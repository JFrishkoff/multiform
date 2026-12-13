"""Staged plane-strain compression with regridding between stages (DAMASK grid solver).

A spectral solver on a fixed reference grid becomes ill-conditioned as the RVE flattens: in the Phase 0
runs the iterations per increment rose from ~35 to the cap of 250 by ~60-70% reduction, after which
the polarization solver accepted diverged (NaN) states. Here the loading is split into stages that end
every `stage_reduction` (default 40%) of thickness reduction. After each stage the deformed RVE is mapped
onto a new regular grid (damask.grid_filters.regrid: nearest deformed point for every new grid point),
whose box is the deformed box. Every new point becomes its own material entry carrying the mapped
orientation and slip resistance; the next stage starts stress-free from F = I on that grid.

What is carried over: crystal orientation and slip resistance xi (all latent-hardening ratios are 1 in
the AA1200 card, so xi is the same on all 12 systems of a point and is carried as a scalar, binned into
`xi_bins` phases that differ only in xi_0). What is not: elastic stresses (a short reloading transient
at the start of each stage) and sub-voxel geometry (nearest-point sampling).
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import yaml

from .rve import load_material_card, numerics, psc_loadcase


def stage_plan(targets, stage_reduction: float = 0.40):
    """Split global target reductions into stages that end every stage_reduction of thickness.

    Returns a list of dicts {r_start, r_end, global_targets, local_targets}; local reductions are
    relative to the thickness at the start of the stage. The last stage ends on the last target.
    """
    targets = sorted(float(t) for t in targets)
    final = targets[-1]
    ends, h = [], 1.0
    while True:
        h *= 1.0 - stage_reduction
        r = 1.0 - h
        if r >= final - 1e-9:
            ends.append(final)
            break
        ends.append(r)
    plan, r0 = [], 0.0
    for r1 in ends:
        g = [t for t in targets if r0 + 1e-9 < t < r1 - 1e-9] + [r1]
        local = [1.0 - (1.0 - t) / (1.0 - r0) for t in g]
        plan.append({'r_start': r0, 'r_end': r1, 'global_targets': g, 'local_targets': local,
                     'is_target': [any(abs(t - x) < 1e-9 for x in targets) for t in g]})
        r0 = r1
    return plan


def _cells_for(size, n_points: int, even: bool = True, ranks: int = 1):
    """Cell counts proportional to the box edges (near-cubic voxels) with about n_points in total.

    DAMASK distributes z slabs over MPI ranks in equal blocks and stops with "Cannot distribute MPI
    processes" if a rank would get none (e.g. 10 slabs on 6 ranks), so cells_z is rounded up to a
    multiple of the rank count.
    """
    size = np.asarray(size, float)
    h = (np.prod(size) / n_points) ** (1.0 / 3.0)
    c = np.maximum(2, np.round(size / h / (2 if even else 1)).astype(int) * (2 if even else 1))
    if ranks > 1:
        c[2] = int(np.ceil(c[2] / ranks) * ranks)
    return c


def end_state(h5):
    """Orientation (quaternions), scalar slip resistance and F at the last increment, in grid cell order."""
    import damask
    r = damask.Result(str(h5))
    r = r.view(increments=r.increments[-1])
    F = np.asarray(r.place('F'), float).reshape(-1, 3, 3)
    O = np.asarray(r.place('O'), float).reshape(-1, 4)
    xi = np.asarray(r.place('xi_sl'), float).reshape(len(F), -1)
    return {'cells': np.array(r.cells), 'size': np.array(r.size), 'F': F, 'O': O, 'xi': xi}


def check_state(state, detF_tol: float = 5e-3) -> dict:
    """Numerical sanity of a stage end state: finite fields and plastic incompressibility of F_bar."""
    F_bar = state['F'].mean(axis=0)
    finite = bool(np.all(np.isfinite(state['F'])) and np.all(np.isfinite(state['O']))
                  and np.all(np.isfinite(state['xi'])))
    det = float(np.linalg.det(F_bar)) if finite else float('nan')
    return {'finite': finite, 'det_F_bar': det, 'F_bar_diag': np.diag(F_bar).tolist() if finite else None,
            'ok': finite and abs(det - 1.0) <= detF_tol}


def write_next_stage(state, outdir, *, material: str, local_targets, d_eps: float, f_out: int,
                     solver: str, n_points: int | None = None, xi_bins: int = 16, ranks: int = 1) -> dict:
    """Regrid a stage end state and write the next stage's DAMASK inputs into outdir."""
    import damask
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    cells_a, size_a = state['cells'], state['size']
    n = int(np.prod(cells_a)) if n_points is None else n_points
    F_field = state['F'].reshape(tuple(cells_a) + (3, 3), order='F')
    F_bar = state['F'].mean(axis=0)
    cells_b = _cells_for(size_a * np.abs(np.diag(F_bar)), n, ranks=ranks)
    idx, size_b = damask.grid_filters.regrid(size_a, F_field, cells_b, return_size=True)
    src = np.asarray(idx).flatten(order='F')                     # flat cell-order index into grid A

    O = state['O'][src]
    xi = state['xi'][src].mean(axis=1)                           # equal on all systems (latent ratios 1)
    lo, hi = float(xi.min()), float(xi.max())
    nb = 1 if hi - lo < 1e3 else xi_bins                          # < 1 kPa spread: one phase
    edges = np.linspace(lo, hi, nb + 1)
    b = np.clip(np.digitize(xi, edges[1:-1]), 0, nb - 1)

    card = load_material_card(material)
    (base_name, base_phase), = card['phase'].items()
    phases = {}
    for k in range(nb):
        p = copy.deepcopy(base_phase)
        v = float(xi[b == k].mean()) if np.any(b == k) else float(edges[k])
        p['mechanical']['plastic']['xi_0_sl'] = [v]
        phases[f'{base_name}_xi{k:02d}'] = p
    cfg = damask.ConfigMaterial()
    cfg['phase'] = phases
    cfg['homogenization'] = {'SX': {'N_constituents': 1, 'mechanical': {'type': 'pass'}}}
    names = np.array(list(phases))[b]
    cfg = cfg.material_add(O=damask.Rotation(O), phase=names, homogenization='SX')
    grid = damask.GeomGrid(material=np.arange(len(src)).reshape(tuple(cells_b), order='F'), size=size_b)

    grid.save(out / 'geom.vti')
    cfg.save(out / 'material.yaml')
    with open(out / 'load.yaml', 'w') as fh:
        yaml.safe_dump(psc_loadcase(local_targets, d_eps=d_eps, f_out=f_out, solver=solver), fh, sort_keys=False)
    with open(out / 'numerics.yaml', 'w') as fh:
        yaml.safe_dump(numerics(), fh, sort_keys=False)
    info = {'cells_from': cells_a.tolist(), 'size_from': size_a.tolist(), 'cells': cells_b.tolist(),
            'size': np.asarray(size_b).tolist(), 'F_bar_from': F_bar.tolist(),
            'points_sampled_fraction': float(len(np.unique(src)) / len(state['F'])),
            'xi_MPa': {'min': lo / 1e6, 'max': hi / 1e6, 'bins': nb}}
    (out / 'regrid.json').write_text(json.dumps(info, indent=1))
    return info
