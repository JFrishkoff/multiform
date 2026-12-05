#!/usr/bin/env python
"""Audit what regridding does to grains in staged runs (scripts/run_staged.py).

The regrid mapping is deterministic (damask.grid_filters.regrid on the stage end state), so it is
recomputed here from the stored results and checked against the next stage's initial orientations
(they must agree exactly). Grain IDs start as the Voronoi grain of every point (stage1/geom.vti) and are
carried through each mapping. For every regrid it reports:
  - grains alive before/after, grains lost, and the volume (point) fraction of the old RVE they held;
  - component fractions (15 deg, nearest; Cube, Goss, Brass, S, Copper, other) of the old points,
    of the new points, and of the points that were dropped (not sampled by any new point);
  - the beta-fibre (kernel ODF, psi0 = 7 deg) of old and new points, NMAD(new vs old) and max f.
A dropped-point component mix that differs from the old mix means biased loss; equal mixes mean noise.

Usage: python scripts/regrid_grain_audit.py <rundir> [...] --out <dir>
Writes <out>/regrid_audit.json and <out>/regrid_audit.csv (one row per run and regrid).
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'src'))
from multiform.orientation import euler_to_matrix, misorientation_to  # noqa: E402
from multiform.regrid import _cells_for, end_state  # noqa: E402
from multiform.texture import COMPONENTS, ROLLING_COMPONENTS, KernelODF, beta_fibre  # noqa: E402

LABELS = list(ROLLING_COMPONENTS) + ['other']


def labels(g, tol=15.0):
    ang = np.stack([misorientation_to(g, euler_to_matrix(COMPONENTS[n].euler)) for n in ROLLING_COMPONENTS])
    near = np.argmin(ang, axis=0)
    inside = ang[near, np.arange(len(g))] <= tol
    return np.where(inside, near, len(ROLLING_COMPONENTS))


def mix(lab):
    return {n: float(np.mean(lab == i)) if len(lab) else float('nan') for i, n in enumerate(LABELS)}


def qmat(q):
    import damask
    return damask.Rotation(q).as_matrix()


def initial_O(stage_dir):
    import damask
    r = damask.Result(str(next(stage_dir.glob('*.hdf5'))))
    r = r.view(increments=r.increments[0])
    return np.asarray(r.place('O'), float).reshape(-1, 4)


def audit(run: Path):
    import damask
    staged = json.loads((run / 'staged.json').read_text())
    stages = [run / f'stage{k}' for k in range(1, len(staged['plan']) + 1) if (run / f'stage{k}').exists()]
    grain = np.asarray(damask.GeomGrid.load(stages[0] / 'geom.vti').material).flatten(order='F')
    n0 = len(np.unique(grain))
    rows = []
    for k in range(len(stages) - 1):
        st = end_state(next(stages[k].glob('*.hdf5')))
        info = json.loads((stages[k + 1] / 'regrid.json').read_text())
        F_field = st['F'].reshape(tuple(st['cells']) + (3, 3), order='F')
        cells_b = np.array(info['cells'])
        assert np.array_equal(_cells_for(st['size'] * np.abs(np.diag(st['F'].mean(0))), int(np.prod(st['cells']))),
                              cells_b), 'cells differ from the run'
        src = np.asarray(damask.grid_filters.regrid(st['size'], F_field, cells_b)).flatten(order='F')
        q_new = initial_O(stages[k + 1])
        dev = float(np.max(1.0 - np.abs(np.sum(st['O'][src] * q_new, axis=1))))
        g_old = qmat(st['O'])
        g_new = g_old[src]
        dropped = np.setdiff1d(np.arange(len(g_old)), src)
        lab_old = labels(g_old)
        b_old = beta_fibre(KernelODF(g_old, psi0_deg=7.0))['f']
        b_new = beta_fibre(KernelODF(g_new, psi0_deg=7.0))['f']
        new_grain = grain[src]
        alive_before, alive_after = np.unique(grain), np.unique(new_grain)
        lost = np.setdiff1d(alive_before, alive_after)
        rows.append({
            'run': run.name, 'regrid': k + 1, 'r_at_regrid': staged['plan'][k]['r_end'],
            'mapping_check_max_1_minus_dot': dev,
            'points_old': len(g_old), 'points_new': len(src), 'points_dropped_frac': len(dropped) / len(g_old),
            'grains_start': int(n0), 'grains_before': len(alive_before), 'grains_after': len(alive_after),
            'grains_lost': len(lost), 'lost_grain_volume_frac': float(np.isin(grain, lost).mean()),
            'mix_old': mix(lab_old), 'mix_new': mix(lab_old[src]), 'mix_dropped': mix(lab_old[dropped]),
            'beta_old': np.round(b_old, 3).tolist(), 'beta_new': np.round(b_new, 3).tolist(),
            'beta_nmad_new_vs_old': float(np.mean(np.abs(b_new - b_old)) / np.mean(b_old)),
            'beta_max_old': float(np.max(b_old)), 'beta_max_new': float(np.max(b_new)),
        })
        grain = new_grain
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument('rundirs', nargs='+')
    p.add_argument('--out', required=True)
    a = p.parse_args()
    out = Path(a.out).expanduser()
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for d in a.rundirs:
        rows += audit(Path(d).expanduser())
        print(d, 'done', flush=True)
    (out / 'regrid_audit.json').write_text(json.dumps(rows, indent=1))
    keys = ['run', 'regrid', 'r_at_regrid', 'grains_before', 'grains_after', 'grains_lost', 'lost_grain_volume_frac',
            'points_dropped_frac', 'beta_nmad_new_vs_old', 'beta_max_old', 'beta_max_new', 'mapping_check_max_1_minus_dot']
    with open(out / 'regrid_audit.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(keys + [f'{w_}_{n}' for w_ in ('old', 'new', 'dropped') for n in LABELS])
        for r in rows:
            w.writerow([round(r[k], 5) if isinstance(r[k], float) else r[k] for k in keys]
                       + [round(r[f'mix_{w_}'][n], 4) for w_ in ('old', 'new', 'dropped') for n in LABELS])


if __name__ == '__main__':
    main()
