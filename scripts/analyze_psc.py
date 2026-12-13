#!/usr/bin/env python
"""Analyse finished plane-strain-compression runs: per-run texture and stress at each target reduction.

Writes <rundir>/analysis.json with, for every target reduction:
  beta fibre skeleton (phi2 = 45..90 step 5), Cube-RD fibre (Phi = 0..45 step 5),
  component fractions (15 deg, nearest), macroscopic F, Cauchy stress, von Mises stress.
Usage: python scripts/analyze_psc.py <rundir> [<rundir> ...] [--psi0 7]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from multiform import damask_io  # noqa: E402
from multiform.texture import KernelODF, beta_fibre, component_fractions, cube_rd_fibre  # noqa: E402


def target_increments(rundir: Path):
    load = yaml.safe_load((rundir / 'load.yaml').read_text())
    case = json.loads((rundir / 'case.json').read_text())
    n = np.cumsum([s['discretization']['N'] for s in load['loadstep']])
    return [0] + n.tolist(), [0.0] + case['reductions']


def analyse(rundir: Path, psi0: float) -> dict:
    h5 = next(rundir.glob('*.hdf5'))
    available = set(damask_io.increments(h5))
    incs, reds = target_increments(rundir)
    macro = damask_io.macro_response(h5)
    out = {'run': rundir.name, 'case': json.loads((rundir / 'case.json').read_text()), 'psi0_deg': psi0,
           'complete': incs[-1] in available, 'targets': []}
    for inc, red in zip(incs, reds):
        if inc not in available:
            continue
        g = damask_io.orientations(h5, inc)
        odf = KernelODF(g, psi0_deg=psi0)
        b = beta_fibre(odf)
        c = cube_rd_fibre(odf)
        k = int(np.where(macro['increment'] == inc)[0][0])
        out['targets'].append({
            'increment': inc, 'reduction_target': red,
            'reduction_actual': float(macro['reduction'][k]),
            'det_F': float(np.linalg.det(macro['F'][k])),
            'sigma_MPa': (macro['sigma'][k] / 1e6).round(3).tolist(),
            'sigma_vM_MPa': float(macro['sigma_vM'][k] / 1e6),
            'beta': {key: np.round(v, 3).tolist() for key, v in b.items()},
            'cubeRD': {key: np.round(v, 3).tolist() for key, v in c.items()},
            'fractions': {key: round(v, 5) for key, v in component_fractions(g).items()},
        })
    out['curve'] = {'eps_vM': macro['eps_vM'].round(5).tolist(),
                    'sigma_vM_MPa': (macro['sigma_vM'] / 1e6).round(3).tolist(),
                    'reduction': macro['reduction'].round(5).tolist()}
    return out


def _target(g, psi0, inc, red, reduction_actual, det_f, sigma, sigma_vm):
    odf = KernelODF(g, psi0_deg=psi0)
    b, c = beta_fibre(odf), cube_rd_fibre(odf)
    return {'increment': inc, 'reduction_target': red, 'reduction_actual': float(reduction_actual),
            'det_F': float(det_f), 'sigma_MPa': (sigma / 1e6).round(3).tolist(), 'sigma_vM_MPa': float(sigma_vm / 1e6),
            'beta': {key: np.round(v, 3).tolist() for key, v in b.items()},
            'cubeRD': {key: np.round(v, 3).tolist() for key, v in c.items()},
            'fractions': {key: round(v, 5) for key, v in component_fractions(g).items()}}


def analyse_staged(rundir: Path, psi0: float) -> dict:
    """Staged (regridded) run, scripts/run_staged.py: chain the stages into one history.

    Thickness: h/h0 = prod over stages of F_bar_zz; det F: product of the stage det(F_bar); strain offsets add.
    """
    staged = json.loads((rundir / 'staged.json').read_text())
    case = json.loads((rundir / 'case.json').read_text())
    out = {'run': rundir.name, 'case': case, 'psi0_deg': psi0, 'staged': True,
           'complete': staged['status'] == 'done', 'targets': [],
           'curve': {'eps_vM': [], 'sigma_vM_MPa': [], 'reduction': []}}
    h_rel, det_acc, eps0 = 1.0, 1.0, 0.0
    for k, st in enumerate(staged['plan'], start=1):
        d = rundir / f'stage{k}'
        h5s = list(d.glob('*.hdf5'))
        if not h5s:
            break
        h5 = h5s[0]
        available = set(damask_io.increments(h5))
        load = yaml.safe_load((d / 'load.yaml').read_text())
        incs = np.cumsum([s['discretization']['N'] for s in load['loadstep']]).tolist()
        reds = list(st['global_targets'])
        if k == 1:
            incs, reds = [0] + incs, [0.0] + reds
        macro = damask_io.macro_response(h5)
        for inc, red in zip(incs, reds):
            if inc not in available:
                continue
            j = int(np.where(macro['increment'] == inc)[0][0])
            F = macro['F'][j]
            out['targets'].append(_target(damask_io.orientations(h5, inc), psi0, inc, red,
                                          1.0 - h_rel * F[2, 2], det_acc * np.linalg.det(F),
                                          macro['sigma'][j], macro['sigma_vM'][j]))
            out['targets'][-1]['stage'] = k
        out['curve']['eps_vM'] += (eps0 + macro['eps_vM']).round(5).tolist()
        out['curve']['sigma_vM_MPa'] += (macro['sigma_vM'] / 1e6).round(3).tolist()
        out['curve']['reduction'] += (1.0 - h_rel * macro['F'][:, 2, 2]).round(5).tolist()
        F_end = macro['F'][-1]
        h_rel *= F_end[2, 2]
        det_acc *= np.linalg.det(F_end)
        eps0 += macro['eps_vM'][-1]
    # keep only the global targets (stage ends that are not targets are bookkeeping)
    wanted = {0.0, *map(float, case['reductions'])}
    out['targets'] = [t for t in out['targets'] if any(abs(t['reduction_target'] - w) < 1e-9 for w in wanted)]
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('rundirs', nargs='+')
    p.add_argument('--psi0', type=float, default=7.0)
    p.add_argument('--suffix', default='')
    a = p.parse_args()
    for d in map(Path, a.rundirs):
        res = analyse_staged(d, a.psi0) if (d / 'staged.json').exists() else analyse(d, a.psi0)
        (d / f'analysis{a.suffix}.json').write_text(json.dumps(res, indent=1))
        print(d.name, 'complete' if res['complete'] else 'INCOMPLETE', len(res['targets']), 'targets')
