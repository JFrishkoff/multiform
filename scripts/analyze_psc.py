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


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('rundirs', nargs='+')
    p.add_argument('--psi0', type=float, default=7.0)
    p.add_argument('--suffix', default='')
    a = p.parse_args()
    for d in map(Path, a.rundirs):
        res = analyse(d, a.psi0)
        (d / f'analysis{a.suffix}.json').write_text(json.dumps(res, indent=1))
        print(d.name, 'complete' if res['complete'] else 'INCOMPLETE', len(res['targets']), 'targets')
