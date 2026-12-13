#!/usr/bin/env python
"""Compare the stage-1 (0 -> 40%) reruns with the refitted start against the original start and Liu.

Usage: python scripts/compare_start_texture.py [new_root] [old_root]
Prints a compact table and writes vv/phase0/results/start_texture_test.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'src'))
from multiform.reference import load_fibres  # noqa: E402

NEW = Path(sys.argv[1] if len(sys.argv) > 1 else '~/runs/multiform/phase0/start_texture_test').expanduser()
OLD = Path(sys.argv[2] if len(sys.argv) > 2 else '~/runs/multiform/phase0/texture_regrid').expanduser()
ref = load_fibres()
SRC = 'cpfft_8192FP'


def mean_at(root, pattern, red):
    out = {'beta': [], 'cubeRD': [], 'fractions': []}
    for a in sorted(root.glob(f'{pattern}/analysis.json')):
        for t in json.loads(a.read_text())['targets']:
            if abs(t['reduction_target'] - red) < 1e-9:
                out['beta'].append(t['beta']['f'])
                out['cubeRD'].append(t['cubeRD']['f'])
                out['fractions'].append(t['fractions'])
    n = len(out['beta'])
    fr = {k: float(np.mean([f[k] for f in out['fractions']])) for k in out['fractions'][0]}
    return n, np.mean(out['beta'], 0), np.mean(out['cubeRD'], 0), fr


def nmad(f, fr):
    return float(np.mean(np.abs(f - fr)) / np.mean(fr))


res = {}
for label, root, pat in [('original start', OLD, 'fft8_cuberd_s[0-9]'), ('joint refit', NEW, 'fft8_cuberdjoint_s[0-9]')]:
    for red in (0.0, 0.40):
        n, b, c, fr = mean_at(root, pat, red)
        bref, cref = ref[(SRC, 'beta', red)][1], ref[(SRC, 'cubeRD', red)][1]
        res[f'{label} {red:.0%}'] = dict(n_seeds=n, nmad_beta=round(nmad(b, bref), 3),
                                         mad_cubeRD=round(float(np.mean(np.abs(c - cref))), 2),
                                         beta_max=round(float(b.max()), 2), beta_max_liu=round(float(bref.max()), 2),
                                         peak_phi2=float(np.asarray(ref[(SRC, 'beta', red)][0])[int(np.argmax(b))]),
                                         peak_phi2_liu=float(np.asarray(ref[(SRC, 'beta', red)][0])[int(np.argmax(bref))]),
                                         fractions={k: round(v, 3) for k, v in fr.items()})
for k, v in res.items():
    print(f'{k:20s} n={v["n_seeds"]} NMAD_beta={v["nmad_beta"]:.3f} MAD_cubeRD={v["mad_cubeRD"]:.2f} '
          f'beta_max={v["beta_max"]} (Liu {v["beta_max_liu"]}) peak_phi2={v["peak_phi2"]} (Liu {v["peak_phi2_liu"]}) '
          f'frac={v["fractions"]}')
(REPO / 'vv/phase0/results/start_texture_test.json').write_text(json.dumps(res, indent=1))
