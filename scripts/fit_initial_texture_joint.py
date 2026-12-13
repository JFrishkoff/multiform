#!/usr/bin/env python
"""Refit the starting texture to BOTH 0% curves of Liu et al. (2010): Cube-RD fibre (Fig. 6c) and
beta-fibre skeleton (Fig. 5c).

The first fit (scripts/fit_initial_texture.py) used only the Cube-RD fibre; its 0% beta skeleton reads
3-4.5 m.r.d. against Liu's ~1.9. Here the objective is the sum of the mean squared errors of the two
curves, and the fibre extent Phi_max is a fifth free parameter (the first fit fixed it at 45 deg).
Same estimator as the results (KernelODF, psi0 = 7 deg), 16384 model orientations with fixed random
numbers. Writes materials/texture_cube_rd_liu2010_joint.json (the first fit is kept for provenance).
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from multiform.reference import load_fibres  # noqa: E402
from multiform.rve import texture_cube_rd  # noqa: E402
from multiform.texture import KernelODF, beta_fibre, cube_rd_fibre  # noqa: E402

PSI0, N_FIT, N_RUN = 7.0, 16384, 1024
# The full beta-skeleton search costs ~170 s at 16384 orientations, too slow for an optimizer. The fit uses
# a surrogate: 4096 orientations, 5 deg search grid, no refinement (the 0% curves are smooth). The result is
# then evaluated with the full estimator (16384 orientations, 2.5 deg grid + 0.5 deg refinement).
N_SURR = 4096
FAST = dict(step=5.0, refine=None)
ref = load_fibres()
Phi_ref, c_ref = ref[('cpfft_8192FP', 'cubeRD', 0.0)]
phi2_ref, b_ref = ref[('cpfft_8192FP', 'beta', 0.0)]


def unpack(x):
    fc, sc, ff, sf, pm = x
    return dict(f_cube=float(fc), sigma_cube=float(sc), f_fibre=float(ff), sigma_fibre=float(sf), Phi_max=float(pm))


def curves(params, n, seed, fast=False):
    odf = KernelODF(texture_cube_rd(n, rng=seed, **params), psi0_deg=PSI0)
    return cube_rd_fibre(odf, Phi_ref)['f'], beta_fibre(odf, **(FAST if fast else {}))['f']


def errors(x, fast=False):
    c, b = curves(unpack(x), N_SURR if fast else N_FIT, 12345, fast)
    return float(np.mean((c - c_ref) ** 2)), float(np.mean((b - b_ref) ** 2))


def objective(x):
    fc, sc, ff, sf, pm = x
    if fc < 0 or ff < 0 or fc + ff > 1 or not (1 < sc < 30) or not (1 < sf < 30) or not (20 < pm < 90):
        return 1e6
    return sum(errors(x, fast=True))


def run_start(x0):
    r = minimize(objective, x0, method='Nelder-Mead', options={'xatol': 0.05, 'fatol': 1e-3, 'maxiter': 200})
    return list(r.x), float(r.fun)


old = json.loads((ROOT / 'materials' / 'texture_cube_rd_liu2010.json').read_text())['params']
starts = [[old['f_cube'], old['sigma_cube'], old['f_fibre'], old['sigma_fibre'], 45.0],
          [0.3, 9.0, 0.15, 6.0, 60.0], [0.35, 10.0, 0.25, 6.0, 50.0]]
import multiprocessing as mp  # noqa: E402
with mp.get_context('fork').Pool(len(starts)) as pool:  # fork: workers inherit everything above
    results = pool.map(run_start, starts)
for x0, (x, f) in zip(starts, results):
    print(f'start {np.round(x0, 3).tolist()} -> surrogate objective {f:.3f} '
          f'{ {k: round(v, 3) for k, v in unpack(x).items()} }', flush=True)
best_x = min(results, key=lambda t: t[1])[0]

p = {k: round(v, 4) for k, v in unpack(best_x).items()}
e_c, e_b = errors(list(p.values()))
e_c0, e_b0 = errors([old['f_cube'], old['sigma_cube'], old['f_fibre'], old['sigma_fibre'], 45.0])
draws = [curves(p, N_RUN, s) for s in range(1, 6)]
c_fit, b_fit = curves(p, N_FIT, 12345)
res = {'params': p,
       'estimator': {'psi0_deg': PSI0, 'n_fit': N_FIT, 'n_run': N_RUN},
       'targets': {'source': 'Liu et al. 2010 Figs. 6c (Cube-RD) and 5c (beta), 0%, digitized by eye',
                   'cubeRD': {'Phi': Phi_ref.tolist(), 'f': c_ref.tolist()},
                   'beta': {'phi2': phi2_ref.tolist(), 'f': b_ref.tolist()}},
       'fit': {'cubeRD_model': c_fit.round(2).tolist(), 'beta_model': b_fit.round(2).tolist(),
               'rms_cubeRD': round(float(np.sqrt(e_c)), 3), 'rms_beta': round(float(np.sqrt(e_b)), 3)},
       'previous_fit_same_metric': {'rms_cubeRD': round(float(np.sqrt(e_c0)), 3), 'rms_beta': round(float(np.sqrt(e_b0)), 3)},
       'run_draws_seed1to5': {'cubeRD_mean': np.mean([d[0] for d in draws], 0).round(2).tolist(),
                              'beta_mean': np.mean([d[1] for d in draws], 0).round(2).tolist()}}
(ROOT / 'materials' / 'texture_cube_rd_liu2010_joint.json').write_text(json.dumps(res, indent=2))
print(json.dumps({k: res[k] for k in ('params', 'fit', 'previous_fit_same_metric', 'run_draws_seed1to5')}, indent=1))
