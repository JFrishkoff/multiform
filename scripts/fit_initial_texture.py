#!/usr/bin/env python
"""Fit the parametric Cube + Cube-RD-fibre + random starting texture to Liu et al. (2010) 0% data.

Liu et al. give the starting texture only as figures (Cube with scatter about RD towards Goss,
Fig. 3; Cube-RD fibre at 0% in Figs. 6b/c). We fit (f_cube, sigma_cube, f_fibre, sigma_fibre) so
that the texture model, analysed with the same estimator used for the results (KernelODF,
psi0 = 7 deg), reproduces the 0% Cube-RD fibre (digitized, Fig. 6c). The fit uses 16384 model
orientations with fixed random numbers (deterministic objective); the 1024-orientation draws used
in the runs are then checked against the target, and the beta fibre at 0% is reported.
Writes materials/texture_cube_rd_liu2010.json.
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
ref = load_fibres()
Phi_ref, f_ref = ref[('cpfft_8192FP', 'cubeRD', 0.0)]


def unpack(x):
    fc, sc, ff, sf = x
    return dict(f_cube=float(fc), sigma_cube=float(sc), f_fibre=float(ff), sigma_fibre=float(sf))


def curve(params, n, seed):
    return cube_rd_fibre(KernelODF(texture_cube_rd(n, rng=seed, **params), psi0_deg=PSI0), Phi_ref)['f']


def objective(x):
    fc, sc, ff, sf = x
    if fc < 0 or ff < 0 or fc + ff > 1 or not (1 < sc < 30) or not (1 < sf < 30):
        return 1e6
    return float(np.mean((curve(unpack(x), N_FIT, 12345) - f_ref) ** 2))


best = None
for x0 in ([0.3, 9.0, 0.3, 6.0], [0.2, 8.0, 0.4, 8.0], [0.4, 11.0, 0.2, 5.0]):
    r = minimize(objective, x0, method='Nelder-Mead', options={'xatol': 0.05, 'fatol': 1e-3, 'maxiter': 400})
    print(f'start {x0} -> rms {np.sqrt(r.fun):.3f} {unpack(r.x)}', flush=True)
    if best is None or r.fun < best.fun:
        best = r

p = {k: round(v, 4) for k, v in unpack(best.x).items()}
fit_curve = curve(p, N_FIT, 12345)
run_curves = np.array([curve(p, N_RUN, s) for s in range(1, 6)])      # the seeds used for the runs
b = beta_fibre(KernelODF(texture_cube_rd(N_RUN, rng=1, **p), psi0_deg=PSI0))
res = {'params': p,
       'estimator': {'psi0_deg': PSI0, 'n_fit': N_FIT, 'n_run': N_RUN},
       'target': {'source': 'Liu et al. 2010 Fig. 6c, 0% (digitized by eye)', 'Phi': Phi_ref.tolist(),
                  'f': f_ref.tolist()},
       'fit': {'model_f': fit_curve.round(2).tolist(), 'rms': round(float(np.sqrt(best.fun)), 3)},
       'run_draws_seed1to5': {'mean': run_curves.mean(0).round(2).tolist(), 'std': run_curves.std(0).round(2).tolist()},
       'check_beta_0pct_seed1': {'phi2': b['phi2'].tolist(), 'model': b['f'].round(2).tolist(),
                                 'target_cpfft_8192FP': ref[('cpfft_8192FP', 'beta', 0.0)][1].tolist()}}
(ROOT / 'materials' / 'texture_cube_rd_liu2010.json').write_text(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
