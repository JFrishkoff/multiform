"""Tiny 8^3 DAMASK plane-strain-compression job: solver installed, BCs honoured, run reproducible.

Marked `solver`; skipped when DAMASK_grid is not on PATH. Runs in CI after the solver build and
locally with `pytest -m solver`. Takes about a minute with 2 MPI ranks.
"""
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

pytestmark = [pytest.mark.solver,
              pytest.mark.skipif(shutil.which('DAMASK_grid') is None, reason='DAMASK_grid not on PATH')]

REPO = Path(__file__).resolve().parents[1]
REDUCTION = 0.20


def _run(case: Path, np_ranks: int = 2) -> Path:
    env = dict(os.environ, OMP_NUM_THREADS='1')
    cmd = ['bash', str(REPO / 'scripts' / 'run_damask.sh'), str(case), str(np_ranks)]
    if np_ranks > 1:
        cmd.append('--oversubscribe')
    subprocess.run(cmd, check=True, env=env)
    return next(case.glob('*.hdf5'))


@pytest.fixture(scope='module')
def runs(tmp_path_factory):
    from multiform.rve import write_case
    out = []
    for name in ('a', 'b'):
        case = write_case(tmp_path_factory.mktemp(name), kind='fft', cells=(8, 8, 8), n_grains=64, seed=3,
                          texture='random', reductions=(REDUCTION,), d_eps=0.02, f_out=1)
        out.append(_run(case))
    return out


def test_converged_and_boundary_conditions(runs):
    from multiform.damask_io import macro_response
    log = (runs[0].parent / 'damask.log').read_text()
    assert 'not converged' not in log.lower()
    m = macro_response(runs[0])
    F = m['F'][-1]
    assert np.isclose(F[2, 2], 1.0 - REDUCTION, rtol=1e-6)           # prescribed ND stretch
    assert np.isclose(F[1, 1], 1.0, atol=1e-9)                          # TD fixed
    assert abs(np.linalg.det(F) - 1.0) < 2e-3                          # plastic incompressibility (+ elastic)
    sig = m['sigma'][-1]
    assert abs(sig[0, 0]) < 1e-2 * abs(sig[2, 2])                       # RD traction-free
    # Flow stress plausibility: sigma_vM ~ M * tau with Taylor factor M ~ 3 and 30 MPa < tau < 90 MPa
    assert 90e6 < m['sigma_vM'][-1] < 300e6


def test_reproducible(runs):
    from multiform.damask_io import compare, increments
    last = increments(runs[0])[-1]
    d = compare(runs[0], runs[1], last)
    assert d['P_max_rel'] < 1e-8 and d['F_max_rel'] < 1e-8 and d['O_max_one_minus_dot'] < 1e-12, d
