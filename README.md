# multiform

Multiscale deformation-processing simulator: a MOOSE process model (rolling first) coupled to
DAMASK crystal-plasticity RVEs, with a documented verification and validation trail.

Hobby project, R&D-grade rigor: every result in `vv/` comes with the script that made it, a run
manifest, and pass/fail criteria that were written down before the result was looked at.

## Status

| Phase | What | State |
| --- | --- | --- |
| 0 | Toolchain, regression suites, repo + CI, reproduce a published rolling texture | in progress |
| 1 | Single-scale baselines (CP calibration, MOOSE rolling with J2) | not started |
| 2 | One-way coupling: streamline histories drive RVEs | not started |
| 3 | Sequential feedback (fitted anisotropic yield, multi-pass) | not started |
| 4 | Surrogate-accelerated coupling | not started |
| 5 | Spin and flow forming (reduced models) | not started |

## Getting started

Everything runs in WSL2 Ubuntu 24.04. Install the toolchain as described in [env/INSTALL.md](env/INSTALL.md).
