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

## Layout

| Path | What |
| --- | --- |
| `src/multiform/` | Library: orientation conventions, texture analysis (kernel ODF, fibres, components), DAMASK case writer, result IO, run manifests |
| `scripts/` | Command-line tools: write a case, run DAMASK with a manifest, analyse, regression suites |
| `materials/` | Material cards (one YAML per material, with provenance) |
| `tests/` | pytest; `-m solver` runs a tiny DAMASK job and needs `DAMASK_grid` on PATH |
| `vv/phaseN/` | V&V evidence per roadmap phase |
| `env/` | Conda environment specs, lock files, install notes |
| `docs/` | Working guides, e.g. [the Gemini + Claude workflow](docs/ai-workflow.md) and its templates |

## Quick start (WSL2 Ubuntu 24.04)

Install the toolchain as described in [env/INSTALL.md](env/INSTALL.md), then:

```bash
source ~/miniforge3/etc/profile.d/conda.sh && conda activate damask
export PYTHONPATH=$PWD/src
python -m pytest                       # unit tests + solver smoke test
python scripts/make_case.py ~/runs/multiform/demo --kind fft --cells 8 8 16 --grains 256 \
    --texture random --reductions 0.5
bash scripts/run_damask.sh ~/runs/multiform/demo 2      # writes manifest.json next to the result
python scripts/analyze_psc.py ~/runs/multiform/demo     # beta fibre, components, stress
```

Simulation output belongs on the Linux file system (`~/runs/...`), not in the repository.
Run DAMASK with MPI ranks and `OMP_NUM_THREADS=1` (OpenMP threads were about 20 times slower here).
