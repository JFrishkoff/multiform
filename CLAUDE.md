# CLAUDE.md — working notes for agents in this repo

Multiscale deformation-processing simulator: MOOSE (process scale, solid_mechanics) coupled to
DAMASK grid-solver crystal-plasticity RVEs. Hobby project held to R&D-grade V&V: every claim in
`vv/` must be reproducible from a script in this repo plus a run manifest.

## Where things run
- Everything runs in WSL2 Ubuntu 24.04 (`wsl -d Ubuntu-24.04`) on the dev laptop
  (i9-13900H, 64 GB RAM, WSL capped at 48 GB / 20 logical CPUs). See `env/INSTALL.md`.
- The repo itself lives on the Windows drive (`D:\Matsci Side Projects\Multiform`, i.e.
  `/mnt/d/Matsci Side Projects/Multiform` in WSL). **Run output goes to the Linux file system**
  under `~/runs/multiform/...`, never into the repo (`.gitignore` blocks `*.hdf5`, `*.vti`).
- Conda envs: `moose` (MOOSE at `~/projects/moose`), `damask` (python-damask 3.1.0 +
  self-built `DAMASK_grid`). Activate with `source ~/miniforge3/etc/profile.d/conda.sh`.
- From PowerShell, quoting `bash -lc "..."` is fragile: write a script file and run
  `wsl -d Ubuntu-24.04 -- bash -l <script>`.

## DAMASK rules
- Never use the conda-forge `damask-grid` binary (HDF5 attribute crash). Use `env/build_damask_grid.sh`.
- Parallelise with MPI ranks and `OMP_NUM_THREADS=1`; OpenMP threads were ~20x slower here.
- Launch runs through `scripts/run_damask.sh <case> <ranks>` so every run gets `manifest.json`
  (input/output SHA-256, code versions, environment hash, wall time).
- WSL exposes 10 cores x 2 threads with no P-/E-core distinction; Windows decides placement.

## Conventions (tested in `tests/test_orientation.py`)
- Sample frame x = RD, y = TD, z = ND. Bunge Euler angles in degrees.
- Orientation matrix g is passive (sample -> crystal), identical to DAMASK `Rotation.as_matrix()`.
- Texture components and ODF estimator: `src/multiform/texture.py` (kernel ODF, psi0 = 7 deg, m.r.d.).

## Layout
- `src/multiform/` library (orientation, texture, rve case writer, DAMASK result IO, manifests)
- `scripts/` CLIs: case writer, runner, regression suites, timing study, analysis
- `materials/` material cards (one YAML per material, with provenance) and fitted starting textures
- `tests/` pytest; `-m solver` needs `DAMASK_grid` on PATH
- `vv/phaseN/` V&V evidence per roadmap phase: README (method, criteria, verdict), results, figures,
  digitized reference data with provenance
- `env/` environment specs, lock files, install notes
- `docs/` guides; `docs/ai-workflow.md` is how Gemini and Claude split and cross-check work here,
  with templates (spec, parameter provenance, model log, review request) in `docs/templates/`

## Working rules
- Pass/fail criteria are written down before a result is looked at; if one is changed afterwards,
  say so in the V&V README and why.
- Literature data that was digitized by eye is labelled as such, with the figure it came from.
- Run `PYTHONPATH=src python -m pytest` (in the `damask` env) before committing.
- Plan doc: "Multiscale Deformation Processing Simulator: Architecture, Roadmap and V&V Plan"
  (claude.ai artifact). The roadmap phases and V&V IDs (CV-*, SV-*, VAL-*) come from it.
