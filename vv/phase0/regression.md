# Phase 0 — solver regression suites on the dev laptop (gate G0, part 1)

Run 2026-12-02 on the dev laptop (WSL2 Ubuntu 24.04, i9-13900H, 20 logical CPUs exposed).
Scripts: [`scripts/regression_moose.sh`](../../scripts/regression_moose.sh),
[`scripts/regression_damask.sh`](../../scripts/regression_damask.sh). Logs stay on the machine under
`~/runs/multiform/regression/{moose,damask}-phase0/`.

**Criterion (from the plan, G0):** each code's own regression suite passes on this machine. Skips that the
suite itself decides (missing optional features) are allowed and listed.

| Suite | Version | Result | Wall time |
| --- | --- | --- | --- |
| MOOSE framework (`test/run_tests -j18`) | commit `df92e8c0`, moose-dev 2026.11.09 | **5727 passed**, 564 skipped, 0 failed | 574 s |
| MOOSE solid_mechanics (`modules/solid_mechanics/run_tests -j18`) | same | **1965 passed**, 126 skipped, 0 failed | 233 s |
| DAMASK Fortran + C++ unit tests (`ctest`, debug build) | v3.1.0 | **26/26 passed** | 10 s (+ build) |
| python-damask (`python/tests`) | 3.1.0 | **2506 passed**, 8 skipped | 46 s |
| DAMASK grid integration tests (8 files, see script) | v3.1.0, self-built `DAMASK_grid` | **60 passed** | 2923 s |

**Verdict: pass.**

Notes and deviations:
- PRISMS-Plasticity, the third code in the plan's G0, is not installed. The plan uses it only as a
  cross-check code, so it is deferred to Phase 1, where CP cross-checks begin. Open item.
- DAMASK's remaining integration tests need the `PRIVATE` test-resources repository, which is not public,
  or a mesh/Marc solver that is not built here (`-DMESH=OFF`). They are not run.
- The DAMASK Fortran unit test first failed with SIGFPE inside `MPI_Init` (Open MPI's UCX layer under WSL2,
  only visible because the debug build traps floating-point exceptions). With UCX disabled
  (`OMPI_MCA_pml=ob1`, shared-memory transport) it passes. The same setting is now the default in
  `scripts/run_damask.sh`. This is an environment issue, not a DAMASK defect.
- MOOSE skips are the suite's own capability checks (e.g. features not compiled into this build); counts
  match the install-day run on 2026-12-01 exactly (5727/564 and 1965/126).
- The MOOSE finite-strain example in the plan ("reproduce one MOOSE Solid Mechanics finite-strain example")
  is covered by the solid_mechanics suite: its finite-strain tests compare against gold Exodus files.
