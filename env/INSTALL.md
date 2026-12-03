# Simulation toolchain install (MOOSE + DAMASK)

Installed and verified 2026-12-01 on the dev laptop (i9-13900H, 20 logical CPUs, 64 GB RAM, RTX 4070 8 GB),
Windows 11 Home build 26200, WSL2 kernel 6.18.58.1, Ubuntu 24.04.5 LTS (distro `Ubuntu-24.04`, stored at `D:\WSL\Ubuntu-24.04`).

## 0. WSL2 (admin, done by hand)

```powershell
wsl --install --no-distribution      # elevated; then reboot
wsl --install -d Ubuntu-24.04 --location "D:\WSL\Ubuntu-24.04"
```

`%USERPROFILE%\.wslconfig` (raises WSL's RAM cap from the 50% default):

```ini
[wsl2]
memory=48GB
processors=20
swap=16GB
```

## 1. Miniforge (inside Ubuntu, no sudo needed)

```bash
curl -fsSLo Miniforge3.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash
conda config --set auto_activate_base false
conda config --add channels https://conda.software.inl.gov/public
```

conda 26.9.4.

## 2. MOOSE (env `moose`)

```bash
conda env create -f moose.yml            # moose-dev 2026.11.09 (mpich)
conda activate moose
mkdir -p ~/projects && cd ~/projects
git clone https://github.com/idaholab/moose.git
cd moose && git checkout df92e8c084c6e1b931186753b28ede80ac3d4b85   # master, 2026-11-27
cd test && make -j18 && ./run_tests -j18
cd ../modules/solid_mechanics && make -j18 && ./run_tests -j18
```

Key versions: moose-dev / moose-build / moose-tools 2026.11.09, moose-petsc 3.26.0, moose-libmesh 2026.10.21_69c4f84,
moose-libmesh-vtk 9.7.1, moose-wasp 2026.10.22_4eb02a2, mpich 5.0.2, gcc/gxx 15.3.0, Python 3.14.10.

Verification:
- Framework tests: 5727 passed, 564 skipped, 0 failed (711 s, -j18)
- solid_mechanics tests: 1965 passed, 126 skipped, 0 failed (247 s, -j18)

Executable: `~/projects/moose/modules/solid_mechanics/solid_mechanics-opt`

## 3. DAMASK (env `damask`, conda-forge only)

**Do not use the prebuilt conda-forge `damask-grid` 3.1.0 binary.** Every build tried
(`hc84c03f_2`, `hbcccf02_1`, `ha27de30_0`, with HDF5 1.14.6 and 2.2.0) aborts at "result init" with
`HDF5 error ... HDF5_utilities.f90:422` ("no attribute name"). The partial result file shows it dies writing the
`compiler_options` attribute; that string embeds the long conda build prefix, and conda's binary prefix
rewriting appears to corrupt the adjacent Fortran string constants. The `python-damask` library is fine.

Instead, the grid solver is compiled from the v3.1.0 source against conda-forge PETSc:

```bash
conda env create -f damask.yml
git clone --depth 1 --branch v3.1.0 https://github.com/damask-multiphysics/DAMASK.git ~/projects/damask-src
bash build_damask_grid.sh            # installs DAMASK_grid into the damask env's bin/
```

Notes on the build script:
- DAMASK 3.1.0's CMake requires PETSc <= 3.25, so PETSc is pinned to 3.25.6.
- conda-forge PETSc's pkg-config does not list the HDF5 Fortran libraries, so
  `-DCMAKE_Fortran_STANDARD_LIBRARIES="-L$CONDA_PREFIX/lib -lhdf5_fortran -lhdf5"` is added.
- Solver is selected with `-DGRID=ON -DMESH=OFF` (not `DAMASK_SOLVER`).
- Release build uses `-O2 -mtune=native -fopenmp`, gfortran 15.3.0.

Key versions: DAMASK 3.1.0 (grid solver from source, python-damask 3.1.0), PETSc 3.25.6, HDF5 2.2.0 (mpi_openmpi),
FFTW 3.3.11 (mpi_openmpi), Open MPI 5.0.11, libfyaml 0.9.6, gfortran 15.3.0, CMake 4.5.1, Python 3.14.10.

Verification: `examples/grid` tensionX on `20grains16x16x16.vti` with the example `material.yaml` and `numerics.yaml`
(phenopowerlaw Al): 100/100 increments converged, result file post-processed with `damask.Result`.
Mean von Mises response: 84 MPa at 0.4% strain, 96 MPa at 7.5% strain.

### Running DAMASK: use MPI ranks, not OpenMP threads

```bash
conda activate damask
ulimit -s unlimited
export OMP_NUM_THREADS=1
mpirun -np 4 DAMASK_grid -g geom.vti -l load.yaml -m material.yaml -n numerics.yaml
```

Measured on the 16^3 example (90 s window, idle machine): serial 28 increments; `mpirun -np 4` 85 increments;
`OMP_NUM_THREADS=4` only 1 increment (about 20x slower than serial, unchanged by `--bind-to none` or
`OMP_WAIT_POLICY=passive`). Cause not yet investigated; keep OMP_NUM_THREADS=1.

Open MPI's UCX transport raises SIGFPE inside `MPI_Init` under WSL2 when floating-point traps are on (DAMASK
debug/test build; `ucp_worker_iface_port_speed`). On one node it is not needed: `scripts/run_damask.sh` and
`scripts/regression_damask.sh` set `OMPI_MCA_pml=ob1 OMPI_MCA_osc=^ucx`.

## 4. Additions on 2026-12-02 (Phase 0)

- `pytest` and `gtest` added to the `damask` env (`conda install --freeze-installed`, no other package changed;
  lock files regenerated). Needed for the multiform tests and DAMASK's own unit tests.
- GitHub CLI 2.106.0 in `~/.local/bin/gh` (official release tarball, checksum verified).
- Regression results on this machine are recorded in `vv/phase0/regression.md`
  (`scripts/regression_moose.sh`, `scripts/regression_damask.sh`).

## Files in this folder

| File | What |
| --- | --- |
| `moose.yml`, `damask.yml` | Minimal, pinned environment specs |
| `*.lock.yml` | Full solved package set (`conda env export`) |
| `*.explicit-linux-64.txt` | Exact URLs + md5 (`conda create --file ...` reproduces bit-for-bit) |
| `build_damask_grid.sh` | DAMASK grid solver build script |
