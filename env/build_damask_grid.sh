#!/bin/bash
# Build the DAMASK 3.1.0 grid solver from source against the conda-forge `damask` env (see damask.yml, INSTALL.md).
# Expects the source at $DAMASK_SRC (default ~/projects/damask-src;
#   git clone --depth 1 --branch v3.1.0 https://github.com/damask-multiphysics/DAMASK.git).
# Uses the active conda env if CONDA_PREFIX is set (CI), otherwise activates `damask` from ~/miniforge3.
set -eo pipefail
if [ -z "${CONDA_PREFIX:-}" ] || [ "$(basename "$CONDA_PREFIX")" != "damask" ]; then
  source ~/miniforge3/etc/profile.d/conda.sh
  conda activate damask
fi
export PETSC_DIR=$CONDA_PREFIX
SRC=${DAMASK_SRC:-~/projects/damask-src}
cd "$SRC"
rm -rf build/grid
cmake -S . -B build/grid -DGRID=ON -DMESH=OFF -DTEST=OFF \
  -DCMAKE_INSTALL_PREFIX=$CONDA_PREFIX -DCMAKE_BUILD_TYPE=RELEASE \
  "-DCMAKE_Fortran_STANDARD_LIBRARIES=-L$CONDA_PREFIX/lib -lhdf5_fortran -lhdf5"
cmake --build build/grid -j"${JOBS:-6}"
cmake --install build/grid
which DAMASK_grid
