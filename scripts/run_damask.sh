#!/bin/bash
# Run DAMASK_grid on a case directory written by scripts/make_case.py, with a run manifest.
# Usage: scripts/run_damask.sh <casedir> [n_ranks] [extra mpirun args...]
# Ranks, not OpenMP threads: OMP_NUM_THREADS=1 (OpenMP was ~20x slower on this machine, env/INSTALL.md).
set -uo pipefail
CASE=$(realpath "$1"); NP=${2:-1}; shift; shift || true
REPO=$(cd "$(dirname "$0")/.." && pwd)
source ~/miniforge3/etc/profile.d/conda.sh
conda activate damask
# Single node: shared-memory transport (ob1), not UCX, which misbehaves under WSL2 (see regression_damask.sh).
export OMPI_MCA_pml=${OMPI_MCA_pml:-ob1} OMPI_MCA_osc=${OMPI_MCA_osc:-^ucx}
export OMP_NUM_THREADS=1 PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}"
ulimit -s unlimited
cd "$CASE"
CMD=(DAMASK_grid -g geom.vti -l load.yaml -m material.yaml -n numerics.yaml)
if [ "$NP" -gt 1 ]; then CMD=(mpirun -np "$NP" --bind-to none "$@" "${CMD[@]}"); fi
python -m multiform.manifest start "$CASE" -- "${CMD[@]}"
"${CMD[@]}" > damask.log 2>&1
rc=$?
python -m multiform.manifest finish "$CASE" "$rc"
echo "$(basename "$CASE"): exit $rc, $(python -c "import json;print(json.load(open('manifest.json'))['wall_s'])") s"
exit $rc
