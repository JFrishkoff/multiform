#!/bin/bash
# Phase 0 follow-up: does the starting texture explain the gap to Liu et al.?
# Reruns stage 1 only (0 -> 40%, before any regrid) of the three 16x16x32 Cube-RD seeds with the
# starting texture refitted to both 0% curves (materials/texture_cube_rd_liu2010_joint.json).
# Same seeds, solver and increment as the main runs, so the only change is the texture parameters.
# Usage: scripts/phase0_start_texture_test.sh [rootdir]
set -o pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
ROOT=${1:-~/runs/multiform/phase0/start_texture_test}
source ~/miniforge3/etc/profile.d/conda.sh
conda activate damask
export PYTHONPATH="$REPO/src"
mkdir -p "$ROOT"
jobs=()
for s in 1 2 3; do
  d="$ROOT/fft8_cuberdjoint_s$s"
  [ -f "$d/case.json" ] || python "$REPO/scripts/make_case.py" "$d" --kind fft --cells 16 16 32 --grains 1024 --seed $s \
      --texture cube_rd --texture-params "$REPO/materials/texture_cube_rd_liu2010_joint.json" \
      --reductions 0.40 --solver spectral_polarization --d-eps 0.02 > /dev/null
  jobs+=("$d")
done
printf '%s\n' "${jobs[@]}" | xargs -P 3 -I{} sh -c 'python "$0/scripts/run_staged.py" "$1" 2 > "$1/staged.log" 2>&1; echo "$(basename "$1"): rc $?"' "$REPO" {}
python "$REPO/scripts/analyze_psc.py" "${jobs[@]}"
echo ALLDONE
