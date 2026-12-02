#!/bin/bash
# Phase 0 rolling-texture reproduction (Liu et al. 2010): write all cases, then run them through a
# fixed-width queue (SLOTS concurrent jobs, RANKS MPI ranks each). Idempotent: finished runs are skipped.
# Usage: scripts/phase0_texture_runs.sh [rootdir]   (default ~/runs/multiform/phase0/texture)
set -o pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
ROOT=${1:-~/runs/multiform/phase0/texture}
SLOTS=${SLOTS:-5}; RANKS=${RANKS:-2}
source ~/miniforge3/etc/profile.d/conda.sh
conda activate damask
export PYTHONPATH="$REPO/src"
mkdir -p "$ROOT"
mk() { [ -f "$ROOT/$1/case.json" ] || python "$REPO/scripts/make_case.py" "$ROOT/$1" "${@:2}" > /dev/null; echo "$ROOT/$1"; }

jobs=()
# 8 Fourier points per grain (16x16x32, Liu Fig. 5c/6c), recrystallisation starting texture
for s in 1 2 3; do jobs+=("$(mk fft8_cuberd_s$s --kind fft --cells 16 16 32 --grains 1024 --seed $s --texture cube_rd)"); done
# full-constraints Taylor, same starting orientations as fft*_s1..3
for s in 1 2 3; do jobs+=("$(mk taylor_cuberd_s$s --kind taylor --grains 1024 --seed $s --texture cube_rd)"); done
# 1 Fourier point per grain (8x8x16, Liu Fig. 5b/6b)
for s in 1 2 3 4 5; do jobs+=("$(mk fft1_cuberd_s$s --kind fft --cells 8 8 16 --grains 1024 --seed $s --texture cube_rd)"); done
# textbook check from a random start
jobs+=("$(mk fft8_random_s1 --kind fft --cells 16 16 32 --grains 1024 --seed 1 --texture random)")

todo=()
for j in "${jobs[@]}"; do
  if [ -f "$j/manifest.json" ] && python -c "import json,sys;sys.exit(json.load(open('$j/manifest.json')).get('exit_code',1))" 2>/dev/null; then
    echo "done: $(basename "$j")"
  else
    todo+=("$j")
  fi
done
echo "queue: ${#todo[@]} jobs, $SLOTS slots x $RANKS ranks"
printf '%s\n' "${todo[@]}" | xargs -P "$SLOTS" -I{} bash "$REPO/scripts/run_damask.sh" {} "$RANKS"
python "$REPO/scripts/analyze_psc.py" "${jobs[@]}"
