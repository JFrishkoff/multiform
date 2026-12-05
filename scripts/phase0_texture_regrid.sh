#!/bin/bash
# Phase 0 rolling-texture reproduction, rerun with regridding every 40% reduction (scripts/run_staged.py).
# Same cases as scripts/phase0_texture_runs.sh (same seeds, so stage 1 has the same geometry and
# orientations); the Taylor runs did not need regridding and their analyses are copied over.
# Idempotent: finished stages are skipped. Usage: scripts/phase0_texture_regrid.sh [rootdir] [oldroot]
set -o pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
ROOT=${1:-~/runs/multiform/phase0/texture_regrid}
OLD=${2:-~/runs/multiform/phase0/texture}
SLOTS=${SLOTS:-5}; RANKS=${RANKS:-2}
source ~/miniforge3/etc/profile.d/conda.sh
conda activate damask
export PYTHONPATH="$REPO/src"
mkdir -p "$ROOT"
mk() { [ -f "$ROOT/$1/case.json" ] || python "$REPO/scripts/make_case.py" "$ROOT/$1" "${@:2}" > /dev/null; echo "$ROOT/$1"; }
POLAR=(--solver spectral_polarization --d-eps 0.02)

jobs=()
for s in 1 2 3; do jobs+=("$(mk fft8_cuberd_s$s --kind fft --cells 16 16 32 --grains 1024 --seed $s --texture cube_rd "${POLAR[@]}")"); done
for s in 1 2 3 4 5; do jobs+=("$(mk fft1_cuberd_s$s --kind fft --cells 8 8 16 --grains 1024 --seed $s --texture cube_rd)"); done
jobs+=("$(mk fft1_cuberdpolar_s1 --kind fft --cells 8 8 16 --grains 1024 --seed 1 --texture cube_rd "${POLAR[@]}")")
jobs+=("$(mk fft1_random_s1 --kind fft --cells 8 8 16 --grains 1024 --seed 1 --texture random)")
for s in 1 2 3; do mkdir -p "$ROOT/taylor_cuberd_s$s"; cp "$OLD/taylor_cuberd_s$s/analysis.json" "$ROOT/taylor_cuberd_s$s/"; done

echo "queue: ${#jobs[@]} staged jobs, $SLOTS slots x $RANKS ranks, started $(date -Iseconds)"
printf '%s\n' "${jobs[@]}" | xargs -P "$SLOTS" -I{} sh -c 'python "$0/scripts/run_staged.py" "$1" "$2" > "$1/staged.log" 2>&1; echo "$(basename "$1"): rc $?"' "$REPO" {} "$RANKS"
echo "queue finished $(date -Iseconds)"
python "$REPO/scripts/analyze_psc.py" "${jobs[@]}"
