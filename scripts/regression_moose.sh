#!/bin/bash
# MOOSE regression suites on this machine (Phase 0, gate G0): framework tests and the solid_mechanics module tests.
# Usage: scripts/regression_moose.sh [outdir]   (default ~/runs/multiform/regression/moose-<date>)
# No `set -u`: MOOSE's conda activation scripts reference unset variables.
set -o pipefail
MOOSE=${MOOSE_DIR:-~/projects/moose}
OUT=${1:-~/runs/multiform/regression/moose-$(date +%Y%m%d-%H%M)}
JOBS=${JOBS:-18}
mkdir -p "$OUT"
source ~/miniforge3/etc/profile.d/conda.sh
conda activate moose
summary="$OUT/summary.txt"
: > "$summary"
log() { echo "$*" | tee -a "$summary"; }
log "MOOSE regression $(date -Iseconds) on $(hostname)"
log "moose commit: $(git -C "$MOOSE" rev-parse HEAD)  dirty: $(git -C "$MOOSE" status --porcelain --untracked-files=no | wc -l) files"
log "moose-dev: $(conda list '^moose-dev$' | awk '/moose-dev/{print $2}')"

for d in test modules/solid_mechanics; do
  name=$(basename "$d")
  t0=$SECONDS
  (cd "$MOOSE/$d" && make -j"$JOBS" > "$OUT/${name}_make.log" 2>&1 && ./run_tests -j"$JOBS" --no-color) > "$OUT/${name}_run_tests.log" 2>&1
  rc=$?
  log "$d: rc=$rc  $(grep -E '^[0-9]+ passed' "$OUT/${name}_run_tests.log" | tail -1)  [$((SECONDS-t0)) s]"
done
log "logs: $OUT"
