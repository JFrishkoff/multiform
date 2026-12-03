#!/bin/bash
# Phase 0 timing study: 16^3 and 32^3 RVEs (32 points per grain, random texture, AA1200 card), plane-strain
# compression with the production numerics (spectral_polarization, d_eps = 0.02), on 1, 2, 4 and 6 MPI ranks,
# one job at a time on an otherwise idle machine.
#
# Full runs to 70% reduction would take about a day for 32^3 on one rank, so every configuration runs a
# fixed window of 6 increments (to 11.3% reduction, past the elastic-plastic transition), and one full
# 16^3 run to 70% on 6 ranks gives the ratio (time to 70%) / (time of the window) used to extrapolate.
# Usage: scripts/timing_study.sh [rootdir]   (default ~/runs/multiform/phase0/timing)
set -o pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
ROOT=${1:-~/runs/multiform/phase0/timing}
source ~/miniforge3/etc/profile.d/conda.sh
conda activate damask
export PYTHONPATH="$REPO/src"
mkdir -p "$ROOT"
WINDOW_RED=0.11307956328284252        # 1 - exp(-0.12): 6 increments of d_eps = 0.02

run_one() {  # name cells np reduction
  local d="$ROOT/$1"
  if [ -f "$d/manifest.json" ] && grep -q '"exit_code": 0' "$d/manifest.json"; then echo "done: $1"; return; fi
  rm -rf "$d"
  python "$REPO/scripts/make_case.py" "$d" --kind fft --cells $2 $2 $2 --grains $(( $2 * $2 * $2 / 32 )) --seed 7 \
      --texture random --reductions $4 --d-eps 0.02 --f-out 1 --solver spectral_polarization > /dev/null
  bash "$REPO/scripts/run_damask.sh" "$d" "$3"
}

for n in 16 32; do
  for np in 1 2 4 6; do run_one "rve${n}_window_np${np}" $n $np $WINDOW_RED; done
done
run_one rve16_full70_np6 16 6 0.70

python - "$ROOT" <<'EOF'
import json, re, sys
from pathlib import Path
root = Path(sys.argv[1])
rows = {}
for m in sorted(root.glob('rve*/manifest.json')):
    j = json.loads(m.read_text())
    log = (m.parent / 'damask.log').read_text()
    iters = len(re.findall(r'Increment \d+/\d+-\d+/\d+ @ Iteration', log))
    rows[m.parent.name] = {'exit': j.get('exit_code'), 'wall_s': j.get('wall_s'), 'iterations': iters}
full, win = rows.get('rve16_full70_np6'), rows.get('rve16_window_np6')
ratio = full['wall_s'] / win['wall_s'] if full and win else None
out = {'runs': rows, 'ratio_full70_to_window_16cubed_np6': ratio}
for k, v in rows.items():
    if 'window' in k and ratio:
        v['extrapolated_to_70pct_h'] = round(v['wall_s'] * ratio / 3600, 2)
(root / 'timing.json').write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
EOF
