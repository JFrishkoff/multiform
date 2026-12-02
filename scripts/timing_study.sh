#!/bin/bash
# Phase 0 timing study: wall time of a 16^3 and a 32^3 RVE in plane-strain compression to 70%
# reduction on 1, 2, 4 and 6 MPI ranks. Runs one job at a time on an otherwise idle machine.
# Usage: scripts/timing_study.sh [rootdir]   (default ~/runs/multiform/phase0/timing)
set -o pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
ROOT=${1:-~/runs/multiform/phase0/timing}
source ~/miniforge3/etc/profile.d/conda.sh
conda activate damask
export PYTHONPATH="$REPO/src"
mkdir -p "$ROOT"
for n in ${SIZES:-16 32}; do
  grains=$(( n * n * n / 32 ))           # 32 points per grain on average
  base="$ROOT/rve${n}_base"
  [ -f "$base/case.json" ] || python "$REPO/scripts/make_case.py" "$base" --kind fft --cells $n $n $n \
      --grains $grains --seed 7 --texture random --reductions 0.70 --f-out 10 > /dev/null
  for np in ${RANKS_LIST:-1 2 4 6}; do
    d="$ROOT/rve${n}_np${np}"
    if [ -f "$d/manifest.json" ] && grep -q '"exit_code": 0' "$d/manifest.json"; then echo "done: rve${n}_np${np}"; continue; fi
    rm -rf "$d"; mkdir -p "$d"
    cp "$base"/{geom.vti,material.yaml,load.yaml,numerics.yaml,case.json} "$d"/
    bash "$REPO/scripts/run_damask.sh" "$d" "$np"
  done
done
python - "$ROOT" <<'EOF'
import json, sys
from pathlib import Path
rows = []
for m in sorted(Path(sys.argv[1]).glob('rve*_np*/manifest.json')):
    j = json.loads(m.read_text())
    log = (m.parent / 'damask.log').read_text()
    rows.append((m.parent.name, j.get('exit_code'), j.get('wall_s'), log.count('converged') ))
print('run, exit, wall_s')
for r in rows: print(*r[:3], sep=', ')
EOF
