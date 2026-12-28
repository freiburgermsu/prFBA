#!/usr/bin/env bash
# The rebuild check of the step-7 header pass on every production salterns run (mag_pipeline.step7_headers check):
# each built genome is rebuilt in scratch with today's code and compared byte for byte with its header-corrected
# file. Reads the runs; writes only under OUT. Andrew 2026-12-28 ~1:10 AM CST: rewrite the headers "after
# demonstrating that it exactly reproduces the results as if the samples were rebuilt".
#   [OUT=...] [HOT_WORKERS=16] [COLD_WORKERS=12] step7_headers_all.sh [run dir ...]
# Default: all runs/salterns_all/*.combined_031, those on /mnt/hot first. A run whose <name>.check.json exists is
# skipped (resume). Touch OUT/STOP to stop before the next run.
set -uo pipefail
OUT=${OUT:-/mnt/hot/magp_rf/step7_headers/check}
PY=$HOME/Documents/py_venv/bin/python
cd "$HOME/Documents/prFBA" || exit 1
mkdir -p "$OUT"
if [ $# -gt 0 ]; then RUNS=("$@"); else
  mapfile -t RUNS < <(for r in mag_pipeline/runs/salterns_all/*.combined_031; do
    fs=$(df --output=target "$(readlink -f "$r/fragments")" | tail -1)
    printf '%s\t%s\n' "$([ "$fs" = /mnt/hot ] && echo 0 || echo 1)" "$r"; done | sort -k1,1n -k2,2 | cut -f2)
fi
fail=0
for r in "${RUNS[@]}"; do
  n=$(basename "$r")
  [ -s "$OUT/$n.check.json" ] && { echo "skip $n (checked)"; continue; }
  [ -e "$OUT/STOP" ] && { echo "STOP file"; exit 4; }
  fs=$(df --output=target "$(readlink -f "$r/fragments")" | tail -1)
  w=${HOT_WORKERS:-16}; [ "$fs" = /mnt/hot ] || w=${COLD_WORKERS:-12}
  echo "[$(date '+%F %T %Z')] $n ($fs, $w workers)"
  if ! $PY -m mag_pipeline.step7_headers check --run-dir "$r" --out "$OUT" --workers "$w" > "$OUT/$n.log" 2>&1; then
    echo "FAILED $n (see $OUT/$n.log)"; fail=1; continue
  fi
  $PY -c "import json,sys; r=json.load(open(sys.argv[1])); print(' ', r['counts'], r['wall_s'], 's', r['skip_reasons'] or '', r['diffs'] or '', 'code same' if r['build_code_same_at_end'] else 'CODE CHANGED')" "$OUT/$n.check.json"
done
echo "[$(date '+%F %T %Z')] all done (failed: $fail)"
exit $fail
