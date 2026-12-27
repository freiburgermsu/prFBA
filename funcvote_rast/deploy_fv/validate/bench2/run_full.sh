#!/bin/bash
# Full domain-filter benchmark run (session 295a1897, 2026-12-25): stage 1 x10, stage 2 x4, score d100 + d200.
set -euo pipefail
B=/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2
cd "$B/code"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY="nice -n 10 /home/freiburger/Documents/py_venv/bin/python -B -W ignore"
L="$B/log"
echo "start $(date)"
if [ ! -f "$B/sel/.stage1_done" ]; then
  printf '%s\n' 0:100 1:100 2:100 3:100 4:100 0:200 1:200 2:200 3:200 4:200 | \
    xargs -P 4 -I{} bash -c 'f=${1%%:*}; d=${1##*:}; '"$PY"' stage1_select.py --fold $f --depth $d > '"$L"'/s1_d${d}_f${f}.log 2>&1 || { echo "stage1 f$f d$d FAILED"; exit 255; }; echo "stage1 f$f d$d ok $(date +%T)"' _ {}
  touch "$B/sel/.stage1_done"
fi
echo "stage1 done $(date)"
mkdir -p "$B/stage2"
for D in 100 200; do
  pids=()
  for C in without with; do
    if [ ! -d "$B/stage2/d${D}_${C}/ec" ]; then
      $PY stage2_ec.py --cond $C --depth $D --sel-root ../sel --out ../stage2/d${D}_${C} --workers 10 > "$L/s2_d${D}_${C}.log" 2>&1 &
      pids+=($!)
    fi
  done
  for p in "${pids[@]}"; do wait $p; done
  echo "stage2 d$D done $(date)"
done
$PY score_dfv.py --depth 100 > "$L/score_d100.log" 2>&1
$PY score_dfv.py --depth 200 > "$L/score_d200.log" 2>&1
echo "scored $(date)"
