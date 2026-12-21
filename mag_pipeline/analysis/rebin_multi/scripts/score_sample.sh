#!/usr/bin/env bash
# Scoring driver for one sample of the five-sample test (PREDECLARE.md sections 4-5). Waits for the sample's binner
# outputs and its cell-B gate, then: DAS D5/D3 for N/Q/A cells -> bin store -> CheckM2 -> GUNC -> GD sets + DAS GD
# for all cells -> CG for all cells -> bin store -> CheckM2 -> GUNC. Idempotent per step (a DAS run with run.txt rc=0
# is not redone). usage: score_sample.sh S THREADS
set -uo pipefail
S=$1; TH=$2
D=/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/rebin_multi/scripts
P=/mnt/hot/prfba_taxfold_runs/explore_ab/multi/$S
PY=/home/freiburger/Documents/py_venv/bin/python
log(){ echo "$(date '+%F %T') $S $*"; }
memwait(){ while [ $(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo) -lt 30 ]; do sleep 120; done; }
das(){ # NAME SETS THR [SETDIR]
  [ -f $P/das/$1/run.txt ] && grep -q "rc=0" $P/das/$1/run.txt && return 0
  memwait; bash $D/das_multi.sh $S "$@" || { log "DAS $1 failed"; exit 2; }
}
need=$($PY -I $D/cells.py | awk '$1!="B"{print $4}' | tr ',' '\n' | sort -u)
log "waiting for binner outputs: $(echo $need | wc -w) sets"
while true; do
  miss=0; for s in $need; do [ -s $P/c2b/$s.tsv ] || miss=$((miss+1)); done
  if [ $miss -eq 0 ] && ! pgrep -f "run_binner.sh $S " > /dev/null; then break; fi
  sleep 300
done
while [ ! -s $P/eval/das_validation.json ]; do sleep 60; done
grep -q '"identical": true' $P/eval/das_validation.json || { log "cell B gate FAILED; stopping"; exit 4; }
log "binners done, gate 1 ok"
while read cell pool seed sets; do
  [ $cell = B ] && continue
  das ${cell}_D5 $sets 0.5; das ${cell}_D3 $sets 0.3
done < <($PY -I $D/cells.py)
memwait; $PY -I $D/bins_multi.py $S || exit 2
bash $D/cm2_multi.sh $S $TH || { log "CheckM2 failed"; exit 2; }
bash $D/gunc_multi.sh $S $TH || { log "GUNC failed"; exit 2; }
$PY -I $D/gd_prep.py $S || exit 2
while read cell pool seed sets; do das ${cell}_GD $sets 0.5 $P/c2b_gd; done < <($PY -I $D/cells.py)
while read cell pool seed sets; do $PY -I $D/cg_select.py $S $cell || exit 2; done < <($PY -I $D/cells.py)
memwait; $PY -I $D/bins_multi.py $S || exit 2
bash $D/cm2_multi.sh $S $TH || { log "CheckM2 (round 2) failed"; exit 2; }
bash $D/gunc_multi.sh $S $TH || { log "GUNC (round 2) failed"; exit 2; }
log "SCORING DONE"
