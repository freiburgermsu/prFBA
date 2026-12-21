#!/usr/bin/env bash
# Scoring driver for the re-assembly sample (PREDECLARE.md section 8): waits for its binner outputs, then DAS D5/D3 for
# M_s1/M_s2 -> bin store -> CheckM2 -> GUNC -> CG -> bin store -> CheckM2 -> GUNC. usage: score_reasm.sh S THREADS
set -uo pipefail
S=$1; TH=$2
D=/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/rebin_multi/scripts
P=/mnt/hot/prfba_taxfold_runs/explore_ab/multi/$S
PY=/home/freiburger/Documents/py_venv/bin/python
log(){ echo "$(date '+%F %T') $S $*"; }
memwait(){ while [ $(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo) -lt 30 ]; do sleep 120; done; }
das(){ [ -f $P/das/$1/run.txt ] && grep -q "rc=0" $P/das/$1/run.txt && return 0
  memwait; bash $D/das_reasm.sh $S "$@" || { log "DAS $1 failed"; exit 2; }; }
need=$($PY -I $D/cells.py $S | awk '{print $4}' | tr ',' '\n' | sort -u)
log "waiting for binner outputs: $(echo $need | wc -w) sets"
while true; do
  miss=0; for s in $need; do [ -s $P/c2b/$s.tsv ] || miss=$((miss+1)); done
  if [ $miss -eq 0 ] && ! pgrep -f "run_binner.sh $S " > /dev/null; then break; fi
  sleep 300
done
log "binners done"
while read cell pool seed sets; do das ${cell}_D5 $sets 0.5; das ${cell}_D3 $sets 0.3; done < <($PY -I $D/cells.py $S)
memwait; $PY -I $D/bins_multi.py $S || exit 2
bash $D/cm2_multi.sh $S $TH || { log "CheckM2 failed"; exit 2; }
bash $D/gunc_multi.sh $S $TH || { log "GUNC failed"; exit 2; }
while read cell pool seed sets; do $PY -I $D/cg_select.py $S $cell || exit 2; done < <($PY -I $D/cells.py $S)
memwait; $PY -I $D/bins_multi.py $S || exit 2
bash $D/cm2_multi.sh $S $TH || { log "CheckM2 (round 2) failed"; exit 2; }
bash $D/gunc_multi.sh $S $TH || { log "GUNC (round 2) failed"; exit 2; }
log "SCORING DONE"
