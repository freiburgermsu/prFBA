#!/usr/bin/env bash
# Prepare the five drawn samples from scratch (poplar_copy/ is kept), then gate 1: DAS Tool on production's three sets
# at 0.5 must equal production's contig2bin. Sequential, 2 threads. usage: prep_all_fresh.sh S...
set -uo pipefail
C=$(dirname "$(readlink -f "$0")"); M=$HOME/magp_refine_first/multi; PY=$HOME/Documents/py_venv/bin/python
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
for S in "$@"; do
  rm -rf $M/$S/{sets,mb,mx,cc,c2b,das,frozen,logs,eval,bins,checkm2,gunc,prep_info.json}
  t0=$(date +%s); $PY -I $C/prep_fresh.py $S > $M/prep_$S.log 2>&1 || { echo "$(date '+%F %T %Z') $S PREP FAILED"; tail -3 $M/prep_$S.log; continue; }
  echo "$(date '+%F %T %Z') $S prep ok in $(( $(date +%s)-t0 ))s"; cat $M/prep_$S.log
  bash $C/das_fresh.sh $S B_D5 mb2500_prod,mx1000_prod,cc2500_prod 0.5
  $PY -I $C/das_validate_fresh.py $S || echo "$S GATE 1 FAILED"
done
echo "PREP ALL DONE $(date '+%F %T %Z')"
