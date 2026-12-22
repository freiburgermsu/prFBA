#!/usr/bin/env bash
# One DAS Tool 1.1.7 cell (rollout flags; production protein + SCG calls reused with --resume).
# usage: das_cell.sh S CELL SET1,SET2,SET3 [05]   (sets = basenames in PILOT/c2b without .tsv; 05 = >= 500 bp inputs)
set -uo pipefail
S=$1; CELL=$2; SETS=$3; V=${4:-}
P=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/$S
export PATH=$HOME/Documents/dastool_env/env/bin:$PATH
if [ "$V" = 05 ]; then CONT=$P/map/ge500.fa; PROT=$P/das/prot05.faa; else CONT=$P/sets/F.fa; PROT=$P/das/prot.faa; fi
I=""; L=""
for s in ${SETS//,/ }; do
  f=$P/c2b/$s.tsv; [ -s $f ] || { echo "$CELL: empty or missing set $s (skipped)"; continue; }
  I="${I:+$I,}$f"; L="${L:+$L,}$s"
done
O=$P/das/$CELL; rm -rf $O; mkdir -p $O
t0=$(date +%s)
DAS_Tool -i "$I" -l "$L" -c $CONT -o $O/$S -p $PROT --resume --search_engine diamond --score_threshold 0.5 \
  --duplicate_penalty 0.6 --megabin_penalty 0.5 --write_bin_evals -t 2 > $O/dastool.stdout 2>&1
rc=$?
echo "$SETS" > $O/sets.txt
n=$(($(wc -l < $O/${S}_DASTool_summary.tsv 2>/dev/null || echo 1)-1))
echo "$S $CELL rc=$rc wall=$(( $(date +%s)-t0 ))s bins=$n sets=$L"
