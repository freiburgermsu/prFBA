#!/usr/bin/env bash
# DAS Tool 1.1.7 for the re-assembly sample (production flags). There are no production protein calls, so the first
# run predicts genes and SCGs itself; its protein + SCG files are then linked as das/prot.faa* and later runs use
# --resume, as the five-sample cells do. usage: das_reasm.sh S NAME SETS THRESH
set -uo pipefail
S=$1; NAME=$2; SETS=$3; TH=$4
P=/mnt/hot/prfba_taxfold_runs/explore_ab/multi/$S
export PATH=$HOME/Documents/dastool_env/env/bin:$PATH
I=""; L=""
for s in ${SETS//,/ }; do
  f=$P/c2b/$s.tsv; [ -s $f ] || { echo "$S $NAME: missing or empty set $s"; exit 3; }
  I="${I:+$I,}$f"; L="${L:+$L,}$s"
done
O=$P/das/$NAME; rm -rf $O; mkdir -p $O $P/das
if [ -s $P/das/prot.faa ]; then RES="-p $P/das/prot.faa --resume"; else RES=""; fi
t0=$(date +%s)
DAS_Tool -i "$I" -l "$L" -c $P/sets/M.fa -o $O/$S $RES --search_engine diamond --score_threshold $TH \
  --duplicate_penalty 0.6 --megabin_penalty 0.5 --write_bin_evals -t 2 > $O/dastool.stdout 2>&1
rc=$?
if [ ! -s $P/das/prot.faa ] && [ -s $O/${S}_proteins.faa ]; then
  for ext in "" .archaea.scg .bacteria.scg; do ln -sf $O/${S}_proteins.faa$ext $P/das/prot.faa$ext; done
fi
echo "$SETS" > $O/sets.txt
if [ $rc -ne 0 ] && grep -q "No bins with bin-score" $O/dastool.stdout; then rc=0; echo "no bin above threshold" >> $O/run.txt; fi
echo "threshold=$TH rc=$rc resume=${RES:+yes}" >> $O/run.txt
n=0; [ -s $O/${S}_DASTool_contig2bin.tsv ] && n=$(cut -f2 $O/${S}_DASTool_contig2bin.tsv | sort -u | wc -l)
echo "$(date '+%F %T') $S $NAME rc=$rc wall=$(( $(date +%s)-t0 ))s bins=$n thr=$TH sets=$L"
exit $rc
