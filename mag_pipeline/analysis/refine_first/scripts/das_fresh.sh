#!/usr/bin/env bash
# One DAS Tool 1.1.7 run on a fresh sample (copy of rebin_multi/scripts/das_multi.sh, root changed): production flags, production protein + SCG calls via --resume,
# contigs = the sample's contigs >= 1 kb (sets/A.fa; every binned contig is >= 1 kb).
# usage: das_multi.sh S NAME SETS THRESH [SETDIR]
#   SETS: comma list of c2b basenames (no .tsv) in SETDIR (default multi/S/c2b); THRESH: --score_threshold
#   output: multi/S/das/NAME/  (S_DASTool_contig2bin.tsv, dastool.stdout, sets.txt, run.txt)
set -uo pipefail
S=$1; NAME=$2; SETS=$3; TH=$4; SD=${5:-}
P=/home/freiburger/magp_refine_first/multi/$S
SD=${SD:-$P/c2b}
export PATH=$HOME/Documents/dastool_env/env/bin:$PATH
I=""; L=""
for s in ${SETS//,/ }; do
  f=$SD/$s.tsv; [ -s $f ] || { echo "$S $NAME: missing or empty set $s"; exit 3; }
  I="${I:+$I,}$f"; L="${L:+$L,}$s"
done
O=$P/das/$NAME; rm -rf $O; mkdir -p $O
t0=$(date +%s)
DAS_Tool -i "$I" -l "$L" -c $P/sets/A.fa -o $O/$S -p $P/das/prot.faa --resume --search_engine diamond \
  --score_threshold $TH --duplicate_penalty 0.6 --megabin_penalty 0.5 --write_bin_evals -t 2 > $O/dastool.stdout 2>&1
rc=$?
echo "$SETS" > $O/sets.txt
note=""
if [ $rc -ne 0 ] && grep -q "No bins with bin-score" $O/dastool.stdout; then rc=0; note=" no_bin_above_threshold"; fi
echo "threshold=$TH setdir=$SD rc=$rc$note" > $O/run.txt
n=0; [ -s $O/${S}_DASTool_contig2bin.tsv ] && n=$(cut -f2 $O/${S}_DASTool_contig2bin.tsv | sort -u | wc -l)
echo "$(date '+%F %T') $S $NAME rc=$rc wall=$(( $(date +%s)-t0 ))s bins=$n thr=$TH sets=$L"
exit $rc
