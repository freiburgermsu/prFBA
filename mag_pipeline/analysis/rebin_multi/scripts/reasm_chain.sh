#!/usr/bin/env bash
# R2_C_D2 re-assembly, stage 1: extract the step-6 read pool, then MEGAHIT 1.2.9 (default k-list, contigs >= 1 kb).
# All CPU on FM: MEGAHIT has no GPU path in our stack. usage: reasm_chain.sh S THREADS
set -euo pipefail
S=$1; TH=$2
P=/mnt/hot/prfba_taxfold_runs/explore_ab/reasm/$S
C=$(dirname "$(readlink -f "$0")")
MH=$HOME/Documents/metag_env/megahit/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit
echo "$(date '+%F %T %Z') extract start"
[ -s $P/pool.json ] || /usr/bin/time -f "TIME extract maxrss_kb=%M wall_s=%e" $HOME/Documents/py_venv/bin/python -I $C/reasm_extract.py $S
echo "$(date '+%F %T %Z') megahit start"
rm -rf $P/megahit; mkdir -p $P/tmp
/usr/bin/time -f "TIME megahit maxrss_kb=%M wall_s=%e user_s=%U" $HOME/Documents/py_venv/bin/python $MH -1 $P/pool_1.fq.gz -2 $P/pool_2.fq.gz -t $TH \
  -m 0.1 --min-contig-len 1000 --tmp-dir $P/tmp -o $P/megahit --out-prefix ${S}_reasm
rm -rf $P/tmp
echo "$(date '+%F %T %Z') megahit done: $(grep -c '>' $P/megahit/${S}_reasm.contigs.fa) contigs"
