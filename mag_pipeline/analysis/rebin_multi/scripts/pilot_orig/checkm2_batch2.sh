#!/usr/bin/env bash
# CheckM2 1.1.0 (rollout env + database) with the sequence-level DIAMOND cache (dmnd_cache.py; CheckM2 flags unchanged).
# usage: checkm2_batch2.sh S THREADS new TODO_FILE      normal CheckM2 run, `diamond` = cache shim
#        checkm2_batch2.sh S THREADS resume BATCH_DIR   batch whose Prodigal step finished: cached DIAMOND, then --resume
set -euo pipefail
S=$1; TH=$2; MODE=$3; ARG=$4
SP=/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/pilot
P=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/$S
E=/home/freiburger/Documents/salterns_rollout_local/envs/checkm2
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd
PY=/home/freiburger/Documents/py_venv/bin/python
export TMPDIR=/mnt/hot/prfba_taxfold_runs/explore_ab/t_cm2_$$; mkdir -p $TMPDIR
export DMND_CACHE_DIR=$P/checkm2 DMND_BLOCK=0.5
if [ $MODE = new ]; then
  [ -s $ARG ] || { echo "nothing to score"; exit 0; }
  B=$P/checkm2/batch_$(date +%m%d_%H%M%S)_$$; mkdir -p $B/in
  while read h; do ln -s $P/bins/fa/$h.fa $B/in/$h.fa; done < $ARG
  export PATH=$SP/shim:$E/bin:$PATH
  checkm2 predict --input $B/in -x fa --output-directory $B/out --threads $TH --database_path $DB --tmpdir $TMPDIR > $B/checkm2.log 2>&1
else
  B=$ARG
  $PY -I $SP/dmnd_cache.py --resume-batch $B $TH > $B/dmnd_cache.log 2>&1
  export PATH=$E/bin:$PATH
  checkm2 predict --input $B/in -x fa --output-directory $B/out --threads $TH --database_path $DB --tmpdir $TMPDIR --resume > $B/checkm2_resume.log 2>&1
fi
rm -rf $TMPDIR $B/tmp $B/out/protein_files $B/out/diamond_output
( flock 9; $PY -I $SP/cm2_append.py $P/checkm2/all.tsv $B/out/quality_report.tsv ) 9> $P/checkm2/.lock
echo "CheckM2 scored $(($(wc -l < $B/out/quality_report.tsv)-1)) bins in $B ($MODE)"
