#!/usr/bin/env bash
# (copy of rebin_multi/scripts/cm2_multi.sh, root changed) CheckM2 1.1.0 (rollout env + database; flags unchanged) on multi/S/bins/todo.txt, with the sequence-level DIAMOND
# cache (dmnd_cache.py through shim/diamond; block 0.5, the FM memory floor). Appends to multi/S/checkm2/all.tsv.
# usage: cm2_multi.sh S THREADS
set -euo pipefail
S=$1; TH=$2
D=/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/rebin_multi/scripts
P=/home/freiburger/magp_refine_first/multi/$S
E=/home/freiburger/Documents/salterns_rollout_local/envs/checkm2
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd
PY=/home/freiburger/Documents/py_venv/bin/python
TODO=$P/bins/todo.txt
[ -s $TODO ] || { echo "$(date '+%F %T') $S CheckM2: nothing to score"; exit 0; }
mkdir -p $P/checkm2
B=$P/checkm2/batch_$(date +%m%d_%H%M%S)_$$; mkdir -p $B/in
while read h; do ln -s $P/bins/fa/$h.fa $B/in/$h.fa; done < $TODO
# short TMPDIR, also --tmpdir: CheckM2's multiprocessing AF_UNIX socket paths must stay under 107 characters
export TMPDIR=/home/freiburger/magp_refine_first/t_cm2_$$; mkdir -p $TMPDIR
export DMND_CACHE_DIR=$P/checkm2 DMND_BLOCK=0.5
export PATH=$D/shim:$E/bin:$PATH
t0=$(date +%s)
checkm2 predict --input $B/in -x fa --output-directory $B/out --threads $TH --database_path $DB --tmpdir $TMPDIR > $B/checkm2.log 2>&1
rm -rf $TMPDIR $B/out/protein_files $B/out/diamond_output
( flock 9; $PY -I $D/cm2_append.py $P/checkm2/all.tsv $B/out/quality_report.tsv ) 9> $P/checkm2/.lock
echo "$(date '+%F %T') $S CheckM2 scored $(($(wc -l < $B/out/quality_report.tsv)-1)) bins in $(( $(date +%s)-t0 ))s ($B)"
