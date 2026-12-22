#!/usr/bin/env bash
# CheckM2 1.1.0 (rollout env + database) on PILOT/bins/todo.txt; appends rows to PILOT/checkm2/all.tsv.
# usage: checkm2_batch.sh S THREADS [TODO_FILE]   (default PILOT/bins/todo.txt)
set -euo pipefail
S=$1; TH=$2; TODO=${3:-}
P=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/$S
E=/home/freiburger/Documents/salterns_rollout_local/envs/checkm2
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd
TODO=${TODO:-$P/bins/todo.txt}
[ -s $TODO ] || { echo "nothing to score"; exit 0; }
B=$P/checkm2/batch_$(date +%m%d_%H%M%S)_$$; mkdir -p $B/in $B/tmp
while read h; do ln -s $P/bins/fa/$h.fa $B/in/$h.fa; done < $TODO
# short local TMPDIR, also given as --tmpdir: CheckM2 points tempfile (and so the multiprocessing AF_UNIX sockets, path limit 107 chars) at --tmpdir
export TMPDIR=/tmp/explab_cm2_$$; mkdir -p $TMPDIR
export PATH=$E/bin:$PATH
checkm2 predict --input $B/in -x fa --output-directory $B/out --threads $TH --database_path $DB --tmpdir $TMPDIR > $B/checkm2.log 2>&1
rm -rf $TMPDIR $B/tmp $B/out/protein_files $B/out/diamond_output
( flock 9; if [ -s $P/checkm2/all.tsv ]; then tail -n +2 $B/out/quality_report.tsv >> $P/checkm2/all.tsv; else cp $B/out/quality_report.tsv $P/checkm2/all.tsv; fi ) 9> $P/checkm2/.lock
echo "CheckM2 scored $(($(wc -l < $B/out/quality_report.tsv)-1)) bins in $B"
