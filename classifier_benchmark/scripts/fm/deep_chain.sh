#!/bin/bash
# Deep vsearch searches for the masked VSEARCH emulation (maxaccepts = 10 + max |E_0.987| over the keys of
# each sequence, buckets up to 262144), after the overnight chain's plan step failed on a 135k-reference
# exclusion set (2026-12-18). Same search parameters as overnight_chain.sh.
set -u
B=/home/freiburger/Documents/prFBA/classifier_benchmark
cd $B
PY=/home/freiburger/Documents/py_venv/bin/python
VS=/home/freiburger/opt/vsearch-2.33.0/vsearch-2.33.0-linux-x86_64/bin/vsearch
log(){ echo "[$(date '+%F %T %Z')] $*"; }
W=out_vsearch_work
rm -f $W/bucket_*.fasta
$PY scripts/vsearch_consensus.py plan --inputs inputs --excl-dir inputs --work $W > logs/vsearch_plan.log 2>&1 || { log "plan failed"; exit 1; }
cat logs/vsearch_plan.log
for f in $(ls $W/bucket_*.fasta | sort -t_ -k3 -n); do
  M=$(basename $f .fasta | cut -d_ -f2)
  [ -s $W/deep_$M.tsv ] && continue
  log "deep search maxaccepts $M: $(grep -c '>' $f) sequences"
  $VS --usearch_global $f --db inputs/refs.fasta --id 0.8 --query_cov 0.8 --strand plus \
      --maxaccepts $M --maxrejects 0 --output_no_hits --threads 12 \
      --userout $W/deep_$M.tsv.part --userfields query+target+id > logs/vsearch_deep_$M.log 2>&1 \
    && mv $W/deep_$M.tsv.part $W/deep_$M.tsv || log "deep $M failed"
done
log "deep searches done"
