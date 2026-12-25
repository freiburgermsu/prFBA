#!/bin/bash
# QIIME 2 classify-consensus-vsearch search with its defaults (include mode), on TF.
# Starts once the official SINTAX run has finished (shares TF's threads with it).
set -u
cd ~/tf_runs/clfbench
T=~/venvs/clf_tools/bin
log(){ echo "[$(date '+%F %T %Z')] $*"; }
while pgrep -u "$USER" -f "vsearch --sintax" > /dev/null; do sleep 60; done
mkdir -p out/vsearch_work
log "vsearch include search (q2 defaults)"
$T/vsearch --usearch_global inputs/unique_queries.fasta --db inputs/refs.fasta \
  --id 0.8 --query_cov 0.8 --strand plus --maxaccepts 10 --maxrejects 0 --output_no_hits \
  --threads ${TH:-4} --userout out/vsearch_work/include.tsv --userfields query+target+id \
  > logs/vsearch_include.log 2>&1
log "vsearch include rc=$?"
