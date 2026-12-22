#!/usr/bin/env bash
# Protein + SCG calls for the 500-999 bp scaffolds with DAS Tool 1.1.7's own steps (prodigal -p meta via
# prodigal_parallel, diamond SCG search), from a throw-away DAS Tool run on short.fa with a one-bin dummy set; then
# das/prot05.faa = production proteins + short proteins, and the two SCG tables concatenated likewise.
# usage: das05_prep.sh S THREADS
set -uo pipefail
S=$1; TH=$2
P=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/$S
export PATH=$HOME/Documents/dastool_env/env/bin:$PATH
D=$P/das05prep; rm -rf $D; mkdir -p $D
grep ">" $P/map/short.fa | head -20 | sed 's/>//' | awk '{print $1"\tdummy.1"}' > $D/dummy.tsv
DAS_Tool -i $D/dummy.tsv -l dummy -c $P/map/short.fa -o $D/short --search_engine diamond --score_threshold 0.5 \
  --duplicate_penalty 0.6 --megabin_penalty 0.5 -t $TH > $D/dastool.stdout 2>&1
ls -la $D
cat $P/das/prot.faa $D/short_proteins.faa > $P/das/prot05.faa
for e in bacteria archaea; do cat $P/das/prot.faa.$e.scg $D/short_proteins.faa.$e.scg > $P/das/prot05.faa.$e.scg; done
echo "short proteins: $(grep -c '>' $D/short_proteins.faa); SCG bacteria $(wc -l < $D/short_proteins.faa.bacteria.scg), archaea $(wc -l < $D/short_proteins.faa.archaea.scg)"
