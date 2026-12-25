#!/bin/bash
# Official tools, include mode, on TF. Each step skips if its output exists.
set -u
cd ~/tf_runs/clfbench
T=~/venvs/clf_tools/bin; E=~/venvs/clf_emu/bin
export PATH=$T:$PATH JAVA_HOME=$HOME/venvs/clf_tools
TH=${TH:-4}
mkdir -p out logs
log(){ echo "[$(date '+%F %T %Z')] $*"; }

# ---- RDP Classifier 2.14: train on the shared reference (species leaves), classify all distinct queries
if [ ! -s out/rdp_official_unique.tsv ]; then
  log "RDP train"
  mkdir -p tools/rdp/model
  [ -s tools/rdp/model/logWordPrior.txt ] || $T/rdp_classifier -Xmx24g train -o tools/rdp/model -s tools/rdp/train.fasta -t tools/rdp/taxonomy.txt > logs/rdp_train.log 2>&1
  cat > tools/rdp/model/rRNAClassifier.properties <<P
bergeyTree=bergeyTrainingTree.xml
probabilityList=genus_wordConditionalProbList.txt
probabilityIndex=wordConditionalProbIndexArr.txt
wordPrior=logWordPrior.txt
classifierVersion=RDP Naive Bayesian rRNA Classifier Version 2.14 (BV-BRC prFBA reference)
P
  log "RDP classify"
  $T/rdp_classifier -Xmx24g classify -t tools/rdp/model/rRNAClassifier.properties -c 0 -f allrank -o out/rdp_official_unique.tsv tools/queries/unique.fasta > logs/rdp_classify.log 2>&1
  log "RDP rc=$?"
fi

# ---- SINTAX (vsearch 2.33.0), cutoff 0 so every rank's confidence is kept
if [ ! -s out/sintax_official_unique.tsv ]; then
  log "SINTAX"
  $T/vsearch --sintax tools/queries/unique.fasta --db tools/sintax/db.fasta --tabbedout out/sintax_official_unique.tsv \
     --strand plus --sintax_cutoff 0 --randseed 1 --threads $TH > logs/sintax.log 2>&1
  log "SINTAX rc=$?"
fi

# ---- Kraken 2 (custom 16S DB on the shared reference, NCBI taxids of prFBA's labels), default confidence 0
if [ ! -s out/kraken2_official_unique.tsv ]; then
  log "Kraken2 build"
  K=tools/kraken/db; mkdir -p $K/taxonomy
  cp inputs/nodes.dmp inputs/names.dmp $K/taxonomy/
  [ -s $K/hash.k2d ] || { $T/kraken2-build --add-to-library tools/kraken/library.fasta --db $K --no-masking > logs/kraken_lib.log 2>&1 && \
                         $T/kraken2-build --build --db $K --threads $TH > logs/kraken_build.log 2>&1; }
  log "Kraken2 classify"
  $T/kraken2 --db $K --threads $TH --output out/kraken2_official_unique.tsv --report out/kraken2_report.txt tools/queries/unique.fasta > logs/kraken_classify.log 2>&1
  log "Kraken2 rc=$?"
fi

# ---- Emu 3.6.2: custom DB, one run per panel over its full-length queries
if [ ! -s tools/emu/db/taxonomy.tsv ]; then
  log "Emu build-database"
  rm -rf tools/emu/db
  # references whose taxid resolve_taxids.py kept (Emu needs every sequence in seq2tax)
  awk 'NR==FNR{k[">"$1]=1; next} /^>/{p=($1 in k)} p' tools/emu/seq2tax.tsv inputs/refs.fasta > tools/emu/refs.fasta
  mkdir -p tools/emu/ncbi && cp inputs/nodes.dmp inputs/names.dmp tools/emu/ncbi/
  (cd tools/emu && $E/python $E/emu build-database db --sequences refs.fasta --seq2tax seq2tax.tsv --ncbi-taxonomy ncbi > ../../logs/emu_build.log 2>&1)
fi
for p in original kmeans random; do
  if [ ! -s out/emu_$p/fl_${p}_read-assignment-distributions.tsv ]; then
    log "Emu $p"
    $E/python $E/emu abundance tools/queries/fl_$p.fasta --db tools/emu/db --threads $TH --keep-read-assignments \
       --keep-counts --output-dir out/emu_$p > logs/emu_$p.log 2>&1
    log "Emu $p rc=$?"
  fi
done
log "all include tools done"
