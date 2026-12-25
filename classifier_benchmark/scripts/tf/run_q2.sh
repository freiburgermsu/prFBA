#!/bin/bash
# Official QIIME 2 (2026.10, q2-feature-classifier) runs on the shared reference, include mode.
#   run_q2.sh import   refs, taxonomy (node-id labels t<id>, as for RDP) and the distinct queries as artifacts
#   run_q2.sh nb       fit-classifier-naive-bayes (default spec) + classify-sklearn (confidence 0.7, orientation same)
#   run_q2.sh vsearch  classify-consensus-vsearch (q2 defaults except --p-strand plus, as in the emulation)
#   run_q2.sh extract  extract-reads for the 7 amplicon regions (q2 2026.10 defaults: identity 0.7,
#                      min length 50, both orientations), exported as FASTA plus per-reference stats
# Env: NJ (classify-sklearn / extract-reads jobs, default 3), TH (vsearch threads, default 6)
set -u
cd ~/tf_runs/clfbench
Q=~/venvs/clf_q2/bin
export PATH=$Q:$PATH
export TMPDIR=$HOME/tf_runs/clfbench/tmp_q2
mkdir -p "$TMPDIR" tools/q2 out/q2 out/q2/regions
NJ=${NJ:-3}; TH=${TH:-6}
step() { echo "[$(date '+%F %T %Z')] $*"; }
run() { step "$*"; "$@"; local rc=$?; step "rc=$rc"; return $rc; }

case "$1" in
import)
  [ -s tools/q2/refs.qza ] || run qiime tools import --type 'FeatureData[Sequence]' \
      --input-path inputs/refs.fasta --output-path tools/q2/refs.qza || exit 1
  [ -s tools/q2/taxonomy.qza ] || run qiime tools import --type 'FeatureData[Taxonomy]' \
      --input-path tools/q2/taxonomy.tsv --output-path tools/q2/taxonomy.qza || exit 1
  [ -s tools/q2/queries.qza ] || run qiime tools import --type 'FeatureData[Sequence]' \
      --input-path inputs/unique_queries.fasta --output-path tools/q2/queries.qza || exit 1
  ;;
nb)
  [ -s tools/q2/nb_classifier.qza ] || run qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads tools/q2/refs.qza --i-reference-taxonomy tools/q2/taxonomy.qza \
      --p-classify--chunk-size 10000 --o-classifier tools/q2/nb_classifier.qza --verbose || exit 1
  run qiime feature-classifier classify-sklearn --i-reads tools/q2/queries.qza \
      --i-classifier tools/q2/nb_classifier.qza --p-confidence 0.7 --p-read-orientation same \
      --p-n-jobs "$NJ" --p-reads-per-batch 2000 --o-classification out/q2/nb_classification.qza --verbose || exit 1
  run qiime tools export --input-path out/q2/nb_classification.qza --output-path out/q2/nb_export || exit 1
  cp out/q2/nb_export/taxonomy.tsv out/q2nb_official_unique.tsv
  ;;
vsearch)
  run qiime feature-classifier classify-consensus-vsearch --i-query tools/q2/queries.qza \
      --i-reference-reads tools/q2/refs.qza --i-reference-taxonomy tools/q2/taxonomy.qza \
      --p-strand plus --p-threads "$TH" --o-classification out/q2/vsearch_classification.qza \
      --o-search-results out/q2/vsearch_search_results.qza --verbose || exit 1
  run qiime tools export --input-path out/q2/vsearch_classification.qza --output-path out/q2/vsearch_export || exit 1
  cp out/q2/vsearch_export/taxonomy.tsv out/vsearch_consensus_official_unique.tsv
  ;;
extract)
  # name fwd rev (5'->3'), from prFBA's region_panel_final.json; FullLength16S keeps the full-reference classifier
  while read -r name fwd rev; do
    [ -s out/q2/regions/$name.fasta ] && continue
    run qiime feature-classifier extract-reads --i-sequences tools/q2/refs.qza \
        --p-f-primer "$fwd" --p-r-primer "$rev" --p-n-jobs "$NJ" \
        --o-reads out/q2/regions/$name.qza --o-read-extraction-stats out/q2/regions/$name.stats.qza \
        --verbose || exit 1
    run qiime tools export --input-path out/q2/regions/$name.stats.qza --output-path out/q2/regions/${name}_stats || exit 1
    run qiime tools export --input-path out/q2/regions/$name.qza --output-path out/q2/regions/${name}_export || exit 1
    mv out/q2/regions/${name}_export/dna-sequences.fasta out/q2/regions/$name.fasta
    rm -rf out/q2/regions/${name}_export
    step "$name: $(grep -c '>' out/q2/regions/$name.fasta) references kept"
  done <<'EOF'
V4 GTGYCAGCMGCCGCGGTAA GGACTACNVGGGTWTCTAAT
V3-V4 CCTACGGGNGGCWGCAG GACTACHVGGGTATCTAATCC
V1-V2 AGAGTTTGATCMTGGCTCAG TGCTGCCTCCCGTAGGAGT
V1-V3 AGAGTTTGATCMTGGCTCAG ATTACCGCGGCTGCTGG
V4-V5 GTGYCAGCMGCCGCGGTAA CCGYCAATTYMTTTRAGTTT
V4-V5_944R GTGYCAGCMGCCGCGGTAA GAATTAAACCACATGCTC
V7-V9 YAACGAGCGCAACCC TACGGYTACCTTGTTACGACTT
EOF
  ;;
all)
  # import, then the NB fit/classify and the region extraction side by side
  "$0" import || exit 1
  NJ=2 "$0" nb > logs/q2_nb.log 2>&1 &
  NJ=3 "$0" extract > logs/q2_extract.log 2>&1
  wait
  ;;
esac
