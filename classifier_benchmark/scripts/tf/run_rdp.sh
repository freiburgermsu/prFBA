#!/bin/bash
# RDP Classifier 2.14 official run (include mode); names are node ids t<id> (tools/rdp/nodes.tsv)
set -u
cd ~/tf_runs/clfbench
T=~/venvs/clf_tools/bin
export PATH=$T:$PATH JAVA_HOME=$HOME/venvs/clf_tools
log(){ echo "[$(date "+%F %T %Z")] $*"; }
mkdir -p tools/rdp/model
log "RDP train"
$T/rdp_classifier -Xmx22g train -o tools/rdp/model -s tools/rdp/train.fasta -t tools/rdp/taxonomy.txt > logs/rdp_train.log 2>&1
log "RDP train rc=$?"
cat > tools/rdp/model/rRNAClassifier.properties <<P
bergeyTree=bergeyTrainingTree.xml
probabilityList=genus_wordConditionalProbList.txt
probabilityIndex=wordConditionalProbIndexArr.txt
wordPrior=logWordPrior.txt
classifierVersion=RDP Naive Bayesian rRNA Classifier Version 2.14 (BV-BRC prFBA reference)
P
log "RDP classify"
$T/rdp_classifier -Xmx22g classify -t tools/rdp/model/rRNAClassifier.properties -c 0 -f allrank -o out/rdp_official_unique.tsv tools/queries/unique.fasta > logs/rdp_classify.log 2>&1
log "RDP classify rc=$?"
