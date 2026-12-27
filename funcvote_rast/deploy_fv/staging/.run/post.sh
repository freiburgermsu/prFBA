#!/usr/bin/env bash
# after a staged build: provenance, offline gate, before/after table, content comparison
set -u
d=$1; p=$2
S=~/prfba_funcvote/deploy_fv/staging; C=~/prfba_funcvote/deploy_fv/compare; PY=~/Documents/py_venv/bin/python
case $d in codif) P=/home/freiburger/Documents/codiffusion_bioreactor;; emilykin) P=/home/freiburger/Documents/EmilyKin;; esac
SYN=$S/$d/synthetic_genomes_fv_bvbrc_d100
cp $S/run_fv_stage.sh $S/.run/prov-$d.sh
PROCS=$p IOW=4 bash $S/.run/prov-$d.sh $d provenance || exit 1
$PY $C/offline_gate.py --genome-dir $SYN --out $C/out/gate_$d.json --gate-workers 4 > $C/out/gate_$d.log 2>&1 || { echo "gate failed"; tail -5 $C/out/gate_$d.log; exit 1; }
echo "gate ok"
$PY $C/selected_before_after.py --dep $d --production $P/synthetic_genomes_bvbrc_d100/asv_reference_selection_d100.json \
  --role-nofilter $C/out/role_none_$d.json.gz --staged $SYN/asv_reference_selection_d100.json \
  --staged-recompute $C/out/role_species_$d.json.gz \
  --manifest-before $P/synthetic_genomes_vote_bvbrc_d100/synthetic_genome_manifest.json \
  --manifest-after $SYN/synthetic_genome_manifest.json \
  --out-tsv $S/$d/selected_before_after.tsv --out-json $S/$d/selected_before_after_summary.json > $C/out/sba_$d.log 2>&1 || { echo "table failed"; tail -20 $C/out/sba_$d.log; exit 1; }
echo "table ok"
$PY $C/compare_content.py --before $P/synthetic_genomes_vote_bvbrc_d100 --after $SYN \
  --table $S/$d/selected_before_after.tsv --out $C/out/content_$d.json --workers 6 > $C/out/content_$d.log 2>&1 || { echo "content failed"; tail -20 $C/out/content_$d.log; exit 1; }
echo "content ok"
