#!/usr/bin/env bash
# After a FINAL build: (1) file-by-file comparison with the staged build Andrew approved,
# (2) the uploader's gates offline (token file and network blocked), (3) the before/after table
# from the final build, compared with the staged table.
set -u
d=$1
S=~/prfba_funcvote/deploy_fv/staging; F=~/prfba_funcvote/deploy_fv/final; C=~/prfba_funcvote/deploy_fv/compare
PY=~/Documents/py_venv/bin/python
case $d in codif) P=/home/freiburger/Documents/codiffusion_bioreactor;; emilykin) P=/home/freiburger/Documents/EmilyKin;; esac
SYN=$F/$d/synthetic_genomes_fv_bvbrc_d100
mkdir -p $F/out
$PY $C/try1_vs_final.py $S/$d/synthetic_genomes_fv_bvbrc_d100 $SYN $F/out/staged_vs_final_$d.json > $F/out/staged_vs_final_$d.log 2>&1 \
  || { echo "compare failed"; tail -5 $F/out/staged_vs_final_$d.log; exit 1; }
echo "compare ok"
$PY $C/offline_gate.py --genome-dir $SYN --out $F/out/gate_$d.json --gate-workers 4 > $F/out/gate_$d.log 2>&1 \
  || { echo "gate failed"; tail -5 $F/out/gate_$d.log; exit 1; }
echo "gate ok"
$PY $C/selected_before_after.py --dep $d --production $P/synthetic_genomes_bvbrc_d100/asv_reference_selection_d100.json \
  --role-nofilter $C/out/role_none_$d.json.gz --staged $SYN/asv_reference_selection_d100.json \
  --staged-recompute $C/out/role_species_$d.json.gz \
  --manifest-before $P/synthetic_genomes_vote_bvbrc_d100/synthetic_genome_manifest.json \
  --manifest-after $SYN/synthetic_genome_manifest.json \
  --out-tsv $F/$d/selected_before_after.tsv --out-json $F/$d/selected_before_after_summary.json > $F/out/sba_$d.log 2>&1 \
  || { echo "table failed"; tail -20 $F/out/sba_$d.log; exit 1; }
if cmp -s $S/$d/selected_before_after.tsv $F/$d/selected_before_after.tsv; then echo "table ok, identical to the staged table"
else echo "table ok, DIFFERS from the staged table:"; diff <(cut -f1-28 $S/$d/selected_before_after.tsv) <(cut -f1-28 $F/$d/selected_before_after.tsv) | head -10; fi
