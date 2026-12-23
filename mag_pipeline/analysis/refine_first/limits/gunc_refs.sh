#!/usr/bin/env bash
# GUNC on the public reference genomes of the species whose bins fail GUNC in every sample (gunc_species.py): does the reference itself fail?
set -eu; O=~/magp_refine_first/limits/gunc_refs; E=~/Documents/salterns_rollout_local/envs/bt_gunc; DB=~/Documents/salterns_rollout_local/refdata/gunc/gunc_db_progenomes2.1.dmnd; mkdir -p $O/in $O/tmp $O/out
for g in $(tail -n +2 ~/magp_refine_first/limits/gunc_species.tsv | cut -f7); do cp -n ~/Documents/prFBA/mag_pipeline/cache/ref_contigs/$g.fna $O/in/$g.fa; done
PATH=$E/bin:$PATH gunc run --input_dir $O/in --file_suffix .fa --db_file $DB --threads ${1:-2} --out_dir $O/out --temp_dir $O/tmp --detailed_output
cat $O/out/*maxCSS*
