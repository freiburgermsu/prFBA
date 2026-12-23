#!/usr/bin/env bash
# Read-only copy, over the existing ssh ControlMaster, of the binner tables and DAS Tool protein/SCG calls of samples
# binned on poplar, in the layout of the earlier samples (multi/<S>/poplar_copy/{concoct,maxbin2,metabat2,dastool}).
# Checks md5 at both ends. usage: poplar_copy.sh S POPLAR_DIR   (POPLAR_DIR relative to salterns_2026/, e.g. rollout/S)
set -euo pipefail
S=$1; SRC=/scratch1/afreiburger/salterns_2026/$2
D=$HOME/magp_refine_first/multi/$S/poplar_copy; mkdir -p $D/{concoct,maxbin2,metabat2,dastool}
ssh -O check poplar 2>/dev/null || { echo "no ControlMaster for poplar"; exit 3; }
t0=$(date +%s)
rsync -t --bwlimit=60000 poplar:$SRC/concoct/contigs2bin.tsv :$SRC/concoct/coverage_table.tsv :$SRC/concoct/split_contigs.fa $D/concoct/
rsync -t poplar:$SRC/maxbin2/contigs2bin.tsv $D/maxbin2/
rsync -t poplar:$SRC/metabat2/contigs2bin.tsv $D/metabat2/
F=$SRC/dastool/out/$S; rsync -t --bwlimit=60000 poplar:${F}_proteins.faa :${F}_proteins.faa.archaea.scg :${F}_proteins.faa.bacteria.scg :${F}_DASTool_contig2bin.tsv $D/dastool/
ssh poplar "cd $SRC && nice md5sum concoct/contigs2bin.tsv concoct/coverage_table.tsv concoct/split_contigs.fa maxbin2/contigs2bin.tsv metabat2/contigs2bin.tsv && cd dastool/out && nice md5sum ${S}_proteins.faa ${S}_proteins.faa.archaea.scg ${S}_proteins.faa.bacteria.scg ${S}_DASTool_contig2bin.tsv | sed 's#  #  dastool/#'" > $D/poplar.md5
( cd $D && md5sum --quiet -c poplar.md5 ) && echo "$S copied from poplar:$SRC in $(( $(date +%s)-t0 ))s, $(du -sh $D | cut -f1), md5 ok"
