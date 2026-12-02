#!/bin/bash
# Nucleotide Kaiju-style classification (prFBA/mag_read_lca.py) on the pilot's CAN_2 100k subsample.
#   lane mag : acceptance run on the legacy combined_full_ont.mmi, then the 291-MAG DB, full + LOO A/B
#   lane ext : the 291 MAGs + 152 step-1 same-species references (grouped to their MAGs), full + LOO A/B
# LOO = the excluded MAGs' contigs leave db.fna; their references stay (step 1's leave-out control).
set -euo pipefail
LANE=$1
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment
W=$P/work/nt_lca
PY=/home/freiburger/Documents/py_venv/bin/python
L=/home/freiburger/Documents/prFBA/mag_read_lca.py
MAGDIR=/home/freiburger/Documents/EmilyKin/dereplicated_genomes
TAX=/home/freiburger/Documents/EmilyKin/leftover_reads_analysis/mag_taxonomy.json
READS=$P/work/reads/CAN_2.sub100k.fastq
T=${THREADS:-6}
mkdir -p $W/out
build() {  # name, extra args
  local n=$1; shift
  [ -s $W/$n/genomes.tsv ] || $PY $L build --genomes $MAGDIR --taxonomy $TAX --out $W/$n "$@"
}
run() {    # db, reads, out
  [ -s $W/out/$3.summary.json ] || /usr/bin/time -v $PY $L classify --db $W/$1 --reads $2 --out $W/out/$3 --threads $T 2> $W/out/$3.log
}
case $LANE in
mag)
  build db_mag
  [ -s $W/out/accept_legacy.summary.json ] || /usr/bin/time -v $PY $L classify --db $W/db_mag --reads $READS \
      --out $W/out/accept_legacy --index /home/freiburger/Documents/EmilyKin/leftover_reads_analysis/combined_full_ont.mmi \
      --mm-args "-N 5 -p 0.8" --t-species 0.80 --t-genus 0.80 --t-family 0.80 --threads $T 2> $W/out/accept_legacy.log
  run db_mag $READS mag_full
  build db_mag_looA --exclude @$P/work/loo_A.txt; run db_mag_looA $P/work/reads/loo_A.fastq mag_looA; rm -f $W/db_mag_looA/db.fna
  build db_mag_looB --exclude @$P/work/loo_B.txt; run db_mag_looB $P/work/reads/loo_B.fastq mag_looB; rm -f $W/db_mag_looB/db.fna
  ;;
ext)
  EXT="--genomes $W/refs --taxonomy $W/meta/refs_manifest.tsv --genome-groups $P/step1/genome_groups_exclusive.json"
  build db_ext $EXT
  run db_ext $READS ext_full
  build db_ext_looA $EXT --exclude @$P/work/loo_A.txt; run db_ext_looA $P/work/reads/loo_A.fastq ext_looA; rm -f $W/db_ext_looA/db.fna
  build db_ext_looB $EXT --exclude @$P/work/loo_B.txt; run db_ext_looB $P/work/reads/loo_B.fastq ext_looB; rm -f $W/db_ext_looB/db.fna
  ;;
esac
echo "lane $LANE done $(date)"
