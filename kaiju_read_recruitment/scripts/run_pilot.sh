#!/bin/bash
# Pilot: Kaiju (protein-level, MAG-leaf taxonomy) on a CAN_2 nanopore subsample.
#   stage map   : minimap2 vs the 291-MAG (+16S refs) index -> recovered/leftover split + truth MAG
#   stage db    : Kaiju DB over pyrodigal proteins of the 291 MAGs, synthetic MAG taxonomy
#   stage kaiju : kaiju -v (greedy, defaults) on every read of the subsample
#   stage loo   : DB without EXCLUDE MAGs; kaiju on the reads whose truth MAG is excluded
# Run under systemd-run (MemoryMax, low CPU weight); FM is shared and busy, so THREADS is small.
set -euo pipefail
STAGE=$1
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment
W=$P/work
K=$W/tools/kaiju_src/kaiju-1.10.4/bin
PY=/home/freiburger/Documents/py_venv/bin/python
MM=/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2
IDX=/home/freiburger/Documents/EmilyKin/leftover_reads_analysis/combined_full_ont.mmi
MAGDIR=/home/freiburger/Documents/EmilyKin/dereplicated_genomes
TAX=/home/freiburger/Documents/EmilyKin/leftover_reads_analysis/mag_taxonomy.json
READS=$W/reads/CAN_2.sub100k.fastq
THREADS=${THREADS:-4}
mkdir -p $W/out $W/logs

case $STAGE in
map)
  $MM -c -x map-ont -N 5 -p 0.8 -t $THREADS "$IDX" "$READS" 2> $W/logs/minimap2.log \
    | $PY $P/scripts/split_reads_by_mapping.py --fastq "$READS" --mag-dir $MAGDIR --out $W/out/reads_split.tsv
  ;;
db)
  D=$W/db/full; mkdir -p $D
  $PY $P/scripts/build_kaiju_mag_db.py --faa $W/db/mags291.faa --taxonomy $TAX --outdir $D
  /usr/bin/time -v $K/kaiju-mkbwt -n $THREADS -a ACDEFGHIKLMNPQRSTVWY -o $D/mags $D/proteins.faa 2> $D/mkbwt.log
  /usr/bin/time -v $K/kaiju-mkfmi $D/mags 2> $D/mkfmi.log
  rm -f $D/mags.bwt $D/mags.sa
  ;;
kaiju)
  D=$W/db/full
  /usr/bin/time -v $K/kaiju -t $D/nodes.dmp -f $D/mags.fmi -i "$READS" -z $THREADS -v -o $W/out/kaiju_full.out 2> $W/logs/kaiju_full.log
  ;;
loo)
  # EXCLUDE: comma-separated MAGs; TAG: run label
  D=$W/db/loo_$TAG; mkdir -p $D
  $PY $P/scripts/build_kaiju_mag_db.py --faa $W/db/mags291.faa --taxonomy $TAX --outdir $D --exclude "$EXCLUDE"
  $K/kaiju-mkbwt -n $THREADS -a ACDEFGHIKLMNPQRSTVWY -o $D/mags $D/proteins.faa 2> $D/mkbwt.log
  $K/kaiju-mkfmi $D/mags 2> $D/mkfmi.log
  rm -f $D/mags.bwt $D/mags.sa
  # reads whose truth MAG is excluded
  $PY - "$W/out/reads_split.tsv" "$EXCLUDE" "$READS" "$W/reads/loo_$TAG.fastq" <<'PYEOF'
import sys, csv
split, excl, fq, out = sys.argv[1], set(sys.argv[2].split(",")), sys.argv[3], sys.argv[4]
keep = {r["read_id"] for r in csv.DictReader(open(split), delimiter="\t") if r["best_mag"] in excl}
n = 0
with open(fq) as fh, open(out, "w") as fo:
    while True:
        h = fh.readline()
        if not h: break
        rec = h + fh.readline() + fh.readline() + fh.readline()
        if h[1:].split()[0] in keep:
            fo.write(rec); n += 1
print(f"loo reads: {n}", file=sys.stderr)
PYEOF
  $K/kaiju -t $D/nodes.dmp -f $D/mags.fmi -i $W/reads/loo_$TAG.fastq -z $THREADS -v -o $W/out/kaiju_loo_$TAG.out 2> $W/logs/kaiju_loo_$TAG.log
  ;;
*) echo "unknown stage $STAGE"; exit 2;;
esac
echo "stage $STAGE done $(date)"
