#!/bin/bash
# Illumina R1 subsample of one sample: nucleotide LCA (291 MAGs; + references) and MAG-protein Kaiju.
# With LOO=1 (CAN_2): truth split from the MAG-only call, leave-one-MAG-out DBs for sets A/B,
# nucleotide + Kaiju on the excluded MAGs' reads, and calibrate.
set -euo pipefail
S=$1; LOO=${LOO:-0}
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment; W=$P/work/nt_lca; U=$W/unassembled
PY=/home/freiburger/Documents/py_venv/bin/python; L=/home/freiburger/Documents/prFBA/mag_read_lca.py
K=$P/work/tools/kaiju_src/kaiju-1.10.4/bin
MAGDIR=/home/freiburger/Documents/EmilyKin/dereplicated_genomes
TAX=/home/freiburger/Documents/EmilyKin/leftover_reads_analysis/mag_taxonomy.json
R=$U/reads/$S.ill200k.fastq; T=${THREADS:-6}
KN="--preset sr --min-block 50 --cov-min 0.8"
mkdir -p $U/out
for D in mag ext; do
  [ -s $U/out/ill_${D}_$S.summary.json ] || $PY $L classify --db $W/db_$D --reads $R --out $U/out/ill_${D}_$S $KN --threads $T 2> $U/logs/ill_${D}_$S.log
done
[ -s $U/out/kaiju_ill_$S.out ] || $K/kaiju -t $P/work/db/full/nodes.dmp -f $P/work/db/full/mags.fmi -i $R -z $T -v -o $U/out/kaiju_ill_$S.out 2> $U/logs/kaiju_ill_$S.log
if [ "$LOO" = 1 ]; then
  # truth: best genome of every read with a MAG hit under the MAG-only DB (circular, as for nanopore)
  awk -F'\t' 'BEGIN{OFS="\t"; print "read_id","read_len","status","best_mag"} !/^#/{print $2,$8,($1=="C"?"recovered":"leftover"),($1=="C"?$15:"")}' \
      $U/out/ill_mag_$S.reads.tsv > $U/ill_split_$S.tsv
  printf '{"min_block": 50, "cov_min": 0.8}\n' > $U/knobs_sr.json
  for X in A B; do
    $PY - $U/ill_split_$S.tsv $P/work/loo_$X.txt $R $U/reads/ill_loo$X.fastq <<'PYEOF'
import sys, csv
split, excl, fq, out = sys.argv[1], set(open(sys.argv[2]).read().strip().split(",")), sys.argv[3], sys.argv[4]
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
    [ -s $U/db_mag_loo$X/genomes.tsv ] || $PY $L build --genomes $MAGDIR --taxonomy $TAX --out $U/db_mag_loo$X --exclude @$P/work/loo_$X.txt --preset sr --threads $T 2> $U/logs/build_loo$X.log
    $PY $L classify --db $U/db_mag_loo$X --reads $U/reads/ill_loo$X.fastq --out $U/out/ill_mag_loo$X $KN --threads $T 2> $U/logs/ill_mag_loo$X.log
    $K/kaiju -t $P/work/db/loo_$X/nodes.dmp -f $P/work/db/loo_$X/mags.fmi -i $U/reads/ill_loo$X.fastq -z $T -v -o $U/out/kaiju_ill_loo$X.out 2> $U/logs/kaiju_ill_loo$X.log
    rm -f $U/db_mag_loo$X/db.fna $U/db_mag_loo$X/db.sr.mmi
  done
  $PY $L calibrate --db $W/db_mag --split $U/ill_split_$S.tsv --full $U/out/ill_mag_$S \
      --loo A:$U/out/ill_mag_looA:@$P/work/loo_A.txt --loo B:$U/out/ill_mag_looB:@$P/work/loo_B.txt \
      --knobs-json $U/knobs_sr.json --out $U/ill_calibration_$S.json 2> $U/logs/ill_calibrate_$S.log
fi
echo "illumina $S done $(date)"
