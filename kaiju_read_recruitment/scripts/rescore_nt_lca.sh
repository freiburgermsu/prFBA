#!/bin/bash
# Re-decide the saved runs (PREFIX.paf.gz; classify --paf never rewrites it) under the current mag_read_lca.py defaults, then calibrate.
set -euo pipefail
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment; W=$P/work/nt_lca
PY=/home/freiburger/Documents/py_venv/bin/python; L=/home/freiburger/Documents/prFBA/mag_read_lca.py
cd $W
for D in mag ext; do
  $PY $L classify --db db_$D --reads $P/work/reads/CAN_2.sub100k.fastq --out out/${D}_full --paf out/${D}_full.paf.gz 2> out/${D}_full.rescore.log &
  for S in A B; do
    $PY $L classify --db db_$D --reads $P/work/reads/loo_$S.fastq --out out/${D}_loo$S --paf out/${D}_loo$S.paf.gz 2> out/${D}_loo$S.rescore.log &
  done
done
wait
for D in mag ext; do
  $PY $L calibrate --db db_$D --split $P/work/out/reads_split.tsv --full out/${D}_full \
    --loo A:out/${D}_looA:@$P/work/loo_A.txt --loo B:out/${D}_looB:@$P/work/loo_B.txt --out out/calibration_$D.json 2> out/calibrate_$D.log &
done
wait
$PY $P/scripts/nt_lca_compare.py --db db_ext --a out/mag_full --b out/ext_full --out out/compare_mag_vs_ext.json > /dev/null
echo "rescore done $(date)"
