#!/bin/bash
# Calibrate both nucleotide-LCA databases (MAG-only, MAG + references) from the saved runs.
set -euo pipefail
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment; W=$P/work/nt_lca
PY=/home/freiburger/Documents/py_venv/bin/python; L=/home/freiburger/Documents/prFBA/mag_read_lca.py
cd $W
for D in mag ext; do
  $PY $L calibrate --db db_$D --split $P/work/out/reads_split.tsv --full out/${D}_full \
    --loo A:out/${D}_looA:@$P/work/loo_A.txt --loo B:out/${D}_looB:@$P/work/loo_B.txt --out out/calibration_$D.json 2> out/calibrate_$D.log &
done
wait
echo "calibrate done $(date)"
