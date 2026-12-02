#!/bin/bash
# The other four CAN subsamples (the reads the Kaiju survey uses), CAN_2 having run in run_nt_lca.sh.
#   lane mag / ext : mag_read_lca.py classify against the 291-MAG DB / MAGs + 152 references
#   lane kaiju     : protein Kaiju against the pilot's MAG-protein DB (work/db/full), for a like-for-like comparison
set -euo pipefail
LANE=$1
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment; W=$P/work/nt_lca
PY=/home/freiburger/Documents/py_venv/bin/python; L=/home/freiburger/Documents/prFBA/mag_read_lca.py
K=$P/work/tools/kaiju_src/kaiju-1.10.4/bin
T=${THREADS:-6}
for S in CAN_1 CAN_3 CAN_4 CAN_5; do
  R=$P/work/reads/$S.sub100k.fastq
  case $LANE in
  mag|ext)
    [ -s $W/out/${LANE}_$S.summary.json ] || /usr/bin/time -v $PY $L classify --db $W/db_$LANE --reads $R --out $W/out/${LANE}_$S --threads $T 2> $W/out/${LANE}_$S.log ;;
  kaiju)
    [ -s $P/work/out/kaiju_full_$S.out ] || /usr/bin/time -v $K/kaiju -t $P/work/db/full/nodes.dmp -f $P/work/db/full/mags.fmi -i $R -z $T -v -o $P/work/out/kaiju_full_$S.out 2> $P/work/logs/kaiju_full_$S.log ;;
  esac
done
echo "lane $LANE done $(date)"
