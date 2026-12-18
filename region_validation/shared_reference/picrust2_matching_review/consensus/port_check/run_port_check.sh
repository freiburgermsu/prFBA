#!/bin/bash
# Full faithful-port check of the consensus vote (port_check.py): gem (400 records, D6 included)
# and ec (all 5 folds, every answered cell, stage O's 360 jobs, trees hoods_f0..4) at the same
# time, so both import the same code bytes. Fetching off. CPU only (no GPU path: set arithmetic).
# Launch on FM (7 python processes: gem + ec parent + 5 fold workers):
#   systemd-run --user --wait --collect --unit=port-check-full -p MemoryMax=24G \
#     nice -n 10 bash run_port_check.sh
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE/.."
OUT=$HERE
PY=/home/freiburger/Documents/py_venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
SCR=${PORT_CHECK_SCRATCH:-$(mktemp -d)}
TAG=${PORT_CHECK_TAG:-}        # output suffix: port_check_{gem,ec}${TAG}.json, {gem,ec}${TAG}.log
echo "$(date '+%F %T %Z') start${TAG:+ (tag $TAG)} on $(hostname); d6 scratch $SCR" >> "$OUT/run.log"
"$PY" port_check.py gem --out "$OUT" --scratch "$SCR/d6" --tag "$TAG" > "$OUT/gem$TAG.log" 2>&1 &
G=$!
"$PY" port_check.py ec --workers 5 --out "$OUT" --tag "$TAG" > "$OUT/ec$TAG.log" 2>&1
E=$?
wait $G
GR=$?
echo "$(date '+%F %T %Z') done${TAG:+ (tag $TAG)}: gem rc=$GR ec rc=$E" >> "$OUT/run.log"
exit $(( GR != 0 || E != 0 ))
