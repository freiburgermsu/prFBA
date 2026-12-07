#!/bin/bash
# Step-6 read sub-step of one FM-read salterns sample on FM's RTX 5070 Ti (prFBA mag_pipeline, 2026-12-07; Andrew
# 12-06 "run everything on gpu"; cross-GPU check PASSED 12-07, analysis/decision2/crossgpu_result.json).
# fm_route.sh <run dir> <work dir>: recruit-reads-job -> reads_job_remote.py --backend gpu (db COPY, so the run's
# recruit/db never gets GPU index files) -> recruit-import-reads; code from snapshot reads_route_2026-12-05.
# Records before/after: gate state (pipeline gate-check), db_key, reads backend. One job on the card at a time.
set -u
RUN=$1; W=$2
SNAP=/home/freiburger/Documents/prFBA/mag_pipeline/runs/code_snapshots/reads_route_2026-12-05/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
MM2=/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2
mkdir -p $W; cd $SNAP || exit 1
log() { echo "[$(date '+%F %T %Z')] $(basename $RUN): $*" | tee -a $W/route.log; }
state() { $PY -m mag_pipeline pipeline gate-check --run-dir $RUN > $W/gate_$1.log 2>&1; local rc=$?
  echo "gate-check rc=$rc state=$(awk '/"state": *"/ && !f {f=1; print}' $W/gate_$1.log | tr -d ' ,')"; }
dbkey() { $PY -c "import json,sys; print(json.load(open(sys.argv[1])).get('db_key') or json.load(open(sys.argv[1])))" $RUN/recruit/db/build_key.json 2>/dev/null | head -c 80; }
backend() { $PY -c "import json,sys; r=json.load(open(sys.argv[1])).get('reads') or {}; print((r.get('classify') or {}).get('backend', r.get('backend','?')), r.get('classified_pairs'))" $RUN/recruit/summary.json; }
log "before: $(state before); db_key $(dbkey); reads backend/pairs $(backend)"
$PY -m mag_pipeline recruit-reads-job --run-dir $RUN >> $W/route.log 2>&1 || { log "FAILED recruit-reads-job"; exit 1; }
rsync -a --exclude '*.mmi' $RUN/recruit/db/ $W/db/
log "remote start"
OMP_NUM_THREADS=2 /usr/bin/time -v nice -n 10 $PY $SNAP/mag_pipeline/tools/reads_job_remote.py --job $RUN/recruit/reads/job \
  --db $W/db --out $W/out --code $SNAP --minimap2 $MM2 --backend gpu --threads 2 --python $PY > $W/remote.log 2>&1 \
  || { log "FAILED reads_job_remote (see remote.log)"; exit 1; }
log "remote done: $(grep -E 'Elapsed' $W/remote.log | tail -1 | sed 's/^\s*//')"
$PY -m mag_pipeline recruit-import-reads --run-dir $RUN --calls $W/out/reads_all >> $W/route.log 2>&1 || { log "FAILED import"; exit 1; }
log "after: $(state after); db_key $(dbkey); reads backend/pairs $(backend)"
rm -f $W/out/unbinned_1.fq.gz $W/out/unbinned_2.fq.gz
log "DONE"
