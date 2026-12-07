#!/bin/bash
# poplar H100 batch for the 18 salterns R1/SF2 samples (decision 2 route; prFBA mag_pipeline, 2026-12-07).
# poplar_batch.sh <gpu index>: one worker per GPU; samples taken from queue.txt under flock. Per sample:
#   FM: recruit-reads-job (snapshot reads_route_2026-12-05, raw read paths from READS_ON_POPLAR) -> rsync job + db
#   (no *.mmi) to poplar -> poplar tmux magp_reads_<S>: run_one.sh <S> <gpu> (nice 10, 2 threads) -> rsync back
#   reads_all.{reads.tsv.gz,summary.json,manifest.json} -> FM: recruit-import-reads.
# Each worker waits for >= 30 GB free on its GPU before a launch. Touch STOP to stop before the next sample.
set -u
G=$1
B=/mnt/hot/magp_reads_gpu_poplar
ROOT=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all
STAGE=/home/freiburger/Documents/salterns_rollout_local/rollout_poplar
SNAP=/home/freiburger/Documents/prFBA/mag_pipeline/runs/code_snapshots/reads_route_2026-12-05/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
P=/scratch1/afreiburger/magp_reads_gpu
log() { echo "[$(date '+%F %T %Z')] gpu$G $*" >> $B/batch.log; }
pop() { exec 9>$B/queue.lock; flock 9; local s; s=$(head -1 $B/queue.txt); [ -n "$s" ] && sed -i 1d $B/queue.txt
  flock -u 9; exec 9>&-; echo "$s"; }
gpu_free() { ssh poplar "nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $G" 2>/dev/null | tr -d ' '; }
one() {
  local S=$1 RUN=$ROOT/$1.combined_031 W=$B/work/$1
  mkdir -p $W
  grep -q '^DONE' $ROOT/status/$S.refine.combined_031 || { log "$S: refine not DONE"; return 1; }
  local r1 r2
  r1=$(awk 'NR==1 {sub(/^poplar:/, "", $3); print $3}' $STAGE/$S/READS_ON_POPLAR)
  r2=$(awk 'NR==2 {sub(/^poplar:/, "", $3); print $3}' $STAGE/$S/READS_ON_POPLAR)
  (cd $SNAP && $PY -m mag_pipeline recruit-reads-job --run-dir $RUN --reads1 $r1 --reads2 $r2) >> $W/route.log 2>&1 \
    || { log "$S: FAILED recruit-reads-job"; return 1; }
  ssh poplar "mkdir -p $P/$S" && rsync -a $RUN/recruit/reads/job/ poplar:$P/$S/job/ \
    && rsync -a --exclude '*.mmi' $RUN/recruit/db/ poplar:$P/$S/db/ || { log "$S: FAILED copy to poplar"; return 1; }
  until [ "$(gpu_free)" -ge 30000 ] 2>/dev/null; do [ -e $B/STOP ] && return 1; sleep 120; done
  ssh poplar "tmux new-session -d -s magp_reads_$S '$P/run_one.sh $S $G'" || { log "$S: FAILED tmux launch"; return 1; }
  log "$S: launched on poplar GPU $G"
  until ssh poplar "grep -q '$S done rc=' $P/run.log" 2>/dev/null; do sleep 60; done
  local rc; rc=$(ssh poplar "grep '$S done rc=' $P/run.log | tail -1 | sed 's/.*rc=//'")
  [ "$rc" = "0" ] || { log "$S: FAILED on poplar rc=$rc"; return 1; }
  rsync -a poplar:$P/$S/out/reads_all.reads.tsv.gz poplar:$P/$S/out/reads_all.summary.json \
    poplar:$P/$S/out/reads_all.manifest.json $W/ || { log "$S: FAILED copy back"; return 1; }
  (cd $SNAP && $PY -m mag_pipeline recruit-import-reads --run-dir $RUN --calls $W/reads_all) >> $W/route.log 2>&1 \
    || { log "$S: FAILED import"; return 1; }
  (cd $SNAP && $PY -m mag_pipeline pipeline gate-check --run-dir $RUN) > $W/gate_after.log 2>&1
  log "$S: imported; gate-check rc=$? $(awk '/"state": *"/ && !f {f=1; print}' $W/gate_after.log | tr -d ' ,')"
  ssh poplar "rm -f $P/$S/out/unbinned_1.fq.gz $P/$S/out/unbinned_2.fq.gz"
}
main() {
  log "worker start"
  while :; do
    [ -e $B/STOP ] && { log "STOP file"; break; }
    S=$(pop); [ -z "$S" ] && { log "queue empty"; break; }
    one "$S" || { log "worker stopped after $S"; return 1; }
  done
}
main; exit $?
