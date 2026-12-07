#!/bin/bash
# FM GPU batch for the 21 FM-read salterns samples (prFBA mag_pipeline, 2026-12-07): one sample at a time on the
# RTX 5070 Ti, each only after its refine lane wrote DONE; fm_route.sh per sample. A sample whose lane status is
# FAILED is skipped and logged (not waited on). Stops at the first route failure.
# Touch /mnt/hot/magp_reads_gpu_fm/STOP to stop before the next sample.
set -u
B=/mnt/hot/magp_reads_gpu_fm
ROOT=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all
SAMPLES="R2A_A_D1 R2A_A_D2 R2A_A_H2O R2A_B_D1 R2A_B_D2 R2A_B_H2O R2A_C_D1 R2A_C_D2 R2A_C_H2O R2_A_D1 R2_A_D2 R2_A_H2O
 R2_B_D1 R2_B_D2 R2_B_H2O R2_C_D1 R2_C_D2 R2_C_H2O R2_restored_C_black R2_restored_D_shore R2_restored_H2O"
log() { echo "[$(date '+%F %T %Z')] $*" >> $B/batch.log; }
main() {
log "batch start"
for S in $SAMPLES; do
  [ -e $B/STOP ] && { log "STOP file: stopping"; break; }
  grep -q "DONE$" $B/work/$S/route.log 2>/dev/null && { log "$S: already done"; continue; }
  st=$ROOT/status/$S.refine.combined_031
  until grep -q '^DONE' $st 2>/dev/null; do
    [ -e $B/STOP ] && { log "STOP file: stopping"; return 0; }
    grep -q '^FAILED' $st 2>/dev/null && break
    sleep 300
  done
  grep -q '^DONE' $st || { log "$S: SKIPPED, lane status: $(head -c 120 $st)"; continue; }
  log "$S: start"
  if $B/fm_route.sh $ROOT/$S.combined_031 $B/work/$S; then log "$S: done"; else log "$S: FAILED, batch stopped"; return 1; fi
done
log "batch end"
}
main; exit $?
