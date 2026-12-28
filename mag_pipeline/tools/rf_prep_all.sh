#!/usr/bin/env bash
# Plan, prep and build the merged refine-first run of every sample that gains genomes (mag_pipeline.rfmerge), before
# its lane (tools/rf_lane.sh, queued by tools/rf_queue.sh). Andrew 2026-12-28: run the 37 samples plus the gate
# sample's final run; production's reference set kept, new fetches in a separate folder; withdraw / trim rule
# approved (1:15 AM CST via taxfold).
#   rf_prep_all.sh OUT [SAMPLE ...]
# Per sample S, under mag_pipeline/runs/salterns_rf/ (a step whose output exists is skipped, so a rerun resumes):
#   S.rf_plan    rf-merge plan  (which genomes are added; withdraw / trim of the production bins they share)
#   S.rf_prep    rf-merge prep --run  (refine --max-iter 0 and checkm1-final over the added and trimmed FASTAs)
#   S.rf_merged  rf-merge build (production's final MAGs and records, minus the withdrawn, plus the prep run's)
# Samples: the arguments, else every sample with added genomes in analysis/refine_first_merge/gate_R2D/
# project_38.json, R2_restored_D_shore first (its lane is the gate), then longest lane first.
# Code: CODE (default the frozen snapshot runs/code_snapshots/rf_2026-12-28/prFBA), the tree the lanes run.
# References a stage fetches go to REF_FETCH (MAGP_REF_CONTIGS_FETCH), never into the shared cache.
# At most JOBS samples at once (default 4; OUT/jobs overrides it live), each started only while MemAvailable >=
# START_MEM_GB (default 40; a prep peaks at ~14 GB, CheckM1). OUT/STOP: no new start. One log per sample in
# OUT/logs/, one status line per start and end in OUT/status.tsv. Exit 0 when every sample built.
set -uo pipefail
OUT=$(realpath -m "${1:?usage: rf_prep_all.sh OUT [SAMPLE ...]}"); shift
PRFBA=$HOME/Documents/prFBA
PKG=$PRFBA/mag_pipeline
CODE=${CODE:-$PKG/runs/code_snapshots/rf_2026-12-28/prFBA}
REF_FETCH=${REF_FETCH:-$PKG/cache/ref_contigs_fetched}
RFROOT=$PKG/runs/salterns_rf
PY=$HOME/Documents/py_venv/bin/python
START_MEM_GB=${START_MEM_GB:-40}
export MAGP_REF_CONTIGS_FETCH=$REF_FETCH
mkdir -p "$OUT/logs" "$REF_FETCH"
log() { echo "[rf_prep_all $(date '+%F %T %Z')] $*" | tee -a "$OUT/driver.log"; }
if [ $# -gt 0 ]; then SAMPLES=("$@"); else
  mapfile -t SAMPLES < <($PY - "$PKG/analysis/refine_first_merge/gate_R2D/project_38.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
gate = "R2_restored_D_shore"
rest = sorted((s for s in d["added_per_sample"] if s != gate),
              key=lambda s: -d["samples"].get(s, {}).get("time_s", {}).get("A", 0))
print("\n".join([gate] + rest))
PY
)
fi
log "start: ${#SAMPLES[@]} samples; CODE $CODE; REF_FETCH $REF_FETCH"

one() {   # one sample, run in the background; its own log
  local s=$1 L=$OUT/logs/$1.log
  local plan=$RFROOT/$s.rf_plan prep=$RFROOT/$s.rf_prep merged=$RFROOT/$s.rf_merged
  {
    cd "$CODE" || exit 9
    echo "[$(date '+%F %T %Z')] $s: CODE $CODE, MAGP_REF_CONTIGS_FETCH $MAGP_REF_CONTIGS_FETCH"
    if [ ! -s "$plan/plan.json" ]; then
      [ -e "$plan" ] && { echo "$plan exists without plan.json: stop"; exit 2; }
      $PY -m mag_pipeline rf-merge plan --sample "$s" --out "$plan" || exit 2
    fi
    if [ ! -s "$merged/merge.json" ]; then
      /usr/bin/time -v $PY -m mag_pipeline rf-merge prep --plan "$plan" --run-dir "$prep" --run || exit 3
      [ -e "$merged" ] && { echo "$merged exists without merge.json: stop"; exit 4; }
      $PY -m mag_pipeline rf-merge build --plan "$plan" --prep-run "$prep" --run-dir "$merged" || exit 4
    fi
    echo "[$(date '+%F %T %Z')] $s: built $merged"
  } >> "$L" 2>&1
}

declare -A PID=()
ok=0; bad=0; i=0
while :; do
  for s in "${!PID[@]}"; do
    if ! kill -0 "${PID[$s]}" 2>/dev/null; then
      wait "${PID[$s]}"; rc=$?; unset "PID[$s]"
      printf '%s\t%s\tend\trc=%s\n' "$(date '+%F %T')" "$s" "$rc" >> "$OUT/status.tsv"
      if [ "$rc" = 0 ]; then ok=$((ok + 1)); log "done $s"; else bad=$((bad + 1)); log "FAILED $s rc=$rc (log $OUT/logs/$s.log)"; fi
    fi
  done
  if [ $i -ge ${#SAMPLES[@]} ] || [ -e "$OUT/STOP" ]; then
    [ ${#PID[@]} -eq 0 ] && break
  else
    jobs_max=${JOBS:-4}; [ -s "$OUT/jobs" ] && jobs_max=$(tr -dc 0-9 < "$OUT/jobs")
    mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)
    if [ ${#PID[@]} -lt "$jobs_max" ] && [ "$mem" -ge "$START_MEM_GB" ]; then
      s=${SAMPLES[$i]}; i=$((i + 1))
      one "$s" & PID[$s]=$!
      printf '%s\t%s\tstart\tmem=%sGB\n' "$(date '+%F %T')" "$s" "$mem" >> "$OUT/status.tsv"
      log "start $s (memory ${mem} GB, running ${#PID[@]})"
      continue
    fi
  fi
  sleep 15
done
log "end: $ok built, $bad failed, $((${#SAMPLES[@]} - i)) not started"
[ $bad -eq 0 ] && [ $i -ge ${#SAMPLES[@]} ]
