#!/usr/bin/env bash
# Refine phase of the all-samples salterns run under a parameterised rule (2026-12-06 CST).
# Andrew chose combined:031 for decision 1 on 2026-12-06 (~9:20 AM CST): "select the combined approach for decision 1
# and implement it for all of the gpu runs" (the 18 R1/SF2 samples, whose step-6 reads go through the poplar GPU
# route). combined:031 is the planted benchmark's pre-declared choice: rule combined with delta_matches=0.2 and
# noown_median_slack=0.05 (validation/planted/score_planted.py GRID; every other parameter at
# contig_audit.DEFAULT_PARAMS).
#
# The salterns session's lane (~/Documents/salterns/reassembly_2026/mag_pipeline_all/run_lane.sh, PHASE=refine
# RULE=<rule>) passes no rule parameters, so this script does its refine phase with them. Everything else is that
# lane's: the same ROOT, code snapshot, readiness test, PAUSE file, memory floor, status/log files and gate check:
#   clone-run $ROOT/<S> -> $ROOT/<S>.$TAG_RULE (hard-links iteration 0), then
#   pipeline run --rule $RULE --args 'refine=--param K=V ...' --until recruit-qc [--no-reads], then
#   pipeline gate-check (must be state 'applied').
# Queue: $ROOT/queue.refine.$TAG_RULE.txt (flock; Q overrides it).
# CPU_READS=0 (Andrew 2026-12-07 10:45 PM CST via the salterns session: "yes, run everything on the gpu"): refine
# with --no-reads, as the 18 R1/SF2 samples did; their step-6 reads come from the FM GPU route
# (/mnt/hot/magp_reads_gpu_fm/fm_batch.sh, after this lane's DONE). recruit's contig stage, recruit-qc and the gate
# do not read the read section, so only the lane's in-refine CPU read classification is skipped.
# Status: $ROOT/status/<S>.refine.$TAG_RULE; log
# $ROOT/logs/<S>.refine.$TAG_RULE.log. Touch $ROOT/PAUSE to stop taking new samples (a running one finishes).
set -uo pipefail
ROOT=${ROOT:-$HOME/Documents/prFBA/mag_pipeline/runs/salterns_all}
SNAP=${SNAP:-$HOME/Documents/prFBA/mag_pipeline/runs/code_snapshots/prod_gate_2026-12-04/prFBA}
STAGE=${STAGE:-$HOME/Documents/salterns_rollout_local/rollout_poplar}
LOCAL=$HOME/Documents/salterns_rollout_local/rollout
RULE=${RULE:-combined}
PARAMS=${PARAMS:-"delta_matches=0.2 noown_median_slack=0.05"}
TAG_RULE=${TAG_RULE:-combined_031}
THREADS=${THREADS:-8}
MIN_AVAIL_GIB=${MIN_AVAIL_GIB:-110}
LANE=${LANE:-1}
PY=$HOME/Documents/py_venv/bin/python
export MAGP_GTDB_SKANI_DB=$HOME/Documents/prFBA/skani_db/skani_gtdb_r226-v0.3 GIT_OPTIONAL_LOCKS=0
TAG=refine.$TAG_RULE
Q=${Q:-$ROOT/queue.$TAG.txt}
CPU_READS=${CPU_READS:-1}
REFINE_ARGS=""
for kv in $PARAMS; do REFINE_ARGS+="--param $kv "; done
mkdir -p "$ROOT/status" "$ROOT/logs"
log() { echo "[lane$LANE $TAG $(date '+%F %T %Z')] $*"; }
avail_gib() { awk '/MemAvailable/ {printf "%d", $2 / 1048576}' /proc/meminfo; }
ready() {   # inputs on FM and a finished iteration 0
  { [ -d "$LOCAL/$1/dastool" ] || [ -e "$STAGE/$1/STAGED" ]; } || return 1
  grep -q '^DONE' "$ROOT/status/$1.iter0" 2>/dev/null
}

pop() {   # next ready sample; the others stay in the queue in order
  exec 9>"$Q.lock"; flock 9
  local s="" rest=()
  while read -r q; do
    [ -z "$q" ] && continue
    if [ -z "$s" ] && ready "$q"; then s=$q; else rest+=("$q"); fi
  done < "$Q"
  if [ -n "$s" ]; then
    if [ ${#rest[@]} -gt 0 ]; then printf '%s\n' "${rest[@]}"; fi > "$Q"
  fi
  flock -u 9; exec 9>&-
  echo "$s"
}

step() {   # step <status file> <log> <what> cmd...: run one command, record a failure
  local st=$1 lg=$2 what=$3; shift 3
  log "$what: $*" >> "$lg"
  /usr/bin/time -f "$what: wall %e s, maxrss %M KB" "$@" >> "$lg" 2>&1
  local rc=$?
  [ $rc -eq 0 ] || echo "FAILED $what rc=$rc $(date '+%F %T %Z')" > "$st"
  return $rc
}

do_refine() {
  local s=$1 run=$ROOT/$1.$TAG_RULE st=$2 lg=$3 reads=()
  if [ ! -e "$run/run.json" ]; then
    step "$st" "$lg" clone-run $PY -m mag_pipeline clone-run --src "$ROOT/$s" --dst "$run" || return 1
  fi
  # as the lane: reads on FM only for the 21 R2/R2A/R2_restored samples; the 18 R1/SF2 keep theirs on poplar
  # (STAGE/<S>/READS_ON_POPLAR) and get the contig stage here, the read sub-step through the decision-2 route
  [ "$CPU_READS" = 1 ] && [ -e "$HOME/Documents/unassembled_nt_lca/salterns/runs/$s/$s.unassembled.mask.npy" ] \
    && [ ! -e "$STAGE/$s/READS_ON_POPLAR" ] || reads=(--no-reads)
  step "$st" "$lg" pipeline $PY -m mag_pipeline pipeline run --run-dir "$run" --rule "$RULE" \
      --args "refine=${REFINE_ARGS% }" --threads "$THREADS" --until recruit-qc "${reads[@]}" || return 1
  step "$st" "$lg" gate-check $PY -m mag_pipeline pipeline gate-check --run-dir "$run" || return 1
  # the state line of the LAST gate-check in the log (a fixed 'tail -40' missed it when gate-check lists many
  # MAGs: R1_A_D2, R1_A_D1, R1_B_D1 on 2026-12-06 were false FAILED gate-state; found by the salterns session)
  local gl; gl=$(grep -n ' gate-check: ' "$lg" | tail -1 | cut -d: -f1)
  [ -n "$gl" ] && tail -n +"$gl" "$lg" | awk '/"state": *"/ && !f {f = 1; print}' | grep -Eq '"state": *"applied"' \
    || { echo "FAILED gate-state $(date '+%F %T %Z')" > "$st"; return 1; }
}

main() {   # one function, "main; exit" at the end: bash has parsed the whole loop before it runs
cd "$SNAP" || exit 1
log "rule $RULE, refine args: ${REFINE_ARGS% }; queue $Q; CPU_READS=$CPU_READS"
while :; do
  [ -e "$ROOT/PAUSE" ] && { log "paused"; sleep 300; continue; }
  [ -s "$Q" ] || { log "queue empty; lane done"; break; }
  while [ "$(avail_gib)" -lt "$MIN_AVAIL_GIB" ]; do log "waiting: $(avail_gib) GiB available"; sleep 120; done
  s=$(pop)
  if [ -z "$s" ]; then log "no sample ready (waiting for staging or iteration 0)"; sleep 300; continue; fi
  st=$ROOT/status/$s.$TAG lg=$ROOT/logs/$s.$TAG.log
  echo "RUNNING lane$LANE $(date '+%F %T %Z')" > "$st"
  log "$s: start ($(avail_gib) GiB available)"
  t0=$(date +%s)
  if do_refine "$s" "$st" "$lg"; then
    echo "DONE $(date '+%F %T %Z') wall=$(( $(date +%s) - t0 ))s" > "$st"; log "$s: done"
  else
    log "$s: $(cat "$st")"
  fi
done
}
main; exit $?
