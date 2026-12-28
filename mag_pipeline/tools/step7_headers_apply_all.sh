#!/usr/bin/env bash
# The step-7 label correction (mag_pipeline.step7_headers apply, then verify) on every production run whose rebuild
# check is complete. Andrew 2026-12-28: "yes proceed with the rewrite, after demonstrating that it exactly reproduces
# the results as if the samples were rebuilt" (shown on R2_restored_D_shore first: apply, restore, apply, verify, and
# 1,280 of 1,281 keys byte-identical to a full pipeline rebuild with the same reference set).
#   step7_headers_apply_all.sh [RUN ...]      (default: every runs/salterns_all/*.combined_031)
# A run is applied when CHECK/<name>.check.json exists (its check finished), counts only equal and skipped keys
# with the build code unchanged during the check, and its synth/header_fix.json records no apply pass; then verified.
# At most HOT_JOBS (default 6) runs on /mnt/hot and COLD_JOBS (default 3) on /mnt/cold at once.
# Journals in JOURNAL/<name>.journal.jsonl (restore undoes a run). One line per run in OUT/apply.status;
# OUT/STOP: no new start. Exit 0 when every run is applied and verified.
set -uo pipefail
cd "$HOME/Documents/prFBA" || exit 1
PY=$HOME/Documents/py_venv/bin/python
CHECK=${CHECK:-/mnt/hot/magp_rf/step7_headers/check}
JOURNAL=${JOURNAL:-/mnt/hot/magp_rf/step7_headers/journal}
OUT=${OUT:-/mnt/hot/magp_rf/step7_headers/apply}
mkdir -p "$OUT/logs" "$JOURNAL"
log() { echo "[apply_all $(date '+%F %T %Z')] $*" | tee -a "$OUT/driver.log"; }
if [ $# -gt 0 ]; then RUNS=("$@"); else mapfile -t RUNS < <(ls -d mag_pipeline/runs/salterns_all/*.combined_031); fi
fs_of() { df --output=target "$(readlink -f "$1/fragments")" | tail -1; }
one() {
  local r=$1 n; n=$(basename "$r")
  { $PY -m mag_pipeline.step7_headers apply --run-dir "$r" --check "$CHECK/$n.check.jsonl.gz" \
        --journal "$JOURNAL/$n.journal.jsonl" &&
    $PY -m mag_pipeline.step7_headers verify --run-dir "$r" --check "$CHECK/$n.check.jsonl.gz" > "$OUT/logs/$n.verify.json" &&
    $PY -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))["ok"] else 1)' "$OUT/logs/$n.verify.json"
  } > "$OUT/logs/$n.log" 2>&1
}
declare -A PID=() FS=()
todo=("${RUNS[@]}"); ok=0; bad=0
while :; do
  for n in "${!PID[@]}"; do
    if ! kill -0 "${PID[$n]}" 2>/dev/null; then
      wait "${PID[$n]}"; rc=$?; unset "PID[$n]"
      printf '%s\t%s\t%s\n' "$(date '+%F %T')" "$n" "rc=$rc" >> "$OUT/apply.status"
      if [ $rc = 0 ]; then ok=$((ok + 1)); log "applied + verified $n"; else bad=$((bad + 1)); log "FAILED $n rc=$rc"; fi
      unset "FS[$n]"
    fi
  done
  left=()
  for r in "${todo[@]}"; do
    n=$(basename "$r"); synth=$(readlink -f "$r/fragments")/synth
    if grep -q '"pass": "apply"' "$synth/header_fix.json" 2>/dev/null; then log "already applied: $n"; ok=$((ok + 1)); continue; fi
    if [ ! -s "$CHECK/$n.check.json" ] || [ -e "$OUT/STOP" ]; then left+=("$r"); continue; fi
    if ! $PY -c 'import json,sys; c=json.load(open(sys.argv[1]))["counts"]; sys.exit(0 if set(c) <= {"equal", "skipped"} and json.load(open(sys.argv[1])).get("build_code_same_at_end", True) else 1)' "$CHECK/$n.check.json"; then
      log "NOT applied $n: its check has keys other than equal/skipped, or the build code changed during it (review)"
      bad=$((bad + 1)); continue
    fi
    f=$(fs_of "$r"); cap=${COLD_JOBS:-3}; [ "$f" = /mnt/hot ] && cap=${HOT_JOBS:-6}
    k=0; for x in "${FS[@]}"; do [ "$x" = "$f" ] && k=$((k + 1)); done
    if [ $k -ge "$cap" ]; then left+=("$r"); continue; fi
    one "$r" & PID[$n]=$!; FS[$n]=$f; log "start $n ($f)"
  done
  todo=("${left[@]}")
  if [ ${#todo[@]} -eq 0 ] && [ ${#PID[@]} -eq 0 ]; then break; fi
  if [ -e "$OUT/STOP" ] && [ ${#PID[@]} -eq 0 ]; then break; fi
  if [ ${#PID[@]} -eq 0 ] && ! systemctl --user is-active -q magp-step7hdr-check; then
    w=0; for r in "${todo[@]}"; do [ -s "$CHECK/$(basename "$r").check.json" ] || w=$((w + 1)); done
    [ $w -eq ${#todo[@]} ] && { log "the check is not running and ${w} runs have no check: stop"; break; }
  fi
  sleep 20
done
log "end: $ok applied, $bad failed, ${#todo[@]} not applied"
[ $bad -eq 0 ] && [ ${#todo[@]} -eq 0 ]
