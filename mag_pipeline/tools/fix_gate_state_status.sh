#!/usr/bin/env bash
# Correct lane status files that read "FAILED gate-state" although the sample's last gate-check printed
# state 'applied' (refine_lane.sh before 2026-12-06 4:05 PM CST checked only the log's last 40 lines, and a
# gate-check listing many MAGs pushes its state line further up). Lanes started before the fix keep the old
# check until they restart, so run this before reading or requeueing statuses (idempotent; read-only on
# anything but the status files it corrects). Usage: fix_gate_state_status.sh [ROOT] [TAG]
set -uo pipefail
ROOT=${1:-$HOME/Documents/prFBA/mag_pipeline/runs/salterns_all}
TAG=${2:-refine.combined_031}
for st in "$ROOT"/status/*."$TAG"; do
  [ -e "$st" ] || continue
  grep -q '^FAILED gate-state' "$st" || continue
  s=$(basename "$st" ".$TAG"); lg=$ROOT/logs/$s.$TAG.log
  gl=$(grep -n ' gate-check: ' "$lg" 2>/dev/null | tail -1 | cut -d: -f1)
  if [ -n "$gl" ] && tail -n +"$gl" "$lg" | awk '/"state": *"/ && !f {f = 1; print}' | grep -Eq '"state": *"applied"'; then
    old=$(head -1 "$st")
    echo "DONE (corrected $(date '+%F %T %Z'): gate-check state applied; was: $old)" > "$st.tmp" && mv "$st.tmp" "$st"
    echo "corrected $s: $old"
  else
    echo "kept $s: $(head -1 "$st")"
  fi
done
