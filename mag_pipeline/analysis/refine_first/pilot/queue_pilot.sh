#!/usr/bin/env bash
# Run the refine-first pilot for the given samples, one after another, each as its own systemd user unit (nice 10, memory cap).
# Refinement runs: JOBS at a time with THREADS each (defaults 2 x 8 = 16 threads). A finished stage or run is reused, so relaunching resumes.
# STOP file: $RF_OUT/STOP (default ~/magp_refine_first/pilot/STOP) lets the running sample finish and skips the rest.
# usage: systemd-run --user --collect --unit=explab2-rf-queue <this script> S1 [S2 ...]     (THREADS=8 JOBS=2 MEM=48 STAGE=all)
set -uo pipefail
D=$(dirname "$(readlink -f "$0")"); O=${RF_OUT:-$HOME/magp_refine_first/pilot}; mkdir -p "$O/logs"
for S in "$@"; do
  [ -e "$O/STOP" ] && { echo "$(date '+%F %T %Z') stop file: $S skipped"; continue; }
  systemd-run --user --wait --collect --quiet --unit="explab2-rf-$S" -p Nice=10 -p MemoryMax=${MEM:-48}G -p LimitNOFILE=65536 --setenv=RF_OUT="$O" --setenv=RF_MAX_LOAD="${RF_MAX_LOAD:-70}" \
    bash -c "~/Documents/py_venv/bin/python -u $D/refine_first.py ${STAGE:-all} --sample $S --threads ${THREADS:-8} --jobs ${JOBS:-2} >> $O/logs/$S.log 2>&1"
  echo "$(date '+%F %T %Z') $S rc=$? | $(tail -1 "$O/logs/$S.log")"
done
~/Documents/py_venv/bin/python "$D/refine_first.py" collect >> "$O/logs/collect.log" 2>&1
echo "$(date '+%F %T %Z') QUEUE DONE"
