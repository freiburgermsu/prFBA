#!/usr/bin/env bash
# Switch-over B (2026-12-16): run the driver on salterns runs one at a time, from a code snapshot.
#
#   greedy_lane.sh <snapshot tag> <list file> <until stage> [threads]
#
# For each sample S in the list, from mag_pipeline/runs/code_snapshots/<tag>/prFBA:
#   pipeline run --run-dir runs/salterns_all/S.combined_031 --adopt --until <stage> --threads T
# under /usr/bin/time -v (OUTD/S.<stage>.time; output in OUTD/S.<stage>.out).
# Before each run it waits for NEED_HOT_GB (default 40) free on /mnt/hot and 10 GB on / (exit 7 after 48 h).
# A file OUTD/STOP stops the lane before its next run. Status lines go to OUTD/lane.status:
#   "[t] S: start (...)", "[t] S: rc=N (...)", and "[t] lane: ..." for everything else.
# The name is not lane.sh on purpose: runs._lane_lists reads processes named lane.sh as the step 7/8 lane.
set -u
TAG=${1:?snapshot tag}; LIST=${2:?list file}; UNTIL=${3:?until stage}; T=${4:-8}
PKG=/home/freiburger/Documents/prFBA/mag_pipeline
SNAP=$PKG/runs/code_snapshots/$TAG/prFBA
OUTD=${GREEDY_LANE_OUTD:-/mnt/hot/magp_greedyB}
PY=/home/freiburger/Documents/py_venv/bin/python
NEED=${NEED_HOT_GB:-40}
[ -d "$SNAP/mag_pipeline" ] || { echo "no snapshot $SNAP" >&2; exit 2; }
[ -r "$LIST" ] || { echo "no list $LIST" >&2; exit 2; }
mkdir -p "$OUTD"
ST=$OUTD/lane.status
log() { echo "[$(date '+%F %T %Z')] $*" >> "$ST"; }
avail() { df -BG --output=avail "$1" | tail -1 | tr -dc '0-9'; }
log "lane: start $TAG, $(wc -w < "$LIST") runs from $LIST, until $UNTIL, $T threads, NEED_HOT_GB $NEED (pid $$)"
for S in $(cat "$LIST"); do
  if [ -e "$OUTD/STOP" ]; then log "lane: STOP file; stopping before $S"; exit 0; fi
  R=$PKG/runs/salterns_all/$S.combined_031
  [ -d "$R" ] || { log "lane: no run dir for $S; skipped"; continue; }
  w=0
  while [ "$(avail /mnt/hot)" -lt "$NEED" ] || [ "$(avail /)" -lt 10 ]; do
    [ $w = 0 ] && log "lane: waiting for room before $S (/mnt/hot $(avail /mnt/hot) GB, / $(avail /) GB)"
    w=$((w + 1))
    if [ $w -gt 2880 ]; then log "lane: no room after 48 h; exit"; exit 7; fi
    sleep 60
  done
  log "$S: start (pipeline run --adopt --until $UNTIL --threads $T)"
  rc=0
  ( cd "$SNAP" && exec /usr/bin/time -v -o "$OUTD/$S.$UNTIL.time" nice -n 10 "$PY" -m mag_pipeline pipeline run \
      --run-dir "$R" --adopt --until "$UNTIL" --threads "$T" ) > "$OUTD/$S.$UNTIL.out" 2>&1 || rc=$?
  wall=$(grep -m1 'Elapsed' "$OUTD/$S.$UNTIL.time" 2>/dev/null | awk '{print $NF}')
  peak=$(grep -m1 'Maximum resident' "$OUTD/$S.$UNTIL.time" 2>/dev/null | awk '{printf "%.1f GB", $NF/1048576}')
  log "$S: rc=$rc (wall ${wall:-?}, peak ${peak:-?})"
done
log "lane: done"
