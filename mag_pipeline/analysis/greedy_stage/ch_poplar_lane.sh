#!/usr/bin/env bash
# Switch-over B (Andrew 2026-12-16 ~11:55 AM CST: "yes, run the poplar jobs"): the clearinghouse contig search on
# poplar for the runs that have no chain shadow (and so no poplar hits to reuse).
#
#   ch_poplar_lane.sh <snapshot tag> <list file>
#
# For each sample S in the list, in order:
#   1. wait until greedy_lane.sh logged "S: rc=0" in OUTD/lane.status (greedy done; skip S on rc != 0);
#   2. clearinghouse export --clusters-subdir greedy from the snapshot (FM; writes <run>/clearinghouse/, including
#      contigs/queries.fa and contigs/run_skani.sh). The no-hit set comes from step 8's status, not the build, so a
#      later export (the driver's clearinghouse stage after amendment 11) keeps these hits when contigs_sha256 matches;
#   3. copy queries.fa + run_skani.sh to poplar POPLAR_ROOT/S and run it detached in tmux (skani 8 threads, nice 10:
#      GTDB r232 then novel_reps), one sample at a time;
#   4. poll poplar's run.log for "all done", then copy hits_*.tsv.gz, the skani logs and run.log back into
#      <run>/clearinghouse/contigs/ (summarize is left to the driver's clearinghouse stage).
# Status lines go to OUTD/chpoplar.status. A file OUTD/STOP_CHPOPLAR stops it before the next sample.
set -u
TAG=${1:?snapshot tag}; LIST=${2:?list file}
PKG=/home/freiburger/Documents/prFBA/mag_pipeline
SNAP=$PKG/runs/code_snapshots/$TAG/prFBA
OUTD=${GREEDY_LANE_OUTD:-/mnt/hot/magp_greedyB}
PY=/home/freiburger/Documents/py_venv/bin/python
POPLAR_ROOT=/scratch1/afreiburger/clearinghouse_greedyB
ST=$OUTD/chpoplar.status
log() { echo "[$(date '+%F %T %Z')] $*" >> "$ST"; }
pssh() { timeout 120 ssh -o BatchMode=yes -o ServerAliveInterval=30 poplar "$@"; }
[ -d "$SNAP/mag_pipeline" ] || { echo "no snapshot $SNAP" >&2; exit 2; }
log "chpoplar: start $TAG, $(wc -w < "$LIST") runs from $LIST (pid $$)"
for S in $(cat "$LIST"); do
  if [ -e "$OUTD/STOP_CHPOPLAR" ]; then log "chpoplar: STOP file; stopping before $S"; exit 0; fi
  R=$PKG/runs/salterns_all/$S.combined_031
  # 1. greedy done?
  until grep -q "] $S: rc=" "$OUTD/lane.status" 2>/dev/null; do sleep 120; done
  if ! grep -q "] $S: rc=0 " "$OUTD/lane.status"; then log "$S: greedy did not finish with rc=0; skipped"; continue; fi
  # 2. export
  log "$S: export start"
  rc=0
  ( cd "$SNAP" && exec nice -n 10 "$PY" -m mag_pipeline clearinghouse export --run-dir "$R" --clusters-subdir greedy ) \
      > "$OUTD/$S.chexport.out" 2>&1 || rc=$?
  CD=$R/clearinghouse/contigs
  if [ $rc -ne 0 ] || [ ! -s "$CD/queries.fa" ] || [ ! -s "$CD/run_skani.sh" ]; then
    log "$S: export rc=$rc (see $S.chexport.out); skipped"; continue
  fi
  sha=$(sha256sum "$CD/queries.fa" | cut -c1-16)
  log "$S: export done ($(grep -c '>' "$CD/queries.fa") contigs, queries sha $sha)"
  # 3. poplar
  P=$POPLAR_ROOT/$S
  if ! pssh "mkdir -p $P" || ! scp -q "$CD/queries.fa" "$CD/run_skani.sh" "poplar:$P/"; then
    log "$S: copy to poplar failed; skipped"; continue
  fi
  now=$(date '+%F %T %Z')
  pssh "cd $P && echo '[$now] $S switch-over B (Andrew 12-16: run the poplar jobs); queries from FM $CD; sha $sha; 8 threads, nice 10' >> run.log && tmux new-session -d -s chB_$S 'bash run_skani.sh'" \
    || { log "$S: poplar launch failed; skipped"; continue; }
  log "$S: poplar search started in $P (tmux chB_$S)"
  # 4. wait and fetch
  w=0
  until [ "$(pssh "grep -c 'all done' $P/run.log" 2>/dev/null || echo 0)" -ge 1 ]; do
    w=$((w + 1)); [ $w -gt 720 ] && { log "$S: no 'all done' after 24 h; moving on (hits not fetched)"; continue 2; }
    sleep 120
  done
  ok=1
  for k in gtdb_r232 novel_reps; do
    scp -q "poplar:$P/hits_$k.tsv.gz" "$CD/" || ok=0
    scp -q "poplar:$P/skani_$k.log" "$CD/" || true
  done
  scp -q "poplar:$P/run.log" "$CD/poplar_run.log" || true
  if [ $ok = 1 ]; then log "$S: hits fetched ($(grep 'rc=' "$CD/poplar_run.log" | tr '\n' ' '))"
  else log "$S: hits missing on poplar ($(grep 'rc=' "$CD/poplar_run.log" 2>/dev/null | tr '\n' ' '))"; fi
done
log "chpoplar: done"
