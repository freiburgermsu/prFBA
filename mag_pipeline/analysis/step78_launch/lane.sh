#!/usr/bin/env bash
# One FM lane over the other 38 salterns combined_031 runs: step 7 (fragment genomes, with gene DNA) and step 8 up to
# top hits, one run after another, each through s78_one.sh. Andrew, 2026-12-10 ~9:50 PM CST: "after the above is
# addressed and the potential lost read question is resolved, the other 38 runs can be queued on FM, given a verified
# pipeline". One lane: step 8's read map needs ~47 GB on top of the 20 GB FM keeps free (sizing run SF2_A_H2O; 40 GB before 2026-12-11).
#
# Usage:  lane.sh <snapshot tag> <run list> [step-8 threads]      (run as a systemd-run --user unit)
# Placement: the root disk is too full for the lane's outputs (~0.5 TB with gene DNA), so each run's fragments/ and
# clusters/ are symlinks to /mnt/hot/magp_runs/<S>/ made before its run (step 7 through a symlinked fragments/ is
# tested: tests/test_fragments.py::test_run_with_fragments_dir_symlinked_to_another_disk). A run whose fragments/ or
# clusters/ already exists as a real directory is left as it is. The lane stops when /mnt/hot has < MIN_HOT_GB free.
# A failed run is recorded in lane.status and the lane goes on to the next run (runs are independent).
set -uo pipefail
TAG=${1:?snapshot tag}; LIST=${2:?run list}; T8=${3:-16}
PKG=/home/freiburger/Documents/prFBA/mag_pipeline
OUTD=/mnt/hot/magp_s78
HOT=/mnt/hot/magp_runs
MIN_HOT_GB=${MIN_HOT_GB:-150}
export WAIT_H=${WAIT_H:-48}
stamp() { TZ=America/Chicago date '+%Y-%m-%d %H:%M:%S %Z'; }
mkdir -p "$OUTD" "$HOT"
for S in $(grep -v '^\s*$' "$LIST"); do
  R=$PKG/runs/salterns_all/$S.combined_031
  [ -d "$R/recruit" ] || { echo "[$(stamp)] $S: no run dir; skipped" | tee -a "$OUTD/lane.status"; continue; }
  if [ -f "$R/clusters/work/tophits.npz" ]; then
    echo "[$(stamp)] $S: top hits exist; skipped" | tee -a "$OUTD/lane.status"; continue
  fi
  free_hot=$(df --output=avail -BG /mnt/hot | tail -1 | tr -dc 0-9)
  if [ "$free_hot" -lt "$MIN_HOT_GB" ]; then
    echo "[$(stamp)] STOP: /mnt/hot has ${free_hot} GB free (< ${MIN_HOT_GB})" | tee -a "$OUTD/lane.status"; exit 5
  fi
  # the run directory's own bytes on the root disk before the run (verify_run.py: placement); kept from a first attempt
  [ -f "$OUTD/$S.root_bytes_before" ] || du -s -B1 -P "$R" | cut -f1 > "$OUTD/$S.root_bytes_before"
  for d in fragments clusters; do
    if [ ! -e "$R/$d" ] && [ ! -L "$R/$d" ]; then
      mkdir -p "$HOT/$S/$d" && ln -s "$HOT/$S/$d" "$R/$d"
    fi
  done
  echo "[$(stamp)] $S: start (fragments -> $(readlink -f "$R/fragments"), clusters -> $(readlink -f "$R/clusters"))" \
    | tee -a "$OUTD/lane.status"
  bash "$PKG/analysis/step78_launch/s78_one.sh" "$S" "$TAG" "$T8" > "$OUTD/$S.out" 2> "$OUTD/$S.err"
  rc=$?
  echo "[$(stamp)] $S: rc=$rc $( [ $rc -eq 0 ] && tail -1 "$OUTD/$S.out")" | tee -a "$OUTD/lane.status"
done
echo "[$(stamp)] lane done" | tee -a "$OUTD/lane.status"
