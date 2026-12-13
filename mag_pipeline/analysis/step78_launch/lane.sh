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
# Full disk (2026-12-13, 12:28 PM CST: another job filled the root disk; R2A_B_D2 failed in step 7 and the next 23
# runs failed within a second each, all "No space left on device"): the run dirs (pipeline.json, logs/) and the
# pipeline genome cache (mag_pipeline/cache/genomes) stay on the root disk. The lane writes ~0.2 MB of run-dir state
# and ~0.1-0.2 GB of genome-cache files there per run. So before each run (and each retry) the lane waits until the
# run dirs' disk has ROOT_MIN_GB free (up to ROOT_WAIT_H hours, then STOP, exit 7), and then checks /mnt/hot. A run
# that failed with "No space left on device" (in its .err, or in what this attempt added to its logs/*.log) is run
# again, up to ENOSPC_TRIES more times, its failed attempt's .out/.err kept as <S>.enospc<k>.out/.err (verify_run.py
# reads their peak RSS too). A run resumes from its stage records (pipeline.json is written atomically; step 7
# rebuilds failed and partial keys). A run that exits 0 although the disk filled during it (step 7 then builds a
# genome without the references it could not cache and goes on) gets "<S>: rc=held ..." instead of "<S>: rc=0": the
# greedy chains (taxfold's queue_runner/run_chain/run_sample) start only on a last line "<S>: rc=0", so it waits for
# a check by hand. Not detected: a step 8 whose own log cannot be written at all (its first line on a full disk) ends
# rc=1 without the error text; the next run still waits for room.
# Lines about a run that are not its start or its rc= begin "lane: " (not "<S>: "): the chains read a run's LAST
# "] <S>: " line, and run_sample/resume_pool reserve step-8 memory while the current run's last line is not an rc=.
# MAGP_LANE_PKG / MAGP_LANE_OUTD / MAGP_LANE_HOT move the package, status dir and outputs (tests only).
set -uo pipefail
TAG=${1:?snapshot tag}; LIST=${2:?run list}; T8=${3:-16}
PKG=${MAGP_LANE_PKG:-/home/freiburger/Documents/prFBA/mag_pipeline}
OUTD=${MAGP_LANE_OUTD:-/mnt/hot/magp_s78}
HOT=${MAGP_LANE_HOT:-/mnt/hot/magp_runs}
MIN_HOT_GB=${MIN_HOT_GB:-150}
# 10 GB: the wetland disk guard on FM (wetland-fm-diskguard, 2026-12-13) pauses every MEGAHIT run below 10 GB free
ROOT_MIN_GB=${ROOT_MIN_GB:-10}; ROOT_WAIT_H=${ROOT_WAIT_H:-48}; ENOSPC_TRIES=${ENOSPC_TRIES:-3}
export WAIT_H=${WAIT_H:-48}
stamp() { TZ=America/Chicago date '+%Y-%m-%d %H:%M:%S %Z'; }
free_gb() { df --output=avail -BG "$1" | tail -1 | tr -dc 0-9; }
say() { echo "[$(stamp)] $*" | tee -a "$OUTD/lane.status"; }
wait_root() {   # 0 once the run dirs' disk has ROOT_MIN_GB free; 1 after ROOT_WAIT_H hours of waiting
  local t0 f said=""
  t0=$(date +%s)
  while f=$(free_gb "$PKG/runs"); f=${f:-0}; [ "$f" -lt "$ROOT_MIN_GB" ]; do   # df failing counts as full
    [ $(( $(date +%s) - t0 )) -ge $(( ROOT_WAIT_H * 3600 )) ] && return 1
    [ -n "$said" ] || { say "lane: waiting for the run dirs' disk to have ${ROOT_MIN_GB} GB free (${f} GB now)"; said=1; }
    sleep 600
  done
  [ -z "$said" ] || say "lane: the run dirs' disk has ${f} GB free; going on"
  return 0
}
enospc() {      # 0 when this attempt hit "No space left on device": its .err, or bytes it added to logs/*.log ($1: sizes before)
  local f off n
  n=$(grep -c "No space left on device" "$OUTD/$S.err" 2>/dev/null); [ "${n:-0}" -gt 0 ] && return 0
  for f in "$R"/logs/*.log; do
    [ -f "$f" ] || continue
    off=$(awk -v p="$f" '$2 == p {print $1}' "$1"); off=${off:-0}
    n=$(tail -c +$((off + 1)) "$f" | grep -c "No space left on device"); [ "${n:-0}" -gt 0 ] && return 0
  done
  return 1
}
mkdir -p "$OUTD" "$HOT"
for v in MIN_HOT_GB ROOT_MIN_GB ROOT_WAIT_H ENOSPC_TRIES; do
  [[ ${!v} =~ ^[0-9]+$ ]] || { say "STOP: $v=${!v} is not a whole number"; exit 2; }
done
for S in $(grep -v '^\s*$' "$LIST"); do
  R=$PKG/runs/salterns_all/$S.combined_031
  [ -d "$R/recruit" ] || { say "$S: no run dir; skipped"; continue; }
  if [ -f "$R/clusters/work/tophits.npz" ]; then
    say "lane: skipped $S (top hits exist)"; continue
  fi
  tries=0
  while :; do
    wait_root || { say "STOP: the run dirs' disk had < ${ROOT_MIN_GB} GB free for ${ROOT_WAIT_H} h"; exit 7; }
    free_hot=$(free_gb "$HOT")
    if [ "$free_hot" -lt "$MIN_HOT_GB" ]; then
      say "STOP: /mnt/hot has ${free_hot} GB free (< ${MIN_HOT_GB})"; exit 5
    fi
    # the run directory's own bytes on the root disk before the run (verify_run.py: placement); kept from a first attempt
    [ -f "$OUTD/$S.root_bytes_before" ] || du -s -B1 -P "$R" | cut -f1 > "$OUTD/$S.root_bytes_before"
    for d in fragments clusters; do
      if [ ! -e "$R/$d" ] && [ ! -L "$R/$d" ]; then
        mkdir -p "$HOT/$S/$d" && ln -s "$HOT/$S/$d" "$R/$d"
      fi
    done
    sizes=$(mktemp "$OUTD/.lane_logsizes.XXXXXX")
    for f in "$R"/logs/*.log; do [ -f "$f" ] && echo "$(stat -c %s "$f") $f"; done > "$sizes"
    say "$S: start (fragments -> $(readlink -f "$R/fragments"), clusters -> $(readlink -f "$R/clusters"))"
    bash "$PKG/analysis/step78_launch/s78_one.sh" "$S" "$TAG" "$T8" > "$OUTD/$S.out" 2> "$OUTD/$S.err"
    rc=$?
    if [ $rc -eq 0 ] && enospc "$sizes"; then
      say "$S: rc=held (exit 0, but 'No space left on device' during the run: step 7 may have built genomes without references it could not cache; check by hand before the greedy chain) $(tail -1 "$OUTD/$S.out")"
      rm -f "$sizes"; break
    fi
    say "$S: rc=$rc $( [ $rc -eq 0 ] && tail -1 "$OUTD/$S.out")"
    if [ $rc -ne 0 ] && [ $tries -lt "$ENOSPC_TRIES" ] && enospc "$sizes"; then
      tries=$((tries + 1)); rm -f "$sizes"
      cp -p "$OUTD/$S.out" "$OUTD/$S.enospc$tries.out"; cp -p "$OUTD/$S.err" "$OUTD/$S.enospc$tries.err"
      say "lane: $S hit a full disk (No space left on device); run again ($tries of $ENOSPC_TRIES) once the disks have room"
      continue
    fi
    rm -f "$sizes"
    break
  done
done
say "lane done"
