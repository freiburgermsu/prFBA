#!/usr/bin/env bash
# One binning lane: takes the next unclaimed line of JOBFILE ("S KIND ARM MINLEN THREADS SEED", run_binner_fresh.sh
# arguments; claim = mkdir) until none is left, then exits. A job starts only with 1-min load <= 70, >= 45 GB
# MemAvailable and the sample prepared (prep_info.json, gate 1 identical). Per job: logs/<KIND>_<ARM>.time.
# STOP file: multi/STOP_BIN ends the lane before its next claim. usage: bin_lane_fresh.sh LANE JOBFILE
set -uo pipefail
LANE=$1; JOBS=$2
C=$(dirname "$(readlink -f "$0")"); M=$HOME/magp_refine_first/multi; K=$M/claims; mkdir -p $K
say(){ echo "$(date '+%F %T %Z') $LANE $*"; }
mapfile -t LINES < "$JOBS"
for line in "${LINES[@]}"; do
  [ -z "$line" ] && continue
  [ -e $M/STOP_BIN ] && { say "stop file"; break; }
  read -r S KIND ARM ML TH SEED <<< "$line"
  mkdir "$K/bin_${S}_${KIND}_${ARM}_s$SEED" 2>/dev/null || continue
  until [ -s $M/$S/prep_info.json ] && grep -qs '"identical": true' $M/$S/eval/das_validation.json; do sleep 20; done
  until awk "{exit !(\$1<=70)}" /proc/loadavg && [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -ge 45 ]; do sleep 30; done
  say "start $line (load $(cut -d' ' -f1 /proc/loadavg))"
  /usr/bin/time -o $M/$S/logs/${KIND}_$ARM.time -f "maxrss_kb=%M wall_s=%e user_s=%U sys_s=%S" bash $C/run_binner_fresh.sh $line; rc=$?
  say "end rc=$rc $line $(tail -1 $M/$S/logs/${KIND}_$ARM.time)"
  [ $rc -eq 0 ] || touch $M/$S/logs/FAILED_${KIND}_$ARM
done
say "lane done"
