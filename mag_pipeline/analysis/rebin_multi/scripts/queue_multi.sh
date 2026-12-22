#!/usr/bin/env bash
# Run job lines one after another, each as its own systemd user unit (nice 10, MemoryMax 24G), for the five-sample
# re-binning test. Lines: "S KIND POOL MINLEN THREADS [SEED]" (run_binner.sh) or "CMD <command...>".
# Waits for the sample's prep_info.json before a binner line; no job starts below 30 GB MemAvailable.
# STOP file: W/STOP_<LANE> finishes the running job and skips the rest. usage: queue_multi.sh LANE JOBFILE
set -uo pipefail
LANE=$1; JOBS=$2
C=$(dirname "$(readlink -f "$0")")
W=/mnt/hot/prfba_taxfold_runs/explore_ab/multi
LOG=$W/logs_$LANE.txt
n=0
while IFS= read -r line; do
  [ -z "$line" ] && continue; [[ "$line" == \#* ]] && continue
  n=$((n+1))
  [ -e $W/STOP_$LANE ] && { echo "$(date '+%F %T') stop file, skipping: $line" >> $LOG; continue; }
  if [[ "$line" != CMD* ]]; then S=${line%% *}; while [ ! -s $W/$S/prep_info.json ]; do sleep 60; done; fi
  while [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -lt 30 ]; do sleep 60; done
  unit=explab2-${LANE}-$(date +%H%M%S)-$n
  echo "$(date '+%F %T') start $unit: $line" >> $LOG
  if [[ "$line" == CMD* ]]; then
    systemd-run --user --wait --collect --pipe --quiet --unit=$unit -p MemoryMax=24G nice -n 10 /usr/bin/time -f "TIME maxrss_kb=%M wall_s=%e user_s=%U sys_s=%S" bash -c "${line#CMD }" >> $LOG 2>&1
  else
    systemd-run --user --wait --collect --pipe --quiet --unit=$unit -p MemoryMax=24G nice -n 10 /usr/bin/time -f "TIME maxrss_kb=%M wall_s=%e user_s=%U sys_s=%S" bash $C/run_binner.sh $line >> $LOG 2>&1
  fi
  echo "$(date '+%F %T') end $unit rc=$? | $(journalctl --user -u $unit --no-pager -o cat 2>/dev/null | grep -o 'Consumed.*' | tail -1)" >> $LOG
done < $JOBS
echo "$(date '+%F %T') lane $LANE done" >> $LOG
