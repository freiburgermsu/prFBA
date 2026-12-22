#!/usr/bin/env bash
# Run job lines (args of run_binner.sh, or "CMD <command...>") one after another, each as its own systemd user unit
# (nice 10, MemoryMax 24G) so journalctl keeps its memory peak and CPU time. usage: queue.sh LANE JOBFILE
set -uo pipefail
LANE=$1; JOBS=$2
SP=/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/pilot
LOG=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/logs_$LANE.txt
n=0
while IFS= read -r line; do
  [ -z "$line" ] && continue; [[ "$line" == \#* ]] && continue
  n=$((n+1))
  # stop file: finish the running job, start no new one
  [ -e /mnt/hot/prfba_taxfold_runs/explore_ab/pilot/STOP_$LANE ] && { echo "$(date '+%F %T') stop file, skipping: $line" >> $LOG; continue; }
  while [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -lt 30 ]; do sleep 60; done
  unit=explab-${LANE}-$(date +%H%M%S)-$n
  echo "$(date '+%F %T') start $unit: $line" >> $LOG
  if [[ "$line" == CMD* ]]; then
    systemd-run --user --wait --collect --pipe --quiet --unit=$unit -p MemoryMax=24G nice -n 10 /usr/bin/time -f "TIME maxrss_kb=%M wall_s=%e user_s=%U sys_s=%S" bash -c "${line#CMD }" >> $LOG 2>&1
  else
    systemd-run --user --wait --collect --pipe --quiet --unit=$unit -p MemoryMax=24G nice -n 10 /usr/bin/time -f "TIME maxrss_kb=%M wall_s=%e user_s=%U sys_s=%S" bash $SP/run_binner.sh $line >> $LOG 2>&1
  fi
  echo "$(date '+%F %T') end $unit rc=$? | $(journalctl --user -u $unit --no-pager -o cat 2>/dev/null | grep -o 'Consumed.*' | tail -1)" >> $LOG
done < $JOBS
echo "$(date '+%F %T') lane $LANE done" >> $LOG
