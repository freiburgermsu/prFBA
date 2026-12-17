#!/bin/bash
# logs FM MemAvailable and the gate units' memory; stops the donor unit (ours, restartable)
# if MemAvailable falls under 20 GiB while it runs.
LOG=/mnt/hot/prfba_taxfold_runs/vote_gates/genecap/memwatch.log
while systemctl --user is-active -q vote-genecap-passA || systemctl --user is-active -q vote-genecap-donors || systemctl --user is-active -q vote-genecap-passB; do
  av=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
  a=$(systemctl --user show vote-genecap-passA -p MemoryCurrent --value 2>/dev/null)
  b=$(systemctl --user show vote-genecap-passB -p MemoryCurrent --value 2>/dev/null)
  d=$(systemctl --user show vote-genecap-donors -p MemoryCurrent --value 2>/dev/null)
  echo "$(date '+%H:%M:%S') avail_GiB=$av passA=$a passB=$b donors=$d" >> $LOG
  if [ "$av" -lt 20 ] && systemctl --user is-active -q vote-genecap-donors; then
    echo "$(date '+%H:%M:%S') MemAvailable $av GiB < 20: stopping vote-genecap-donors" >> $LOG
    systemctl --user stop vote-genecap-donors
  fi
  sleep 30
done
echo "$(date '+%H:%M:%S') watcher exit" >> $LOG
