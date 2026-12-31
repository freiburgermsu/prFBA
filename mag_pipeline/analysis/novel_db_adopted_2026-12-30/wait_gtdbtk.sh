#!/bin/bash
# Q1 rebuild: GTDB-Tk r232 (tools/novel_db_gtdbtk.sh, the 12-08 settings) on the 128 new queries, started only
# after the FMX CheckM2 unit has ended and FM's 1-min load is under 48 at two checks 5 min apart. Gives up after
# 8 h. Touch WAIT_STOP beside this file to end the wait.
H=$(dirname "$(readlink -f "$0")"); R=$(dirname "$H"); LOG=$H/wait.log
ts() { date '+%F %T %Z'; }
deadline=$(( $(date +%s) + 8*3600 )); ok=0
echo "[$(ts)] wait start" >> "$LOG"
while :; do
  [ -e "$H/WAIT_STOP" ] && { echo "[$(ts)] WAIT_STOP" >> "$LOG"; exit 0; }
  [ "$(date +%s)" -gt "$deadline" ] && { echo "[$(ts)] gave up after 8 h" >> "$LOG"; exit 1; }
  fmx=$(systemctl --user is-active magp-c2rescore-fmx); load=$(cut -d' ' -f1 /proc/loadavg)
  avail=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
  if [ "$fmx" != active ] && awk -v l="$load" 'BEGIN{exit !(l<48)}' && [ "$avail" -ge 60 ]; then ok=$((ok+1)); else ok=0; fi
  echo "[$(ts)] fmx=$fmx load=$load avail=${avail}G ok=$ok" >> "$LOG"
  if [ $ok -ge 2 ]; then
    echo "[$(ts)] START GTDB-Tk" >> "$LOG"
    exec env CPUS=16 PPLACER_CPUS=4 bash /home/freiburger/Documents/prFBA/mag_pipeline/tools/novel_db_gtdbtk.sh \
      "$H/batchfile_new.tsv" "$R/gtdbtk_new" /mnt/hot/novel_db_adopted_gtdbtk_scratch >> "$H/gtdbtk.log" 2>&1
  fi
  sleep 300
done
