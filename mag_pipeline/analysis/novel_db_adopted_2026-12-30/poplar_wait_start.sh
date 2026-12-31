#!/bin/bash
# Q1 rebuild (PLAN.md, Search, item 3): start the full clearinghouse search of the 99 residual queries on
# poplar only when our busy threads + 32 stay within the 160-thread cap and at least 400 GB are available,
# at two checks 10 minutes apart. Busy threads = the summed %CPU of our processes / 100 (top's second
# sample, 5 s). Gives up after 24 h. Touch $D/WAIT_STOP to end the wait; once started, the tool's own
# PAUSE / STOP files apply ($D/out/PAUSE, $D/out/STOP). Same tool, archive set and settings as 12-06
# (RESULT.md: nice 19, 16 workers x 2 threads); a new RAM directory.
D=/scratch1/afreiburger/clearinghouse_full_2026-12-30_adopted
PY=/scratch/afreiburger/venvs/biot/bin/python
LOG=$D/wait.log
CAP=160
NEED=32
MEM_MIN_GB=400
ts() { date '+%Y-%m-%d %H:%M:%S %Z'; }
deadline=$(( $(date +%s) + 86400 ))
ok=0
echo "[$(ts)] wait start: cap $CAP, need $NEED, mem >= ${MEM_MIN_GB} GB" >> "$LOG"
while :; do
  if [ -e "$D/WAIT_STOP" ]; then echo "[$(ts)] WAIT_STOP: exit without starting" >> "$LOG"; exit 0; fi
  if [ "$(date +%s)" -gt "$deadline" ]; then echo "[$(ts)] gave up after 24 h" >> "$LOG"; exit 1; fi
  busy=$(top -b -n 2 -d 5 -u afreiburger | awk '/^top -/{n++} n==2 && $1 ~ /^[0-9]+$/ {s+=$9} END{printf "%d", s/100+0.5}')
  avail=$(free -g | awk '/^Mem:/{print $7}')
  if [ -n "$busy" ] && [ -n "$avail" ] && [ $((busy + NEED)) -le $CAP ] && [ "$avail" -ge $MEM_MIN_GB ]; then
    ok=$((ok + 1))
  else
    ok=0
  fi
  echo "[$(ts)] busy=$busy avail=${avail}G ok=$ok" >> "$LOG"
  if [ $ok -ge 2 ]; then
    echo "[$(ts)] START the full search" >> "$LOG"
    exec nice -n 19 "$PY" "$D/clearinghouse_full_remote.py" --archives "$D/archives.atb_last.tsv" \
      --mag-db "$D/magdb_residual" --out "$D/out" --workers 16 --threads 2 \
      --shm-root /dev/shm/afreiburger_chfull_q1 >> "$D/run.log" 2>&1
  fi
  sleep 600
done
