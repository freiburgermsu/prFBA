#!/usr/bin/env bash
# run_unit.sh <name> <GB> <lane> <cmd>: one limits-study step (at most 8 threads) as a user unit. Two lanes (a, b), one job at a time in each, so the study
# never runs more than 16 threads. A job starts once the 1-minute load is at most 70 and 40 GB + <GB>/2 are free.
# Lanes la and lb are for light steps (2 threads): they skip the load wait, not the memory wait. Logs: limits/logs/<name>.log
set -u; n=$1; g=$2; lane=$3; shift 3; ML=70; [[ $lane == l* ]] && ML=999; D=$(dirname "$(readlink -f "$0")"); L=~/magp_refine_first/limits/logs; mkdir -p $L; systemctl --user reset-failed explab2-rf-$n 2>/dev/null; rm -f $L/$n.log
systemd-run --user --unit=explab2-rf-$n -p Nice=10 -p MemoryMax=${g}G --working-directory=$D bash -c "exec 9> $L/lane_$lane.lock; flock 9; until [ \$(awk '{print int(\$1)}' /proc/loadavg) -le $ML ] && [ \$(awk '/MemAvailable/{print int(\$2/1048576)}' /proc/meminfo) -ge $((40+g/2)) ]; do sleep 5; done; echo \"start \$(date '+%T %Z')\"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; $* > $L/$n.log 2>&1; echo \"end rc=\$? \$(date '+%T %Z')\"" 2>&1 | tail -1
