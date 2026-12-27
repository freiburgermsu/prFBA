#!/bin/bash
# guard.sh <threads>: exit 0 only if our running threads + <threads> stay at or under 160 and memory and disks have room.
N=$1; [[ $N =~ ^[0-9]+$ ]] || { echo "usage: guard.sh THREADS"; exit 2; }; R=$(ps -u "$(id -u)" -L -o stat= | grep -c '^R'); M=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo); S=$(df --output=avail -BG ${RASTTK_SCRATCH:?} | tail -1 | tr -dc 0-9); S1=$(df --output=avail -BG ${RASTTK_ROOT:?} | tail -1 | tr -dc 0-9)
echo "guard $(date '+%F %I:%M:%S %p %Z'): our running threads $R + $N (limit ${LIMIT:-160}), MemAvailable $M GB, free /scratch $S GB, /scratch1 $S1 GB, load $(cut -d' ' -f1 /proc/loadavg)"
[ "${R:-0}" -ge 1 ] && [ $((R+N)) -le ${LIMIT:-160} ] && [ $M -ge 300 ] && [ $S -ge 50 ] && [ $S1 -ge 500 ] || { echo "guard: no room, not starting"; exit 5; }
