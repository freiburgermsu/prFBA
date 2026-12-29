#!/usr/bin/env bash
# Run this machine's arms one at a time, each only while MemAvailable >= MINGB (waits otherwise).
# run_machine.sh MINGB INPUT "ARM MODE ROOT [VAR=value ...]" ...
set -uo pipefail
MIN=$1 IN=$2; shift 2
HERE=$(cd "$(dirname "$0")" && pwd)
for spec in "$@"; do
  set -- $spec
  until [ $(( $(awk '/MemAvailable/{print $2}' /proc/meminfo) / 1048576 )) -ge "$MIN" ]; do sleep 60; done
  echo "$(date '+%F %T %Z') start $spec"
  arm=$1 mode=$2 root=$3; shift 3
  "$HERE/run_arm.sh" "$arm" "$mode" "$IN" "$root" "$@" && echo "$(date '+%F %T %Z') done $arm" || echo "$(date '+%F %T %Z') FAILED $arm rc=$?"
done
