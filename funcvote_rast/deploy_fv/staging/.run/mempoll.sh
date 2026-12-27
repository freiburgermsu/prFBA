#!/usr/bin/env bash
# poll a user unit's cgroup memory.peak until the unit ends; last value in $2
u=$1; out=$2; cg=/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/app.slice/$u.service
while systemctl --user is-active -q $u; do
  [ -r $cg/memory.peak ] && echo "$(date +%T) peak=$(( $(cat $cg/memory.peak) / 1048576 )) MiB current=$(( $(cat $cg/memory.current) / 1048576 )) MiB" > $out
  sleep 20
done
