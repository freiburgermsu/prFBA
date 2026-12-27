#!/bin/bash
# annotate.sh RUN CONTAINERS: names every pack of RUN/packs.tsv. Results: RUN/ann/<pack>.tsv.gz (sha256, function, stage, hits).
# A pack that fails or loses its container is tried once more in a second round; what is still missing is listed in RUN/ann/failed.txt (reason in RUN/ann/fail/<pack>).
# Stop: touch RUN/ann/STOP (containers end after their current pack). Resume, also after a crash: rm -f RUN/ann/STOP and run the same command again.
# Exit codes: 0 all packs done, 1 packs missing, 2 wrong call, 4 stopped, 5 no room (guard.sh), 6 already running, 7 a k-mer table is damaged.
H=$(dirname $(readlink -f $0)); RUN=$(readlink -f $1); N=$2; A=$RUN/ann; NAME=rasttk_packs.$(echo $A | md5sum | cut -c1-8); [[ $NAME =~ ^rasttk_packs\.[0-9a-f]{8}$ ]] || { echo "md5sum or cut gave nothing: not starting"; exit 2; }; [ -s $RUN/packs.tsv ] && [ "$N" -ge 1 ] || { echo "usage: annotate.sh RUN CONTAINERS (after pack.py)"; exit 2; }
mkdir -p $A; exec 9>$A/pool.lock; flock -w 20 9 || { echo "annotate.sh already runs on $RUN (if it was killed: touch $A/STOP, wait about a minute, rm $A/STOP and start again)"; exit 6; }
pod() { ${RASTTK_ROOT:?}/bin/pod --cgroup-manager=cgroupfs "$@" 2>/dev/null 9>&-; }
# Containers that outlived a killed annotate.sh: podman may call them 'Up' although their processes are gone. Those are removed; living ones must end first.
ids=$(pod ps -aq --filter label=rasttk_packs=$A) || { echo "podman does not answer: not starting"; exit 8; }
live=$(ps -u "$(id -u)" -o args= | grep -cE -- "[-]-label rasttk_packs=$A |[c]onmon .* -n $NAME\.")   # podman clients and helpers, also when podman has lost its records
for c in $ids; do p=$(pod inspect -f '{{.State.Pid}}' $c) && [ -n "$p" ] || { echo "podman does not answer for container $c: start again"; exit 8; }; if grep -q in_worker.sh /proc/$p/cmdline 2>/dev/null; then live=$((live+1)); else pod rm -f $c > /dev/null; fi; done
[ "$live" = 0 ] || { echo "$live containers of an earlier start still work on $A: touch $A/STOP, wait about a minute, rm $A/STOP and start again"; exit 6; }
[ -e $A/STOP ] && { echo "STOP file present: rm $A/STOP and run again to resume"; exit 4; }
echo "checking the k-mer tables, 64 GB $(date '+%I:%M:%S %p %Z')"; sed "s#@RASTTK_ROOT@#${RASTTK_ROOT:?}#; s#@RASTTK_SCRATCH@#${RASTTK_SCRATCH:?}#" $H/tables.sha256 | nice -n 19 sha256sum -c --quiet - || { echo "a k-mer table or settings file is missing, damaged or changed: not starting"; exit 7; }
tail -n +2 $RUN/packs.tsv | cut -f1 | sort > $A/all.txt; T=$(wc -l < $A/all.txt)
left() { find $A -maxdepth 1 -name '*.tsv.gz' -size +0 -printf '%f\n' | sed 's/\.tsv\.gz$//' | sort | comm -23 $A/all.txt - > $1; wc -l < $1; }
for round in 1 2; do
  L=$(left $A/todo.txt); [ $L = 0 ] || [ -e $A/STOP ] && break
  C=$(( N<L ? N : L )); $H/guard.sh $C || exit 5
  echo "round $round: $L of $T packs to do, $C containers, $(date '+%I:%M:%S %p %Z')"; $H/pool.sh $A/todo.txt $C $RUN/packs $A $NAME || exit $?
done
L=$(left $A/failed.txt); [ -e $A/STOP ] && [ $L -gt 0 ] && { rm $A/failed.txt; echo "stopped: $((T-L)) of $T packs done. rm $A/STOP and run again to resume"; exit 4; }
echo "DONE $((T-L)) of $T packs, $L without a result $(date '+%I:%M:%S %p %Z')"; for p in $(head -20 $A/failed.txt); do echo "MISSING $p $(grep -m1 -iE 'error|implausible|cannot|rc=[1-8]' <(tail -n +2 $A/fail/$p 2>/dev/null; head -1 $A/fail/$p 2>/dev/null) | cut -c1-200 | grep . || echo 'never finished: its container or all containers ended, see ann/log')"; done
[ $L -le 20 ] || echo "and $((L-20)) more in $A/failed.txt"; [ $L = 0 ]
