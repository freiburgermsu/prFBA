#!/bin/bash
W=${RASTTK_ROOT:?}; cd /tmp; s=$(date +%s)
for m in proteins contigs; do for k in 0 1 2 3; do
  G=$(awk -v k=$k 'NR%4==k' $W/cfg/ids.txt | tr '\n' ' '); [ $m = proteins ] || continue; $W/bin/run_local.sh $m $G > $W/logs/p40_$m.$k.log 2>&1 & done; wait; echo "$m done $(( $(date +%s)-s )) s"
  [ $m = proteins ] && for k in 0 1 2 3; do G=$(awk -v k=$k 'NR%4==k' $W/cfg/ids.txt | tr '\n' ' '); $W/bin/run_local.sh contigs $G > $W/logs/p40_contigs.$k.log 2>&1 & done; wait; [ $m = proteins ] && echo "contigs done $(( $(date +%s)-s )) s"
done; echo DONE
