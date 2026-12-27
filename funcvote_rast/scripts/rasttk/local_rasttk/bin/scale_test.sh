#!/bin/bash
# Throughput and memory of the pool at 8, 16 and 32 containers (contigs) and 32 (proteins); 40 pilot genomes, repeated under new ids.
W=${RASTTK_ROOT:?}; K=${RASTTK_SCRATCH:?}/rasttk_kmer; S=$W/scale; mkdir -p $S/in; cd $S
[ -s $W/logs/copy_tables.log ] && grep -q "sha256 equal" $W/logs/copy_tables.log || { echo "table copy not verified"; exit 1; }
for g in $(cat $W/cfg/ids.txt); do for r in 1 2 3 4 5 6 7 8; do for m in contigs proteins; do [ -e in/${g}_r$r.$m.gto.json ] || cp $W/in/$g.$m.gto.json in/${g}_r$r.$m.gto.json; done; done; done
ids() { [ $1 = 0 ] && { head -3 $W/cfg/ids.txt | sed "s/$/_r1/"; return; }; for r in $(seq $1); do for g in $(cat $W/cfg/ids.txt); do echo ${g}_r$r; done; done; }
drop() { for f in $K/V2Data/kmer.table.mem_map $K/Release70/Merged/8/table.binary; do dd if=$f iflag=nocache count=0 status=none; done; }
sample() { # every 10 s: time, load, our R threads, MemAvailable, sum of PSS and private memory of our container processes
  while [ -e $S/run_$1/.on ]; do
    R=$(ps -u "$(id -u)" -L -o stat= | grep -c '^R'); A=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
    P=$(for p in $(pgrep -u "$(id -u)" -f 'starman|rast_|kmer|kb_runtime|/kb/' ); do cat /proc/$p/smaps_rollup 2>/dev/null; done | awk '/^Pss:/{p+=$2} /^Private_(Clean|Dirty):/{v+=$2} /^Rss:/{r+=$2} END{printf "%d %d %d", r/1048576, p/1048576, v/1048576}')
    echo "$(date +%s) $(cut -d' ' -f1 /proc/loadavg) $R $A $P"; sleep 10
  done > $S/run_$1/usage.txt; }
go() { # tag mode containers repeats
  local d=$S/run_$1; rm -rf $d; mkdir -p $d; ids $4 > $d/ids.txt; touch $d/.on; sample $1 & 
  echo "== $1 $(date '+%H:%M:%S') load $(cut -d' ' -f1-3 /proc/loadavg)"; local t=$(date +%s)
  $W/bin/pool.sh $2 $d/ids.txt $3 $S/in $d/out; local e=$(date +%s); rm $d/.on; wait
  echo "$1 wall=$((e-t))s genomes=$(ls $d/out/*.gto.json | wc -l)/$(wc -l < $d/ids.txt) ready=$(grep -h 'ready after' $d/out/log/*.log | sed 's/.*after //' | sort -n | tail -1)"
}
echo "START $(date)"; drop
go cold1 proteins 1 0
go c8 contigs 8 1
go c16 contigs 16 2
go c32 contigs 32 4
go p32 proteins 32 8
echo "ALLDONE $(date)"
