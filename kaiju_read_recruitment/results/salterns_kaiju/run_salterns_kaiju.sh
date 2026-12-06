#!/bin/bash
# Kaiju (greedy, defaults: -e 3 -s 65 -m 11 -E 0.01 seg) against UniRef90 2026_03 (object ref:47bbda83..., built
# 2026-12-03) on ALL reads of the 39 salterns samples (map_1/map_2.fq.gz, the reads the GPU campaign uses).
# Asked by Andrew 2026-12-04; launched by the prFBA Kaiju session. 16 threads (poplar 160-thread cap), nice 10.
# kaiju-multi in batches of 4 samples (one index load per batch, ~1.5 min); a sample is done when <s>.kaiju.out.gz and
# <s>.done exist, so a restart skips it. Status: status.log. Stop between batches: touch STOP.
set -u
T=/scratch1/afreiburger/salterns_kaiju_uniref90
K=/scratch1/afreiburger/tools/kaiju_build/kaiju-1.10.4/bin
F=/scratch1/afreiburger/kbdl_readsurvey/store_uniref90/protein_survey_dbs/acceptance-build-uniref90_2026_03/kaiju.fmi
N=/scratch1/afreiburger/kbdl_readsurvey/work_uniref90_build/taxonomy/nodes.dmp
RD=/scratch1/afreiburger/salterns_2026/rollout/reads
THREADS=${THREADS:-16}
say() { echo "$(date "+%F %T %Z") $*" >> $T/status.log; }
mkdir -p $T/out $T/logs
todo=(); for d in $RD/*/; do s=$(basename $d); [ -e $T/out/$s.done ] || todo+=($s); done
say "start: ${#todo[@]} samples to do, $THREADS threads"
for ((i=0; i<${#todo[@]}; i+=4)); do
  [ -e $T/STOP ] && { say "STOP file seen; exiting"; exit 0; }
  b=("${todo[@]:i:4}"); i1=""; i2=""; o=""
  for s in "${b[@]}"; do i1+="$RD/$s/map_1.fq.gz,"; i2+="$RD/$s/map_2.fq.gz,"; o+="$T/out/$s.kaiju.out,"; done
  say "batch ${b[*]}"
  nice -n 10 /usr/bin/time -v $K/kaiju-multi -z $THREADS -t $N -f $F -i ${i1%,} -j ${i2%,} -o ${o%,} > $T/logs/batch_$i.log 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then say "batch ${b[*]} FAILED rc=$rc (log logs/batch_$i.log)"; exit $rc; fi
  for s in "${b[@]}"; do
    n=$(wc -l < $T/out/$s.kaiju.out); c=$(grep -c "^C" $T/out/$s.kaiju.out)
    nice -n 10 gzip -f $T/out/$s.kaiju.out && echo "$n $c" > $T/out/$s.done && say "$s done: $n pairs, $c classified"
  done
done
say "ALL_DONE"
