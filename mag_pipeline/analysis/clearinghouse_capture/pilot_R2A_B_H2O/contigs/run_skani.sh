#!/bin/bash
# Clearinghouse capture pilot, contigs: the pilot's step-7 E2 query contigs (>= 2 kb, 15,811) searched
# exactly as step 7 searched GTDB r226 (skani 0.3.2 search --qi --short-header -t 8 --min-af 0), against
# the clearinghouse's two representative skani DBs. Read-only on the DBs.
set -u
W=/scratch1/afreiburger/clearinghouse_capture
D=$W/R2A_B_H2O/contigs
SK=$W/bin/skani
declare -A DB=( [gtdb_r232]=/scratch1/afreiburger/kbdl_refs/gtdb_r232_skani [novel_reps]=/scratch1/chenry/kbdl/skani_dbs/ad1c32979e1b4cc897c5f32631e2cc9e )
for k in gtdb_r232 novel_reps; do
  echo "[$(date '+%F %T %Z')] start $k" >> $D/run.log
  /usr/bin/time -v nice -n 10 $SK search -d ${DB[$k]} --qi --short-header -q $D/queries_e2.fa -o $D/hits_$k.tsv.part -t 8 --min-af 0 > $D/skani_$k.log 2>&1
  rc=$?
  [ $rc -eq 0 ] && mv $D/hits_$k.tsv.part $D/hits_$k.tsv
  echo "[$(date '+%F %T %Z')] done $k rc=$rc" >> $D/run.log
done
echo "[$(date '+%F %T %Z')] all done" >> $D/run.log
