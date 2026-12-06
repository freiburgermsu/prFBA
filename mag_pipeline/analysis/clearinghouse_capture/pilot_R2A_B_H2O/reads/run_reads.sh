#!/bin/bash
# Clearinghouse capture pilot, reads: sylph (1.0.0) profiles of the pilot's U pairs and of all its pairs against the
# prebuilt GTDB r232 c200 database (199,923 species representatives), -u (estimate unknown). 8 threads, nice 10.
set -u
W=/scratch1/afreiburger/clearinghouse_capture
D=$W/R2A_B_H2O/reads
SY=/scratch1/afreiburger/tools/sylph_env/bin/sylph
PY=/scratch1/afreiburger/venvs/gpusw/bin/python
R=/scratch1/afreiburger/salterns_2026/rollout/reads/R2A_B_H2O
DB=$W/db/gtdb-r232-c200-dbv2.syl2db
log() { echo "[$(date '+%F %T %Z')] $*" >> $D/run.log; }
log start
( nice -n 10 wget -q -c -O $DB.part http://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r232-c200-dbv2.syl2db && mv $DB.part $DB && log "db downloaded $(stat -c %s $DB) B" ) &
dl=$!
nice -n 10 $PY $D/extract_U.py $W/R2A_B_H2O/R2A_B_H2O.U.mask.npy $R/map_1.fq.gz $R/map_2.fq.gz $D/U_1.fq.gz $D/U_2.fq.gz 27080937 >> $D/run.log 2>&1 || { log "extract FAILED"; }
log "extract done"
/usr/bin/time -v nice -n 10 $SY sketch -1 $D/U_1.fq.gz -2 $D/U_2.fq.gz -d $D/sk_U -t 8 > $D/sketch_U.log 2>&1; log "sketch U rc=$?"
/usr/bin/time -v nice -n 10 $SY sketch -1 $R/map_1.fq.gz -2 $R/map_2.fq.gz -d $D/sk_all -t 8 > $D/sketch_all.log 2>&1; log "sketch all rc=$?"
wait $dl; log "download rc=$?"
[ -s $DB ] || { log "no db"; exit 1; }
for s in U all; do
  /usr/bin/time -v nice -n 10 $SY profile $DB $D/sk_$s/*.sylsp -u -t 8 > $D/profile_$s.tsv.part 2> $D/profile_$s.log && mv $D/profile_$s.tsv.part $D/profile_$s.tsv
  log "profile $s rc=$?"
done
log "all done"
