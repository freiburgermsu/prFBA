#!/bin/bash
# build_novel_sylph.sh: extract the 78,132 novel_all_representatives from their 1,480 KBDL archives, verify the
# names against the skani DB's 78,132, then sketch one sylph database (c=200, as gtdb-r232-c200). Run in tmux on poplar.
# novel_reps_names.txt (78,132 names, checked to reproduce byte for byte on 2026-12-16) was made on FM from the skani DB:
#   strings -n 6 /mnt/warm/clearinghouse_db/novel_reps_skani/index.db | grep -o 'inputs/[^/]*\.fasta' \
#     | sed -E 's#inputs/##; s#\.fasta$##' | sort -u > novel_reps_names.txt
set -u
R=/scratch/afreiburger/novel_reps_sylph; PY=/scratch/afreiburger/venvs/biot/bin/python
log() { echo "[$(date '+%F %T %Z')] $*" | tee -a $R/build.log; }
cd $R
log "extract start (16 workers)"
/usr/bin/time -v -o $R/time_extract.txt nice -n 10 $PY extract_novel_reps.py --archives /scratch1/afreiburger/clearinghouse_full_2026-12-06/archives.tsv --out $R/run --workers 16 >> $R/extract.log 2>&1
log "extract rc=$? ($(ls $R/run/done | wc -l) of 1480 archives done)"
$PY extract_novel_reps.py --verify --names $R/novel_reps_names.txt --out $R/run > $R/verify.out 2>&1
log "verify: $(tr -d '\n ' < $R/run/verify.json | cut -c1-200)"
n=$(wc -l < $R/run/genomes.list)
[ "$n" -eq 78132 ] || { log "STOP: genomes.list has $n, not 78132"; exit 2; }
log "sketch start: $n genomes, -c 200, 32 threads"
/usr/bin/time -v -o $R/time_sketch.txt nice -n 10 $R/bin/sylph sketch --gl $R/run/genomes.list -c 200 -t 32 -o $R/novel_reps_c200 > $R/sketch.log 2>&1
rc=$?
log "sketch rc=$rc; $(ls -la $R/novel_reps_c200.syldb 2>&1)"
[ $rc -eq 0 ] && sha256sum $R/novel_reps_c200.syldb > $R/novel_reps_c200.syldb.sha256 && log "all done"
