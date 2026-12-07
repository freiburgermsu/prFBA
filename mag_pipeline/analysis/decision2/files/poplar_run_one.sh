#!/bin/bash
# Step-6 read sub-step for one salterns R1/SF2 sample on a poplar H100 (decision 2 route, prFBA mag_pipeline).
# run_one.sh <sample> <gpu index>. One sample per GPU; nice 10; 2 classify threads.
set -u
S=$1; G=$2
P=/scratch1/afreiburger/magp_reads_gpu
cd $P/$S || exit 1
echo "[$(date '+%F %T %Z')] $S start on GPU $G" >> $P/run.log
CUDA_VISIBLE_DEVICES=$G OMP_NUM_THREADS=2 /usr/bin/time -v nice -n 10 /scratch1/afreiburger/venvs/gpusw/bin/python $P/reads_job_remote.py \
  --job $P/$S/job --db $P/$S/db --out $P/$S/out --code /scratch1/afreiburger/unasm_wetland/code/prFBA \
  --minimap2 /scratch1/afreiburger/wetland_reasm1k/minimap2 --backend gpu --threads 2 > $P/$S/remote.log 2>&1
RC=$?
echo "[$(date '+%F %T %Z')] $S done rc=$RC" >> $P/run.log
exit $RC
