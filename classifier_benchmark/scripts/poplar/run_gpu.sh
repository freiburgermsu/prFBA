#!/bin/bash
# GPU ports on poplar: run_gpu.sh METHOD GPU MODES [MEM_LIMIT_GIB]
#   METHOD rdp | q2nb | sintax | q2nb_region (needs inputs/region_hash/ref_hash7_<region>.npz)
#   loops over the three panels; a mode whose output exists is skipped (gpu_classify.py)
#   exclude modes need inputs/excl_<panel>.npz
set -u
M=$1; G=$2; MODES=$3; LIM=${4:-24}   # GiB
cd /scratch1/afreiburger/clfbench
export CUDA_PATH=$PWD/envs/clf_gpu/targets/x86_64-linux CUDA_VISIBLE_DEVICES=$G
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUPY_GPU_MEMORY_LIMIT=$((LIM * 1073741824))
for P in original kmeans random; do
  EX=""; case $MODES in *exclude*) EX="--excl inputs/excl_$P.npz";; esac
  [ "$M" = q2nb_region ] && EX="$EX --region-dir inputs/region_hash"
  echo "[$(date '+%F %T %Z')] $M $P $MODES gpu=$G"
  nice -n 10 envs/clf_gpu/bin/python -u scripts/gpu_classify.py --method $M --panel $P --modes $MODES --inputs inputs --out out $EX
  rc=$?; echo "[$(date '+%F %T %Z')] $M $P rc=$rc"
done
