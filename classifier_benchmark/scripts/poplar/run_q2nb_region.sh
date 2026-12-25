#!/bin/bash
# Region-trained q2 NB port on poplar (GPU only): include mode as soon as the region feature matrices are
# here (inputs/region_hash/DONE), then the masked modes once the overnight chain has delivered
# inputs/excl_<panel>.npz for all three panels.   run_q2nb_region.sh [GPU] [MEM_LIMIT_GIB]
cd /scratch1/afreiburger/clfbench
G=${1:-1}; LIM=${2:-16}
until [ -e inputs/region_hash/DONE ]; do sleep 60; done
scripts/poplar/run_gpu.sh q2nb_region "$G" include "$LIM"
until [ -s inputs/excl_original.npz ] && [ -s inputs/excl_kmeans.npz ] && [ -s inputs/excl_random.npz ]; do sleep 120; done
sleep 120
scripts/poplar/run_gpu.sh q2nb_region "$G" exclude_0.987,exclude_0.995 "$LIM"
echo "[$(date '+%F %T %Z')] ALLDONE"
