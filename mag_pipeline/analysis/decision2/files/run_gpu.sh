#!/bin/bash
# Decision 2 GPU-equivalence gate (prFBA mag_pipeline, 2026-12-05): classify the pilot R2A_B_H2O's step-6 unbinned
# pairs with mag_read_lca's GPU backend (gpusw.seedmap) against the pilot's own recruit DB (copied; *.mmi left out),
# with the CPU run's preset and knobs (sr, --cov-min 0.8 --min-block 50 --t-species 0.995).
#   run_gpu.sh smoke   first 200,000 pairs (smoke_{1,2}.fq.gz) -> smoke/reads_head200k.*
#   run_gpu.sh full    all 19,253,881 pairs (unbinned_all_{1,2}.fq.gz) -> gpu/reads_all.*
# Refuses unless mag_read_lca.py is byte-identical to the copy the FM CPU run used. One GPU (CUDA_VISIBLE_DEVICES),
# 2 CPU threads, nice 10.
set -u
MODE=${1:?smoke or full}
G=/scratch1/afreiburger/magp_gpu_gate/R2A_B_H2O
CODE=/scratch1/afreiburger/unasm_wetland/code/prFBA
PY=/scratch1/afreiburger/venvs/gpusw/bin/python
WANT=8b9149555fd9dc8078f498a90f9ed8382893badee005c383a26e2ca604972072
cd $G
log() { echo "[$(date '+%F %T %Z')] $*" >> run.log; }
HAVE=$(sha256sum $CODE/mag_read_lca.py | cut -d' ' -f1)
if [ "$HAVE" != "$WANT" ]; then log "REFUSED: mag_read_lca.py sha256 $HAVE != $WANT"; exit 2; fi
case $MODE in
  smoke) R1=$G/smoke_1.fq.gz; R2=$G/smoke_2.fq.gz; OUT=$G/smoke/reads_head200k ;;
  full)  R1=$G/unbinned_all_1.fq.gz; R2=$G/unbinned_all_2.fq.gz; OUT=$G/gpu/reads_all ;;
  *) echo "mode: smoke or full"; exit 2 ;;
esac
mkdir -p $(dirname $OUT)
log "$MODE start (GPU ${CUDA_VISIBLE_DEVICES:-unset}); mag_read_lca.py $HAVE"
sha256sum $(dirname $($PY -c "import gpusw;print(gpusw.__file__)"))/*.py >> $(dirname $OUT)/gpusw_sha256.txt
OMP_NUM_THREADS=2 PYTHONPATH=$CODE /usr/bin/time -v nice -n 10 $PY $CODE/mag_read_lca.py \
  --minimap2 /scratch1/afreiburger/wetland_reasm1k/minimap2 classify --db $G/db \
  --reads $R1 --reads2 $R2 --out $OUT \
  --backend gpu --preset sr --threads 2 --gz --cov-min 0.8 --min-block 50 --t-species 0.995 > $OUT.classify.log 2>&1
RC=$?
log "$MODE done rc=$RC"
exit $RC
