#!/bin/bash
# Cross-GPU check (prFBA mag_pipeline, 2026-12-07): run_gpu.sh's classify on FM's RTX 5070 Ti. Criterion:
# mag_pipeline/analysis/decision2/crossgpu_criterion.json (declared before this ran).
set -u
D=/mnt/hot/magp_gpu_crosscheck/R2A_B_H2O
CODE=/home/freiburger/Documents/prFBA/mag_pipeline/runs/code_snapshots/reads_route_2026-12-05/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
MM2=/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2
WANT=8b9149555fd9dc8078f498a90f9ed8382893badee005c383a26e2ca604972072
cd $D
log() { echo "[$(date '+%F %T %Z')] $*" >> run_fm.log; }
HAVE=$(sha256sum $CODE/mag_read_lca.py | cut -d' ' -f1)
[ "$HAVE" = "$WANT" ] || { log "REFUSED: mag_read_lca.py sha256 $HAVE != $WANT"; exit 2; }
sha256sum $(dirname $($PY -c "import gpusw;print(gpusw.__file__)"))/*.py > fm/gpusw_sha256.txt
( while :; do nvidia-smi --query-gpu=memory.used,power.draw,utilization.gpu --format=csv,noheader,nounits | sed "s/^/$(date +%s), /"; sleep 2; done ) > fm/nvsmi.csv 2>&1 &
POLL=$!
log "full start (FM RTX 5070 Ti); mag_read_lca.py $HAVE"
OMP_NUM_THREADS=2 PYTHONPATH=$CODE /usr/bin/time -v nice -n 10 $PY $CODE/mag_read_lca.py \
  --minimap2 $MM2 classify --db $D/db \
  --reads $D/unbinned_all_1.fq.gz --reads2 $D/unbinned_all_2.fq.gz --out $D/fm/reads_all \
  --backend gpu --preset sr --threads 2 --gz --cov-min 0.8 --min-block 50 --t-species 0.995 > $D/fm/reads_all.classify.log 2>&1
RC=$?
kill $POLL
log "full done rc=$RC; peak card MiB $(awk -F', ' '{if ($2 > m) m = $2} END {print m}' fm/nvsmi.csv)"
exit $RC
