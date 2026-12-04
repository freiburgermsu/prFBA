#!/usr/bin/env bash
# wetland_poplar_worker.sh (runs ON poplar) -- one wetland GPU worker (wetland_handoff_worker.py --lean) on one H100, restarted if it
# exits (2026-12-03: FM's GPU is off until its PSU is replaced, so the wetland queue runs on poplar's H100s).
# Tier 2 is db/wetland_reps, the 6,198 species representatives, the same set as FM's wetland/db_dataset (db.contigs.tsv md5
# 8ea601b9150f7b484d895dfa60a2c50f). The 12-02 poplar build, db/wetland, indexed all 13,164 MAGs because build_db.py omitted
# --include @meta/reps.txt; build_db_reps.py rebuilt it as db/wetland_reps.
# SHARE caps each worker's CuPy pool at 0.9 x card / SHARE; every poplar worker uses 4 (about 21.6 GB on an H100 NVL), so up to 4
# workers (wetland + GROW) can share one card without restarting any of them.
# usage (tmux unasm_w<N>): GPU=<index> TAG=w<N> bash wetland_poplar_worker.sh      stop between runs: touch $W/out/STOP
set -uo pipefail
: "${GPU:?}"; SHARE=${SHARE:-4}; TAG=${TAG:-w$GPU}
W=${W:-/scratch1/afreiburger/unasm_wetland}; DB=${DB:-$W/db/wetland_reps}
PY=${PY:-/scratch1/afreiburger/venvs/gpusw/bin/python}; CODE=${CODE:-$W/code}
# pin the CPU thread pools (pyarrow sizes its pool from OMP_NUM_THREADS): poplar has 336 threads, our jobs there are capped at 160
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 POLARS_MAX_THREADS=2 RAYON_NUM_THREADS=2
# numpy madvises large arrays for transparent huge pages; on poplar (THP defrag "madvise", 2 TB of page cache) every fresh large
# allocation then stalls in compaction: 1.36 GB took 5-19 s to touch instead of 1.4 s, and loading the 62 GB tier-2 index ran at
# 10-20 MB/s (40+ min per worker) instead of ~5 min (2026-12-03)
export NUMPY_MADVISE_HUGEPAGE=0
mkdir -p "$W/logs"
while [ ! -e "$W/out/STOP" ]; do
  CUDA_VISIBLE_DEVICES=$GPU nice -n 10 "$PY" -u "$CODE/prFBA/unassembled_campaign/wetland_handoff_worker.py" --handoff "$W/handoff" \
    --dataset-db "$DB" --mags-by-run "$W/meta/mags_by_run.json" --out "$W/out" --gpu-share "$SHARE" --lean >> "$W/logs/worker_$TAG.log" 2>&1
  rc=$?   # before the $(date) below, which would reset $?
  echo "[$(date '+%F %T %Z')] $TAG: worker exited (rc $rc)" >> "$W/logs/worker_$TAG.log"
  sleep 60
done
echo "[$(date '+%F %T %Z')] $TAG: STOP present, exiting" >> "$W/logs/worker_$TAG.log"
