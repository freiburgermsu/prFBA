#!/usr/bin/env bash
# grow_poplar_worker.sh (runs ON poplar) -- one GROW GPU worker loop (2026-12-03; FM's GPU is off until its PSU is replaced).
# Each round: ready_<tag>.tsv = the samples of meta/samples_poplar.tsv whose reads are READY (grow_poplar_fetch.sh), that are not done
# and have not FAILED twice; gpu_campaign.py --lean claims them one at a time (mkdir locks in out/, shared by all poplar workers;
# FM's grow_poplar_sync.sh adds claim stubs for the samples FM/TF took), then the reads of finished samples are deleted.
# usage (tmux unasm_g<N>): GB=/scratch1/afreiburger/unasm_grow GPU=<index> TAG=g<N> bash grow_poplar_worker.sh   (SHARE defaults to 4)
# stop between samples: touch $GB/out/STOP
set -uo pipefail
: "${GB:?}" "${GPU:?}"; SHARE=${SHARE:-4}; TAG=${TAG:-gpu$GPU}
PY=${PY:-/scratch1/afreiburger/venvs/gpusw/bin/python}; CODE=${CODE:-/scratch1/afreiburger/unasm_wetland/code}
# SHARE caps each worker's CuPy pool at 0.9 x card / SHARE; poplar's workers all use 4 (24 GB pools on an H100 NVL), so up to 4
# workers (wetland + GROW) can share one card without restarting any of them. Pin the CPU thread pools (pyarrow sizes its pool
# from OMP_NUM_THREADS): poplar has 336 threads and our jobs there are capped at 160 in total.
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 POLARS_MAX_THREADS=2 RAYON_NUM_THREADS=2
# no transparent-huge-page madvise from numpy: on poplar it stalls every fresh large allocation in compaction (see
# wetland_poplar_worker.sh; 2026-12-03)
export NUMPY_MADVISE_HUGEPAGE=0
mkdir -p "$GB/logs" "$GB/out"
while [ ! -e "$GB/out/STOP" ]; do
  R=$GB/meta/ready_$TAG.tsv
  { head -1 "$GB/meta/samples_poplar.tsv"
    while IFS=$'\t' read -r S rest; do
      [ -e "$GB/reads/$S/READY" ] && [ ! -e "$GB/out/$S/$S.manifest.json" ] || continue
      [ "$(grep -c "FAILED $S:" "$GB/out/events.log" 2>/dev/null)" -ge 2 ] && continue
      printf '%s\t%s\n' "$S" "$rest"
    done < <(tail -n +2 "$GB/meta/samples_poplar.tsv"); } > "$R.tmp" && mv "$R.tmp" "$R"
  if [ "$(wc -l < "$R")" -gt 1 ]; then
    CUDA_VISIBLE_DEVICES=$GPU nice -n 10 "$PY" "$CODE/prFBA/unassembled_campaign/gpu_campaign.py" --samples "$R" --dataset-db "$GB/db_dataset" \
      --out "$GB/out" --gpu-share "$SHARE" --lean >> "$GB/logs/worker_$TAG.log" 2>&1
  fi
  for d in "$GB"/reads/*/; do s=$(basename "$d"); [ -e "$GB/out/$s/$s.manifest.json" ] && rm -rf "$d"; done
  sleep 120
done
echo "[$(date '+%F %T %Z')] $TAG: STOP present, exiting" >> "$GB/logs/worker_$TAG.log"
