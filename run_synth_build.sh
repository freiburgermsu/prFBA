#!/usr/bin/env bash
# Full per-ASV synthetic-genome build (exact selection -> warm genome cache -> parallel merge).
# Reproduces the codiffusion_bioreactor/genome_objects data, keyed per ASV. Launched in tmux.
set -o pipefail
cd /home/freiburger/Documents/prFBA || exit 2
# The union merge with k/n, as this script ran before --content and --pfunc had other defaults
# (pinned 2026-12-30, when the vote's default key became role). It reproduces no shipped build:
# those also merged RefSeq features (git 3ce12d0 and earlier), and its --out-dir exists.
~/Documents/py_venv/bin/python build_synthetic_genomes_parallel.py \
  --content union --pfunc kn \
  --hits    /home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits/asv_top20_alignment_hits.json \
  --out-dir /home/freiburger/Documents/EmilyKin/synthetic_genomes \
  --procs 56 --io-workers 32
echo "RUN_DONE exit=$?"
