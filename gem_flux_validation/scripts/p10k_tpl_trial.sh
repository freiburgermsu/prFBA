#!/usr/bin/env bash
# TF: the 260 trial truth models (200 random, 60 archaea) with each candidate template set (p10k_templates.py).
export GF_DOCS=$HOME/tf_runs/gemflux_p10k/Documents PYTHONUNBUFFERED=1 PYTHONWARNINGS=ignore PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$GF_DOCS/ModelSEEDpy-p10kfix P10K_SPLIT=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$GF_DOCS/prFBA/gem_flux_validation" || exit 1; F=data/panel10k_fix
for t in "$@"; do
  P10K_TEMPLATES=$t $HOME/venvs/gemflux/bin/python scripts/p10k_rebuild.py validate --units ${UNITS:-$F/tpl_trial_units.txt} \
    --unitsjson ${UNITSJSON:-units_rebuild.json} --out $F/trial_split_tpl-$t --workers 32 --mem-floor 10 > $F/tpl_trial_$t.log 2>&1
done
