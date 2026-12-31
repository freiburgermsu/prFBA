#!/usr/bin/env bash
# One host's side of the panel rebuild with an edited template set (PANEL10K_DESIGN.md). Started by p10k_watch.py.
# Arguments: host (FF, FM, poplar; TF until 2026-12-26), phase (truth, arms), template set, unit list, workers, memory floor in GB.
# Live limits in data/panel10k_fix on each host: workers_max_split, thread_cap (all running threads of this user), STOP_split.
set -uo pipefail
H=$1; PHASE=$2; TSET=$3; UNITS=$4; W=$5; MEM=$6
case $H in
  FM) D=$HOME/Documents; PY=$D/py_venv/bin/python;;
  FF) D=$HOME/runs/gemflux_p10k/Documents; PY=$HOME/venvs/py_venv/bin/python; export GF_DOCS=$D;;
  TF) D=$HOME/tf_runs/gemflux_p10k/Documents; PY=$HOME/venvs/gemflux/bin/python; export GF_DOCS=$D;;
  poplar) R=${P10K_ROOT:?}; D=$R/Documents; PY=${P10K_PYTHON:?}
    export GF_DOCS=$D TMPDIR=$R/tmp; unset GRB_LICENSE_FILE
    exec 9> $R/run.lock; flock -n 9 || { echo "already running"; exit 1; };;       # held = running (p10k_watch.py reads it)
esac
export PYTHONPATH=$D/ModelSEEDpy-p10kfix PYTHONUNBUFFERED=1 PYTHONWARNINGS=ignore PYTHONDONTWRITEBYTECODE=1
export P10K_SPLIT=1 P10K_TEMPLATES=$TSET OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1; F=data/panel10k_fix
$PY scripts/p10k_rebuild.py run --host "$H" --phase "$PHASE" --unitsjson "$UNITS" --out "$F/models_split_tpl-$TSET" \
  --workers "$W" --mem-floor "$MEM" >> "$F/run_${PHASE}_tpl-$TSET.log" 2>&1
