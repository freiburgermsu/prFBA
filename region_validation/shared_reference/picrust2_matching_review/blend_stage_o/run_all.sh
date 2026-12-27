#!/bin/bash
# Full Stage O blend run (BLEND_STAGE_O_RULE.md): vote and blend, then the exploratory size-matched control, then the score.
set -uo pipefail
cd "$(dirname "$(readlink -f "$0")")"
export PYTHONPATH=/home/freiburger/Documents/ModelSEEDpy-c2e31a0 PYTHONUNBUFFERED=1
PY="/home/freiburger/Documents/py_venv/bin/python -W ignore"
for A in vote blend sizectl; do
  while [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -lt 40 ]; do sleep 60; done
  $PY blend_stage_o.py run --arm $A --workers ${NW:-10}
  # a second pass retries any row with status error once
  $PY blend_stage_o.py run --arm $A --workers ${NW:-10}
done
$PY blend_stage_o.py score && echo "ALL DONE $(date '+%F %T %Z')"
