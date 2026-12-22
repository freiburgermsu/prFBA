#!/usr/bin/env bash
# CheckM2 then GUNC on the staged versions (predas_rescue, Part 1).
set -uo pipefail
while [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -lt 35 ]; do sleep 60; done
bash /home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/predas_rescue/scripts/cm2_predas.sh PREDAS 8 && bash /home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/predas_rescue/scripts/gunc_predas.sh PREDAS 8 && echo "PART1 SCORED $(date '+%F %T %Z')"
