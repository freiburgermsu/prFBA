#!/usr/bin/env bash
# After Part 1 is scored: plan and run the refinement, pick, re-score, report.
set -uo pipefail
PY=/home/freiburger/Documents/py_venv/bin/python; O=/mnt/hot/prfba_taxfold_runs/explore_ab/predas; A=/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/predas_rescue/scripts
until grep -q "PART1 SCORED" $O/logs/score_initial.log; do sleep 30; systemctl --user is-active --quiet explab2-predas-score || { sleep 5; grep -q "PART1 SCORED" $O/logs/score_initial.log || { echo "PART 1 FAILED"; exit 1; }; }; done
$PY $A/refine_near.py plan && $PY -u $A/refine_near.py run --threads 8 && $PY $A/accept.py pick && bash $A/cm2_predas.sh PREDAS 8 && bash $A/gunc_predas.sh PREDAS 8 && $PY $A/accept.py report && echo "PREDAS DONE $(date '+%F %T %Z')"
