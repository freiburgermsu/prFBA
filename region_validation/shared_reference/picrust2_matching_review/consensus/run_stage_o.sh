#!/bin/bash
# Part 4b (CONSENSUS_RUN_RULE.md clarification 13): Stage O's own harness, unmodified, on
# (1) the 8-amplicon rebuild control (original population) and (2) the vote's population.
# Launched as the transient unit consensus-stage-o (systemd-run --user, Nice 10, 6 workers).
set -euo pipefail
SR=/home/freiburger/Documents/prFBA/region_validation/shared_reference
HERE=$SR/picrust2_matching_review/consensus
OUT=$HERE/work/stage_o
PY="/home/freiburger/Documents/py_venv/bin/python -W ignore"
OT=$SR/scripts/objective_tuning.py
W=$SR/data/pfunc_estimators/stage_o_weights_E3.json      # Stage O's est = E3 (its meta)
ARMS="two_tier/lin/G0/X100,kn/lin/G0/X100,est/lin/G0/X100,est/lin/G0/X1,oracle/lin/G0/X100"
NW=${NW:-6}
export PYTHONPATH=/home/freiburger/Documents/ModelSEEDpy-c2e31a0 PYTHONUNBUFFERED=1
echo "== rebuild control $(date)"
$PY $OT --outdir $OUT/union_ctl --weights $W --arms $ARMS --workers $NW \
    --only "$(cat $OUT/control_keys.txt)" --expect-modelseedpy c2e31a0
echo "== consensus models $(date)"
$PY $OT --outdir $OUT/cons --population $OUT/population_vote.json --weights $W --arms $ARMS \
    --workers $NW --expect-modelseedpy c2e31a0
echo "== score $(date)"
cd $HERE && $PY stage_o.py score
echo "== done $(date)"
