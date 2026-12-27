#!/usr/bin/env bash
# TF's share of the split panel rebuild (PANEL10K_DESIGN.md, "Rebuild"). Arguments: phase (truth, arms), shard, [--reverse].
# First 32 split models are built again and must equal poplar's (data/panel10k_fix/split_trial, record files);
# only then does the run start. Resumable: a passed check is not repeated.
set -uo pipefail
PHASE=${1:-truth}; SHARD=${2:-7-9/10}; REV=${3:-}; UNITS=${UNITS:-units_rebuild.json}; W=${WORKERS:-32}
export GF_DOCS=$HOME/tf_runs/gemflux_p10k/Documents PYTHONUNBUFFERED=1 PYTHONWARNINGS=ignore PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$GF_DOCS/ModelSEEDpy-p10kfix P10K_SPLIT=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$GF_DOCS/prFBA/gem_flux_validation" || exit 1
P=data/panel10k_fix; PY=$HOME/venvs/gemflux/bin/python
log() { echo "$(date '+%F %T %Z') $*" >> $P/tf_chain.log; }
n=$(wc -l < $P/validate_tf_split.txt)
if ! grep -qs "^identical $n/$n;" $P/validate_split_tf.log; then
  log "check: $n split models"
  $PY scripts/p10k_rebuild.py validate --units $P/validate_tf_split.txt --out $P/validate_split_tf --ref $P/split_trial --workers "$W" --mem-floor 10 > $P/validate_split_tf.log 2>&1
  log "check: $(grep -a '^identical' $P/validate_split_tf.log)"
  grep -qs "^identical $n/$n;" $P/validate_split_tf.log || { log "NOT STARTED: the check failed"; exit 1; }
fi
log "run: phase $PHASE, shard $SHARD, $W workers, $UNITS $REV"
$PY scripts/p10k_rebuild.py run --phase "$PHASE" --shard "$SHARD" --unitsjson "$UNITS" $REV --out $P/models_split --workers "$W" --mem-floor 10 >> $P/run_split.log 2>&1
log "run ended: rc $?"
