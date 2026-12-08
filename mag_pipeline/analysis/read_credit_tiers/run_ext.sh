#!/bin/bash
# Driver of the §9 extension (option C; rule frozen in README §9 before any extension output). FM.
#   run_ext.sh prep <lane> <nlanes>   CPU lane: labels, extract, three DB builds (+ plan checks) of every nlanes-th run
#   run_ext.sh gpu                    GPU lane: classify the three arms, per-MAG counts, support; then score and trace
# A run whose prep or GPU step fails is marked (<run>/prep.failed, gpu.failed), logged and left out, never dropped
# silently. Log: /mnt/hot/read_credit_tiers/ext.log
set -uo pipefail
cd "$(dirname "$0")"
PY=/home/freiburger/Documents/py_venv/bin/python
W=/mnt/hot/read_credit_tiers
log() { echo "[$(date '+%F %T %Z')] $*"; }
mapfile -t RUNS < $W/ext_samples.txt
prep_one() {
  local S=$1
  [ -e $W/$S/labels.npz ] || $PY arms.py labels $S || return 1
  [ -e $W/$S/extract.done.json ] || $PY arms.py extract $S || return 1
  for arm in heldout leaveA leaveB; do $PY arms.py build $S $arm || return 1; done
}
gpu_one() {
  local S=$1
  for arm in heldout leaveA leaveB; do $PY arms.py classify $S $arm || return 1; done
  $PY ext.py bymag $S || return 1
  $PY ext.py support $S || return 1
}
case "$1" in
  prep)
    for i in "${!RUNS[@]}"; do
      [ $((i % $3)) -eq "$2" ] || continue
      S=${RUNS[$i]}
      [ -e $W/$S/prep.done ] && continue
      if prep_one $S; then touch $W/$S/prep.done; log "$S: prep done"; else echo failed > $W/$S/prep.failed; log "$S: prep FAILED"; fi
    done
    log "prep lane $2 DONE";;
  gpu)
    for S in "${RUNS[@]}"; do
      while [ ! -e $W/$S/prep.done ] && [ ! -e $W/$S/prep.failed ]; do sleep 30; done
      if [ -e $W/$S/prep.failed ]; then log "$S: left out (prep failed)"; continue; fi
      [ -e $W/$S/gpu.done ] && continue
      if gpu_one $S; then touch $W/$S/gpu.done; log "$S: gpu done"; else echo failed > $W/$S/gpu.failed; log "$S: gpu FAILED"; fi
    done
    if $PY ext.py score && $PY ext.py trace; then log "extension DONE"; else log "extension scoring FAILED"; fi;;
  *) echo "usage: run_ext.sh prep <lane> <nlanes> | gpu"; exit 2;;
esac
