#!/bin/bash
# Steps 2 to 5 of run/RUNBOOK.md, one after the other, for the full run Andrew approved on 2026-12-23. Stops at the first step whose exit code is not 0. Sends no signals.
# Safe to start again: finished work is kept. To stop: touch $RUN/ann/STOP during annotation.
cd ${RASTTK_ROOT:?}/run || exit 1
PY="nice -n 19 ${RASTTK_PYTHON:?}"; RUN=$RASTTK_ROOT/full
exec 8> $RUN/chain.lock; flock -n 8 || { echo "chain already runs"; exit 6; }
step() { local n=$1 t=$2 rc; shift 2; echo "$(date '+%F %I:%M:%S %p %Z') $n starts"
  { [ $t = 0 ] || ./guard.sh $t; } && "$@" >> $RUN/$n.log 2>&1 8>&-; rc=$?
  echo "exit code $rc $(date '+%F %I:%M:%S %p %Z')" >> $RUN/$n.log; echo "$(date '+%F %I:%M:%S %p %Z') $n exit code $rc | $(grep -v '^exit code' $RUN/$n.log | tail -n 1 | cut -c1-200)"
  [ $rc = 0 ] || { echo "CHAIN STOPPED at $n"; exit $rc; }; }
step extract 16 $PY extract.py $RUN 16
step pack 8 $PY pack.py $RUN 8
step annotate 0 ./annotate.sh $RUN 16
step collect 8 $PY collect.py $RUN 8
echo "CHAIN DONE $(date '+%F %I:%M:%S %p %Z')"
