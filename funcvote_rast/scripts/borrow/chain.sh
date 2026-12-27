#!/bin/bash
# Match targets as the fetch delivers them, then trace and calibrate. Stops before the validation half is read.
set -uo pipefail
cd /home/freiburger/prfba_funcvote/borrow; PY=/home/freiburger/Documents/py_venv/bin/python
export PYTHONPATH=/home/freiburger/Documents/ModelSEEDpy-c2e31a0 PYTHONUNBUFFERED=1
while [ ! -s data/sample.json ]; do
  [ -s data/fetch_log.json ] && $PY scripts/match.py match
  systemctl --user is-active --quiet prgr-borrow-fetch || { sleep 5; [ -s data/sample.json ] || { echo "FETCH ENDED WITHOUT SAMPLE"; exit 1; }; }
  sleep 30
done
$PY scripts/match.py calls --workers 6 && $PY scripts/match.py match && $PY scripts/match.py trace --workers 8 && $PY scripts/evaluate.py calibrate && echo "CHAIN DONE $(date '+%F %T %Z')"
