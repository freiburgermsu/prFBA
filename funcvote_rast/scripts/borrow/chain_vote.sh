#!/bin/bash
# Amendment 1's voting targets: fetch after the main fetch, match after the main matching.
set -uo pipefail
cd /home/freiburger/prfba_funcvote/borrow; PY=/home/freiburger/Documents/py_venv/bin/python
export PYTHONPATH=/home/freiburger/Documents/ModelSEEDpy-c2e31a0 PYTHONUNBUFFERED=1
while systemctl --user is-active --quiet prgr-borrow-fetch; do sleep 30; done
$PY scripts/fetch_vote.py || exit 1
while systemctl --user is-active --quiet prgr-borrow-match; do sleep 30; done
export BORROW_SAMPLE=sample_vote.json
$PY scripts/match.py calls --workers 6 && $PY scripts/match.py match && $PY scripts/match.py trace --workers 8 && echo "VOTE CHAIN DONE $(date '+%F %T %Z')"
