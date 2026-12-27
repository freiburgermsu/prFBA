#!/usr/bin/env bash
# acceptance of the domain filter, selection only (accept_select.py); read-only on the projects
set -u
PY=/home/freiburger/Documents/py_venv/bin/python
A=/home/freiburger/prfba_funcvote/deploy_fv/accept
for d in codif emilykin; do
  $PY $A/accept_select.py $d || echo "FAIL new $d"
  $PY $A/accept_select.py $d --tree $A/head_tree --a0-only --tag _head || echo "FAIL head $d"
done
echo "ACCEPT DONE $(date)"
