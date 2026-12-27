#!/bin/bash
# Extend the fv1 string store: first every genome the vote and E3 need (39,975), then the rest of the PGFam catalogue's genomes (112,159).
cd /home/freiburger/prfba_funcvote; PY=/home/freiburger/Documents/py_venv/bin/python
$PY -u scripts/fetch_fv1.py --ids function_cache/prod54k_todo.txt --out function_cache/fv1 --snapshot 2026-12-22 --concurrency 8 --tag prod54k --skip-existing && echo "PROD54K DONE $(date '+%F %T %Z')"
$PY -u scripts/fetch_fv1.py --ids function_cache/catalogue_todo.txt --out function_cache/fv1 --snapshot 2026-12-22 --concurrency 8 --tag catalogue --skip-existing && echo "CATALOGUE DONE $(date '+%F %T %Z')"
