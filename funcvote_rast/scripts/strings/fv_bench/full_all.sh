#!/usr/bin/env bash
# The full comparison (split strings, repaired gapfiller): gene content and models side by side, then Stage O. Resumable: gem and stageo skip finished work.
set -u; cd "$(dirname "$(readlink -f "$0")")"; PY="$HOME/Documents/py_venv/bin/python -W ignore"; L=out/log
[ -s out/imports_start.sha256 ] || ./hashes.sh > out/imports_start.sha256
git -C ~/Documents/ModelSEEDpy-p10kfix rev-parse HEAD > out/modelseedpy_commit.txt
( for G in pilot rest; do $PY ec.py run --groups $G --workers 12 && $PY ec.py score --groups $G || exit 1; done; $PY report.py ec --groups pilot rest ) > $L/ec.log 2>&1 & e=$!
( $PY gem.py prep || exit 1; $PY gem.py run --setup p10kfix --mode split --workers 20; $PY gem.py run --setup p10kfix --mode split --workers 20 && $PY gem.py score --setup p10kfix --mode split && $PY report.py gem --setup p10kfix ) > $L/gem.log 2>&1 & g=$!
wait $e; echo "EC exit $? $(date '+%F %T %Z')"
( { [ -e out/stageo/est_ecs.json.gz ] || $PY stageo.py prep; } && for A in pgfam string role pgfam string role; do $PY stageo.py run --arm $A --setup repaired --workers 14 || exit 1; done && $PY stageo.py score --setup repaired && $PY report.py stageo --setup repaired ) > $L/stageo.log 2>&1 & s=$!
wait $g; echo "GEM exit $? $(date '+%F %T %Z')"
wait $s; echo "STAGEO exit $? $(date '+%F %T %Z')"
( cd ~ && sha256sum -c --quiet ~/prfba_funcvote/fv_bench/out/imports_start.sha256 ) && echo "imports unchanged" || echo "IMPORTS CHANGED DURING THE RUN"
echo "FULL DONE $(date '+%F %T %Z')"
