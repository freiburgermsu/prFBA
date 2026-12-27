#!/usr/bin/env bash
# The full comparison, one part per call, each a systemd user unit writing to out/ (gem and stageo resume when called again;
# gem always preps first, over all 200 organisms: models are stored by function set, so only new sets are built).
#   full.sh ec                      both halves of the EC benchmark (pilot groups, then the rest), scored, report
#   full.sh gem    [workers] [setup]  200 organisms, both builder modes; setup repaired (default) | historical | p10kfix
#   full.sh stageo [workers] [setup]  360 amplicons x 3 arms; setup historical (default) | repaired
# Memory: ec about 10 GB in all (peak while a fold is read); gem and stageo about 2 GB per worker.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"; mkdir -p out/log
P=${1:?ec, gem or stageo} PY="$HOME/Documents/py_venv/bin/python -W ignore"
case $P in
  ec)     N=${2:-12} S=;                 M=40; CMD="for G in pilot rest; do $PY ec.py run --groups \$G --workers $N && $PY ec.py score --groups \$G || exit 1; done; $PY report.py ec --groups pilot rest" ;;
  gem)    N=${2:-12} S=${3:-repaired};   M=$((N * 3 + 10)); CMD="$PY gem.py prep || exit 1; $PY gem.py run --setup $S --workers $N; $PY gem.py run --setup $S --workers $N && $PY gem.py score --setup $S && $PY report.py gem --setup $S" ;;
  stageo) N=${2:-8}  S=${3:-historical}; M=$((N * 3 + 10)); CMD="{ [ -e out/stageo/est_ecs.json.gz ] || $PY stageo.py prep; } && for A in pgfam string role pgfam string role; do $PY stageo.py run --arm \$A --setup $S --workers $N || exit 1; done && $PY stageo.py score --setup $S && $PY report.py stageo --setup $S" ;;
  *) echo "unknown part $P" >&2; exit 2 ;;
esac
L=$PWD/out/log/$P${S:+_$S}.log
systemd-run --user --collect --unit=prgr-fvb-full-$P${S:+-$S} -p Nice=10 -p MemoryMax=${M}G -p WorkingDirectory=$PWD -E OMP_NUM_THREADS=1 -E OPENBLAS_NUM_THREADS=1 -E MKL_NUM_THREADS=1 \
  -E PYTHONUNBUFFERED=1 -E FVBENCH_OUT=$PWD/out -p StandardOutput=append:$L -p StandardError=append:$L bash -c "$CMD; echo EXIT \$? \$(date)"
echo "log: $L"
