#!/usr/bin/env bash
# arm A7 on the A1 failures of one folder: run_a7.sh <fail list> <tag> <workers> [units json]
B=${GF_DOCS:-$HOME/Documents}; [ -d $HOME/tf_runs/gemflux_p10k ] && B=$HOME/tf_runs/gemflux_p10k/Documents && export GF_DOCS=$B && PY=$HOME/venvs/gemflux/bin/python || PY=$HOME/Documents/py_venv/bin/python
cd $B/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1 ATPL_ARM=A7 PYTHONPATH=$B/ModelSEEDpy-c2e31a0-gfcand
U=""; [ -n "$4" ] && U="--unitsjson $B/$4"
$PY arm_build.py --units $1 --workers $3 --tag $2 $U >> logs/arm_A7$2.log 2>&1
