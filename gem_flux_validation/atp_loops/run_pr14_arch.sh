#!/usr/bin/env bash
# 30 random archaeal truth models with the corrected gapfiller, without (A8) and with (A10) the 14 edits
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1 PYTHONPATH=$HOME/Documents/ModelSEEDpy-c2e31a0-gfcand; P=~/Documents/py_venv/bin/python
ATPL_ARM=A8 $P arm_build.py --units data/units_pr14_arch.txt --workers 10 --tag _arch > logs/arm_A8_arch.log 2>&1 &
ATPL_ARM=A10 $P arm_build.py --units data/units_pr14_arch.txt --workers 10 --tag _arch > logs/arm_A10_arch.log 2>&1 &
wait
