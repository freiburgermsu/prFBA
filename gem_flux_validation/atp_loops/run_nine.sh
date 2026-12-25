#!/usr/bin/env bash
# the nine follow-up edits on top of the 14 of ModelSEEDTemplates#22: controls (A10, A9 repeated), A12 against A10, A11 against A9
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1; P=~/Documents/py_venv/bin/python; D=$HOME/Documents; F=$D/ModelSEEDpy-c2e31a0-gfcand; O=$D/ModelSEEDpy-c2e31a0
( PYTHONPATH=$F ATPL_ARM=A10 $P arm_build.py --units data/units_ctl9.txt --workers 6 --tag _ctl9 > logs/arm_A10_ctl9.log 2>&1
  PYTHONPATH=$F ATPL_ARM=A12 $P arm_build.py --units data/units_pr14_pair.txt --workers 14 > logs/arm_A12.log 2>&1
  PYTHONPATH=$F ATPL_ARM=A12 $P arm_build.py --units data/units_pr14_arch.txt --workers 14 --tag _arch > logs/arm_A12_arch.log 2>&1 ) &
( PYTHONPATH=$O ATPL_ARM=A9 $P arm_build.py --units data/units_ctl9_a9.txt --workers 3 --tag _ctl9 > logs/arm_A9_ctl9.log 2>&1
  PYTHONPATH=$O ATPL_ARM=A11 $P arm_build.py --units data/units_pr14_leaky.txt --workers 14 > logs/arm_A11.log 2>&1 ) &
wait; echo done > logs/run_nine.done
