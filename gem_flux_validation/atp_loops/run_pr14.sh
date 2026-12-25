#!/usr/bin/env bash
# the 14 template edits alone: A10 (all three gapfiller fixes) on 67 pairs of A8_trial, then A9 (gapfiller as pinned) on A2's 160
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1; P=~/Documents/py_venv/bin/python; D=$HOME/Documents
PYTHONPATH=$D/ModelSEEDpy-c2e31a0-gfcand ATPL_ARM=A10 $P arm_build.py --units data/units_pr14_pair.txt --workers 12 > logs/arm_A10.log 2>&1
PYTHONPATH=$D/ModelSEEDpy-c2e31a0 ATPL_ARM=A9 $P arm_build.py --units data/units_pr14_leaky.txt --workers 12 > logs/arm_A9.log 2>&1
