#!/usr/bin/env bash
# six truth models named by the slideshow session's reviewer (loop rxn14414 of #14 + rxn00145 + rxn08793), rebuilt with both full sets
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1; P=~/Documents/py_venv/bin/python; D=$HOME/Documents
for a in TA TB; do ( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=$a $P split_arm.py --units data/units_six.txt --workers 5 > logs/split_${a}_six.log 2>&1 ) & done
wait; echo done > logs/run_six.done
