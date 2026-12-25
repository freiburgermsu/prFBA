#!/usr/bin/env bash
# rxn48586: 100 random models that run it backwards on glucose, rebuilt with the nine (T23) and with the nine + rxn00145 + rxn48586 (T25); in-place census beside it
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1; P=~/Documents/py_venv/bin/python; D=$HOME/Documents
( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=T23 $P split_arm.py --units data/units_split_tetra.txt --workers 20 > logs/split_T23c.log 2>&1 ) &
( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=T25 $P split_arm.py --units data/units_split_tetra.txt --workers 20 > logs/split_T25.log 2>&1 ) &
( PYTHONPATH=$D/ModelSEEDpy-c2e31a0 $P tetra_census.py run 8 > logs/tetra_census.log 2>&1 ) &
wait; echo done > logs/run_tetra.done
