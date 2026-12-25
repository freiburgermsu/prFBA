#!/usr/bin/env bash
# after run_tetra: the full edited template set without (TA) and with (TB) rxn00145, rxn48583, rxn48586 forward-only
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1; P=~/Documents/py_venv/bin/python; D=$HOME/Documents
while systemctl --user is-active -q atploops-tetra; do sleep 10; done
( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=TA $P split_arm.py --units data/units_TA.txt --workers 16 > logs/split_TA.log 2>&1 ) &
( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=TB $P split_arm.py --units data/units_TB.txt --workers 36 > logs/split_TB.log 2>&1 ) &
wait; echo done > logs/run_all3.done
