#!/usr/bin/env bash
# after the census: pick the targeted units, build them with the 14 (T14) and with all 23 (T23); then the rxn00145 side arms
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1; P=~/Documents/py_venv/bin/python; D=$HOME/Documents
while systemctl --user is-active -q atploops-ninecensus || systemctl --user is-active -q atploops-splitctl; do sleep 10; done
[ "$(wc -l < data/nine_census.jsonl)" -ge 9995 ] || { echo "census incomplete" > logs/run_split.done; exit 1; }
$P pick_split.py > logs/pick_split.log 2>&1 || { echo "pick failed" > logs/run_split.done; exit 1; }
( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=T14 $P split_arm.py --units data/units_split_all.txt --workers 20 > logs/split_T14b.log 2>&1 ) &
( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=T23 $P split_arm.py --units data/units_split_all.txt --workers 20 > logs/split_T23b.log 2>&1 ) &
wait
( PYTHONPATH=$D/ModelSEEDpy-p10kfix ATPL_ARM=T24 $P split_arm.py --units data/units_split_dependent.txt --workers 24 > logs/split_T24.log 2>&1 ) &
( PYTHONPATH=$D/ModelSEEDpy-c2e31a0 ATPL_ARM=A13 $P arm_build.py --units data/units_a13.txt --workers 10 > logs/arm_A13.log 2>&1 ) &
wait; echo done > logs/run_split.done
