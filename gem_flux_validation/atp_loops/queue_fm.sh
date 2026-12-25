#!/usr/bin/env bash
# FM half of the rebuild arms (random halves of the same lists as TF)
cd ~/Documents/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
run() { A=$1; U=$2; S=$3; case $A in A2|A0) M=ModelSEEDpy-c2e31a0;; A5) M=ModelSEEDpy-311f720;; *) M=ModelSEEDpy-c2e31a0-gfcand;; esac
  ATPL_ARM=$A PYTHONPATH=$HOME/Documents/$M ~/Documents/py_venv/bin/python arm_build.py --units data/$U --shard $S --workers ${W:-28} >> logs/arm_${A}_fm.log 2>&1; }
run A1 units_core600.txt 0/2; run A3 units_core600.txt 0/2; run A2 units_core600.txt 0/2; run A6 units_sub160.txt 0/1
run A1 units_restgated.txt 0/2; echo done >> logs/queue_fm.done
