#!/usr/bin/env bash
B=$HOME/tf_runs/gemflux_p10k/Documents; cd $B/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1 GF_DOCS=$B
run() { A=$1; U=$2; S=$3; case $A in A2|A0) M=ModelSEEDpy-c2e31a0;; A5) M=ModelSEEDpy-311f720;; *) M=ModelSEEDpy-c2e31a0-gfcand;; esac
  ATPL_ARM=$A PYTHONPATH=$B/$M ~/venvs/gemflux/bin/python arm_build.py --units data/$U --shard $S --workers ${W:-20} >> logs/arm_${A}_tf.log 2>&1; }
run A1 units_core600.txt 1/2; run A3 units_core600.txt 1/2; run A2 units_core600.txt 1/2; run A5 units_sub160.txt 0/1
run A1 units_restgated.txt 1/2; echo done >> logs/queue_tf.done
