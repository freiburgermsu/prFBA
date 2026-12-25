#!/usr/bin/env bash
# third queue (A2 cut to sub160): waits for this host's A1 half, then runs the arms in order of importance
B=$HOME/tf_runs/gemflux_p10k/Documents; cd $B/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
export GF_DOCS=$B
until grep -q "300/300" logs/arm_A1_tf.log; do sleep 10; done
systemctl --user stop atploops-arms-tf
run() { A=$1; shift; case $A in A2|A0) M=ModelSEEDpy-c2e31a0;; A5) M=ModelSEEDpy-311f720;; *) M=ModelSEEDpy-c2e31a0-gfcand;; esac
  ATPL_ARM=$A PYTHONPATH=$B/$M ~/venvs/gemflux/bin/python arm_build.py --workers 20 "$@" >> logs/arm_${A}_tf.log 2>&1; }
run A1 --units data/units_headline.txt --shard 1/2 --unitsjson $B/prFBA/gem_flux_validation/data/panel10k/units_vote.json --tag _headline
run A2 --units data/units_sub160.txt --shard 1/2
run A3 --units data/units_sub160.txt --shard 1/2
run A5 --units data/units_sub160.txt
run A1 --units data/units_restgated.txt --shard 1/2
echo done > logs/queue3_tf.done
