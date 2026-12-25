#!/usr/bin/env bash
# third queue (A2 cut to sub160): waits for this host's A1 half, then runs the arms in order of importance
B=$HOME/Documents; cd $B/prFBA/gem_flux_validation/atp_loops; export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
until grep -q "300/300" logs/arm_A1_fm.log; do sleep 10; done
systemctl --user stop atploops-arms-fm
run() { A=$1; shift; case $A in A2|A0) M=ModelSEEDpy-c2e31a0;; A5) M=ModelSEEDpy-311f720;; *) M=ModelSEEDpy-c2e31a0-gfcand;; esac
  ATPL_ARM=$A PYTHONPATH=$B/$M ~/Documents/py_venv/bin/python arm_build.py --workers 28 "$@" >> logs/arm_${A}_fm.log 2>&1; }
run A1 --units data/units_headline.txt --shard 0/2 --unitsjson $B/prFBA/gem_flux_validation/data/panel10k/units_vote.json --tag _headline
run A2 --units data/units_sub160.txt --shard 0/2
run A3 --units data/units_sub160.txt --shard 0/2
run A6 --units data/units_sub160.txt
run A1 --units data/units_restgated.txt --shard 0/2
echo done > logs/queue3_fm.done
