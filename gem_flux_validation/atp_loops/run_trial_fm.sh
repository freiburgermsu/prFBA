#!/usr/bin/env bash
# waits for arm A5 on this host, then runs the three-fix trial's FM share
until [ -f /home/freiburger/Documents/prFBA/gem_flux_validation/atp_loops/logs/queue4_fm.done ] && ! systemctl --user is-active -q atploops-q4-fm; do sleep 10; done
exec bash /home/freiburger/Documents/prFBA/gem_flux_validation/atp_loops/run_a8.sh data/units_trial_fm.txt _trial 34 prFBA/gem_flux_validation/data/panel10k/units_vote.json
