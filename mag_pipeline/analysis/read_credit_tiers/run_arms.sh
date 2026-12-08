#!/bin/bash
# Driver of the read-credit tier calibration arms (README §7, frozen ~11:35 AM CST 2026-12-08). FM; one GPU job at
# a time. Null arm on R2_B_D2 first: any difference from the stored production calls stops everything.
# Launch: systemd-run --user --unit read-credit-arms ... run_arms.sh  (log: /mnt/hot/read_credit_tiers/arms.log)
set -euo pipefail
cd "$(dirname "$0")"
PY=/home/freiburger/Documents/py_venv/bin/python
W=/mnt/hot/read_credit_tiers
A() { $PY arms.py "$@"; }
prep() {   # labels and FASTQs of one sample (skipped when present)
  [ -e $W/$1/labels.npz ] || A labels $1
  [ -e $W/$1/extract.done.json ] || A extract $1
}
S0=R2_B_D2
prep $S0
A build $S0 null
A classify $S0 null
A null-check
for S in R2_B_D2 R1_A_D2 R1_B_D1 R2_A_D1 SF2_C_H2O SF2_A_H2O; do
  prep $S
  for arm in heldout leaveA leaveB; do
    A build $S $arm
    A classify $S $arm
  done
done
A score
echo "[$(date '+%F %T %Z')] arms DONE"
