#!/usr/bin/env bash
# After the control (production's own bins, two samples): both must have production's exact contig sets and the same keep_final; then refine the
# near misses in two lanes, then the merged bins, then collect.
set -u; A="$(cd "$(dirname "$0")" && pwd)"; L=/mnt/hot/prfba_taxfold_runs/explore_ab/predas/fix/logs; PY=~/Documents/py_venv/bin/python
until grep -q "^CONTROL " $L/control.log; do sleep 20; systemctl --user is-active --quiet explab2-predas-fix-control || { sleep 5; grep -q "^CONTROL " $L/control.log || { echo "CONTROL DIED"; exit 1; }; }; done
n=$(grep -c "contig-set differences none" $L/control.log); k=$(grep -cE "field differences.*(keep_final|n_removed|gunc_pass_final)" $L/control.log)
[ "$n" -eq 2 ] && [ "$k" -eq 0 ] || { echo "CONTROL NOT MATCHED: contig sets equal in $n of 2, decision fields differ in $k"; exit 1; }
echo "control matched, starting $(date '+%F %T %Z')"
$PY -u $A/refine_fix.py run --src refine_in --lane 0/2 --threads 8 & a=$!
$PY -u $A/refine_fix.py run --src refine_in --lane 1/2 --threads 8 & b=$!
wait $a; ra=$?; wait $b; rb=$?
$PY -u $A/refine_fix.py run --src refine_in_m --threads 12; rc=$?
echo "exit codes $ra $rb $rc"; $PY $A/refine_fix.py collect --src refine_in; $PY $A/refine_fix.py collect --src refine_in_m; echo "FIX CHAIN DONE $(date '+%F %T %Z')"
