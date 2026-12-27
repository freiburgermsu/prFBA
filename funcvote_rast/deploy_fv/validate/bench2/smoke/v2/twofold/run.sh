#!/bin/bash
# two folds in one stage-2 run (fold 1 stride sample + fold 4 targeted), both conditions, one at a time
V=/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2
cd $V/../../code
for c in without with; do
  /usr/bin/time -v nice -n 10 $HOME/Documents/py_venv/bin/python -B -W ignore stage2_ec.py --cond $c --depth 100 --sel-root $V/twofold/sel \
     --out $V/twofold/s2_$c --workers 4 --limit-md5s $V/twofold/md5s.txt > $V/twofold/s2_$c.log 2>&1
  echo "$c rc=$?" >> $V/twofold/DONE
done
