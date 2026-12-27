#!/bin/bash
# stage-2 smokes after the review fixes, one at a time (each parent ~8 GB, 4 workers)
B=/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2
cd $B/code
PY="$HOME/Documents/py_venv/bin/python"
run() {  # name cond depth selroot md5s
  /usr/bin/time -v nice -n 10 $PY -B -W ignore stage2_ec.py --cond $2 --depth $3 --sel-root $4 --out $B/smoke/v2/s2/$1 \
      --workers 4 --limit-md5s $5 > $B/smoke/v2/s2/$1.log 2>&1
  echo "$1 rc=$?" >> $B/smoke/v2/s2/DONE
}
run f1_d100_without without 100 $B/smoke/v2/sel $B/smoke/s2/md5s_f1.txt
run f1_d100_with    with    100 $B/smoke/v2/sel $B/smoke/s2/md5s_f1.txt
run f4t_d100_without without 100 $B/smoke/v2/targeted/sel $B/smoke/s2/md5s_f4t.txt
run f4t_d100_with    with    100 $B/smoke/v2/targeted/sel $B/smoke/s2/md5s_f4t.txt
run f1_d200_without without 200 $B/smoke/v2/sel $B/smoke/s2/md5s_f1.txt
run f1_d200_with    with    200 $B/smoke/v2/sel $B/smoke/s2/md5s_f1.txt
echo ALL >> $B/smoke/v2/s2/DONE
