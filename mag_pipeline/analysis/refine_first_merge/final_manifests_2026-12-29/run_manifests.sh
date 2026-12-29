#!/bin/bash
# sha256 manifests of the 38 finished refine-first merged runs (2026-12-29, after the queue ended 7:14 AM CST), before
# any after-lanes change (read-tie rerun) rewrites part of them. Per sample: the run folder (its symlinked step-8
# folders walked) and the two step-8 folders the run folder does not link (ch_search, reads_route).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PY=/home/freiburger/Documents/py_venv/bin/python
HM=$HERE/../hash_manifest.py
RUNS=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf
one() {
  s=$1; r=$RUNS/$s.rf_merged; h=/mnt/hot/magp_rf/$s.rf_merged
  [ -d "$h" ] || h=$(readlink -f "$r/pool" | xargs dirname)
  nice -n 10 $PY $HM "$r" "$HERE/$s.tsv.gz" || echo "FAILED $s run"
  for d in ch_search reads_route; do
    [ -d "$h/$d" ] && { nice -n 10 $PY $HM "$h/$d" "$HERE/${s}_hot_$d.tsv.gz" || echo "FAILED $s $d"; }
  done
  echo "done $s $(date '+%H:%M:%S')"
}
export -f one; export PY HM HERE RUNS
cut -f1 $RUNS/queue_2026-12-28/list.tsv | grep -v '^#' | xargs -P 12 -I{} bash -c 'one {}'
echo "ALL DONE $(date '+%F %T %Z')"
