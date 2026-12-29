#!/bin/bash
# E4 of the read-tie plan, full form: re-hash every merged run after the read-tie rerun, the same way as
# refine_first_merge/final_manifests_2026-12-29/run_manifests.sh, into after_manifests/; compare_manifests.py then
# checks that only the read-tie files changed.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
PY=/home/freiburger/Documents/py_venv/bin/python
HM=$HERE/../refine_first_merge/hash_manifest.py
RUNS=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf
OUTD=$HERE/after_manifests
mkdir -p "$OUTD"
one() {
  s=$1; r=$RUNS/$s.rf_merged; h=/mnt/hot/magp_rf/$s.rf_merged
  [ -d "$h" ] || h=$(readlink -f "$r/pool" | xargs dirname)
  nice -n 10 $PY $HM "$r" "$OUTD/$s.tsv.gz" || echo "FAILED $s run"
  for d in ch_search reads_route; do
    [ -d "$h/$d" ] && { nice -n 10 $PY $HM "$h/$d" "$OUTD/${s}_hot_$d.tsv.gz" || echo "FAILED $s $d"; }
  done
  echo "done $s $(date '+%H:%M:%S')"
}
export -f one; export PY HM OUTD RUNS
cut -f1 $RUNS/queue_2026-12-28/list.tsv | grep -v '^#' | xargs -P 12 -I{} bash -c 'one {}'
echo "ALL DONE $(date '+%F %T %Z')"
