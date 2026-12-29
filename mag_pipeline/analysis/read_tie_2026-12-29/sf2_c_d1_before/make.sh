#!/bin/bash
# Step 4 of the read-tie plan: SF2_C_D1's run is production's (salterns_all/SF2_C_D1.combined_031), which has no final
# manifest; this records its state before the read-tie rule writes into it (same tool as the merged runs' manifests).
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
PY=/home/freiburger/Documents/py_venv/bin/python
HM=$HERE/../../refine_first_merge/hash_manifest.py
nice -n 10 $PY $HM /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all/SF2_C_D1.combined_031 "$HERE/SF2_C_D1.tsv.gz"
for d in ch_search reads_route; do
  [ -d /mnt/hot/magp_runs/SF2_C_D1/$d ] && nice -n 10 $PY $HM /mnt/hot/magp_runs/SF2_C_D1/$d "$HERE/SF2_C_D1_hot_$d.tsv.gz"
done
echo "ALL DONE $(date '+%F %T %Z')"
