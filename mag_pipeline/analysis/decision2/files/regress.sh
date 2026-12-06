#!/bin/bash
# Decision 2 route regression on FM (2026-12-05): export the pilot's read job into a scratch copy of recruit/, run
# tools/reads_job_remote.py with the CPU backend (the backend of the pilot's own run), import, and compare the
# parquet with the pilot's read_assignments.parquet. Writes only under /mnt/warm/magp_gpu_gate/regress.
set -euo pipefail
cd /home/freiburger/Documents/prFBA
G=/mnt/warm/magp_gpu_gate/regress
RUN=mag_pipeline/runs/R2A_B_H2O.v2
PY=$HOME/Documents/py_venv/bin/python
echo "[$(date '+%F %T %Z')] export"
$PY -m mag_pipeline recruit-reads-job --run-dir $RUN --out-dir $G/recruit --threads 8
echo "[$(date '+%F %T %Z')] remote (cpu)"
MM=$($PY -c "import sys; sys.path.insert(0,'.'); from mag_pipeline import common as C; print(C.MINIMAP2)")
nice -n 10 $PY mag_pipeline/tools/reads_job_remote.py --job $G/recruit/reads/job --db $G/recruit/db --out $G/remote \
  --code /home/freiburger/Documents/prFBA --minimap2 $MM --python $PY --backend cpu --threads 8
echo "[$(date '+%F %T %Z')] import"
$PY -m mag_pipeline recruit-import-reads --run-dir $RUN --out-dir $G/recruit --calls $G/remote/reads_all --threads 8
echo "[$(date '+%F %T %Z')] compare"
$PY - <<'PY'
import pyarrow.parquet as pq, json
a = pq.read_table("/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2/recruit/read_assignments.parquet")
b = pq.read_table("/mnt/warm/magp_gpu_gate/regress/recruit/read_assignments.parquet")
cols = ["read_ordinal", "mag", "identity", "tier", "status"]
same = a.select(cols).equals(b.select(cols))
s0 = json.load(open("/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2/recruit/summary.json"))["reads"]
s1 = json.load(open("/mnt/warm/magp_gpu_gate/regress/recruit/summary.json"))["reads"]
res = dict(rows=(a.num_rows, b.num_rows), tables_equal=same, by_status_equal=s0["by_status"] == s1["by_status"],
           recruited_by_mag_equal=s0["recruited_by_mag"] == s1["recruited_by_mag"],
           mask_equal=s0["pool_mask_sha256"] == s1["pool_mask_sha256"])
json.dump(res, open("/mnt/warm/magp_gpu_gate/regress/regress_result.json", "w"), indent=1)
print(res)
assert all(v for k, v in res.items() if k != "rows")
PY
echo "[$(date '+%F %T %Z')] PASS"
