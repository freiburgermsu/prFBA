#!/usr/bin/env bash
# Pilot check of step 8's read pairs from the reads host (cluster_reads.py,
# tools/sparse_pairs_remote.py), on FM, where the pilot's raw reads are. A scratch copy of the
# pilot run's step-6/7 tables (runs/step8_reads_pilot/run) goes through the whole route; the
# pilot itself (runs/R2A_B_H2O.v2) is only read. Pass: step 8's pool and query text from the
# sparse pair equal the pilot's own (compare_pilot.py).
set -euo pipefail
cd "$(dirname "$0")/../../.."                      # ~/Documents/prFBA
PY=~/Documents/py_venv/bin/python
PIL=mag_pipeline/runs/R2A_B_H2O.v2
SCR=mag_pipeline/runs/step8_reads_pilot
OUT=mag_pipeline/analysis/step8_reads/files
mkdir -p "$SCR/run/recruit" "$SCR/run/fragments" "$OUT"
cp "$PIL/run.json" "$SCR/run/"
cp "$PIL"/recruit/{contig_assignments.tsv,read_assignments.parquet,summary.json} "$SCR/run/recruit/"
cp "$PIL"/fragments/{routing.tsv,summary.json,pool.json} "$SCR/run/fragments/"
echo "start $(date '+%F %T %Z')"
$PY -m mag_pipeline cluster-reads-job --run-dir "$SCR/run" --max-read-pairs 2000000
/usr/bin/time -v $PY mag_pipeline/tools/sparse_pairs_remote.py --job "$SCR/run/step8_reads/job" \
    --out "$SCR/run/step8_reads/sparse" 2> "$OUT/remote_time.txt"
$PY -m mag_pipeline cluster-reads-check --run-dir "$SCR/run"
$PY -m mag_pipeline cluster --run-dir "$SCR/run" --targets-list "$PIL/clusters/work/targets.tsv" \
    --reads1 "$SCR/run/step8_reads/sparse/sparse_1.fq.gz" --reads2 "$SCR/run/step8_reads/sparse/sparse_2.fq.gz" \
    --max-read-pairs 2000000 --stop-after pool --threads 4
$PY -m mag_pipeline cluster-reads-check --run-dir "$SCR/run" --after-pool
$PY mag_pipeline/analysis/step8_reads/compare_pilot.py "$PIL" "$SCR/run" "$OUT/pilot_compare.json"
cp "$SCR/run/step8_reads/job/job.json" "$OUT/job.json"
cp "$SCR/run/step8_reads/sparse/sparse.manifest.json" "$SCR"/run/step8_reads/check*.json "$OUT/"
echo "end $(date '+%F %T %Z')"
