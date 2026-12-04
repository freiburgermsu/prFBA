#!/usr/bin/env bash
# The step-6 pilot exactly as run on 2026-12-03 (FM, foreground, 4 threads, nice 10), from a frozen
# stand-in of the R2A_B_H2O refine run (the live run directory is only read). ~8 min in all.
# Rerun after the review fixes (steps 2-3 only): 4:20-4:26 PM CST, and with the final code at
# 4:38-4:44 PM CST (logs work/pilot_w5fix_*.log); both reruns agree row for row.
set -euo pipefail
cd /home/freiburger/Documents/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
W=mag_pipeline/validation/recruit_holdout/work
free -g | sed -n 1,2p
# 1. stand-in: clone-run + hard links of iterations 1..k + refine.finalize (compared with the source)
$PY -m mag_pipeline.validation.recruit_holdout.standin --src mag_pipeline/runs/R2A_B_H2O \
    --dst $W/standin
# 2. contig recruitment (DB build + classify), then the reads dry run on the first 100k unbinned pairs
#    (written to recruit/read_assignments.head100000.parquet and summary.json 'reads_head100000',
#    never to the canonical read_assignments.parquet that step 8 reads)
/usr/bin/time -v nice -n 10 $PY -m mag_pipeline recruit --run-dir $W/standin --threads 4 \
    > $W/pilot_contigs.log 2>&1
/usr/bin/time -v nice -n 10 $PY -m mag_pipeline recruit --run-dir $W/standin --no-contigs --reads \
    --reads-max-pairs 100000 --threads 4 > $W/pilot_reads.log 2>&1
# 3. held-out test (10%, seed 0) and the leave-MAG-out control for the 12 HQ/MQ MAGs
/usr/bin/time -v nice -n 10 $PY -m mag_pipeline.validation.recruit_holdout.holdout \
    --run-dir $W/standin --work $W/holdout --threads 4 > $W/pilot_holdout.log 2>&1
/usr/bin/time -v nice -n 10 $PY -m mag_pipeline.validation.recruit_holdout.holdout \
    --run-dir $W/standin --work $W/holdout --threads 4 --no-holdout --absent all \
    > $W/pilot_absent.log 2>&1
# not run here: recruit-qc (CheckM2 + GUNC at 16 threads; see run_recruit.sh STAGES=qc)
