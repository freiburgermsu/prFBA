#!/usr/bin/env bash
# Production steps 6-7 on runs/R2A_B_H2O.v2 (orchestrator, 2026-12-03/04 CST), from a frozen code
# snapshot, as systemd user units. The driver (pipeline.py) does the bookkeeping in
# runs/R2A_B_H2O.v2/pipeline.json and logs/<stage>.log.
#
# Plan (pipeline run --adopt):
#   refine          skip (adopted: run by hand at 4:32-6:39 PM CST, unit magp-refine-v2)
#   checkm1-final   skip (adopted: final/qc/checkm1/qa.tsv)
#   checkm1-fixed   RUN: the driver cannot adopt it (it lists no output, because it may
#                   legitimately score nothing). Its last step is refine.finalize, so this rerun
#                   also rewrites final/ with the merged finalize (audit_status on the
#                   MINORITY_ANCHOR / IDENTITY_CONFLICT MAGs, _meta.code) before recruit stamps
#                   final/selection.json. The CheckM1 fixed-marker numbers of 6:39 PM CST should
#                   come back unchanged (same bins, same marker sets).
#   recruit         RUN, contigs and the whole unbinned read pool (--reads)
#   recruit-qc      RUN (CheckM2 + GUNC of the MAGs that gained contigs)
#   -- gate check:  this script stops (exit 3) unless recruit-qc's gate describes the contig
#                   table (`pipeline gate-check`, state 'applied'). Since 2026-12-04 recruit-qc
#                   gates recruit/contig_assignments.tsv itself: the RECRUITED rows of a reverted
#                   MAG become GATE_REVERTED and fragments / cluster pool them (MAG basis
#                   final/bins + recruit/bins_gated), so reverted MAGs no longer stop the run.
#                   The gate.json of 2:52 AM CST predates that change ('legacy'): regate once,
#                   from a snapshot of the new code, before part 2:
#                     cd $SNAP && GIT_OPTIONAL_LOCKS=0 $PY -m mag_pipeline pipeline run \
#                       --run-dir $RUN --only recruit-qc --threads 8
#                   (it reuses the CheckM2/GUNC outputs: the recruit-qc stage took 2 s in the
#                   driver replay of 9:36 AM CST, plus the driver's start). Part 2 then runs
#                   from that snapshot: the earlier snapshot's fragments.py refuses the gated
#                   table (unknown step-6 status GATE_REVERTED). The pipeline itself refuses
#                   fragments and cluster on a legacy, stale or incomplete gate, and on a
#                   missing one unless --allow-ungated-recruit (PlanRefused).
#   fragments       RUN only with UNTIL=fragments (--skip-reads: DESIGN 8.3)
# cluster (steps 8-9) is NOT run here: it waits for the cluster-rule decision (TUNING.md) and
# runs on a read subsample (--args 'cluster=--max-read-pairs N'), because mapping the whole
# unbinned read pool against the 41.9 Gbp REFDB is too big for FM (runs/ORCHESTRATOR_TODO.md).
#
# Two launches from ONE snapshot (FM capacity review, 2026-12-04): part 1 (UNTIL=recruit-qc,
# the default) now; part 2 (UNTIL=fragments) only after the tuning run's tune3 map has started
# and MemAvailable >= 80 GiB (fragments has no driver memory wait: its own guard fails fast
# below 69.2 GB before E1 and 78 GB before E2; a relaunch from the same snapshot skips finished
# stages and reuses a finished E1). Relaunch only from the same SNAP: fragments' E2 key and the
# REFDB stamp carry the code tree's path (the MAGP_GTDB_SKANI_DB setenv pins the E2 DB path).
# Launch a COPY of this file kept in the snapshot's top directory (runs/ inside a snapshot is a
# link to the live runs/, and bash reads a script while it runs):
#   cp -p runs/prod_v2_steps6to7.sh runs/code_snapshots/<tag>/
#   systemd-run --user --unit magp-prod-v2 --collect -p LimitNOFILE=1048576 \
#     -p MemoryMax=48G -p MemorySwapMax=0 -p CPUWeight=50 --nice=10 \
#     --setenv=SNAP=<snapshot prFBA> --setenv=THREADS=8 --setenv=UNTIL=recruit-qc \
#     --setenv=MAGP_GTDB_SKANI_DB=/home/freiburger/Documents/prFBA/skani_db/skani_gtdb_r226-v0.3 \
#     --setenv=GIT_OPTIONAL_LOCKS=0 --working-directory=<snapshot prFBA> \
#     bash runs/code_snapshots/<tag>/prod_v2_steps6to7.sh
# (part 2: unit magp-prod-v2-frag, UNTIL=fragments; the same SNAP and copy.) If a unit dies
# inside checkm1-fixed, check that final/bins holds 28 FASTAs before relaunching; if not, run
# `python -m mag_pipeline refine --run-dir <run> --report-only` from the snapshot first.
# Never run recruit by hand into this run dir, and never delete pipeline.json (OUTPUTS['recruit']
# is summary.json, written before the read pool: --adopt could then skip the read table).
set -euo pipefail
SNAP=${SNAP:?set SNAP to the code snapshot prFBA directory}
RUN=/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2
PY=/home/freiburger/Documents/py_venv/bin/python
THREADS=${THREADS:-8}
UNTIL=${UNTIL:-recruit-qc}
case "$UNTIL" in
  recruit-qc|fragments) ;;
  *) echo "UNTIL must be recruit-qc or fragments, not $UNTIL" >&2; exit 2 ;;
esac
cd "$SNAP"
echo "[magp-prod-v2 $(date '+%F %T %Z')] code $SNAP, run $RUN, threads $THREADS, until $UNTIL"
"$PY" -m mag_pipeline pipeline run --run-dir "$RUN" --adopt --until recruit-qc --dry-run \
    --threads "$THREADS"
"$PY" -m mag_pipeline pipeline run --run-dir "$RUN" --adopt --until recruit-qc \
    --threads "$THREADS"
# recruit-qc's gate must describe the contig table (state 'applied'); reverted MAGs are fine now
"$PY" -m mag_pipeline pipeline gate-check --run-dir "$RUN" || {
  echo "recruit-qc's gate does not describe recruit/contig_assignments.tsv (above): regate first:" \
       "cd $SNAP && GIT_OPTIONAL_LOCKS=0 $PY -m mag_pipeline pipeline run --run-dir $RUN" \
       "--only recruit-qc --threads $THREADS" >&2
  exit 3; }
if [ "$UNTIL" = fragments ]; then
  "$PY" -m mag_pipeline pipeline run --run-dir "$RUN" --adopt --until fragments --dry-run \
      --threads "$THREADS"
  "$PY" -m mag_pipeline pipeline run --run-dir "$RUN" --adopt --until fragments \
      --threads "$THREADS"
fi
echo "[magp-prod-v2 $(date '+%F %T %Z')] done (until $UNTIL)"
