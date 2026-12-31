# Rescoring the 39 adopted runs' CheckM2 outputs with the recipe: a measurement (declared 2026-12-30, committed 7356105 at 8:07 PM CST, before the first job started at 8:07:32 PM)

## Why

On 2026-12-30 (~7:07 PM CST) Andrew approved the MAG pipeline follow-ups ("7) yes proceed."). They include adopting
the L3 fix and "whether to rerun stored samples with it". The recipe is now in `qc.run_checkm2` (1c4c896).

`INVENTORY.md` shows that all 283 stored CheckM2 outputs behind the 39 adopted runs were made on FM with the stock
launcher. The L3 pin and the TensorFlow switches change nothing on FM. The sorted listing can change a number: by up
to 0.73 completeness in the 12-28 tests, against gate limits of 1.0 contamination and 2.0 completeness. This step
measures what the recipe would change in those 283 outputs, and whether any decision would change.

It is a measurement only:
- Nothing is written into any run folder.
- No stored number is replaced.
- Nothing is re-finalized.
- What to do with the result is Andrew's decision.

## What is rerun

Every one of the 283 outputs is rerun with `qc.run_checkm2`, from the frozen code snapshot
`runs/code_snapshots/rescore_2026-12-30` (1c4c896 or later; same `qc.py`), with 8 threads (as stored) and nice 10. Each
rerun uses the input folder of the stored run:
- iteration QC: `<iteration>/qc/input`;
- step-6 QC: `recruit/qc/input`;
- pool QC: `pool/cluster_bins`.

Outputs go to new folders: `/mnt/hot/magp_checkm2_rescore_2026-12-30/<sample>/<stage>/checkm2` on FM, and the same
layout under FF's `~/fm_mirror/home/` for FF's share.

**The refine loop is not replayed.** Its audits, selections and contig removals are not rerun; only CheckM2 is.
GUNC and CheckM1 stay at their stored values in every decision below.

## Input identity (I), checked for every job

- I1, before the run: an iteration QC input must match its stamp (`qc_input_stamp.json`). It must hold the same MAG
  list, and each file's sha256 must equal the stamp's.
- I2, after the run: every rescore's `out/protein_files` must be byte-equal to the stored run's, with the same file
  set. Prodigal is deterministic, so this proves the same genes went in. Any change in a number then comes from
  DIAMOND chunk order, so no stock control arm is needed.

A job that fails I1 or I2 is left out of the flip counts and reported by name.

## Criterion 0: the harness reproduces every stored decision

`harness.py` counts decisions with the pipeline's own functions:
- `qc.qc_rows` for per-iteration keep/HQ;
- `qc.gate` for refine gates and the step-6 gate;
- `qc.checkm1_floor` for keep_final and hq_final;
- `cluster_pool.outcome` for pool outcomes.

Fed the stored tables, it must reproduce all of these:
- C0a. Every refine gate decision in every stored `iter<k>/gate.json` of the 39 production sources: accepted or not,
  against the stored accepted iteration. It replays the accepted iteration per MAG from k = 1 upward.
- C0b. `keep_final` and `hq_final` of every row of the 39 adopted `final/refine_summary.tsv`. Each comes from the QC row
  at the MAG's accepted iteration (`final/selection.json`) and the final CheckM1, through `checkm1_floor`.
- C0c. Every step-6 verdict in the 39 adopted `recruit` gate records. It uses `qc.gate`, with the final-iteration row as
  "before" and the step-6 QC row as "after".
- C0d. Every pool outcome in the 39 adopted `pool/cluster_qc.tsv` files, from `qc_rows` on the pool QC and
  `cluster_pool.outcome`.
- C0e. The totals in `../refine_first_merge/per_sample_totals/per_sample_totals.json`: 1,316 kept MAGs, 514 HQ, and the
  pooled and pooled-HQ counts.

If C0 fails anywhere, the harness is fixed, not the criterion. No rescored number is read until C0 passes, and the fix
is recorded.

## What is counted

**Per output:** rows are compared by Name, as sets. Rows on one side only must not occur. For each row, the change in
completeness (general and specific), contamination, and the model used.

**Decision flips.** The rescored numbers replace only the CheckM2 columns. Both sides of every gate use rescored rows.
- F1: refine gate accepted ↔ rejected.
- F2: keep_final or hq_final. With them, the kept MAG and HQ totals.
- F3: step-6 gate accept ↔ revert.
- F4: pool outcome (POOLED_HQ, POOLED_MQ, FAILED_QC).
- F0, reported only: keep and HQ in each iteration's QC table.

Once a MAG's F1 flips at iteration k, the loop would have taken another path. Its later iterations, keep_final and
step-6 gate are then reported as not evaluable, and counted as affected by the flip.

## Outcome rule

- **No flip in F1 to F4:** report to Andrew with the per-output changes, and propose replacing the stored numbers with
  the recipe's. How they would be stored is part of the proposal.
- **Any flip:** stop, and list each flip for Andrew with its numbers. Nothing is stored or re-finalized: that would
  change the 1,316 / 514 totals.

## FF's share

FF takes jobs only after FF-P passes.

**FF-P:** `qc.run_checkm2` on R2_B_H2O's 594 pool bins, on FM and on FF. This input is 3 DIAMOND chunks of 250 genomes,
and the pool's query tables are larger than the 18-MAG input of I1/I2 (1c4c896). Pass: byte-equal reports and
byte-equal DIAMOND output. If FF-P fails, every job runs on FM.

## Machines and limits

- CPU only: CheckM2's Prodigal, DIAMOND and TensorFlow models have no GPU path in our stack.
- FM: at most 5 jobs of 8 threads, while at least 20 GB stays free.
- FF: at most 4 jobs of 8 threads (FF may use all 32).
- One `systemd-run --user` unit per machine, which exits when its queue is empty.
- prfba-80, whose studies share FM, is told before the start.

## Hazard recorded here (for the cut-over plan)

QC stamps record inputs, not the recipe. Head code run into any of the 39 run folders would therefore reuse their
stock CheckM2 outputs and gate recipe numbers against them. So no refine, step-6 or pool relaunch goes into those
folders with head code until Andrew decides whether the stored numbers are replaced.
