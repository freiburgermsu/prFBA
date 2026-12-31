# CheckM2 rescore of the 39 adopted runs: result (2026-12-30; FMX added 2026-12-31, 12:00 AM CST)

MAG pipeline session. Plan: `PLAN.md` (committed 7356105 at 8:07 PM CST, before the first job).

## Verdict: no decision flip

Every one of the 283 stored CheckM2 outputs behind the 39 adopted runs was rerun with the recipe (sorted listing,
TensorFlow switches, L3 pin; `qc.run_checkm2`, 1c4c896). Fed into the pipeline's own decision functions, the
rescored numbers change no decision.

| What is decided | Decisions compared | Flips |
|---|---:|---:|
| F1, refine gate (accepted or rejected), every iteration of the 39 production sources | 1,695 | 0 |
| F2, keep_final and hq_final | 1,532 MAGs | 0 |
| F3, step-6 gate (accept or revert) | 711 | 0 |
| F4, pool outcome (POOLED_HQ, POOLED_MQ, FAILED_QC) | 262,941 clusters | 0 |
| F0, keep and HQ in each iteration's QC table (reported only) | 3,420 rows | 0 |

- **F4's count.** It counts every cluster of the 39 pools: 179,829 are NOT_ASSESSABLE (no QC bin), 83,105 are FAILED_QC
  and 7 are POOLED_MQ. 83,085 of them have a CheckM2 row.
- **Totals.** They are unchanged: 1,316 kept MAGs, 514 HQ, 7 pooled clusters, 0 pooled HQ.
- **No evaluability problem.** No MAG's F1 flipped, so no later iteration was "not evaluable".

Under the plan's outcome rule ("No flip in F1 to F4: report to Andrew with the per-output changes, and propose
replacing the stored numbers with the recipe's"), this report carries a proposal. Nothing has been stored or
re-finalized.

## The runs

- **Jobs.** 283, from 8:07 PM to 9:47 PM CST, with 8 threads each at nice 10:
  - FM: 66 jobs (5 slots); these include all 39 pool outputs.
  - FF: 217 jobs (4 slots, started after FF-P passed: `FFP.md`). All of them are iteration or step-6 outputs.
- **All 283 ended with rc 0.**
- **I2, protein files.** Byte-equal to the stored run's in all 283, so the same genes went in.
- **I1, input stamps.** All 205 stamped inputs match their stamps. The 78 pool and step-6 outputs have no stamp; I2
  covers them.
- **The recipe ran in every job.** Each output has its `checkm2_recipe.json`, and all 283 records agree:
  - recipe 1, with the same launcher (sha256 9c696d73) and L3 shim source (17cfc0c7);
  - `TF_ENABLE_ONEDNN_OPTS=0`, `ONEDNN_MAX_CPU_ISA=AVX2`, the shim in `LD_PRELOAD` pinned to 16,777,216 bytes;
  - rows sorted, and the row count equal to the report's.
- **The shim's effect is checked before each run.** `l3shim_library` refuses unless `getconf` reports its probe value
  under the shim. The record's `machine.l3_bytes` is the unpinned value by design: 33,554,432 on FF's 7950X,
  16,777,216 on FM.
- **Criterion 0 passed before any rescored number was read** (ced4e23, `c0.json`): fed the stored reports, the harness
  reproduces every stored decision of the 39 runs.

## What changes: values only

| | Rows compared | Rows changed | Outputs with a change |
|---|---:|---:|---:|
| Iteration QC | 3,420 | 64 | 46 of 205 |
| Step-6 QC | 711 | 15 | 13 of 39 |
| Pool QC | 83,085 | 88 | 31 of 39 |
| **All** | **87,216** | **167** | **90 of 283** |

- **Rows on one side only: 0.** The input folders hold 87,243 FASTAs. The 27 not compared are pool bins in which
  Prodigal called no gene, and CheckM2 writes no row for them on either side (`missing_rows.json`).
- **The changes are on both machines.** On iteration inputs, 43 of 1,978 rows changed on FF and 21 of 1,442 on FM, and
  every pool change was made on FM. This fits the sorted listing as the cause (it changes which genomes share a
  DIAMOND chunk), not the machine.
- **Largest absolute change per column** (`rescored.json`, `changes.max_abs_change`):
  - **completeness 4.69 and general completeness 4.69:** one pool bin of R2A_B_H2O (`greedy.0666`, 7.73 → 12.42),
    which is FAILED_QC either way;
  - **specific completeness 0.73;**
  - **contamination 0.19.**
- **On iteration rows,** within one model: general completeness at most 1.00, specific at most 0.71, contamination at
  most 0.19. Each is inside the gate's limits (completeness drop 2.0, contamination rise 1.0).
- **Model switches: 3 rows, all one MAG.** `R1_B_D1__maxbin2.Bin.022_sub` switches at iterations 0, 1 and 2 (specific ↔
  general). Its two models sit 3 to 4 points apart, so the switch moves the completeness that KEEP and HQ read by 2.8
  to 3.6 points. A switch like this is the way a future rescore could flip a decision.
- **12-28 reproduced exactly** (`../ff_parity/checkm2_sort_2026-12-28/RESULT.md`): R2A_C_D2's pool changes in 8 of
  4,010 bins, by at most 0.73 completeness, and R2_restored_D_shore's in 5 of 3,154, by at most 0.16. The manuscript
  cites the first figure, and it stands.

### Closest to a line

The changed values nearest a KEEP line (completeness 50, contamination 10) or an HQ line (90, 5). None crosses one.

| Output | MAG | Value | Stored → rescored | Line |
|---|---|---|---|---|
| R2_restored_D_shore iter0 | concoct.bin.012_sub | completeness | 50.10 → 50.33 | KEEP 50 (not kept either way: GUNC fails) |
| R1_B_D1 iter2 | maxbin2.Bin.022_sub | contamination | 5.17 → 5.19 | HQ 5 (completeness about 78 to 82: not HQ either way) |
| R1_B_D1 iter1 | maxbin2.Bin.022_sub | contamination | 5.23 → 5.21 | HQ 5 (same) |
| R2_restored_D_shore iter1 | maxbin2.Bin.053_sub | contamination | 6.02 → 5.99 | HQ 5 |
| R2A_A_D1 iter0 | concoct.bin.004 | contamination | 3.55 → 3.70 | HQ 5 |

Every other change is at least 1.33 points from a line. All rows are listed in `changed_rows.tsv`.

## What storing would change in the run tables

`stored_columns.py` traces each stored CheckM2 value to the report row it came from, the way `refine.py` and
`cluster_pool.py` build it, and applies the same rule to the rescored reports (`stored_columns_diff.tsv`).
- **How the summary is built:** the `_final` completeness is read under the model of the MAG's first iteration
  (`checkm2_model_0`), and a pool entry of a MAG copies the summary's `_final` columns.
- **All 1,532 summary rows and all 1,323 pool entries trace to a stored report.**

| File | Rows | Rows that would change |
|---|---:|---:|
| `final/refine_summary.tsv` | 1,532 | 23 (19 in a `_final` column: 16 kept MAGs, 6 of them HQ) |
| `pool/manifest.json` | 1,323 | 16 (all MAGs, 6 HQ; no pooled cluster) |

- **The largest change on a kept MAG is the model switch above.** `R1_B_D1__maxbin2.Bin.022_sub`'s `checkm2_model_0`
  goes from specific to general, and its final completeness from 81.28 to 78.51.
- **Otherwise:** final completeness changes by at most 0.75 (`R1_B_D2__metabat2.bin.037`, 95.00 → 95.75) and final
  contamination by at most 0.17 on a kept MAG.
- **Other files carry copies of these values:** each iteration's `qc.tsv`, `trajectory.tsv`, the gate records'
  details and the REPORT.md files.

## Added check FMX: FM reruns the 217 reports FF made

Declared in `FMX.md` (committed f58b2d4 at 9:59:24 PM CST, before the first FMX job at 9:59:30 PM). FF-P tested a pool
input, while FF's 217 reports come from iteration and step-6 inputs. Before proposing to store them, FM reruns every
one with the same frozen code, input and stamp. The pass criterion is byte-equal reports and protein files for all
217. It changes no criterion of the plan and does not touch the flip counts.

**Result: PASS (12:00 AM CST on 2026-12-31).** `fmx.json`; the `VALIDATED` file in this folder names it.

| FF's 217 reports, rerun on FM | Equal |
|---|---:|
| rc 0 and I1 passed (or no stamp) | 217 |
| `quality_report.tsv`, byte for byte | 217 |
| protein files, byte for byte | 217 |
| DIAMOND output (recorded, not a criterion) | 217 |

- **Run:** unit `magp-c2rescore-fmx`, 9:59 PM to 11:57 PM CST, 6 slots of 8 threads at nice 10. It exited by
  itself when its queue was empty.
- **What follows:** FF's 217 reports count as validated for storing, as they are. Option A or B below would store
  the 283 reports of the rescore unchanged: 66 made on FM, and 217 made on FF and reproduced on FM.

## Proposal for Andrew: how the recipe's numbers would be stored (Q4)

**Where the answers stand (12:00 AM CST on 2026-12-31).**
- **Storing:** Andrew, 10:39 PM CST to the sessions-review session: "4). ok, rescoring sounds good if justified". FMX
  is the justification for FF's reports; the verdict above is the justification for storing at all (no decision moves).
- **The method:** not answered yet. Option A writes into the 39 adopted folders, so it needs his explicit yes. The
  sessions-review session is putting the question to him as a plain yes or no. Nothing has been stored.

Each option below starts with the same code change, needed in any case. **It landed in commit 5e47360 (pushed
2026-12-30, full suite 1,635 passed, 1 skipped):**
- **QC reuse checks the recipe.** `qc_input_stamp.json` records inputs, not the recipe, so head code run into one of
  the 39 folders would otherwise have reused a stock CheckM2 output.
- **What it does:** reuse requires `checkm2_recipe.json` with `recipe == CHECKM2_RECIPE` beside the output
  (`qc.checkm2_recipe_state`).
  - A stock output that no record has used yet is rerun with the recipe.
  - Once a record has used it (an iteration's `gate.json`, `audit/audit.json`, `refine.json`, the pool's
    `manifest.json` or `cluster_qc.tsv`, step 6's `recruit/qc/gate.json`), the pipeline stops with
    `CheckM2RecipeError` instead of silently changing numbers a record was built from.
  - The same guard is in `run_qc`, `cluster_pool` and `recruit`, with 9 new tests.

**A. Store in place, keep the stock outputs beside them (recommended).**
1. **Swap the outputs.** For each of the 283 outputs, rename the stored `checkm2/` to `checkm2.stock_2026-12-30/`
   (nothing deleted), and put the rescored output, with its recipe record, in its place.
2. **Rebuild the tables that copy CheckM2 values, with the pipeline's own functions:** each `qc.tsv`, the step-6 QC
   table, `pool/cluster_qc.tsv`, `final/refine_summary.tsv`, `final/trajectory.tsv` and `pool/manifest.json`.
   - Every decision column (keep, hq, outcome, accepted) must come out byte-equal.
   - Only the CheckM2 value columns may differ, and only at the rows of `stored_columns_diff.tsv` and
     `changed_rows.tsv`.
   - The `gate.json` records stay as written: they record the decisions made, and F1 shows those decisions are the
     same.
3. **Re-pin `adopted.py`.** `final/refine_summary.tsv` and `pool/manifest.json` are two of its three pinned files, in
   23 and 16 rows. Make new reference manifests, rewrite the table with `make_table.py`, then `adopted verify`
   (1,316 / 514 / 7 / 0) and the tests.
4. **Declare a plan with these pass criteria before executing**, as for the cut-over.
- **What it touches:** it writes into `final/` and `iter*/qc/` of the 39 adopted folders, which this session otherwise
  never writes. It needs your explicit yes.
- **Why recommended:** your 12-29 decision was to sort "for the sake generating and storing reproducible numbers". With
  A, every stored number is reproducible on FM and FF.

**B. Side by side.**
- No run folder changes. A recipe table (the rescored values of all 87,216 rows) lives in this folder, and `adopted.py`
  serves it as the numbers to report.
- The cost: two sets of numbers live on, and the run folders keep the stock ones.

**C. Keep the stock numbers.**
- Report the recipe's effect as a known uncertainty: one MAG moves 2.8 points through a model switch; otherwise at most
  0.75 completeness and 0.19 contamination.
- The code change above still applies to every future run.

**In every option:**
- **GUNC values stay as stored.** Andrew answered "7) yes" at 10:51 PM CST to sorting GUNC's listing in the pipeline,
  like CheckM2's. New runs now sort it (`tools/gunc_sorted.py`, `qc.run_gunc`, 5e47360). Rescoring the GUNC values
  already stored would be a separate question (`../ff_parity/gunc_order_2026-12-30`).
- **Which reports A or B would store:** FF's 217 as they are (FMX passed), with FM's 66.

## Machines

- **CPU only.** CheckM2's Prodigal, DIAMOND and TensorFlow models have no GPU path in our stack.
- **FM:** 66 rescore jobs, then the 217 FMX jobs (6 slots of 8 threads). **FF:** 217 rescore jobs.
- **Units:** `magp-c2rescore` and `magp-c2rescore-ff` exited by themselves when their queues were empty. So did
  `magp-c2rescore-fmx`, at 11:57 PM CST. No rescore worker is left.

## Files

- `rescored.json`: the harness output (flips, counts, totals, per-output changes).
- `changed_rows.tsv`: every changed value, one line per output, MAG and column.
- `stored_columns.py`, `stored_columns_diff.tsv`: what storing would change in the run tables.
- `FMX.md`, `fmx.py`, `fmx.json`, `VALIDATED`: the added check and its verdict.
- `/mnt/hot/magp_checkm2_rescore_2026-12-30/`: the rescored outputs.
  - `jobs/<id>/out/`: the report, recipe record, `job.json` and logs of each job.
  - `fmx/<id>/`: FM's reruns.
