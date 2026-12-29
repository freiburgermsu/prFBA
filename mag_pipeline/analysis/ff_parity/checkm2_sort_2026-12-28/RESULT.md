# CheckM2 parity between FM and FF: result

Tests run 2026-12-28 by the MAG pipeline session: the first from 9:21 to 9:52 PM CST, the replication from 9:54 to 10:15 PM, step 6's call from 10:22 to 10:31 PM and its diagnostics until 10:56 PM.
Criteria: `VALIDATION_CRITERIA.md`, committed at 9:21 PM (31cfbbb) before any arm ran.
Replication: `VALIDATION_CRITERIA_REPLICATION.md`, committed at 9:53 PM (484b988) before it ran.
Step 6's call: `VALIDATION_CRITERIA_STEP6.md`, committed at 10:22 PM (001d4bb) before it ran.

## Update 2026-12-29 (1:32 AM CST): step 6's difference explained and fixed

See `../diamond_ff_2026-12-29/RESULT.md`.
- **Cause.** DIAMOND picks its seed search from the CPU's L3 cache size: 16 MB on FM, 32 MB on FF. That changes the search for query tables of exactly 32 MB, which covers the step-6 call below.
- **Fix.** Pinning the L3 value DIAMOND sees to FM's 16 MB, together with this note's recipe, gives FM's step-6 report and DIAMOND file on FF (E1); on FM it changes nothing.
- **What is superseded.** The bottom line below, written before that test, still says step 6 differs on FF. That is now true only without the pin.

## Bottom line

**CheckM2 cannot move to FF for work that must match FM's numbers:** the pinned refine-first lanes, and anything compared with production.
- **Pool QC (many small bins).** The recipe gives FF exactly FM's numbers; replication passed.
- **Step 6's call (one sample's 18 MAGs, one DIAMOND chunk).** FF still differs from FM with the recipe (S-C FAIL): DIAMOND returns different hits on FF from the same protein files, in the same order, at 1 thread as at 8. The cause is not found. This is one sample; whether other MAG-sized chunks differ is untested.
- **FF reproduces itself on step 6's call.** Its stock run, its recipe run, a 1-thread run and a run with FM's libm all give the same values on this sample. So a project run wholly on FF with the recipe (which removes the listing-order dependence on any machine) should be self-consistent, as far as tested; the constraint is not to mix FF's and FM's CheckM2 numbers in one result.
- **So the FF split stays as it is:** CheckM2 and GUNC on FM.
- **What the recipe does fix** is FM's own dependence on the file system: with it, FM's two file systems gave the same values on all three inputs (byte-equal reports except for row order). Whether to adopt it for that reason alone is Andrew's call.

## Verdict

**First test, as declared: criteria 1 to 3 FAIL and criterion 4 passes.** So this test does not call the recipe machine-independent.
- "Equal" was declared as a byte-equal `quality_report.tsv`.
- Every failing pair holds the same 3,154 rows with identical values, in a different order.

The declared bar could not have been met, even by FM against itself:
- CheckM2 collects its per-genome results from worker processes through multiprocessing queues (`predictQuality.py` lines 379 to 449). So the row order follows the order in which workers finish.
- Two stock runs on FM's /mnt/hot already differ in row order only: the gate sample's `.rf_merged` and `.rf_splitcheck`.
- The pipeline reads the report by Name (`qc.parse_checkm2`), so row order never reaches a table.

The verdict stands as declared. The replication on a second sample declared "same rows" as its bar before it ran.

**Replication (R2A_C_D2, 4,011 bins, 17 chunks), 9:54 to 10:15 PM: both criteria PASS.** On this sample the recipe is machine-independent:
- FF and FM give the same rows (all 4,010 bins with values, every value equal);
- FM's two file systems give the same rows;
- the 17 DIAMOND chunk files are byte-equal in both pairs.

**Step 6's call (gate sample, 18 MAGs, one DIAMOND chunk), 10:22 to 10:31 PM: S-L PASS, S-C FAIL.**
- FM on its two file systems gives the same rows and a byte-equal DIAMOND file.
- FF with the recipe differs from FM in 11 of the 18 rows and in 248 of 32,698 DIAMOND lines.
  - By column: Completeness_Specific in all 11 rows, Completeness_General and Contamination in 5 each (contamination by up to 0.46, completeness by up to 0.65).
  - In the two values the pipeline uses (the completeness of the model CheckM2 chose, and contamination): 8 of the 18 MAGs, the same 8 as between the stock runs.
- FF's recipe run gives exactly the values of FF's own stock run (`.rf_ffcheck`): every column of every row. This pair was compared after the result (`result_step6_addendum.json`); S3's DIAMOND file had been deleted by then, so the equality is shown on the reports only.
- The stock runs themselves differ in 12 of the 18 rows (8 in the used values). The criteria's background line, "4 of the 18 reports differ", was read off the first hunk of a truncated diff and was wrong. So the recipe does not make FF worse: it only removes one Completeness_Specific difference on FM's side (S1 against FM stock, below).
- Guard deviation: FF's arm was started with a 30 GB memory guard, not the declared 75 GB; FF had 88 GB available, so the declared guard would also have passed.

## First test: results

Input: the gate sample's pool bins (3,154 bins, 13 DIAMOND chunks of 250). Same command as the pipeline (8 threads, `--allmodels`).
The recipe: every directory listing sorted (`checkm2_sorted.py`), plus `TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2`.

| Pair | What it tests | Bytes equal | Same rows | Bins differing | Largest difference | DIAMOND chunk files equal |
|---|---|---|---|---|---|---|
| A1 / A2 | listing sorted, FM /mnt/hot vs FM / (criterion 1) | no | **yes** | 0 | 0 | 13 of 13 |
| B2 / A3 | recipe, FF vs FM (criterion 2) | no | **yes** | 0 | 0 | 13 of 13 |
| A3 / A1 | the TensorFlow switches on FM (criterion 3) | no | **yes** | 0 | 0 | 13 of 13 |
| A0 / FM stock | stock, FM / vs FM /mnt/hot (positive control) | no | no | 3 | completeness 0.16 (general model 0.37) | 0 of 13 (no chunk holds the same genomes) |
| B1 / A1 | listing sorted only, FF vs FM | no | no | 1 | completeness 0.01 (`greedy.0138`, specific model 4.27 vs 4.28) | 13 of 13 |
| FF stock / FM stock | the known difference | no | no | 7 | completeness 0.11 (general model 1.38) | 0 of 13 |
| A1 / FM stock | sorted vs production's numbers | no | no | 5 | completeness 0.16 (general 0.29, specific 0.11) | 0 of 13 |

"Largest difference" is for the completeness of the model CheckM2 used, unless a model is named. Contamination did not change in any pair, and no bin changed model.

Criterion 4 passes. The per-chunk genome sets of all five sorted arms (A1, A2, A3, B1, B2) are equal, and all 13 differ from FM's stock chunks. So the patch took effect on both machines.

## Replication: results

Input: R2A_C_D2's pool bins (4,011 bins; CheckM2 skips `R2A_C_D2__greedy.3275`, whose protein file is empty, in every arm and in the lane's stock run, so each report has 4,010 rows). Every arm used the recipe.

| Pair | What it tests | Same rows | Bins differing | DIAMOND chunk files equal |
|---|---|---|---|---|
| R1 / R2 | FM /mnt/hot vs FM / (R-L) | **yes** (bytes differ in row order) | 0 | 17 of 17 |
| R3 / R1 | FF vs FM (R-C) | **yes** (bytes differ in row order) | 0 | 17 of 17 |
| R1 / lane's stock report | the recipe vs production's settings | no | 8 | 0 of 17 (no chunk holds the same genomes) |

Against the lane's stock report, the recipe changes 8 of 4,010 bins:
- completeness of the model used by at most 0.73 points (specific model 0.73, general model 0.28);
- contamination and model unchanged;
- no KEEP or HQ crossing.

Times: R1 10.4 min and R2 10.3 min on FM, R3 6.7 min on FF (with four FF lanes running there).

## Step 6's call: results

| Report | Contamination rise, `maxbin2.Bin.024` | `rf.cc1000_Q.cc.77` | `metabat2.bin.015` | MAGs reverted by the gate |
|---|---|---|---|---|
| FM stock (production), S1 and S2 (recipe, FM) | +2.20 | +1.31 | +19.33 | the same 4 |
| FF stock and S3 (recipe, FF) | +1.74 | +1.05 | +19.54 | the same 4 |

The gate reverts at a contamination rise above 1.0 or a completeness drop above 2.0. No decision changes in this sample, but `rf.cc1000_Q.cc.77` comes within 0.05 of the limit on FF, so a decision can flip elsewhere.

**Diagnostics** (after the verdict, not criteria; `result_step6_diagnostics.json`):
- The 18 protein files that Prodigal writes are byte-equal on FM and FF.
- With 1 thread instead of 8, each machine reproduces its own 8-thread result exactly, and FM and FF still differ by the same 248 DIAMOND lines.
- FF run with FM's `libm.so.6` (glibc 2.39-0ubuntu8.12; FF's own is 8.14) gives FF's result unchanged.
- The DIAMOND 2.1.11 binary has only SSE4.1 and AVX2 code paths, and both CPUs take AVX2.

Untested candidates are machine properties that DIAMOND reads itself, such as the number of CPUs (64 on FM against 32 on FF) or the memory size, or differences in the CPUs' instruction behavior.
Pool bins, by contrast, gave byte-equal DIAMOND files on both machines (30 chunks over two samples). Whatever differs shows up on MAG-sized genomes and not on the small pool bins.

## What this shows

1. **The listing order is the main cause, even on FM alone.**
   - Stock CheckM2 run on FM's / (A0) and on FM's /mnt/hot (production) builds different chunks, and 3 bins change.
   - With the listing sorted (A1, A2), both file systems build the same chunks, the DIAMOND output is byte-equal, and every value matches.
   - Production is consistent today only because every refine-first lane writes its pool on /mnt/hot. ext4 orders a directory by a hash of the file names that is seeded per file system, so the same names in another folder of the same file system come out in the same order.
2. **DIAMOND is machine-independent on pool bins, but not on step 6's MAGs.** Given the same chunks of pool bins, every DIAMOND result file is byte-equal between FF's 7950X and FM's 3970X (13 chunks here, 17 in the replication). On the gate sample's 18 step-6 MAGs it is not (above; one sample).
3. **The rest is TensorFlow.**
   - With the listing sorted but TensorFlow left as is, FF differs from FM in one bin by 0.01: the same bin and values as in the 1:56 PM test.
   - On FF's Zen 4, TensorFlow 2.17 turns on its oneDNN custom operations by default and oneDNN runs at AVX-512. On FM's Zen 2 neither happens: oneDNN runs at AVX2 (checked with `ONEDNN_VERBOSE=1` at 9:19 PM).
   - With `TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2`, FF gives FM's values exactly (B2 = A3), and the switches change nothing on FM (A3 = A1).
4. **Cost against production's numbers (for Andrew's decision).**
   - Sorting changes 5 of 3,154 bins of the gate sample by at most 0.16 completeness points (general model 0.29, specific 0.11), and 8 of 4,010 bins of R2A_C_D2 by at most 0.73. Contamination does not change in either.
   - No bin crosses KEEP (completeness >= 50, contamination < 10) or HQ (>= 90, < 5).
   - On step 6's 18 MAGs the recipe changes 1 row against FM stock: Completeness_Specific by 0.07, a value the pipeline does not use there (the general model was chosen). The DIAMOND file is not byte-equal to stock's, because sorting changes the order of the genomes inside the chunk. The recipe changes none of step 6's gate decisions on the gate sample.
   - GUNC is not part of these tests: it was equal between FM and FF in the first FF check.

**Times:** FM arms took 7.5 to 8.3 min each, with FM's load at about 58 on 64 threads. FF arms took 4.4 to 4.6 min. CheckM2 has no GPU path; every arm ran on CPU.

## What adopting the recipe would mean (Andrew's decision)

- **Change.** `qc.run_checkm2` would call CheckM2 through a sorted listing (this folder's wrapper, or a sort at `fileManager.py:182` and the two other listings) and set `TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2` on every machine.
- **Gain.** It removes CheckM2's hidden dependence on the file system: today two FM file systems give different numbers (A0), and only the fact that every pool is written on /mnt/hot keeps production consistent. Pool QC alone could also run on FF, but step 6's call could not, so FF still cannot run whole lanes that must match FM.
- **Cost.**
  - Numbers made the new way differ slightly from those already in production (above: 5 of 3,154 and 8 of 4,010 bins, at most 0.73 points, no threshold crossed). Mixing old and new runs would need either a CheckM2 rerun of the old ones (about 8 min per sample on FM) or acceptance of differences of that size.
  - It is not proposed for the running refine-first lanes, which are pinned.

## For jobs coming FF's way (Andrew's decision)

- **One machine per project for CheckM2.** A new project whose CheckM2 runs all happen on FF (or all on FM) is consistent with itself, as far as tested; only mixing the two in one result breaks it. With the recipe, pool QC is also independent of the folder a project writes to.
- **Find the DIAMOND difference.** Untested candidates are listed above (CPU count, memory size, the CPUs' instruction behavior). Each takes a few small DIAMOND runs on the 18 step-6 MAGs. If one of them explains it, a setting could make FF match FM for MAGs too.
- **Adopt the recipe**, as above, for FM's file-system robustness; it is compatible with either option.

## Records (this folder)

- `VALIDATION_CRITERIA.md`, `VALIDATION_CRITERIA_REPLICATION.md` and `VALIDATION_CRITERIA_STEP6.md`: the declared criteria.
- Scripts:
  - `checkm2_sorted.py`, the wrapper;
  - `run_arm.sh` and `run_machine.sh`, the arm runners;
  - `compare.py` and `compare_rep.py`, the comparisons;
  - `arms.json` and `arms_replication.json`, where the outputs were, all of them now deleted.
- `result.{json,txt}`, `result_replication.{json,txt}` and `result_step6.{json,txt}`: every comparison; `result_step6_diagnostics.json`: the diagnostics.
- `compare_step6.py`, `arms_step6.json`, `run_arm_threads.sh`: the step-6 test and its 1-thread diagnostic.
- `compare_step6_addendum.py` and `result_step6_addendum.json`: the comparisons added after the result (S3 against FF stock, counts by column and in the used values, the stock DIAMOND hashes).
- `reports/step6_*`: the step-6 arms' reports and run records, and copies of the two stock reports (`step6_FM_stock`, `step6_FF_stock`).
- `reports/`:
  - every arm's `quality_report.tsv.gz`, plus both stock reports of the gate sample;
  - each arm's run record (`*.arm.txt`) and CheckM2 log lines (`*.checkm2_info.log`).
- `chunks.json.gz`: per arm, every DIAMOND chunk's genome list and sha256.
- `chunks_replication.json.gz`: the same for the replication.
- The raw outputs (protein files, DIAMOND results, FF's copies of the bins) were deleted after the records were written: 261 MB for the first test, 268 MB for the replication and 282 MB for the step-6 test. Nothing was written into a run folder or into `fm_mirror`'s run and cache paths.
