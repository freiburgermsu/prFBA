# Stored CheckM2 outputs behind the 39 adopted runs: which machine made them (2026-12-30, ~7:55 PM CST)

Read-only inventory, step 2 of the work Andrew approved on 2026-12-30 at ~7:07 PM CST ("7) yes proceed."). The approved
row included the L3 cache fix and "whether to rerun stored samples with it". Script: `inventory.py`; tables:
`inventory.tsv` (one row per output) and `inventory.json` (rows and summary).

**Result: all 283 stored CheckM2 outputs were made on FM, with the stock launcher.** FM's L3 is 16 MB, so the L3 pin
would not have changed any of them. None has a `checkm2_recipe.json`.

| Source | Outputs | Made | Machine and record |
|---|---|---|---|
| Production refine iterations (`salterns_all/<S>.combined_031` or its base run) | 167 | 12-04 to 12-08 | FM: refine lanes ran as FM user units; Andrew's option C kept TF out of refine |
| Refine-first prep iteration (`<S>.rf_prep/iter0` = merged `iter100`) | 38 | 12-28, 1:44 to 8:18 AM | FM: one driver (`prep_all_2026-12-28/driver.log`), memory guard reading FM's 215 GB |
| Step-6 QC of the merged runs (`recruit/qc/checkm2`) | 38 | 12-28 2:06 AM to 12-29 1:38 AM | FM: step 6 runs on FM in every lane, and each FF pull checks "step 6 equal" |
| Pool QC of the merged runs (`pool/qc/checkm2`) | 38 | 12-28 4:17 AM to 12-29 6:38 AM | FM: the FF split mounts CheckM2's env empty, and each pull checks "no pool or clearinghouse on FF" |
| SF2_C_D1 production step 6 and pool QC | 2 | 12-07 and 12-17 | FM lanes |

Each merged run reads 3 to 7 refine iterations (the production ones plus `iter100`). The 283 reports hold 87,216 rows.

**Cross-check on the samples FF touched.** Times are each CheckM2 log's first line, in CST.
- FF split lanes, where CheckM2 could not run on FF:
  - R2_C_H2O: step 6 at 2:48 PM, before its FF part (3:05 PM); pool at 9:01:44 PM, after its pull (9:00:24 PM).
  - R2_C_D1: pool at 11:35 PM, after its FF part ended at 11:33 PM.
  - R2_restored_C_black: pool at 12:38 AM on 12-29.
  - SF2_A_D1: pull at 12:41 AM, pool at 12:42 AM.
  - SF2_B_D1: step 6 at 12:41 AM, pool at 2:17 AM.
- The non-split first trial on 12-28: FF's R2_restored_H2O and R2_B_H2O copies were never brought back. FM ran both
  again: step 6 at 1:37 and 1:38 AM on 12-29, pool at 4:54 and 6:17 AM.
- R2_C_D2's FF part failed; FM ran it again, with its pool at 5:06 AM on 12-29.

**Checks.**
- Every output exists, has a report, and has its input folder.
- Iteration QC: each stamp's MAG count equals its report's row count.
- In 17 pool QC runs, the report has 1 to 5 fewer rows than the input has FASTAs (27 in all). Checked on all 27, by
  `missing_rows.py` (output `missing_rows.json`):
  - every missing bin is tiny (1,023 to 2,592 bp);
  - its stored protein file in `out/protein_files` is empty (0 bytes), and the log shows one empty-mean warning per such
    bin;
  - no input FASTA is newer than its report.

  So CheckM2 dropped bins with no called gene from its report. The inputs were not changed after the run.
- Step-6 and pool QC have no `qc_input_stamp.json`: those stages call `qc.run_checkm2` directly.
- Production's iteration 0 is hard-linked from the base run `<S>/iter0`, where its log is kept.

**What this means for the rerun question.**
- The L3 pin changes none of the stored numbers.
- The TensorFlow switches change nothing on FM either: E2 (full recipe on FM) equals S1 (FM stock with the sorted
  listing), in `../ff_parity/diamond_ff_2026-12-29`.
- The one part of the recipe that can move a stored number is the sorted listing. On FM it changed completeness by at
  most 0.73 in the 12-28 tests, with no threshold crossed (`../ff_parity/checkm2_sort_2026-12-28`).
- So a rescore measures the effect of the sorted listing alone on the 283 stored outputs. Its plan is written
  separately (`PLAN.md` here) before any run.
