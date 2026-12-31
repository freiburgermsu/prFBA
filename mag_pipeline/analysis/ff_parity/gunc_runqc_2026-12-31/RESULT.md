# The pipeline's own sorted GUNC reproduces the sorted test run (RESULT, 2026-12-31, 9:31 AM CST)

**Result: P1, P2 and P3 all pass.** The criteria were declared in `PLAN.md` before the first arm started.
- `qc.run_gunc`, as the pipeline now calls it (commit 5e47360), gives the same GUNC output on FM and on FF.
- That output equals the sorted test run of 12-30 (G3), file for file.

| Criterion | Comparison | Files compared | Result |
|---|---|---|---|
| P1 | R1 (FM, `qc.run_gunc`) vs G3 (12-30, FM sorted) | 2,365 + gene counts + maxCSS table | equal |
| P2 | R2 (FF, `qc.run_gunc`) vs G3 | 2,365 + gene counts + maxCSS table | equal |
| P3 | each arm's `gunc_recipe.json`: recipe 1, wrapper sha256 = `tools/gunc_sorted.py` at 5e47360 | both arms | pass |

**Reported, not criteria:**
- R1 equals R2 in all 2,365 files, in gene counts and in the maxCSS table.
- **The wrapper's path on FF.** R2 ran a `git archive` copy of the committed package on FF, so its recorded wrapper path
  is that copy's `mag_pipeline/tools/gunc_sorted.py`, not the live tree's. Its sha256 (`38bc998b…`) equals the file at
  5e47360, which is what P3 checks. R1's path is the live tree's file, with the same sha256.
- Both arms checked the input before GUNC started: the 594 pool genomes hash to `daf2c650e7601cc7`, as on 12-30.

**What ran.**
- R1 on FM: 8:59:27 to 9:10:23 AM CST, 8 threads, nice 10, unit `magp-gunc-runqc-fm` (peak 647 MB).
  Output: `/mnt/hot/magp_gunc_runqc_2026-12-31/R1_fm`.
- R2 on FF: 9:03:13 to 9:10:48 AM CST, 8 threads, nice 10, inside `~/fm_mirror/ff_bwrap.sh`.
  Output: FF's `~/fm_mirror/home/magp_gunc_runqc_2026-12-31/R2_ff`.
- Both arms ran `run_arm.py`, which calls `qc.run_gunc` and hashes the same file set as 12-30's `hashes.py`.
- CPU only: GUNC's Prodigal and DIAMOND have no GPU path in our stack.

**What this means.**
- New GUNC runs in the pipeline give the same numbers on FM and FF. That closes the GUNC part of the FF parity work:
  GUNC needs no L3 pin (12-30), and the sorted listing is now in the code.
- On this sample the sorted listing gives FM's stored output (12-30 already showed this), so no stored FM number moves
  here.
- **Open, for Andrew:** whether to rescore the GUNC values already stored in the adopted runs with the sorted listing.
  One sample cannot show how often a stored FM value would move. No stored GUNC value was changed.

**Files.** `PLAN.md`, `run_arm.py`, `judge.py`, `result.json`, and `evidence/` (`R1_fm.json`, `R2_ff.json`: each arm's
record with its per-file hashes). The outputs stay in the two folders above until the check copies are cleaned up
(`../../ff_check_cleanup_2026-12-30/DELETION_LIST.md`).
