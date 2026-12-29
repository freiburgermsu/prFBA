# FF widening trials of 2026-12-28: result

MAG pipeline session, written 2026-12-28 at about 11:40 PM CST.
Criteria: `runs/salterns_rf/ff_widen_2026-12-28/VALIDATION_CRITERIA.md`, written at 9:01 PM, before either trial lane started.

## Verdict: not validated

VALIDATED required both trial lanes to pass all three criteria. One did not:

| Lane | Row type tried | 1. Part lines | 2. FF spot check | 3. Missing inputs (strace) |
|---|---|---|---|---|
| SF2_A_D1 | raw reads only in FM's READS_ON_FM copy | pass (FF part done 10:34 PM) | pass (20 of 20, of 585 linked) | pass (0 GAP; 11 paths, all exempt) |
| R2_C_D2 | production's step 7 on /mnt/cold | **fail** (FF part failed 11:31 PM, in step 7) | not reached | **fail** (2 GAP) |

So `ff_widen_2026-12-28/VALIDATED` is not written, and the /mnt/cold row type stays off FF, as declared.

## Why R2_C_D2 failed

- **The failure.** Step 7 (`fragments`) stopped after 11 min with `FileNotFoundError: --reuse-from .../salterns_all/R2_C_D2.combined_031: no .../fragments/pool.json`.
- **The cause: a staging gap in the frozen FF script.**
  - On FM the reuse path is a chain of two links: `salterns_all/R2_C_D2.combined_031/fragments` → `/mnt/hot/magp_runs/R2_C_D2/fragments` → `/mnt/cold/magp_runs/R2_C_D2/fragments`.
  - The push copied the end of the chain into FF's cold mirror (`pool.json` is there), but not the middle link on /mnt/hot. On FF the chain dangles.
  - The strace check names exactly these two paths as its GAP lines.
- **What it is not.** It is not a difference in results. No step-7 output was made on FF, and nothing was pulled.
- **What it took.** The FF part waited 105 min for FF's single heavy slot, then failed 11 min into step 7.

## What happens now

- **R2_C_D2 goes back to FM's queue** (declared). Its lane unit was reset at about 11:34 PM, as the FF driver does for a lane that ended before its pull.
  - FM's queue resumes it at row 31 with its own frozen lane script. That script runs the same steps by default.
  - Step 6 is recorded done and the reads are imported, so the lane skips both and starts at step 7.
  - `ff_widen_2026-12-28/STOP` was written; this folder has no driver.
- **SF2_A_D1 is held** in its pre-pull wait. It passed all three criteria, but the folder's bar was joint, so using its FF output alone would be a waiver: Andrew's call.
  - **If Andrew accepts it:** write `ff_widen_2026-12-28/VALIDATED`. The lane then pulls (its guards must pass) and finishes on FM. Only SF2_A_D1 would pull, because R2_C_D2's FF lane has ended. Later FF drivers could take READS_ON_FM rows (`FF_ALLOW_FMREADS=1`, not `FF_ALLOW_COLD`).
  - **If he declines:** write `ff_widen_2026-12-28/NOT_VALIDATED`. The lane then exits (rc 5); reset its unit, and FM's queue runs the row from step 7.
    - FM's queue will have taken the running unit over by then (row 37), so the exit makes the queue write PAUSE.
    - Remove PAUSE once the exit is confirmed to be this one.
  - Holding costs one of FM's 9 lane slots once the queue takes it over, and nothing else.
- **For later projects:** the cold type needs a push that recreates the production link chain on FF (or a reuse path that is resolved before the push), and a new trial. That is a change to `tools/rf_ff.sh` after the pinned lanes, not during them.

## Records

- `runs/salterns_rf/ff_widen_2026-12-28/check/`: `strace_SF2_A_D1.tsv`, `strace_R2_C_D2.tsv` and the tail of R2_C_D2's step-7 log on FF.
  - This run folder is not tracked: the FF driver's log names FF's host.
- FF's copies of R2_C_D2 (the run, 2.8 GB, and production's step 7 in the cold mirror, 14 GB) are deleted after this note. The logs needed are copied above.
- Lanes and CPU/GPU: step 6 of both lanes ran on FM (its GPU for the reads). Steps 7 to greedy ran on FF's CPUs; none of them has a GPU path in this pipeline.
