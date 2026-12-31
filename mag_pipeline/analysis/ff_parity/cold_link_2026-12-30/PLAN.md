# FF cold-link trial: criteria, declared before any trial run (2026-12-30)

MAG pipeline session. Plan written before the check run is built, and committed with the fix.

## Why

- **Andrew, 12-28 ~8:55 PM CST:** "validate it, since the long-term intention is to use FF as much as FM so it's environments and files should be set-up now for the jobs in these projects that are coming its way".
- **Andrew, 12-30 7:07 PM CST:** "7) yes proceed." This row covers the MAG pipeline follow-ups.
- **The R2_C_D2 widening trial of 12-28 was NOT VALIDATED** (`analysis/refine_first_merge/FF_WIDEN_TRIAL_RESULT.md`).
  - What happened: step 7 stopped on FF before any output, because production's step 7 is reached through a chain of two links (`salterns_all/R2_C_D2.combined_031/fragments` → `/mnt/hot/magp_runs/R2_C_D2/fragments` → `/mnt/cold/magp_runs/R2_C_D2/fragments`), and the push copied only the two ends.
  - Consequence: the "production's step 7 on /mnt/cold" row type stayed off FF.
  - By now most samples' production step 7 is on /mnt/cold: R1_A_D1's chain has the same shape.

## The fix (`tools/rf_ff.sh`)

- `chain_hops` lists every link of a symlink chain and its end, and `send_chain` sends each one.
- The push sends production's `fragments` chain this way, strictly: a hop outside the mirrors fails the push. It treats every symlink chain in a run.json input the same way, but leniently: hops outside the mirrors are skipped, as before.
- `rf_ff.sh hops PATH` prints the hops without any network access. On the real chain it lists `/mnt/hot/magp_runs/R2_C_D2/fragments` and then `/mnt/cold/magp_runs/R2_C_D2/fragments`.
- `tests/test_rf_ff_sh.py` covers four cases: relative and absolute links, a non-link, a linked parent folder, and a loop.

## When

- **After the CheckM2 rescore finishes.** `ensure_ff` rewrites `~/fm_mirror/ff_bwrap.sh` on FF, and the rescore's FF jobs launch through that file.
- **And only when poplar's ControlMaster is up.** The finish runs the clearinghouse contig search there.

## The check run

- **Build:** `R2_C_D2.rf_coldcheck`, a fresh `rf-merge build` of R2_C_D2 from the same plan and prep as FM's `R2_C_D2.rf_merged`. It goes in `runs/salterns_rf/` and `/mnt/hot/magp_rf/`; these are new names, and none of the 39 current folders is touched.
- **The split, as in the accepted split folder** (`runs/salterns_rf/ff_split_accepted_2026-12-28`):
  - FM: step 6 (fm6).
  - FF: step 7, the spot check, step 8 and greedy (ffmid), in bubblewrap with CheckM2's and GUNC's environments mounted empty.
  - FM after the pull: the pool, the clearinghouse and DONE (finish8).
  - Run with `FF_CHECK=1` (pull without VALIDATED) and `FF_STRACE=1`.
- **Code:**
  - lane scripts and package code: the frozen ones of the merged lanes (`rf_lane.sh` of the split folder, snapshot `rf_2026-12-28`), so that step 6 and the pool use the same CheckM2 launcher as `R2_C_D2.rf_merged`;
  - the push: the fixed `rf_ff.sh`, frozen into the trial folder `runs/salterns_rf/ff_cold_2026-12-30/`, with `SPLIT`.
- **Read tie:** after DONE, the read-tie rerun of 12-29 is applied to the check run exactly as it was to `R2_C_D2.rf_merged`: snapshot `tiefix_2026-12-29`, `analysis/read_tie_2026-12-29/rerun_runs.py`, into the check run only.

## Precondition, checked before the push

**P.** The check run's `recruit/` tables equal those of `R2_C_D2.rf_merged`. Before the push, the check run holds only step 6, so `compare_runs.py` compares just those tables; every `recruit/` row it prints must read equal.
- If P fails, nothing is pushed. The trial stops with "no verdict (FM's step 6 not reproduced)".
- In that case the difference is a fact about FM, not about FF, and I report it as such.

## VALIDATED (for the cold row type) is written only if all of these hold

1. **Push and links.** No pushed link dangles inside bubblewrap on FF. Under `ff_bwrap.sh`, a `find -L ... -type l` over the pushed run, production's run folder and the `fragments` chain prints nothing.
2. **Equal tables.**
   - Every table that `compare_runs.py --big` compares is equal between `R2_C_D2.rf_coldcheck` and `R2_C_D2.rf_merged`, after the read-tie rerun.
   - That includes step 7's genomes, the step-8 hits, the greedy table, `pool/cluster_qc.tsv`, `clearinghouse/contig_calls.tsv` and the read tables.
   - Paths that contain the run's name are compared with the name swapped, as in the earlier checks.
3. **Spot checks.** 20 of 20 on FF (`spot.json`) and again on FM (`spot_fm.json`). The lane ends with DONE.
4. **No missing inputs.** `analysis/refine_first_merge/ff_strace_gaps2.sh` (start = the FF part's start) reports no `GAP` line. The exempt classes are those of the split check:
   - `__pycache__` files;
   - `lane.status`;
   - the forbidden write roots;
   - git's configuration files.
5. **Lane log.** It shows fm6 and finish8 on FM and ffmid on FF. The pull's guards passed, and the FF part did not call CheckM2 or GUNC.

Otherwise `NOT_VALIDATED` is written with the reason.
Nothing of the check run enters any current run either way: it is a check copy.
The criteria are not changed after a result.

## What VALIDATED covers

- **It covers:** rows whose production step 7 is reached through a link chain onto /mnt/cold (`FF_ALLOW_COLD=1`), run with the frozen scripts of the trial folder.
- **It does not cover:**
  - CheckM2 on FF (the recipe's parity is a separate result: `../checkm2_recipe_impl_2026-12-30`, `../../checkm2_rescore_2026-12-30/FFP.md`);
  - GUNC on FF (`../gunc_order_2026-12-30`; GUNC sorting is Andrew's call).

## Cost and placement

- **FM:** step 6 of one sample (the reads on FM's GPU), the pool and the clearinghouse.
- **FF:** steps 7 to greedy, about 2 to 3 hours on 8 to 16 threads.
- **poplar:** one contig search.
- **Disk:** one check copy, about 3 GB on / and about 25 GB on /mnt/hot. It is deleted after the verdict, once the manuscript and the slides have the lesson (Andrew's 12-28 rule).
