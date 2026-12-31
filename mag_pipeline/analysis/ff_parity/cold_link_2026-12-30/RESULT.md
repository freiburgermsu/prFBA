# FF cold-link trial: NOT VALIDATED (RESULT, 2026-12-31, 9:50 AM CST)

**Verdict: NOT_VALIDATED, on criteria 1 and 4.** The criteria were declared in `PLAN.md` before the trial and are not
changed here. Every table the trial made on FF equals production's, but two declared checks failed as written.

| Criterion (PLAN.md) | Result | What was found |
|---|---|---|
| P, precondition | pass | the check run's 5 `recruit/` tables equal `R2_C_D2.rf_merged`'s (22:30 CST, 12-30) |
| 1, no dangling link inside bubblewrap | **fail** | 4 links of production's run folder dangle on FF (below) |
| 2, equal tables | **fail as written** | 23 of 23 tables equal; the step-7 genomes row reads "differ" (key order only, below) |
| 3, spot checks | pass | 20 of 20 on FF, 20 of 20 again on FM; the lane ended with DONE |
| 4, no missing inputs | **fail** | 2 GAP lines: two gene-sequence cache files that FF's mirror lacked |
| 5, lane log | pass | fm6 and finish8 on FM, ffmid on FF; the pull's guards passed; no CheckM2 or GUNC call on FF |
| Guard of `LANDING_NOTE.txt` | holds | `cache/refdb/lineages.tsv` unchanged on FM and in FF's mirror (sha256 `29bbc756…`) |

## The failures

**Criterion 1: four dangling links.**
- `find -L` inside `ff_bwrap.sh` on FF, over the pushed run, production's run folder and the `fragments` chain, printed 4
  links: `greedy`, `clusters`, `clearinghouse` and `pool` of `salterns_all/R2_C_D2.combined_031`.
- They point to production's own step-8-and-later outputs in `/mnt/hot/magp_runs/R2_C_D2/`, which exist on FM. The
  push sends the run folder with its links but not those targets, because the check lane never reads them.
- The `fragments` chain resolves on FF with no dangling hop, so the fix of `tools/rf_ff.sh` works. The pushed check run
  has no dangling link.
- The FF part did not try to open any of the four: none is among the strace's failed calls.
- The same four links of `R2_restored_D_shore.combined_031` also dangle in the copy that the accepted 12-28 split check
  left on FF. That check did not run this `find`.
- So the failure comes from how criterion 1 was scoped (production's whole run folder, not only what the lane reads).
  It is still a failure as written.

**Criterion 4: two inputs missing on FF.**
- `ff_strace_gaps2.sh` (start = the FF part's start, 23:18:49 CST) gives 2 GAP lines:
  `/mnt/hot/mag_gene_seqs/2026801.15.json.gz` and `/mnt/hot/mag_gene_seqs/2485130.3.json.gz`.
- Both were added to FM's gene-sequence cache after FF's copy of it was last synced: on 12-28 at 6:49 PM and on 12-29 at
  3:54 AM CST.
- On FF the lane did not find them and made them again in FF's mirror (11:21 to 11:22 PM CST). Decompressed, they differ
  from FM's only in the `created` field; the sequences are identical. That is why the genomes still came out equal.
- The other entries are exempt classes of the split check: git's configuration (2), `__pycache__` (3), the forbidden
  write roots (2) and `lane.status` (1).
- **The fix:** sync `/mnt/hot/mag_gene_seqs` to FF's mirror before each FF part. The cache grows as samples run.

**Criterion 2, as written.**
- Every table `compare_runs.py --big` compares is equal: step 7's pool, E1 and E2 hits and routing, the cluster
  inputs, the greedy tables, `pool/cluster_qc.tsv`, `pool/greedy_fold.tsv`, `clearinghouse/contig_calls.tsv` and the
  read tables (the read-tie rerun applied first; it moved 0 of 202 rows, as on production).
- The step-7 genomes row reads "differ". Of 1,015 genome keys, 968 are linked to production's files and byte-equal.
  The other 47 were rebuilt on FF. Their genome and genome-object files are byte-equal; only their provenance copies
  differ, and those are equal as JSON. The bytes differ in key order alone, which follows Python's hash seed, as in
  the gate of 12-27 (`analysis/refine_first_merge/VALIDATION_FOR_PAPER_AND_SLIDES.md`, row 3).
- The criterion asked for every compared row to read equal, and this row does not, so it is recorded as failed as
  written, with the content equal. The step-7 folder's own `manifest.json` and `progress.json` (build bookkeeping) also
  differ; `compare_runs.py` does not compare them.

## What ran

- **12-30, FM:** build of `R2_C_D2.rf_coldcheck` (10:04 PM CST), step 6 (10:04 to 10:28 PM), precondition P, the push
  (10:31 to 10:33 PM).
- **FF, attempt 1** (10:33 to 10:47 PM): step 7's E2 search stopped at its memory guard (49 GB available; it needs
  about 38 GB and keeps 20 GB free). Another job held FF's memory. A waiter restarted the FF part once FF had at least
  80 GB free and a load under 8, twice 10 minutes apart.
- **FF, attempt 2** (11:18 PM to 12:14 AM CST, 12-31): steps 7 to greedy, under strace.
- **FM:** the pull (12:15 AM), then the pool, the clearinghouse (with the contig search on poplar) and DONE
  (12:16 to 12:52 AM). Then the read-tie rerun and the comparison (`criterion2_compare.txt`, `.json`).
- CPU only on FF. Step 6's read mapping ran on FM's GPU, as in production.

## What this means

- **The data path works:** everything FF computed equals production's. The two failures are setup gaps, not differences
  in results.
- **The cold row type is still not cleared for FF.** Production's step 7 on /mnt/cold stays on FM until either:
  - Andrew waives criteria 1 and 4 for this trial (the outputs are equal and the causes are known), or
  - a new trial, with the gene-sequence cache synced first and criterion 1 scoped to what the lane reads, declared
    before it runs, passes on another cold-row sample (R1_A_D1 has the same chain shape).
- Nothing of the check run entered any current run. The check copy is deleted after the slides and the manuscript
  have the lesson (`../../ff_check_cleanup_2026-12-30/DELETION_LIST.md`).

## Files

- Here: `PLAN.md`, `criterion2_compare.txt` and `.json`, `tiefix/` (the read-tie rerun's record), `tiefix_check_run.py`.
- Trial folder (`runs/salterns_rf/ff_cold_2026-12-30/`, not in git): `trial.log`, `rf_ff.log`, `P_compare.*`,
  `C1_RESULT.txt`, `c1_dangling.txt`, `LANDING_NOTE.txt`, `attempt1/` and `NOT_VALIDATED`.
- Spot checks: `runs/salterns_rf/R2_C_D2.rf_coldcheck/logs/spot.json` and `spot_fm.json`.
