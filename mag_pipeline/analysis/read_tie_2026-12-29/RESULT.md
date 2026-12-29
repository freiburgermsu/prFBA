# Read-tie fix: result (the contigs' tie rule for the clearinghouse read profile)

MAG pipeline session, 2026-12-29 CST. Plan and expected effects: `PLAN.md` (declared at 06dc518, before any code change; amendment 1 at 7620e04, before the gate and any result). Approved by Andrew on 2026-12-28, about 9:00 PM CST ("is this either keeping consistent with the latest methodology or making the methods consistent across data types? if either are true, then yes do it"). This fix makes the read profile follow the rule the contig calls already use.

## Summary

- **The rule is in place in all 39 samples:** the 38 refine-first merged runs, plus production's SF2_C_D1. Every check passed.
- **The gate passed (E1, E2).** The gate pair, R2_restored_D_shore .rf_merged and .rf_splitcheck, used to differ in 2 rows of `read_taxonomy.tsv`. With the rule, the two give identical rows and identical reads.joint blocks.
- **The four FM rerun profiles agree.** Two of them flipped twins again; all four give the lane's rows.
- **In all 39 samples, 217 rows of the joint profile came from a tie group.** A tie group is genomes with identical scores on all nine of sylph query's numeric columns.
  - Sylph had already named the GTDB r232 twin in 202 of them.
  - In 15 rows, in 10 samples, it had named the novel-rep twin. Each was an MGnify genome, and each is now credited to its own GTDB r232 twin, which is also that species' representative.
  - No other kind of move occurred. No tie group had two members in a profile, and no profile row lacked a query row.
- **The share moved is small (E5).** The most in one sample is 0.26% of the no-hit read pairs (R2A_C_D2), and the mean is 0.012%. No sample is near the 1% flag.
- **Nothing else changed (E4).**
  - `profile_*.tsv` are byte-identical to the final manifests.
  - So are `contig_calls.tsv` and everything in `summary.json` outside the reads block.
  - The GTDB-only reads keys are unchanged.
  - In particular, the pool, greedy clusters, A1 credit, the clearinghouse contigs searched and the contig calls did not change.
- **Full re-hash of every run folder (E4, full form): PASS.** Only the read-tie files were added, and only `read_taxonomy.tsv` and `summary.json` changed. That holds for all 38 run folders, their 76 step-8 folders, and SF2_C_D1.

## Method

- **The rule** (`clearinghouse.py`, commit 2c48414):
  1. Run one `sylph query` of the sample's sketch against both databases (`-m 95`, no read reassignment; `reads/query_joint.tsv`).
  2. A profile row is in an exact tie when its genome's query row equals another genome's on all nine numeric columns: Adjusted_ANI, Eff_cov, ANI_5-95_percentile, Eff_lambda, Lambda_5-95_percentile, Median_cov, Mean_cov_geq1, Containment_ind and Naive_ANI. Only genomes of the profile's own databases count.
  3. The tie goes to the gtdb_r232 member, then the smallest genome id, as in the contig calls.
  4. A moved row takes the canonical genome's db, genome, source, self_derived and lineage. Its seq_abundance and ani stay as they were.
- **Outputs:**
  - `profile_*.tsv` stay sylph's own output.
  - `read_taxonomy.tsv` gains a last column, `sylph_pick`: the genome sylph named, on a moved row.
  - `reads/ties.tsv` records one event per profile row: moved, kept_canonical, canonical_present, no_query_row or no_tie.
  - summary reads.joint gains a `tie_rule` block.
  - New runs get the query inside `reads`. Finished runs get it with `clearinghouse reads-query`, which refuses unless the profiles recorded the same sketch.
- **Tests:** in `tests/test_clearinghouse.py`. They cover:
  - a tie moved to gtdb_r232, and a tie inside one database;
  - ties counted only within the profile's own databases;
  - the canonical genome already a row;
  - one column apart (no tie), another sketch, no query, input order;
  - `reads-query` on real sylph with toy databases.
  The whole mag_pipeline suite: 1,577 passed, 1 skipped (an opt-in real-panel test).
- **Code for the runs:** the frozen snapshot `runs/code_snapshots/tiefix_2026-12-29` (commit 2c48414; `sha256sum -c` OK).
- **Driver:** `rerun_runs.py`, 4 runs at a time on FM. It ran on CPU: sylph has no GPU path (8 threads and about 11 GB peak per query, about 20 s per sample). Per run it does this:
  1. Refuse unless the files it will touch equal the final manifest.
  2. Back up `read_taxonomy.tsv`, `summary.json` and `contig_calls.tsv` into `clearinghouse/reads/pre_tiefix/`, checksummed.
  3. Run `reads-query`, then `summarize`.
  4. Check E3, E4 (the fast part) and E5.
- **SF2_C_D1** is production's run (`salterns_all/SF2_C_D1.combined_031`), so it has no final manifest. Before writing into it, I recorded its manifest (`sf2_c_d1_before/`) and dry-ran the fix on a scratch copy. The real run then gave the same result.

## Gate (E1, E2): `gate.py`, `gate/gate.json`

Both runs of the pair were copied to scratch, and nothing in their run folders was written: their 44 files hash the same before and after.

| | rf_merged | rf_splitcheck |
|---|---|---|
| `read_taxonomy.tsv` rows before the fix | 256 | 256 (2 differ from rf_merged) |
| tie groups in the joint profile | 8 | 8 (the same 8, same canonical genomes) |
| sylph named the GTDB twin | 8 | 6 |
| moved by the rule | 0 | 2 (MGYG000494838 to GCA_963772635.1, MGYG000494839 to GCA_963772765.1) |
| rows differing after the fix (`sylph_pick` aside) | 0 | 0 |

- **E1: PASS.**
  - reads.joint differs between the two only in `tie_rule` (which rows sylph's pick put where) and in `profile_json.sketch`.
  - The sketch stamp differs because a sylph sketch stores its read file's path. The no-hit read pairs are identical (same `reads_sha256`).
- **E2: PASS.**
  - Rerun `rf_merged.2` named MGYG000495493 where the lane named GCA_963783355.1. The rule moves it back.
  - Reruns `rf_splitcheck.1` and `.2` named the GTDB twins where that lane had named MGnify ones.
  - With the rule, all four give their lane's rows exactly.

- **The query itself is reproducible.** On R2_restored_D_shore.rf_merged's sketch, the run's `query_joint.tsv` (1:12 PM CST) and an earlier separate query (12:46 PM CST) give the same 200 rows, sorted, apart from the Sample_file column.
- **`gate.py` cannot be rerun as written:** rf_merged now holds the fix and rf_splitcheck does not. `gate/gate.json` is the record.

## All samples (E3, E5): `effect.tsv`, `effect.json`, `runs/<S>.json`

The 10 samples with a move. Shares are percent of the sample's no-hit read pairs.

| sample | joint rows | tie groups | moved | share moved | GTDB r232 share before → after | novel reps with r232 twin, before → after |
|---|---:|---:|---:|---:|---|---|
| R2A_A_D2 | 84 | 10 | 1 | 0.0608 | 1.012 → 1.073 | 0.167 → 0.107 |
| R2A_A_H2O | 419 | 4 | 1 | 0.0035 | 5.571 → 5.574 | 0.622 → 0.618 |
| R2A_B_D2 | 140 | 24 | 2 | 0.0258 | 3.040 → 3.066 | 0.145 → 0.120 |
| R2A_B_H2O | 430 | 5 | 1 | 0.0043 | 5.377 → 5.381 | 0.442 → 0.437 |
| R2A_C_D1 | 107 | 20 | 1 | 0.0582 | 3.178 → 3.236 | 0.066 → 0.008 |
| R2A_C_D2 | 108 | 27 | 5 | 0.2641 | 4.529 → 4.793 | 0.264 → 0.000 |
| SF2_A_D2 | 294 | 15 | 1 | 0.0035 | 4.701 → 4.704 | 0.597 → 0.594 |
| SF2_B_D1 | 277 | 7 | 1 | 0.0340 | 4.400 → 4.434 | 0.668 → 0.634 |
| SF2_B_H2O | 480 | 5 | 1 | 0.0066 | 8.759 → 8.766 | 1.367 → 1.360 |
| SF2_C_D1 | 293 | 10 | 1 | 0.0138 | 3.959 → 3.973 | 0.394 → 0.380 |

**Totals over the 39 samples:**
- 217 tie-group rows: 202 already canonical, 15 moved, 0 canonical present.
  - Every one of the 217 is a two-member group of one GTDB r232 genome and one novel rep, with the GTDB genome canonical (`effect.json`, `tie_group_composition`).
  - So in 202 rows sylph had named the GTDB twin itself.
- 0 rows without a query row, and 0 moves in the GTDB-only profile.
- Summed over samples, the GTDB r232 share goes from 195.32 to 195.79 points, and the share of novel reps with an r232 twin from 28.92 to 28.45.
- Each sample's total joint share (`share_pct`) is unchanged, so `per_sample_totals` (`ch_reads_share_pct`) is unaffected.
- **E3 holds in every sample.**
  - The (profile, seq_abundance, ani) multiset is unchanged, and so is the row count.
  - Every row that names `sylph_pick` was that genome's row before.
  - Every other row is unchanged, all columns compared.

All 15 moves, each a novel rep (MGnify) moved to its GTDB r232 twin genome, which is also that species' representative:

| sample | sylph named | credited to | share |
|---|---|---|---:|
| R2A_A_D2 | MGYG000494838 | GCA_963772635.1 | 0.0608 |
| R2A_A_H2O | MGYG000525375 | GCA_039591855.1 | 0.0035 |
| R2A_B_D2 | MGYG000494947 | GCA_963774425.1 | 0.0165 |
| R2A_B_D2 | MGYG000494946 | GCA_963774435.1 | 0.0093 |
| R2A_B_H2O | MGYG000525375 | GCA_039591855.1 | 0.0043 |
| R2A_C_D1 | MGYG000494946 | GCA_963774435.1 | 0.0582 |
| R2A_C_D2 | MGYG000494946 | GCA_963774435.1 | 0.0869 |
| R2A_C_D2 | MGYG000497035 | GCA_963809895.1 | 0.0829 |
| R2A_C_D2 | MGYG000494944 | GCA_963774415.1 | 0.0517 |
| R2A_C_D2 | MGYG000497041 | GCA_963809955.1 | 0.0345 |
| R2A_C_D2 | MGYG000493436 | GCA_963748065.1 | 0.0081 |
| SF2_A_D2 | MGYG000524616 | GCA_032127075.1 | 0.0035 |
| SF2_B_D1 | MGYG000525375 | GCA_039591855.1 | 0.0340 |
| SF2_B_H2O | MGYG000519959 | GCA_965603065.1 | 0.0066 |
| SF2_C_D1 | MGYG000501506 | GCA_036279475.1 | 0.0138 |

## E4, full form: `after_manifests.sh`, `compare_manifests.py`

Every run folder was hashed again after the rerun (`after_manifests.sh`, 1:19-1:31 PM CST), together with the two step-8 folders it does not link (ch_search, reads_route). `compare_manifests.py` compared each manifest with the final manifest of 2026-12-29 (`compare_manifests.json`). **PASS: 114 of 114 manifests.**

- **The 38 run folders:** 691,401 files before, 691,667 after.
  - The 266 new files are exactly the 7 read-tie files of each run: `query_joint.tsv`, `query_joint.json`, `sylph_query_joint.log`, `ties.tsv` and the three `pre_tiefix/` backups.
  - Changed: `read_taxonomy.tsv` and `summary.json` in each run, and nothing else. Nothing was removed.
  - Each run's `pre_tiefix/` backup equals the final manifest's files.
- **The 76 step-8 folders (722 files):** unchanged.
- **SF2_C_D1** (production's run, against its own manifest made just before; `sf2_c_d1_compare.json`): PASS.
  - 12,105 files before, 12,112 after (the same 7 files added).
  - Only `read_taxonomy.tsv` and `summary.json` changed.

**For the manuscript:**
- The pool, greedy clusters, A1 credit, the clearinghouse contigs searched and the contig calls did not change.
- In the read profile, only the 15 rows above moved, from a novel rep to its GTDB r232 twin. Each sample's assigned share is unchanged.

## Departures and slips

- **Amendment 1, made before the gate ran.**
  - The plan's own design (a `sylph_pick` column and a `tie_rule` block) records sylph's arbitrary pick. So E1 as first worded ("identical apart from times and paths") could not pass.
  - E1 and E2 now compare `read_taxonomy.tsv` without `sylph_pick`, and `tie_rule` by its groups. They were committed before any result.
  - Also per the plan's step 5, `ties.tsv` lists every row, including no_tie.
- **A bug in my E3 check stopped the driver at 1:15 PM CST, on SF2_B_H2O.** The data were right.
  - The first version compared rows by position. SF2_B_H2O's one move re-sorted it past another row of equal abundance (0.0066). The check therefore counted 2 changed rows for 1 move, and the driver stopped new starts, as designed.
  - A diff of the nine old columns shows exactly one row replaced.
  - The check now compares full rows as multisets, which is stricter. It failed on three planted faults (a changed ani, a genome changed without a pick, a pick naming a genome that was no row before) and passed once the file was restored.
  - It was then applied to all 23 finished runs (all passed), and the 15 unstarted runs resumed under it.
  - Record: `STOP_2026-12-29_1315_check_bug.txt`.
- **The reference tables' recorded path** in reads.joint now points into the new snapshot. The tables are the same files (same sha256 and size).

## Files

- In each run's `clearinghouse/reads/` (38 merged runs and SF2_C_D1):
  - new: `query_joint.tsv`, `query_joint.json`, `sylph_query_joint.log` and `ties.tsv`;
  - changed: `read_taxonomy.tsv` (one more column, and moved rows);
  - backup: `pre_tiefix/` (the three files as the manifests recorded them).
- `summary.json` reads.joint now has `tie_rule`.
- Here: `PLAN.md`, `gate.py` and `gate/gate.json`, `rerun_runs.py` and `runs/`, `tabulate.py` and `effect.tsv`/`.json`, `after_manifests.sh` and `after_manifests/`, `compare_manifests.py` and `compare_manifests.json`, `sf2_c_d1_before/`, `sf2_c_d1_after/` and `sf2_c_d1_compare.json`.
- The scratch copies on `/mnt/hot/magp_tiegate_2026-12-29` were deleted once this report was written.
