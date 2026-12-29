# Read-tie fix: the contigs' tie rule for the clearinghouse read profile (plan, declared before any code change)

MAG pipeline session, 2026-12-29 CST. Approved by Andrew on 2026-12-28 about 9:00 PM CST, answering whether to make the fix after the pinned lanes: "is this either keeping consistent with the latest methodology or making the methods consistent across data types? if either are true, then yes do it". It makes the reads follow the rule the contigs already use, so it makes the methods consistent across data types.

## The problem (`refine_first_merge/FF_SPLIT_CHECK_RESULT.md`)

- In the joint read profile, sylph sometimes has to choose between two copies of one genome: a GTDB r232 representative and its twin among the novel reps (an MGnify copy).
- The copy it picks changes from run to run, even on the same sketch on the same machine.
- When it picks the novel copy, `read_taxonomy.tsv` gives that row no lineage (`novel_rep:lineage_unavailable`, decision C). The GTDB copy would carry its r232 lineage.
- The contig calls already break exact ties by a fixed rule: the gtdb_r232 database first, then the smallest reference id (`clearinghouse.contig_taxonomy`, `best_refs`).

## Evidence that these are exact ties (12-29, before this plan)

I ran `sylph query` (no read reassignment, `-m 95`, both databases, 8 threads) on R2_restored_D_shore.rf_merged's sketch: 37 s, peak 11 GB.
- The three twin pairs seen flipping score identically on every numeric column: Adjusted_ANI, Eff_cov, ANI_5-95_percentile, Eff_lambda, Lambda_5-95_percentile, Median_cov, Mean_cov_geq1, Containment_ind and Naive_ANI.
- The pairs: GCA_963772635.1 / MGYG000494838 at 96.08; GCA_963772765.1 / MGYG000494839 at 95.90; GCA_963783355.1 / MGYG000495493 at 96.55.

## The rule

For each detected genome G in a profile (joint, and the GTDB-only profile, where cross-database ties cannot occur):

1. Take the `sylph query` rows of the same sketch against both databases.
2. G's tie group is G plus every genome whose query row equals G's on all nine numeric columns above, limited to the profile's own databases.
3. The canonical genome of the group is the gtdb_r232 member, then the smallest genome id: the contigs' rule.
4. If the canonical genome is not G and not already a row of the profile, the row is credited to the canonical genome. Its db, genome, source, self_derived and lineage come from the canonical genome; seq_abundance and ani are unchanged.
5. Otherwise the row stays as sylph wrote it, and the case is counted:
   - the canonical genome is already its own row;
   - G has no query row;
   - G has no tie.

## Where it applies

- `reads/profile_gtdb_r232.tsv` and `reads/profile_joint.tsv` stay sylph's own output, unchanged. Nothing reruns sylph profile, and the slides scripts that count their rows are not affected.
- New: `reads/query_joint.tsv` (the query, sylph's output), `reads/query_joint.json` (argv, databases, sketch and its sha256, sylph version), and `reads/ties.tsv` (every row the rule moved, and every counted case).
- Canonical rows feed `reads/read_taxonomy.tsv` and `summary.json`'s reads.joint block.
  - `read_taxonomy.tsv` gains one last column, `sylph_pick`: the genome sylph named, when the rule moved the row.
  - reads.joint gains a `tie_rule` block: the rule, rows moved, share moved and counted cases.
- If a run has no `query_joint.tsv`, nothing is moved and `tie_rule` says "not applied (no query)". Older runs keep their meaning.
- A new subcommand, `clearinghouse reads-query --run-dir RUN`, adds the query to a finished run. It refuses unless the sketch's sha256 equals the one the profiles recorded. `reads` runs the query itself after the profiles, so new runs get it.

## Expected effects (declared now; not changed after the results)

- **E1 (the gate pair):** R2_restored_D_shore.rf_merged and R2_restored_D_shore.rf_splitcheck differ today in 2 rows of `read_taxonomy.tsv`. With the rule, both give identical `read_taxonomy.tsv` and reads.joint blocks, apart from times and paths.
- **E2 (reruns):** the four FM rerun profiles in `refine_first_merge/gate_R2D/ff_split_check/sylph_tie_rerun_FM/` (two per sketch), run through the rule against their own sketch's query, each give the same canonical rows as their sketch's lane table.
- **E3 (what moves):** in every sample only rows in an exact-tie group whose sylph pick is not canonical change genome. The multiset of (seq_abundance, ani) per profile is unchanged, and `profile_*.tsv` are byte-identical to the final manifests. I expect the moved rows to be novel reps with an r232 twin, moved to that twin. Any other kind of move is reported by name.
- **E4 (nothing else changes):** after the rerun, these are equal to the final manifests (`refine_first_merge/final_manifests_2026-12-29/`): everything outside `clearinghouse/reads/` and `clearinghouse/summary.json`, and inside summary.json everything except the reads block and its times.
  - In particular: pool, greedy, A1 credit, clearinghouse contigs searched and contig calls.
  - The manuscript session asked to be told whether any of these changed.
- **E5 (size):** the share moved per sample is reported. The 12-28 exposure measure on 11 lanes put rows of twin genomes at 0 to 0.37% of the no-hit pairs per sample, and only part of that can be an exact tie with the wrong pick. A sample above 1% would be reported as unexpected.

## Procedure

1. Code: `clearinghouse.py` (the rule, `reads-query`, the query inside `reads`). Tests in `tests/test_clearinghouse.py`: a tie moved to gtdb_r232; a tie inside one database to the smallest id; no tie; canonical already present; no query. The whole mag_pipeline test suite must pass.
2. Gate: E1 and E2 on R2_restored_D_shore (.rf_merged, .rf_splitcheck and the reruns' profiles), on copies in scratch: nothing in a run folder is written until E1 and E2 pass.
3. All samples: the 38 merged runs, 4 at a time on FM, CPU (sylph has no GPU path). For each run:
   - copy `read_taxonomy.tsv` and `summary.json` into `clearinghouse/reads/pre_tiefix/`;
   - run `reads-query`, then `summarize`;
   - check E3 and E4 against the manifests.
4. SF2_C_D1: its run is production's (`salterns_all/SF2_C_D1.combined_031`). It is done the same way, with the same backup, after the 38 pass.
5. Report: `RESULT.md` + `.pdf`. Tell the manuscript session whether pool, greedy, A1 credit or clearinghouse contigs searched changed, and give the new read-profile numbers.

If E1 or E2 fails, nothing is written into any run, and the result goes to Andrew.

## Amendment 1 (2026-12-29 CST, while writing the tests, before the gate ran and before any result)

The plan contradicts itself.
- "Where it applies" declares a `sylph_pick` column in `read_taxonomy.tsv` and a `tie_rule` block in reads.joint, with rows moved and share moved.
- These record which twin sylph picked, and that pick is the arbitrary part.
- So between the gate pair they must differ whenever sylph picked differently, and E1 as written ("identical ... apart from times and paths") could not pass.

The design stays as declared. E1 and E2 are made exact about what must match:
- **E1:** `read_taxonomy.tsv` of the two runs is equal on every column except `sylph_pick`. reads.joint is equal apart from times, paths and `tie_rule`.
  - Inside `tie_rule`, both runs have the same rule, `applied` and `rows`.
  - The same tie groups, with the same canonical genomes, take part in each run.
  - Only how they split between `moved`, `kept_canonical` and `canonical_present` may differ.
  - `ties.tsv` is provenance: it may differ in the same way, and in nothing else.
- **E2:** "the same canonical rows" means every `read_taxonomy.tsv` column except `sylph_pick`.

The plan's step 5 says every counted case is recorded. So `ties.tsv` lists every row of both profiles, one event per row: moved, kept_canonical, canonical_present, no_query_row or no_tie. `tie_rule` counts each kind.
