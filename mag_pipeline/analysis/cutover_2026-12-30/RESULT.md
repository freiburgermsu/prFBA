# Cut-over: result (2026-12-30)

The plan (`PLAN.md`) was committed and pushed at 6fd1c74 (8:33 PM CST) before any step was carried out.

## Result: PASS on every criterion

| Criterion (PLAN.md) | Result |
|---|---|
| 39 rows | 39: 38 `rf_merged`, 1 production (SF2_C_D1) |
| Every fingerprint equals the post-read-tie manifests | 117 of 117 (39 runs × 3 files) |
| Every sample's counts equal `per_sample_totals.tsv`, and the sums equal its TOTAL row | 39 of 39, and the TOTAL row |
| `verify()` on the live tree | OK |
| Totals | 1,316 pool MAGs, 514 HQ, 7 pooled clusters, 0 HQ |
| Full suite | 1,590 passed, 1 skipped (+7 tests in `tests/test_adopted.py`) |

## What was made

- **`mag_pipeline/adopted.py`:** the table (`ADOPTED`, 39 rows) and its resolver: `samples`, `row`, `run_dir`, `runs`, `pool_counts`, `verify`, and the commands `python -m mag_pipeline adopted list|verify`.
- **`analysis/cutover_2026-12-30/make_table.py`:** wrote the rows once, after all of its checks passed.
- **`tests/test_adopted.py`:** the table's shape; the resolver and an unknown sample; `verify` on synthetic runs (a match, a changed file, a missing folder, a count); the pool counts by source and against the manifest's summary; and a live `verify`.
- **README:** a "Which salterns run is current" section.

## One change from the plan, a stronger check

- **The plan:** record the pooled-cluster counts in the table, and rely on the fingerprints to pin them.
- **What was found:** `pool/manifest.json` holds the pooled cluster genomes as entries of their own (`source: cluster_genome`; 7 over the 39 runs), next to the MAGs (`source: mag`).
- **What was built instead:** `pool_counts` recounts all four numbers from the entries, and checks each one against the manifest's own `_meta.summary`.
  - My first version counted every entry as a MAG, and the summary check caught it (R1_A_D2: 69 entries against 68 pool MAGs). Nothing was written before the fix.

## Not changed, as declared

- No file or folder was moved, renamed, deleted or relinked.
- `rfmerge.py`, `tools/rf_*.sh`, `refine_lane.sh`, `novel_db.py` and the dated analysis scripts are untouched.
- The hazard in the plan stays in force: no refine, step-6 or pool relaunch in the 39 current folders until Andrew decides on the CheckM2 rescore.

## Next

- Owners are notified by message: slides, salterns, job-status, the audit session and the manuscript session.
- Q1–Q4 of the plan go to Andrew.
