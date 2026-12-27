# The read-pair bar for rule A1

When may a read pair with no reference hit be credited to the MAG it was placed on? This study tested 120 combinations of
coverage and identity on pairs whose true MAG is known.

- **Rule, fixed beforehand:** `RULE.md`. **Result:** `RESULT.md`.
- **What happened next:** `RESULT.md` calls the bar a candidate. On 2026-12-20 Andrew chose its best cell, identity of at
  least 0.92 at any coverage, and restricted the credit to MAGs that pass quality control. The bar now in use is in
  `mag_pipeline/a1_bar.py`.
- `production_credit.tsv` is also read by `mag_pipeline/analysis/greedy_stage/l3_compare.py`.

| Step | Command | Makes |
|---|---|---|
| 1 | `python a1_pair_bar.py all` | alignments and per-pair tables for 37 samples, under `/mnt/hot/a1_pair_bar` (948 MB, not in git) |
| 2 | `python a1_pair_bar.py score` | `f1_surface.tsv`, `per_sample.tsv`, `bootstrap.json`, `result.json` |
| 3 | `python a1_pair_bar.py production --cov 0 --id 0.92` | `production_credit.tsv`, `production_credit.json` |
| 4 | `python a1_pair_bar.py tables` | the tables of `RESULT.md`, printed |

**Inputs**
- Step 1: the test sets made by `mag_pipeline/analysis/read_credit_tiers/` (under `/mnt/hot/read_credit_tiers`) and minimap2.
  They hold reads, so they are not in git.
- Step 3: the step 8 outputs of 27 samples, and `placed_on_mag_evidence.py` from branch `taxfold`
  (`mag_pipeline/analysis/cpg_pool/`), read from a checkout of that branch at `~/Documents/prFBA-taxfold`. The script
  checks its sha256 first. `RESULT.md` says that file was untracked; it has since been committed unchanged.
- The `note` in `production_credit.json` was added by hand.
