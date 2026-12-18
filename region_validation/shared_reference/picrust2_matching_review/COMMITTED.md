# What of this benchmark is in git

Committed on 2026-12-17 at Andrew's request ("commit the benchmark's folder", about 7:30 AM CST), when he adopted
the consensus vote as prFBA's gene-content rule. The folder on FM holds 46,681 files (1.9 GB). Git has 104 of them
byte-identical: the code, the rules and results write-ups, the logs, the summaries and the reference outputs small
enough to track. The 20 run logs are force-added past `region_validation/.gitignore` (`*.log`), because the write-ups
cite them. Three more items are committed compressed, because the scripts that recompute reported numbers read them
(the benchmark's author, 12-17):
- `consensus/work/flux_gem/hoods.pkl.gz` (26 MB; `hoods.pkl` is 107 MB): read by `flux_gem_score.pgfam_f1()` (the GEM
  PGFam F1 gain, +0.024 FL, +0.090 V4) and `r1_add.py`; it is also the per-record q and carriers oracle for the port.
- `consensus/work/pgfam_sets.pkl.gz` (53 MB; 189 MB raw): read by `pgfam_f1()` with `hoods.pkl`.
- `consensus/work/flux_gem/rows.tar.gz` (39 MB; 200 files, 257 MB raw): `flux_gem_score.py` re-scores every GEM
  readout from these rows.

To use them in a clone: `gunzip -k` the two pickles in place, and `tar -xzf rows.tar.gz` inside `flux_gem/`. All
three were checked to decompress byte-identical to the FM files (gzip -n, tar sorted with mtime 0).

`MANIFEST_SHA256.tsv.gz` lists every file in the FM folder with its size, its sha256 and how it is in git (`yes`;
`gzip` or `tar.gz` for the three items above; `no`), so the files that stay on FM can be checked.

Left out (see `.gitignore`), with the reason:
- `consensus/work/sim/` (754 MB): simulation inputs; five files are over GitHub's 100 MB per-file limit.
- `consensus/work/trees/fa/`, `trees/ctl_fa/` (about 45,800 small files) and `trees/*.pkl` (dist.pkl 70 MB, the five
  `hoods_f*.pkl` 2-27 MB): needed only to rerun the tree-scoring stage. Every tree number in the paper and slides comes
  from the committed `trees/cells.csv.gz` (with `paper_numbers.py` and `trees_posthoc.py`).
- `consensus/work/flux_gem/genomes/` (200 files, 102 MB): the GEM harness's vote genomes.
  `flux_gem/genomes_digests.tsv` keeps each one's `cons_digest` (what the faithful-port check compares) with its
  function, PGFam, F2 and fallback counts.
- `consensus/work/flux_gem/models/` (25 MB): the harness's models (rebuildable; not bitwise reproducible).
- `consensus/work/backup_pre_verify2_2026-12-12/`: copies made before verification pass 2; git history replaces them.

Upstream inputs outside this folder, not committed (ignored by `.gitignore:47`, `region_validation/shared_reference/data/*`,
or untracked), recorded here so the FM copies can be checked:

| file | bytes | sha256 | read by |
|---|---|---|---|
| `region_validation/shared_reference/data/weighted_objective/population.json` | 8,728,125 | `5d13cf1e2d4e75c45810578ec1e1a9283f8cb5707dfe7051312d195fe0a6ae90` | `stage_o.py`, `paper_numbers.py` (Stage O re-scoring) |
| `region_validation/shared_reference/data/objective_tuning/per_amplicon.jsonl` | 44,892,660 | `d12f7a36a78cb9061d04d819a60a1cc708d3741a85bf2cd6e31246a482536048` | `stage_o.py`, `paper_numbers.py` |
| `gem_flux_validation/data/main/rows/` (200 files, 364 MB) | | `e8313b4930725b977cb4ebdba703bf3d833fd2cc790b2da5c1ee20c97259af1e` (sha256 of the sorted `sha256sum` listing) | `flux_gem_score.py` (the stored arm rows) |
