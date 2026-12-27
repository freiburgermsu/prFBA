# Function strings against PGFams as PrGR's vote key: scripts and results

PrGR decides which genes a probabilistic genome gets by a vote among related genomes. These scripts compare two things the vote can count: PGFams (BV-BRC's protein families) and function strings (the RAST function names), whole or split into single functions.

| Document (in `funcvote_rast/`) | Made by |
|---|---|
| `FV_PILOT_RESULT.md` | `fv_pilot/` |
| `FV_FULL_RESULT.md`, parts 1 to 3 | `fv_bench/`; full tables in `fv_bench/out/report/` |
| `FV_FULL_RESULT.md`, E3 probabilities (Brier 0.070 against 0.100) | `fvbuild/e3/` |
| `FV_FULL_RESULT.md`, reference selection (3.6% of real queries) | `fvbuild/selection/` |
| `SEED_ROUTE_RESULT.md`, part 1 (fast SEED route) | `fvwf/fast_vs_full/` |
| `SEED_ROUTE_RESULT.md`, part 2 (strings that name several functions) | `fvwf/multifunction/` |

## Set up

The scripts keep the paths they ran with.

1. Copy this folder's contents to `~/prfba_funcvote/`. This repository is at `~/Documents/prFBA`.
2. Check out branch `fv-strings` as a worktree at `~/Documents/prFBA-fv`. It holds the library: `function_strings.py`, `consensus_vote.py`, `pfunc_strings.py`, `select_references.py`, `seed_annotate.py`.
3. Python with numpy, pandas, pyarrow and orjson. Models also need cobra and Gurobi, the fast SEED route pyrodigal. Everything runs on the CPU.

## Order

**1. The store of function strings** (`scripts/`, `function_cache/fv1/`)
- `fetch_fv1.py --ids function_cache/fv1/benchmark_snapshot_set_14137.txt --out function_cache/fv1 --snapshot 2026-12-20 --tag bench14137` downloads one record per BV-BRC genome.
- `integrity_fv1.py` checks them. It expects only these 14,137 genomes, so run it before the store grows.
- `fetch_chain_1222.sh` adds the rest of the catalogue's genomes. The E3 calibration needs them; the comparison itself does not. Its two id lists are too large to keep here.
- BV-BRC changes: a new download can differ from the snapshot. `ec.md`, `gem_p10kfix.md` and `stageo_repaired.md` give the hash of the records they used.

**2. Pilot** (`fv_pilot/`, about 5 minutes): `fv_pilot.py run`, `fv_pilot.py score`, then `tfam_check.py` from inside the folder.

**3. Full comparison** (`fv_bench/`)
- `selfcheck.py 20` first. With the present library, run it as `PYTHONPATH=~/Documents/prFBA-fv python selfcheck.py 20`. On 2026-12-26 it gave equal votes in all 80 tests.
- `full_all.sh` runs everything; it took 7.6 hours on two machines. `full.sh ec|gem|stageo` starts one part.
- `common.py` holds the three votes. `ec.py` scores gene content, `gem.py` builds and scores models, `stageo.py` measures flux on reactions the organism lacks, `report.py` writes the tables.
- `gem.py` and `stageo.py` skip finished work. To share the models between machines, copy the files of `out/gem/p10kfix/units/`.
- `hashes.sh` writes checksums of the imported files; `out/imports_start.sha256` holds those of the run.

**4. E3 probabilities** (`fvbuild/e3/`): `calib.py run --tag _alpha --alphas 8,12,16,24,32,64,128 --min-clades 3`, then `calib.py score --tag _alpha`. The catalogue comes from `pfunc_strings.py`; the stored result used one of 61,961 genomes.

**5. Reference selection** (`fvbuild/selection/`): `sel_compare.py` with `plan`, `run16s`, `mag`, `vote16s`, `deploy`, `why` and `report`, in that order.

**6. Library checks**
- `fvbuild/vote/pilot_check.py`: the library's vote equals the pilot's in 200 of 200 cells, for fold 0 and for fold 1 (`FV_FOLD=1`).
- `fvbuild/integrate/check_build.py OUT_DIR`: checks a built genome set for blank functions, probabilities outside 0 to 1 and duplicate ids. The builds in `deploy_fv` (branch `fv-domain-scripts`) call it.
- `fvbuild/seed_client/validate_a3n.py`: `seed_annotate.py` gives the stored function for 7,283 of 7,286 genes of 5 BV-BRC genomes.

**7. Strings that name several functions** (`fvwf/multifunction/scripts/`)
- `builder_test.py <ModelSEEDpy folder>`, `run_models.sh`, `models_an.py`, `census.py 2000`, `semi.py`, `vote.py`, `vote_an.py`, `vote_sep.py`, `panel_shift.py 800`.
- `kbase_path_test.py` and `kbase_path_test_fixed.py` read built genomes the way the KBase model app does, offline.
- `check/` holds the second counts, written separately. `SEED_ROUTE_RESULT.md` gives the corrected numbers.

**8. Fast SEED route** (`fvwf/fast_vs_full/scripts/`; 40 public BV-BRC genomes)
- Databases: `probe_all.py`, then `genus_cover.py`.
- Annotation: `run_e2e.py`, then `score_e2e.py`, `calls_diff.py` and `cause.py`.
- Organism names: `run_names.py 2` and `score_names.py`; `run_hints.py` and `score_hints.py`.
- Models: `drafts.py`, `models.py`, `draft_compare.py`, `score_models.py`, `b1_only.py`, `attribute.py`.
- `check/` holds the second counts.
- Run this way, no script sends the public SEED server more than two requests at once.

## Inputs that are not in this repository

- **The record index `fv_index.sqlite`** (4.8 GB): `function_strings.py` builds it from the records when it is missing.
- **EC benchmark:** 16S hits, predictions and reference sets under `region_validation/shared_reference/data/` (run artefacts, ignored by git).
- **`fv_bench/gem.py`:** the function-set digests of an earlier run, `consensus/work/flux_gem/genomes/`.
- **`fv_bench/stageo.py`:** the Stage O code and inputs in `picrust2_matching_review/blend_stage_o/`.
- **Model code:** ModelSEEDpy 601c1ce (`~/Documents/ModelSEEDpy-p10kfix`) and e1a4d70 (`ModelSEEDpy-c2e31a0-gfcand`), both public on branch `p10k-gapfill-fixes` of `freiburgermsu/ModelSEEDpy`, ModelSEEDTemplates 21a8084 (`ModelSEEDTemplates-c12run`), ModelSEEDDatabase e8446e3e.
- **`fvwf/`:** the genome sample, stored routes and `score_venues.py` of `~/prfba_funcvote/venue_pilot/`; `scripts/match.py` and `out/sets.json` of `~/prfba_funcvote/borrow/`.
- **`report.py`:** the PDF step calls `~/Documents/repo_reports/md_to_pdf.py`. The JSON and markdown are written before it.
- **`sel_compare.py deploy`, `genus_cover.py`, `kbase_path_test*.py`:** files of other projects.

## Differences from the original run

- **Library version:** the full comparison ran with a `function_strings.py` from before the first commit on `fv-strings` (its checksum is in `out/imports_start.sha256`). The self-check above used the present version.
- **Two files without a script:** `similarity_source_genomes.json` and `similarity_accuracy.json` in `fvwf/fast_vs_full/out/` come from an interactive step. `check/c7.py` recounts the second.
- **`census_summary.json`** is the summary part of `census.json`.
