# deploy_fv: depth-100 PrGR deployments with function strings, and the domain-filter benchmark

Scripts, decision rule and reports of two pieces of PrGR work from 2026-12-24 to 12-25.
They were written and run on FM under `~/prfba_funcvote/deploy_fv/`.
The absolute paths inside the scripts still point there, and also to `~/Documents/prFBA-fvdom` (a worktree of `fv-domain`), `~/Documents/prFBA`, the two project folders, `~/prfba_funcvote/{fv_bench,fvbuild,function_cache}` and `~/Documents/repo_reports`.
To rerun them elsewhere, change those paths, in the path variables at the top and in the script bodies.

1. **Function-string rebuilds** of the two depth-100 deployments (codiffusion and EmilyKin) with the species-count domain filter.
2. **The domain-filter benchmark**: the filter scored on the genus-held-out 16S panel under a rule fixed before scoring.

## The filter and the build configuration

The filter is on branch `fv-domain`, commit `a4fc044`:
- `select_references.py`: `DomainFilter`, `TaxdumpDomains`, and the flags (`add_domain_filter_args`);
- `build_synthetic_genomes.py` registers the flags for both builders (`add_selection_args`), and `build_synthetic_genomes_parallel.py` fills the gene-family cache for the filtered candidates;
- `write_mapping_provenance.py` and `upload_kbase_genomes.py` record the filter's entry in the provenance and the KBase metadata;
- `README.md` documents it, and `tests/test_domain_filter.py` tests it.

`deployment_d100/build_d100.py` passes the flags through unchanged.

The species-count domain filter works per ASV.
It counts the distinct species among the bacterial hits and among the archaeal hits, and drops the hits of the domain with fewer species.
A tie drops nothing.
It is opt-in; without `--domain-filter` the build reproduces production.

Both builds use

```
--selection-key role --content vote --content-key role --content-sources bvbrc
--content-pricing e3 --pfunc kn --domain-filter species
```

and record the content rule
`VOTE|K=100|tau=0.02|species|reps_first=False|THR=0.5-1e-12|role|donors=none|F2=none|p=E3[role](n>=1)`
as `rule_id` in each per-ASV provenance file and in the manifest.

## Layout

| path | what it holds |
|---|---|
| `staging/run_fv_stage.sh` | Staging build of one deployment from the `fv-domain` worktree; it logs the tree's state but does not require a clean tree (the staged builds ran at `696fbc7` with the filter's 6 files uncommitted). Modes: `dryrun` lists the function records the build needs and the store lacks (`build_synthetic_genomes_parallel.py --content-function-dry-run`); `smoke` sets up a private genome-cache overlay (symlinks to the shared cache, which is never written) and runs `build_d100.py` and `check_build.py` on the first ASVs; `full` does the same for every ASV and then runs `deployment_stats.py`; `provenance` runs `write_mapping_provenance.py`. It uses an existing copy of the function-record index. Nothing uploads, and nothing is written into a project folder. |
| `staging/.run/post.sh` | The staging post-build step: provenance mode, the uploader's gates offline, the before/after table and the content comparison. |
| `staging/.run/mempoll.sh` | Polls a systemd unit's memory peak; the source of the logged peaks. |
| `final/run_fv_final.sh` | The final build. It requires the `fv-domain` tree to be clean at exactly `a4fc044`, and uses the staged inputs: the staged genome-cache overlay (copied) and the staged function-record store. |
| `final/post_final.sh` | After a final build: a file-by-file comparison with the staged build, the uploader's gates offline (token file and network blocked), and the before/after table compared with the staged one. |
| `accept/` | Acceptance of the filter, selection only (`accept_select.py`, `run_accept.sh`). The production selection without the filter is recomputed and compared record by record with the shipped audit, once with the `fv-domain` tree and once with `accept/head_tree` (a pre-filter tree). Then the same selection is run on the domain-filtered hits. |
| `compare/` | Comparisons between builds: `role_select.py` (the role-keyed selection with and without the filter, for the before/after table), `selected_before_after.py` (the per-ASV before/after table), `result_tables.py` (summary tables of the deployment report, printed), `compare_content.py`, `try1_vs_final.py`, `offline_gate.py` and `merged_taxid_leak.py`. |
| `validate/dfv_common.py` | Shared code of the benchmark: paths, the panel, and the filter loaded from the `fv-domain` worktree. Its `domain_filter()` keeps the earlier, pre-`a4fc044` filter interface. |
| `validate/dfv_bench_sel.py` | The earlier benchmark driver. Its `map` step wrote the panel domain map below and runs at `a4fc044`. Its `fold` step (through `domain_filter()`) ran against the earlier filter interface and does not run at `a4fc044`; its outputs (`validate/out/sel/`, not committed) are what `bench2/code/smoke_checks.py` reads. Superseded by `bench2/` for the scored run. |
| `validate/out/domain_map.json` | Domain and species taxid of each of the panel's 8,872 taxids, from the NCBI taxdump, with `domain_map_meta.json`. |
| `validate/bench2/PREDECLARE.md` / `.pdf` | The decision rule (R1–R3) and amendments 1 and 2. The rule and amendment 1 were written before any scoring; amendment 2 after the smoke scoring and before the full run. |
| `validate/bench2/code/` | `stage1_select.py` (selection with and without the filter, per fold and depth), `stage2_ec.py` (EC scoring), `score_dfv.py` (bootstrap and verdict), `smoke_checks.py`, `check_parse.py` and `test_gates.py`. |
| `validate/bench2/run_full.sh` | The full run: stage 1 for 5 folds at depths 100 and 200 (4 processes at once), then stage 2 for both conditions at once (10 workers each), then the scorer. |
| `validate/bench2/out/` | `verdict_d100.json` / `verdict_d200.json`, `scores_d*.json`, `REPORT_d*.md` / `.pdf`. |
| `validate/bench2/sel/`, `validate/bench2/stage2/` | The metadata of each stage-1 and stage-2 run (`f*_meta.json`, `stage2_meta.json`, `meta_all.json`). |
| `validate/bench2/smoke/` | The smoke runs, in two rounds: `out_*` and `s2/` before the review fixes of the code, `v2/` after them (its driver `v2/run_s2.sh`; the first round's driver is not kept). PREDECLARE amendment 2 lists the subsets seen; `v2/twofold/` scores their union, and `review_tail/` holds the md5 lists of a stage-1-only check. Also the negative tests of the fail-closed gates (`v2/doctor2`, `v2/doctor6`, `v2/petest`). The md5 lists are panel queries. |
| `validate/bench2/verify/` | The independent recompute, the cause analysis (with `SUMMARY_mechanism.json`), the referee's evidence (`rule/evidence.json`; the referee left no script) and the two skeptics: scripts and panel-only outputs. Some skeptic outputs came from inline runs and have no script. The scripts of the post-hoc deployment checks (`m5_deploy`, `m7_extra`, `m8_fixes`, `s9_deploy`, `d1_deploy`, `s5_clean`) are here; their outputs are not. |
| `validate/bench2/RESULT.md` / `.pdf` | The benchmark report (public copy; see its first paragraph). |

## Benchmark result

The filter does not outperform, so the package default stays off.
The pre-declared rule has three parts:
- R1: a gain in gene content in both arms;
- R2: no domain harmed beyond −0.005;
- R3: in each domain, fewer answered cells with a genome of the wrong domain, and more corrections than harms at the rank-1 hit.

R1 fails, R2 holds, and R3 fails in Archaea, so the outcome is "harm".
Details, the post-hoc cause analysis and the verification are in `validate/bench2/RESULT.md`.

## How to regenerate

Run these scripts from a separate checkout of this branch: `final/run_fv_final.sh` requires the `fv-domain` tree to be clean at exactly `a4fc044`, and that commit does not contain this folder.

**Deployments**, in the order they ran on 12-24 (the logs are not committed):
1. `accept/run_accept.sh`. Its filtered step also saved the deployment domain map that the later steps read; without it, the builds make the map from the taxdump themselves.
2. Copy the function-record index (`fvbuild/core/fv_index.sqlite`) and the E3 clade catalogue into `staging/store/`.
3. `run_fv_stage.sh <dep> dryrun`, with `DOMF=none` and with `DOMF=species`.
4. Fetch the records the dry runs list into `staging/store/fetched/` (1,089 records), and bring the catalogue copy up to date with `pfunc_strings.py build-catalogue`. The function-record section of the `fv-domain` README describes both steps.
5. A second round of dry runs; it listed nothing missing.
6. `compare/role_select.py`, without the filter and with it, for each deployment.
7. `run_fv_stage.sh codif smoke`, then `run_fv_stage.sh <dep> full`, with the full build's output saved to `log/build_<dep>.log` (the provenance mode quotes it).
8. `staging/.run/post.sh <dep> <procs>`.
9. `final/run_fv_final.sh <dep>`, then `final/post_final.sh <dep>`.

Create the folders the scripts write into first: `log/`, `staging/<dep>/`, `compare/out/`, `final/<dep>/` and `final/log/`.
The full builds of step 7 ran twice: a first round (about 7:35–8:08 PM CST) was rebuilt from 8:23 PM after review fixes, and `compare/merged_taxid_leak.py` ran during the first round (about 7:50 PM). The rebuilt staged set is the one compared below.

`final/run_fv_final.sh` exited with code 1 for both deployments, and a rerun will too.
Its closing check flags `domain_map.json` as changed, because every build with the filter rewrites that file (same 22,385 taxids before and after).
Every other step of it passed, and `post_final.sh` confirmed the outputs.
The final build's genome, genome-object, taxonomy and selection files came out byte-identical to the staged ones.
The provenance files parse equal but differ in bytes: the key order of their `function_prevalence` dict follows Python's per-process string hashing.

**Benchmark**, in a separate checkout (the run overwrites the committed outputs there):
1. Point the paths at the checkout's `funcvote_rast/deploy_fv/validate/`: `VAL` in `code/stage1_select.py` line 47 (it also supplies `dfv_common.py` and `out/domain_map.json`, and stage 1's `BENCH2` is `VAL/bench2`), `BENCH2` in `code/stage2_ec.py` line 67 and `code/score_dfv.py` line 57, and `B` in `run_full.sh` line 4. The output folders must lie under `BENCH2`.
2. `rm -r stage2` (`run_full.sh` skips stage 2 whenever `stage2/<run>/ec/` exists) and `mkdir log`.
3. `bash run_full.sh`. On FM it took 20 min 46 s.

**Inputs outside this folder:**
- the `fv-domain` worktree at `a4fc044`, and the live tree's `pfunc_estimator.py`, which stage 1 requires to equal the worktree's;
- the benchmark folds in the prFBA tree: `fold_plan.json` and `ec_scored_cells.csv.gz` (tracked); per fold, not tracked: `hits/asv_top20_alignment_hits.json` (1.3–1.5 GB), `predictions.json` (410–550 MB) and `_cache_pgfam_subset.json` (160–185 MB);
- for the scorer, the consensus folder's `ec_score.py` and `work/ec/ec_summary.json` (tracked);
- the panel files the verify scripts read: `panel_md5_seq.json`, `_cache_panel_ec.json`, the per-fold `ref_db.json`, `ref_id_db.json` and `queries.fna`, and the fold hits (not tracked);
- the NCBI taxdump (`nodes.dmp`, `names.dmp`; `merged.dmp` for `merged_taxid_leak.py`), not tracked;
- the function-string tooling `~/prfba_funcvote/fv_bench` (stage 2, and the scorer's stored `out/ec/cells_{pilot,rest}.parquet`) and `~/prfba_funcvote/fvbuild` (`check_build.py`, the record index). Both belong to the function-string work and are in this repository on branch `hardware-aware-alignment-dispatch` (commit `a2010a6`; `check_build.py` added in `d2a20a5`), under `funcvote_rast/scripts/strings/fv_bench/` and `funcvote_rast/scripts/strings/fvbuild/`. Copied to `~/prfba_funcvote/`, they match the paths here. The record index `fv_index.sqlite` (4.8 GB) and fv_bench's `out/ec/cells_*.parquet` are not committed there: `function_strings.py` builds the index from the records, and `fv_bench/ec.py` makes the cells again;
- the function-record store `~/prfba_funcvote/function_cache/fv1/records`;
- `~/Documents/repo_reports/md_to_pdf.py` for the scorer's PDFs (or `--no-pdf`);
- for the builds and the acceptance: each project's depth-100 hit table, FASTA, taxonomy table, production `mapping_provenance.json`, `gene_families_tieset.json`, the production audit and vote build, and the BV-BRC genome cache.

## Not committed, and why

- **Genome objects and genome-cache overlays.** Large; the builds make them.
- **The function-record store, its index copy and the catalogue copy.** Inputs of the builds, made by the function-string tooling (steps 2 and 4 above); the builds do not write them.
- **Per-ASV tables and manifests of the two deployments**: the before/after tables and their summaries, mapping summaries, abstention lists, build manifests, the comparison outputs (`compare/out/`), the acceptance's selection records (`accept/out/`), and the deployment domain map that lists the projects' hit taxa. They are unpublished data of those projects. The scripts that make them are here.
- **Deployment-specific analyses**, the `q34/` folder: thin-genome checks, the merged-taxid effect on the deployments, member and domain counts. Several of its scripts name individual project ASVs. Also the outputs of the benchmark's post-hoc deployment checks.
- **The skeptics' written verdicts** (`RESULTS_skeptic1.json`, `CHECKS_skeptic2.json`, `RESULTS_skeptic2.json`). They mix panel checks with deployment checks. The panel evidence behind each of their amendments is committed (`skeptic2/s3_analyze.json`, `s6_flagcheck.json`, `e1_ec.json`, `skeptic1/near_*.json`, `sym_*.json`, `mechanism/archaeal_touched_cells.tsv`).
- **The deployment report and the request notes.** They hold project member names, abundance shares and upload details.
- **The KBase upload wrapper, and all logs.** They hold workspace details.
- **Code copies**: `accept/head_tree` (2.1 GB, a plain copy; its pipeline files equal commit `696fbc7`, the parent of `a4fc044`, so `git worktree add accept/head_tree 696fbc7` makes an equivalent), `validate/snap/` (a copy of an earlier `select_references.py`), `smoke/patch/` (the patch scripts and backups used while writing `code/`), and the launch copies in `staging/.run/` (`prgr-dfv-*.sh`, `prov-*.sh`) and `final/.run/` (the same bytes as the committed scripts, or their earlier dry-run versions).
- **Run outputs that the run makes again**: the stage-1 selection dumps (`sel/*.json.gz`), the stage-2 per-cell tables, every `*.parquet` (ignored by the repository), the smoke logs and selections, the verify caches (`hits/`, `skeptic1/panel16s.json.gz`).
- **Any file over 100 MB.**

`.gitignore` in this folder keeps these out if the scripts are rerun in place.

## Naming

PrGR is the probabilistic genome reconstruction: selection, the vote, E3 pricing and the genome objects.
prFBA is only the flux simulation.
Nothing in this folder runs prFBA.
