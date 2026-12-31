# Panel-10k: what is needed to regenerate the models and scores

The 10,000-genome comparison of metabolic models (design, history and results: `../../PANEL10K_DESIGN.md`), as rebuilt on
2026-12-23 to 12-31, and the 200-organism comparison built again the same way. The models are not in the repository (60,557 for the
panel, 53,635 of them in the final comparison; 1,289 for the 1,779 arms of the 200 organisms). This folder holds the exact function
sets behind them, so that they can be built again without BV-BRC and without our genome cache.

**Two maskings.** The genus and family masks were made twice. The final ones, `gtdb/`, remove every hit that NCBI (merged ids resolved)
or GTDB r232 places in the source's genus or family; the manuscript and the slides give their scores. The ones before, `mm`, go by
NCBI's names alone; their files lie at the top of this folder and are kept for the comparison of the two. The arms without a mask are the
same in both, except 82 source-removed votes that a deeper search changed. `gtdb/` holds only what differs: 8,023 function sets that `mm` does not have.

## Pins

| Part | Version |
|---|---|
| ModelSEEDpy | `601c1ce`, branch `p10k-gapfill-fixes` of freiburgermsu/ModelSEEDpy (c2e31a0 + the three gapfiller repairs; the last two are cshenry/ModelSEEDpy#116) |
| Templates | set `curated`: `templates_curated_v7.0.tar.xz`, the exact files used. `templates_curated_edits.json.xz` names the source of every edit and the SHA-256 of each file. Built by `scripts/p10k_templates.py` from ModelSEEDTemplates `2294299`, the pull requests #9 and #11 to #22 at the commits named there, nine relatives of #22's reactions (now in #23), and the review edits listed under `PATCH` in that script |
| ModelSEEDDatabase | `e8446e3e`, branch `charge-imbalance-corrections` of freiburgermsu/ModelSEEDDatabase (ModelSEED/ModelSEEDDatabase#324) |
| Function strings | `function_strings.py` at commit `39f27fb` of this repository (branch `fv-strings`) |
| Solver | Gurobi 13.0.1 with a full license, one thread per model |
| Python 3.12 | cobra 0.29.1, optlang 1.9.1, gurobipy 13.0.1, numpy 2.4.6, scipy 1.17.1, pandas 3.0.3, orjson 3.11.7, ijson 3.5.0, taxopy 0.14.0, statsmodels 0.14.6, matplotlib 3.10.3; for ModelSEEDpy chemicals 1.3.3, chemw 0.3.5, deepdiff 6.7.1, icecream 2.1.5, Jinja2 3.1.6, requests 2.32.4 (do not pip-install the clone; `PYTHONPATH` is enough) |

The `pins` block inside `plan.json` (here and in `gtdb/`) holds the planner's settings of the first run, ModelSEEDpy c2e31a0 and templates 21a8084; the models of
the final comparison were built with the versions in this table.

## Steps

Everything runs on the CPU. The clones lie side by side in one folder, here `$GF_DOCS`:

```bash
export GF_DOCS=/path/to/folder P10K_PYTHON=/path/to/python; cd $GF_DOCS
git clone -b hardware-aware-alignment-dispatch https://github.com/freiburgermsu/prFBA
git clone https://github.com/freiburgermsu/ModelSEEDpy ModelSEEDpy-p10kfix && git -C ModelSEEDpy-p10kfix checkout 601c1ce
git clone https://github.com/freiburgermsu/ModelSEEDDatabase ModelSEEDDatabase-e8446e3e && git -C ModelSEEDDatabase-e8446e3e checkout e8446e3e
git -C prFBA fetch origin fv-strings
cd prFBA/gem_flux_validation
export PYTHONPATH=$GF_DOCS/ModelSEEDpy-p10kfix P10K_SPLIT=1 P10K_TEMPLATES=curated OMP_NUM_THREADS=1
```

1. **Lay the files out:** `$P10K_PYTHON scripts/p10k_release.py unpack`. It writes the plans, unit lists, neighbors and all function
   sets to the places the scripts read (2 GB), checks every set against its digest and the templates against their SHA-256,
   puts the templates into `$GF_DOCS/ModelSEEDTemplates-panel-curated`, and replaces no existing file.
2. **Models,** 5 to 7 CPU-minutes each, 53,635 in all for the final masks (`_mm` in place of `_gtdb` gives the 52,534 of the ones before, 45,612 of them the same); `--workers` (default 20) and `--mem-floor` (no model starts while less than
   30 GB of memory is free) should fit the machine:

   ```bash
   M=data/panel10k_fix/models_split_tpl-curated; U=units_strings_tpl-curated_gtdb.json
   $P10K_PYTHON scripts/p10k_rebuild.py run --phase truth --unitsjson $U --out $M
   $P10K_PYTHON scripts/p10k_rebuild.py run --phase arms --unitsjson $U --out $M
   ```

   Single models: `validate --unitsjson $U --units FILE --out data/panel10k_fix/check_split_tpl-curated`, with unit ids one per line in
   FILE. `scripts/p10k_watch.py` spreads the run over several machines; it, `p10k_handover.sh`,
   `p10k_start_arms.sh` and `p10k_fm_arms.sh` are written for ours.
3. **Scores:** `bash scripts/p10k_finish.sh gtdb` (`WORKERS` sets the processes at once; it solves every model once more for minimum L2), into
   `data/panel10k_fix/scores_gtdb`, then
   `$P10K_PYTHON scripts/p10k_release.py compare data/panel10k_fix/scores_gtdb`. Its exit code is about `cells.csv` only. For the masks
   before: `p10k_finish.sh mm` and `compare data/panel10k_fix/scores_mm --masks mm`. With both scored,
   `PRGR_TAXDUMP_DIR=/path/to/taxdump P10K_GTDB=$PWD/data/panel10k_gtdb/gtdb_names.json $P10K_PYTHON scripts/p10k_gtdb_compare.py` writes
   `against_ncbi_masks.json`; the folder it names holds NCBI's `nodes.dmp`, `names.dmp` and `merged.dmp`.
   Expected differences: in `against_ncbi_masks.json` two shares of the first masks by 0.0002 (weights are stored here to nine decimals, and one organism's
   last voter lies exactly on the limit); elsewhere bootstrap intervals by about 0.001, and up to 0.002 for the archaea in `context.json` (they depend on the order in
   which the processes finish); in `summary.json` the identity control, which needs the models of the first 200-organism run (not here);
   in `steps.json` the count `l2/models` (for `mm` 57,317 here and 52,523 in a clean rebuild, because our folder also held the models of earlier masks; the same holds for `gtdb`). `unnamed.json` is made only if NCBI's `nodes.dmp`,
   `names.dmp` and `merged.dmp` lie in the repository's folder (ours are of 2026-06-05).
4. **The 200-organism comparison:**

   ```bash
   mkdir -p data/main_curated_again
   MAIN200_RELEASED=1 $P10K_PYTHON scripts/main200_rebuild.py --plan data/main/plan.json --out data/main_curated_again --workers 20
   $P10K_PYTHON scripts/score.py --run data/main_curated_again --plan data/main/plan.json     # cells.csv, summary.json
   $P10K_PYTHON scripts/tables.py --run data/main_curated_again                                # numbers.json, table_gemflux.tex
   ```

   The released scores of this run are in `data/main_curated/`.

Going further back:

- **The vote:** `$P10K_PYTHON scripts/p10k_release.py vote --records DIR` fetches the function records of about 81,000 genomes (the
  77,701 that vote and the selected ones) from BV-BRC into DIR (about 8 GB with the index; two requests at a time, so days), votes again on `gtdb/neighbors.json`, and compares every arm's set with the
  released one (`--masks mm`: the masks before, 80,336 genomes, 73,122 sets). BV-BRC can have changed a genome since.
- **Selections and neighbors:** `scripts/p10k_remask.sh`; its header gives the call for the final masks. It needs the panel's 16S and MAG search records, which are too large for the
  repository.
- **Function sets of the genomes themselves:** they were read from BV-BRC's PATRIC features; the sets here are what that gave.

- **GTDB names of BV-BRC's genomes:** `scripts/p10k_gtdb_names.py`, from GTDB r232's taxonomy files and a table of BV-BRC genome ids
  and assembly accessions. The result is `gtdb/gtdb_names.json.xz`.

## Files here

Final masks, in `gtdb/`:

| File | What it is | Where `unpack` puts it |
|---|---|---|
| `summary.json`, `steps.json`, `baselines.json`, `context.json`, `unnamed.json`, `cells.csv.xz` | **the scores of the manuscript and the slides** | stay here |
| `against_ncbi_masks.json`, `baselines_ncbi_draws.json` | the two maskings compared; the baselines with random genomes drawn by NCBI's names alone | stay here |
| `panel_function_sets.bin.xz`, `function_strings_more.txt.xz` | the function sets that `mm` does not have, and the strings that are new in them | `data/panel10k_fix/vote_strings_gtdb` |
| `units.json.xz`, `vote_arms.json.xz` | the distinct models with their cells; the vote's result per arm | `data/panel10k_fix/units_strings_tpl-curated_gtdb.json`, `vote_strings_gtdb/arms.json` |
| `plan.json.xz`, `selections_16s.json.xz`, `neighbors.json.xz` | plan, 16S selections and voting genomes | `data/panel10k_gtdb/` |
| `gtdb_names.json.xz` | GTDB genus and family of 818,405 BV-BRC genomes, and whether the accession or only the assembly number matched (GTDB r232, CC BY-SA 4.0) | `data/panel10k_gtdb/gtdb_names.json` |
| `unusable.txt` | the 9 models that cannot be built or gapfilled | stays here |

At the top: the masks before (`mm`), and what both use:

| File | What it is | Where `unpack` puts it |
|---|---|---|
| `panel_function_sets.bin.xz`, `function_strings.txt.xz` | the function set of every model, and the strings they refer to (format: `scripts/p10k_release.py`) | `data/panel10k_fix/truth_sets`, `vote_strings_mm` |
| `units.json.xz` | the distinct models and the cells each one serves | `data/panel10k_fix/units_strings_tpl-curated_mm.json` |
| `truth_units.json.xz` | the first unit list; the truth models' part of it is used | `data/panel10k_fix/units_rebuild.json` |
| `plan.json.xz` | selected references, template and lineage of every organism and arm | `data/panel10k_mm/plan.json` |
| `selections_16s.json.xz` | the 16S selections behind it, with search depth | `data/panel10k_mm/selections_16s_deep5000.json` |
| `neighbors.json.xz` | the genomes that vote for each arm, with weights | `data/panel10k_mm/vote/hoods.pkl` |
| `vote_arms.json.xz` | the vote's result per arm: digest and size of the function set | `data/panel10k_fix/vote_strings_mm/arms.json` |
| `main200_function_sets.bin.xz`, `main200_weights.tar.xz` | the 1,914 genomes and the function weights of the 200-organism comparison | read directly; `data/main/weights` |
| `cells.csv.xz`, `summary.json`, `steps.json`, `baselines.json`, `context.json`, `unnamed.json` | the scores of the masks before | stay here |
| `unusable.txt` | the 11 models that cannot be built or gapfilled | stays here |
| `first_run_*` | plan and scores of the first run (2026-12-21), superseded: gapfiller fault, leaking masks | `data/panel10k/` (the summary stays here) |
| `trial_units.txt`, `tpl_trial_units*.txt`, `split_trial_compare.json` | model ids and result of the trials; the arm models in `trial_units.txt` belong to the first run's vote, whose function sets are not here | stay here |
| `manifest.jsonl` | start time, versions and order of the build runs started on our main machine | stays here |
