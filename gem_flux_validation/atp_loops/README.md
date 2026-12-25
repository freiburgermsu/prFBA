# ATP from nothing in the panel-10k truth models

Scripts and results behind the report `reports/ATP from nothing in panel models.pdf` (also `.html`). 18% of the panel-10k truth models made ATP from
water and protons. The report gives the cause (a gapfilling screen that switched itself off), the fixes and the tests. These are metabolic models of
genomes; the prFBA objective is not involved.

| Step | Scripts | Main results in `data/` |
|---|---|---|
| Extent and loops of the leaky models | `extent.py`, `loop_census.py`, `census_an.py`, `families.py`, `loop_thermo.py` | `extent.tsv`, `loop_census.jsonl`, `families.json`, `loop_steps.json` |
| Why the screen failed | `replay.py`, `replay_an.py`, `raw_draft.py`, `debug_nogrowth.py`, `why_nogrow.py` | `replay.jsonl`, `raw_draft.jsonl` |
| Fixes 2 and 3 (prototypes; the final code is cshenry/ModelSEEDpy#116) | `resolve_patch.py`, `fix3_an.py`, `failures.py` | `fix3.json` |
| Template edits (ModelSEEDTemplates#22) | `template_patch.py`, `edits_table.py`, `twin_loops.py`, `bigg_bounds.py`, `pr14_evidence.py`, `pr14_text.py` | `edits.json`, `bigg_bounds.json`, `pr14_tests.json` |
| Rebuild arms and their comparison | `arm_build.py`, `arms_an.py`, `trial_an.py`, `headline_an.py`, `retro.py`, `retro14.py`, `yield_census.py`, `yield_an.py`, `queue*.sh`, `run_*.sh` | `arms_summary.json`, `trial.json`, `headline.json` |
| Twelve more reactions (ModelSEEDTemplates#23, follow-up to #22) | `nine_census.py`, `nine_an.py`, `nine_pairs.py`, `split_arm.py`, `tetra_*.py`, `all3_*.py`, `cyt3_*.py`, `cytc_routes.py`, `nine_evidence.py`, `nine_text.py` | `nine_census.jsonl`, `nine_tests.json`, `tetra_tests.json`, `all3_tests.json`, `cyt3_census.json` |
| BV-BRC name of the Na+ pyrophosphatase (ModelSEEDTemplates#20) | `napase_drafts.py`, `napase_census.py`, `napase_names.py` | `napase_drafts.json`, `napase_census.json`, `napase_names.json` |
| Repair of one EmilyKin model | `repair_96e9.py` | `deployment_d100/downstream_e3/README.md` |
| Report | `report_*.py`, `figs.py`, `build_report.py`, `preview.sh` | `reports/` |

- `pr14_*` and "the 14" mean the fourteen reactions of #22, not pull request #14.
- Not committed because of their size: the rebuilt models (`data/arms/`, `data/arms_split/`), `data/yield_records.json` (from `yield_census.py`) and the logs.
  The analysis scripts of the rebuild arms need the models.
- The builds need the panel's inputs in `../data/panel10k*`, the ModelSEEDpy and ModelSEEDTemplates worktrees named in each script, and Gurobi. All of them ran on CPU.
