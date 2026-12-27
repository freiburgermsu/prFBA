# Stage O test of the reaction blend

Does adding the reaction-level vote's extra reactions to PrGR's voted genome improve prFBA's flux? It does not, and the
blend was not adopted. Result: `../BLEND_STAGE_O_RESULT.md`. Rule, fixed beforehand: `../BLEND_STAGE_O_RULE.md`.

| Step | Command | Makes |
|---|---|---|
| 1 | `python blend_stage_o.py adds` | `work/adds.json`: the reactions to add per amplicon, checked against the stored benchmark |
| 2 | `bash run_all.sh` | `work/vote.jsonl`, `work/blend.jsonl`, `work/sizectl.jsonl` (360 models each), then `work/summary.json` |

Step 2 runs `blend_stage_o.py run --arm vote`, `blend` and `sizectl`, then `blend_stage_o.py score`. It needs Gurobi and
about four hours with 10 workers; `NW` sets the number of workers. There is no GPU path.

**Inputs**
- In git: `../consensus/work/stage_o/` (the 360 amplicons and the earlier vote rows),
  `../consensus/work/ec/ec_scored_cells.csv.gz`, `../consensus/work/pgfam_sets.pkl.gz` (unpack in place), and, under
  `region_validation/shared_reference/`, `data/pfunc_estimators/stage_o_weights_E3.json` and the harness in `scripts/`.
- Not in git, all under `region_validation/shared_reference/data/`: the benchmark's fold predictions and hits (`prfba/`),
  `panel_ec_universe.json` and `weighted_objective/per_amplicon.jsonl`. The benchmark and the harness make them.
- Other repositories: ModelSEEDpy at commit `c2e31a0` (the script stops on any other) and ModelSEEDTemplates at `21a8084`.
  `run_all.sh` and the harness hold the folders these are read from.

Only `work/summary.json`, which holds every number in the result, is kept here. The per-model rows (about 3 MB per arm)
and `adds.json` (7 MB) are made by the steps above.
