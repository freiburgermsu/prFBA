# Stage O test of the reaction blend: rule, fixed before any blended Stage O model is built

Written 2026-12-21, 8:27 PM CST.
Andrew, 2026-12-21 (about 8:21 PM CST): "yes, also run the Stage O test and report those results."
This is the test offered on 2026-12-20 at 10:24 PM CST: does the 12-11 reaction blend steer flux toward or away from reactions the real organism has?
Naming: content prediction is **PrGR**; the weighted flux simulation is **prFBA**.

## What is tested

- **Vote:** PrGR's standard gene content, the PGFam vote (CV of `CONSENSUS_RUN_RULE.md`), in Stage O's harness exactly as in Part 4b.
- **Blend:** the same model plus the reactions the second, reaction-level vote adds.
  - Additions for a cell = R_rxn − R_fam of Part 2: q_r ≥ 0.5 over the vote's own neighbours, not reached by any winning gene family (clarification 12).
  - Each addition is the template's own reaction in its own direction, on one pseudo-gene `r1_<rxn>`, put into the draft before ATP correction, so correction and gapfilling see it (clarification 9).
  - A reaction the draft already carries with a gene is skipped; one present without a gene gets the pseudo-gene; one missing from the template is skipped. All three are counted.

## Already known (disclosure)

- EC benchmark: reaction F1 +0.006 [0.005, 0.007]; about 29 additions per cell, 57% of them in the truth genome (pooled precision of the vote's own reactions: 0.83).
- GEM harness, full-length 16S, 169 organisms: Biolog +0.014 (CI 0.003 to 0.026, p 0.052); 1.9 fewer gapfilled reactions.
- Part 4b: vote − union −0.043 TAF.
- **Expected direction.** TAF credits precision, not recall. The additions are less precise than the model they join, so a small rise in TAF is the likely result. The secondary readouts below exist so that this is not mistaken for the whole effect.

## Population, pins, harness

- The 360 Stage O amplicons with the vote's EC sets: `consensus/work/stage_o/population_vote.json`.
- `scripts/objective_tuning.py` is imported unmodified. The additions, their probabilities and the second truth are hooked in from `blend_stage_o/blend_stage_o.py`.
- ModelSEEDpy c2e31a0; templates 21a8084 (`ModelSEEDTemplates-c12run`); reversals applied; E3 weights `stage_o_weights_E3.json`; seed 1729.
- **Both arms are rebuilt here, on the same host,** because the second truth has to be scored on the vote's models too.

## Two truths

Stage O decides whether a reaction is "truth-present" from a truth model built **from EC numbers only**. The blend's reactions come from gene-family roles, including transporters and other roles with no EC number, so that truth would call such an addition absent even when the organism has it.

- **T_role (primary):** a reaction is present if it is in the harness's EC truth model **or** in the truth genome's own `rxn_role` set (the namespace the additions were voted in, and the truth of Part 2). The same truth is applied to both arms.
- **T_ec (sensitivity):** the harness's own truth, unchanged. It is a worst case for the blend.

## Pricing arms

| Arm | Pseudo-gene p | Use |
|---|---|---|
| `two_tier/lin/G0/X100` | 1 | sets each model's D; **Q1**, content at matched pricing |
| `est/lin/G0/X1` | q_r | **Q2**, the tuned prFBA objective with E3 prices |
| `est/lin/G0/X100` | q_r | secondary |

## Readouts (blend − vote, paired by amplicon)

- **Primary: Q1**, TAF face midpoint under T_role: truth-absent gene-backed flux on the optimal face / the model's own D.
- **Q2:** the same at the tuned objective.
- **Secondary:**
  - Q1 and Q2 under T_ec; face minimum and maximum.
  - **Whole-model TAF:** (truth-absent gene-backed + truth-absent gapfilled flux) / (gene-backed + gapfilled flux at the D arm's optimum), under T_role. This is the fairer total when an addition replaces a reaction that gapfilling would have added without a gene.
  - Gapfilled reactions, gene-backed reactions, static precision (both truths), yield ratio.
  - Additions per model: made, skipped, share present in the truth; and the share of D carried by the additions.
- **Pooling:** B (all answered amplicons at population weights) is primary; A (n ≥ 2) is reported. Weights are Stage O's.
- **Uncertainty:** cluster bootstrap over `group_id`, 2,000 draws, seed 1729, strata resampled within.

## Reading (SESOI 0.01 TAF, Stage O's), applied to Q1 under B

| Verdict | Condition |
|---|---|
| **Better** | estimate ≤ −0.01 and the 95% CI below 0 |
| **Worse** | estimate ≥ +0.01 and the 95% CI above 0 |
| **No meaningful change** | the 90% CI inside ±0.01 |
| **Inconclusive** | anything else |

Whether to adopt the blend is Andrew's call. Nothing is changed in production by this test.

## Exploratory control: size-matched additions

- For each amplicon, the same number of reactions as the blend actually added, drawn (seed 1729 and the amplicon key) from reactions that lost the vote: 0 < q_r < 0.5, in the template, and not carried with a gene by the draft. They get the same treatment and p = 1 at the two-tier arm.
- If the pool is smaller than the number needed, all of it is used and the shortfall is counted.
- It shows how much of any change comes from adding *any* plausible reactions. It runs after the two main arms and cannot change the verdict.

## Controls (reported, not hidden)

1. The vote's reaction sets recomputed here equal the stored benchmark per cell: `np_Rfam`, `np_Rrxn`, `n_add`, `tp_add` in `ec_scored_cells.csv.gz`. Any mismatch stops the run.
2. The rebuilt vote models against Part 4b's stored rows: n_new_rxn, n_gene_backed, D, and the two-tier TAF midpoint within 1e-6. Part 4b already showed that a rebuild can land on another gapfill solution of the same size (1 of 8), so the match rate is reported. If fewer than 80% match, the run is reported as not reproducing Part 4b.
3. Every addition is gene-backed in the gapfilled model, and none is counted as gapfilled.

## Compute

Gurobi on CPU; there is no GPU path. FM under `systemd-run`, nice 10, 8 workers of about 1.5 GB. TF is full.
