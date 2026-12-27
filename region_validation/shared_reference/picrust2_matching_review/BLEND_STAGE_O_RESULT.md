# Stage O test of the reaction blend: result

Written 2026-12-21, 11:43 PM CST. Rule fixed before any blended model was built: `BLEND_STAGE_O_RULE.md` (8:32 PM CST, sha256 de0db22f…).
**Status:** complete. The size-matched control was added 2026-12-22, 12:41 AM CST; it did not change the numbers above it.

**Decision (Andrew, 2026-12-22, about 12:33 PM CST): not adopted.** "the blended approach seems undesirable, skip it."

## Answer

**The blend makes the flux worse, so I recommend not adopting it.** Adding the reaction-level vote's extra reactions to PrGR's voted genome sends more prFBA flux through reactions the real organism does not have.

| Truth-absent flux (lower is better) | Vote | Vote + blend | Change (95% CI) |
|---|---|---|---|
| **Main score**, equal pricing | 9.8% | 11.7% | **+2.0 points (0.1 to 4.9)** |
| Tuned prFBA objective, E3 prices | 9.0% | 10.6% | +1.6 (−0.2 to 4.5) |
| Counting gapfilled reactions too | 11.7% | 13.4% | +1.7 (0.0 to 4.4) |
| Original Stage O truth (EC numbers only), equal pricing | 9.9% | 12.3% | +2.5 (0.7 to 5.5) |

- **Verdict by the fixed rule: worse.** The change is above 1 point and its interval excludes zero.
- **How firm it is:** the interval starts just above zero. Under the tuned objective it includes zero, so that comparison alone is inconclusive. Every version of the score points the same way.
- **Scale:** on this harness the vote had cut truth-absent flux by 4.3 points against the union of the selected genomes. The blend gives back about half of that (2.5 points on the same truth, 2.0 on the main one).

## Why

- The blend adds a median of 28 reactions per model. **57% of them are in the real organism,** against 83% of the vote's own reactions.
- The added reactions carry 2.9% of the model's gene-backed flux on average, and are used in 303 of 360 models.
- **Most models barely change:** 242 of 360 move by less than 1 point (median change 0.04 points). 84 get worse by more than a point, 34 get better.

## What the blend does improve

- Gapfilling adds 3.7 fewer reactions per model (95% CI 2.7 to 4.9; 81.8 against 85.5).
- On 12-11 it raised reaction F1 by 0.006, and Biolog growth agreement by 0.014 on 169 organisms (not significant).
- The score that includes gapfilled reactions was added so this benefit would count. The blend is still worse on it.

## Control: the same number of runner-up reactions

For each model, the blend's additions were replaced by as many reactions that had lost the vote. Only 16% of those are in the real organism, against 57% of the blend's.

| Change against the vote, main score | Blend | Runner-up reactions |
|---|---|---|
| All amplicons (95% CI) | +2.0 (0.1 to 4.9) | +0.8 (−0.4 to 2.1) |
| Two or more selected genomes | +1.1 (0.4 to 2.1) | +1.6 (1.0 to 2.4) |
| Gapfilled reactions | −3.7 | −2.6 |

- **The blend cannot be told apart from adding runner-up reactions:** the intervals overlap, and which one is worse depends on the group of amplicons.
- So being right more often did not buy better flux. Adding reactions beyond the voted families raises truth-absent flux about as much either way.
- 3 of the 360 control models failed the ATP check and are left out. This control is exploratory and does not enter the verdict.

## Checks

| Check | Result |
|---|---|
| Added reactions match the 12-11 benchmark, cell by cell | 360 of 360 |
| Rebuilt vote models match the stored 12-11 rows (gapfill size, gene-backed reactions, flux, score) | 360 of 360 |
| Models built without error, both arms | 720 of 720 |
| Added reactions wrongly counted as gapfilled | 0 |

## How it was scored

- 360 16S amplicons whose organism's genome is known. Each model is built, gapfilled and solved; the score is the share of gene-backed flux through reactions the organism lacks, at the middle of the range of equally good solutions.
- **Truth:** Stage O's own truth is built from EC numbers only, so it would call an added transporter wrong even when the organism has it. The main score therefore also accepts any reaction in the organism's own gene-family set, for both models alike.
- Averages are weighted to the real mix of amplicons (87% with one selected genome). For those with two or more, the main change is +1.1 points (0.4 to 2.1).
- Intervals: bootstrap over holdout groups, 2,000 draws.

## Limits

- The score rewards precision and does not credit a missing reaction that is restored, except through gapfilling.
- The models use ModelSEEDpy c2e31a0, as on 12-11. It lacks a later gapfilling fix (311f720), found on 12-21 to change growth in some models. All 720 models here pass the ATP check, and both arms use the same version, but absolute values could shift.
- CPU only (Gurobi; no GPU path): FM, 10 workers.

Data: `blend_stage_o/work/summary.json`.
