# Function strings against PGFams in the PrGR vote: the full comparison

Written 2026-12-22, 10:28 PM CST. Comparisons only: no pass/fail bar was set, and the choice is Andrew's.
"Function strings" means the vote on single functions, with multi-function strings split (Andrew, 12-22). Both votes use the same relatives, weights and 0.5 cut. Two things differ: what is counted, and that today's PGFam version also adds, without a vote, the selected genomes' functions that have no PGFam. The function-string version adds nothing unvoted.

*Note, 2026-12-26: a fault in the taxonomy lookup (retired NCBI ids) is being repaired. The numbers on metabolic models (section 2) may change slightly; those of sections 1 and 3 do not.*

## In short

| Test | Function strings against PGFams |
|---|---|
| **Gene content**, 28,405 unseen cases | **Better,** by a small and very consistent margin (about 0.01 F1) |
| **Models**, 200 organisms | **Better on average on all 14 measures;** clearest for V4 |
| **Flux on reactions the organism lacks**, 360 cases | **No measurable difference** |
| **Genomes from outside BV-BRC** | **Not tested:** the benchmark has none |

## 1. Gene content

57,021 answered cases, split into the 263 groups already used for the pilot and 2,035 groups not looked at before. This is the unseen part.

| F1 | PGFams | Function strings | Change (95% CI) |
|---|---|---|---|
| EC numbers, organism's own annotation as truth | 0.811 | 0.820 | +0.010 (0.009 to 0.010) |
| EC numbers, PGFam-based truth | 0.785 | 0.792 | +0.007 (0.006 to 0.007) |
| Model reactions | 0.806 | 0.819 | +0.013 (0.012 to 0.013) |
| Named functions | 0.703 | 0.724 | +0.021 (0.020 to 0.021) |

- **The gain on the PGFam-based truth depends on the unvoted additions.** That truth can't count functions without a PGFam, so adding them there only hurts. Against the PGFam vote without them, the gain is 0.003 (0.002 to 0.004), not 0.007.
- With the organism's own annotation as truth it is the other way round: the additions help the PGFam vote by 0.007 (pilot groups), so the gains there are against its better form.
- The pilot groups gave almost the same changes.
- **It holds in every subgroup:** all eight 16S regions, near and distant relatives, and any level of PGFam coverage. The gain is largest where PGFams are sparse (+0.015 against +0.005 on EC numbers).
- Splitting multi-function strings accounts for about 0.0015 of the 0.010.
- This benchmark's own mark for a change that matters, set earlier, is 0.02. Only the named-function gain reaches it.
- Against PICRUSt2 on EC numbers: +0.025 with the organism's own annotation as truth, and level (−0.0005, −0.003 to +0.002) with the PGFam-based truth.

## 2. Metabolic models

200 organisms, split strings, repaired gapfiller. Each score compares a model with the organism's own model (1 = identical).

| | PGFams | Function strings | Change (95% CI) |
|---|---|---|---|
| **Full-length 16S** | | | |
| Glucose fluxes | 0.622 | 0.637 | +0.014 (0.001 to 0.030) |
| Growth on Biolog media | 0.506 | 0.524 | +0.018 (−0.000 to 0.038) |
| Gene-backed reactions | 0.799 | 0.812 | +0.014 (0.009 to 0.018) |
| **V4** | | | |
| Glucose fluxes | 0.559 | 0.581 | +0.022 (0.008 to 0.037) |
| Growth on Biolog media | 0.391 | 0.437 | +0.046 (0.025 to 0.069) |
| Gene-backed reactions | 0.747 | 0.767 | +0.019 (0.014 to 0.025) |

- **It is an average, not a rule:** glucose fluxes improve in 107 organisms and get worse in 69 (full-length), and in 111 against 75 (V4).
- All models built and passed every check. None makes ATP from nothing.

## 3. Flux on reactions the organism lacks

360 cases from the genus-held-out benchmark (Stage O), repaired gapfiller. Lower is better.

| | PGFams | Function strings | Change (95% CI) |
|---|---|---|---|
| Share of flux on absent reactions | 9.2% | 9.1% | −0.1 points (−1.4 to 1.3) |
| The same, tuned prFBA objective | 8.2% | 8.0% | −0.3 (−1.5 to 1.2) |
| The organism's reactions recovered | 80.8% | 83.0% | +2.2 (1.5 to 2.8) |
| Model's gene-backed reactions that are right | 85.8% | 85.5% | −0.3 (−0.7 to 0.0) |
| Gapfilled reactions | 80.8 | 77.2 | −3.6 (−5.7 to −2.0) |

- Function strings recover more of the organism's reactions and need less gapfilling, without more false flux. They do not reduce it either.
- 57 cases get worse by more than one point, 64 get better, and 239 barely move.
- The interval is wide, because 87% of the weight rests on the 60 cases with a single selected genome.

## What this does not show

- **Outside genomes.** Letting in genomes that BV-BRC never annotated is the main argument for function strings, and nothing here measures it.
- **The new probabilities in flux.** Function-based E3 probabilities scored better than PGFam-based ones on gene content (Brier 0.070 against 0.100, pilot groups), but no model has used them yet.
- **Real growth data.** Truth is always the organism's own annotated genome or model.

## If function strings are chosen

- **Rebuild:** both deployments (3,225 and 3,755 genomes) and their KBase copies, and the panel's 43,241 arm models.
- **Reference selection barely depends on the choice:** there, PGFams only break ties between genomes of one species. Switching changes which of them is picked for 3.6% of real queries.
- **Code:** all parts are written and reviewed one by one; testing them together is under way.
- **Mixed sources:** SEED names 3.6% of the genes BV-BRC calls hypothetical, so SEED-annotated genomes bring slightly more functions into a vote.

## Corrected on 12-23

Another session recomputed this report for the manuscript. Three rounded values and the V4 organism counts were wrong by a little (they are fixed above), and the effect of the unvoted additions was missing. The conclusions in the first table are unchanged.

## Checks

- The code was reviewed independently before the run (three major faults fixed), and its votes equal the new PrGR code in 80 of 80 tests.
- The shipped PGFam vote is reproduced in 28,394 of 28,405 unseen cases and 28,608 of 28,616 pilot ones.
- Glucose fluxes, gene-backed reactions and the flux averages were recomputed from the raw records with separate code: the changes agree to within 0.001.
- Nine report and panel scripts of other sessions changed during the run. None of them is loaded by this comparison.

## Compute

FM and TF, CPU only, because the solver and gapfilling have no GPU version. TF built the models of 72 organisms, after giving bit-identical results on 40 test models. 2:48 PM to 10:26 PM CST on 12-22.

Data: `~/prfba_funcvote/fv_bench/out/` (full tables in `report/ec.pdf`, `gem_p10kfix.pdf`, `stageo_repaired.pdf`).
