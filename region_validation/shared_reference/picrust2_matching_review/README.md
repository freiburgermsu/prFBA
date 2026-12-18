# prFBA vs PICRUSt2: what the sessions found about matching, and where prFBA can improve

Review written 2026-12-09, ~6:15 PM CST, at Andrew's request: "review prFBA claude sessions for
comparisons of the matching logic to that of PICRUSt, with the intention of identifying any room
for improvement of the prFBA approach."

Untracked, not committed. It changes no existing file. Section 3 was the review's only new computation; the pilot that followed is summarised in
§6 and reported in `PILOT_RESULTS.md`. It
is a post hoc, descriptive check (`neighbour_check.py`, output in `neighbour_check.log`). It ran
CPU-only on FM because it is set arithmetic over existing predictions, with no GPU path.

## 0. Sources reviewed

| When (CT) | Session | What it contributed |
|---|---|---|
| Sept 17 – Oct 15 | `0c6f5bc6` main thread | Install, as-shipped comparison and README. The main thread survives only as compaction summaries; the durable record is `region_validation/picrust2_comparison/README.md`. |
| Oct 13, ~10 AM CDT | `0c6f5bc6` subagents (workflow `wf_33ba6501`) | Design audits for the controlled benchmark. Their conclusions are distilled in `SPEC.md` §0 (D1–D23). |
| (all dates) | subagent transcripts | 1,875 subagent files mention PICRUSt2. Only their final reports were keyword-screened (parsimony, ancestral, consensus, placement, accessory); none were read in full. |
| Oct 16, 12:58 PM CDT | `99b1c5b4` | PICRUSt2 and MAGs (README §"PICRUSt2 and MAGs"; memory `picrust2-mags.md`) |
| Oct 18 – 28 | `0c6f5bc6` | Controlled result and the nested-CV vs exact-tie explanation (Oct 28, 3:43 PM CDT) |
| Nov 2 – 3 | `0c6f5bc6` | Stage E estimators and Stage O objective (`PFUNC_ESTIMATORS_RESULTS.md`, `OBJECTIVE_TUNING_RESULTS.md`) |
| Nov 17, 10:45 AM CST | `400ec395` | Full re-score; phenotype McNemar now 4/22 media for PICRUSt2 |
| **Dec 7, 11:07 PM CST** | `3952e96b` | **The only mechanism analysis found in the top-level transcripts:** Andrew asked "why does PICRUSt outperform prFBA with the same database? can some of the algorithmic benefits there improve the genome-selection method from prFBA?" The answer exists only in that transcript. The 12-09 paper session (`4896c5f5`) left it out of `prFBA.tex` for that reason. Section 2 preserves it. |

Authoritative numbers are from `data/summary_genus.json`: leave-genus-out, density 1.0, EC space,
63,871 scoreable cells. The Dec 7 answer recomputed them ad hoc over 63,890 rows, which included
unscoreable rows. It gave 0.778 / 0.686, and its precision and recall figures are answered-cell
means. The differences are in the third decimal.

## 1. The two pipelines, as compared

| Step | prFBA (shipped) | PICRUSt2 2.6.3 |
|---|---|---|
| Match | Smith-Waterman identity of the amplicon against every reference 16S. The top 100 hits (depth 100) pass a reliability gate (coverage ≥ 0.90, \|SW − edlib\| ≤ 0.02). | hmmalign to the reference MSA, then EPA-ng maximum-likelihood placement on a full-length 16S tree |
| Novelty | Tier by best identity (0.987 / 0.945 / 0.865); **abstain below 0.865** | NSTI, reported but never used to abstain (only `--min_align 0.8` drops a query) |
| Choose | Exact-tie set at the best identity, one genome per species (legacy: an 8-stage reducer). The selection is **one genome in 86% of answered cells**. | None: there is no genome choice |
| Infer | **Union** of the selected genomes' gene content. p = k/n, or E3 when n ≥ 2 (shipped 11-12; it changes p only, not the gene set). | castor max-parsimony hidden-state prediction (edge exponent 0.5) of every trait at the attachment node. This is an ancestral-state consensus over the clade. SPEC D6: it assigns the attachment node's reconstructed state, so it can never copy the nearest tip (include-self ceiling 0.934 at 8,600 tips). |

## 2. What the sessions established

**As shipped, prFBA looked better; the controlled test reversed it.**
- *As shipped*, each method used its own reference. On the 61,044 amplicons both answer (depth 100,
  exact-tie union; `prFBA.tex` l.759), prFBA's conditional EC F1 is 0.802 against PICRUSt2's 0.727.
  The README's depth-20 pair (0.798 vs 0.729, precision 0.790 vs 0.669) is unmatched: it compares
  different answered sets. The README credited picking "one good genome, not averaging many". Two
  asymmetries produced that lead:
  - prFBA searched ~315,000 BV-BRC genomes against PICRUSt2's 27,870;
  - truth was BV-BRC annotation, which is prFBA's own vocabulary.

  At depth 100 the population means are about level: union 0.723 vs 0.729; legacy 0.734, +0.005
  [+0.0006, +0.0101].
- *Controlled*: both methods used one fold-restricted reference and one answer key. PICRUSt2 scored
  **0.7787** against **0.6867** for prFBA (nested CV, which is the legacy rule). The Δ is −0.092
  [−0.107, −0.081]. It holds in all 8 regions and both domains (Archaea 0.788 vs 0.736). At leave
  family out it is −0.123.

**Decomposition (Dec 7 session, re-verified against the summary here):**

| Component | Contribution to the 0.092 gap |
|---|---|
| Abstention scored as 0 (10.7% of cells) | 0.061 (forced prFBA 0.7473 → Δ −0.031) |
| Worse answers where prFBA answers (57,021 cells: 0.769 vs 0.796) | 0.024 |
| Worse forced answers where it abstains (6,850 cells: 0.565 vs 0.634) | 0.008 |

- **prFBA ≈ copy the nearest genome.** Forced legacy scores 0.7473 and `base_nn1` 0.7451. The SPEC
  pre-registers nn1 as the bar a selection method must clear; PICRUSt2 clears it by +0.034.
- **PICRUSt2 wins on precision.** On matched cells its precision is 0.836 against 0.758, its recall
  0.778 against 0.809, and it predicts 438 ECs per genome against 506. A copied genome brings its own
  accessory ECs, while parsimony drops a trait that only one relative carries.
- **A better single genome cannot beat PICRUSt2.** The max-F1 oracle (`base_clade_max`) reaches
  0.790, only 0.011 above PICRUSt2's 0.779. To get past PICRUSt2, prFBA has to *combine* genomes.
- **Abstention is barely informative.** It scores only +0.021 over a random mask of the same size.

**What has already been tried on the inference side (Stage E, Nov 2–3, post hoc).** E3 is
identity-weighted prevalence over the top 100 hits, shrunk to a family prior.
- Thresholded at q ≥ 0.5, it changes macro F1 by **+0.032** [0.029, 0.034] against the union. That
  is about 0.799 on answered cells against PICRUSt2's 0.796: a tie, unpaired and post hoc.
- About three quarters of that gain is **support expansion**: 48.7 ECs per cell are added from
  outside the union, and 29.0 of them are true.
- **Pruning the anchor's own ECs gives little:**
  - union-only thresholding: +0.0085, below the SESOI;
  - at n = 1: +0.0058;
  - at n ≥ 2: +0.025.
- So E3 matches PICRUSt2 through *recall*. **PICRUSt2's precision mechanism has not been
  reproduced.**
- **Shipped E3 changes p only, and only at n ≥ 2.** The Stage O flux gain at n = 1 did not
  replicate. F1 gains are not flux gains.

**Phenotype and MAGs.**
- *Phenotype.* McNemar favours PICRUSt2 on 4 of 22 media, and it is +0.28 media over all genomes
  (p = 0.057). prFBA's earlier edge over nn1 is gone (p = 0.41).
- *MAGs.* PICRUSt2 has no genome input and reaches a MAG only through its 16S: about 25% of real
  GTDB MAGs carry one. prFBA's whole-genome ANI matching is a structural advantage there. Its
  0.935 vs 0.790 head-to-head is as shipped, with both asymmetries. **The MAG arm has never been
  run in the shared-reference harness.**

## 3. New checks (post hoc, descriptive; `neighbour_check.py`)

**Gate.** The recomputed `base_nn1` and `picrust2` F1 match `cells.csv.gz` on all 63,871 cells: no
cell differs by more than 1e-4, and the means are 0.7451 and 0.7787.

**a. Neighbour choice is not the gap.** PICRUSt2's placement-nearest tip
(`closest_reference_genome`) is the same genome as prFBA's identity-ranked rank-1 in only
**39.5%** of cells. Even so, copying the placement-nearest tip scores **0.7418**, against 0.7451
for copying prFBA's rank-1.
The 39.5% is a lower bound on how often the two methods pick an equivalent donor. When several
hits tie on the amplicon, which genome is rank-1 is arbitrary. The robust result is that the two
copies score the same.

| Cells | Copy placement-nearest | Copy identity-nearest | PICRUSt2 |
|---|---|---|---|
| Neighbours differ (38,653) | 0.729 | 0.734 | 0.775 |
| Neighbours agree (25,218) | 0.761 | 0.761 | 0.785 |

Phylogenetic placement does not find better donors than SW identity. The +0.034 is the
parsimony reconstruction.

**b. The gap is present at every identity and widest for distant queries.**

| prFBA rank-1 identity | n | PICRUSt2 | prFBA forced | nn1 | Gap |
|---|---|---|---|---|---|
| < 0.865 (abstains) | 6,775 | 0.634 | 0.567 | 0.569 | 0.067 |
| 0.865–0.90 | 9,008 | 0.734 | 0.703 | 0.701 | 0.031 |
| 0.90–0.93 | 14,060 | 0.784 | 0.756 | 0.752 | 0.028 |
| 0.93–0.945 | 10,486 | 0.808 | 0.779 | 0.775 | 0.029 |
| 0.945–0.96 | 10,978 | 0.819 | 0.793 | 0.790 | 0.026 |
| 0.96–0.975 | 8,961 | 0.823 | 0.800 | 0.799 | 0.024 |
| 0.975–0.987 | 3,601 | 0.823 | 0.803 | 0.801 | 0.020 |

The selector changes F1 by −0.002 to +0.004 against nn1 across the bins. PICRUSt2 is also ahead on the variable
ECs (training-panel prevalence 0.05–0.95): 0.798 against 0.775.

**c. Below the family floor, the constant baseline is worse, not better.** On the 6,850 abstained
cells:
- the constant set scores 0.491;
- a forced copy scores 0.565;
- PICRUSt2 scores 0.634.

A fallback to the global constant set would not recover the gap. A clade-specific prior was not
tested. Parsimony at a deep attachment point recovers it.

**d. prFBA's steeper density slope comes from coverage.** Slopes are per log10 reference tips,
from 25% to 100% density.

| Arm | Population F1 slope | Coverage slope |
|---|---|---|
| prFBA (legacy) | 0.107 | 0.124 |
| nn1 (copy, always answers) | 0.030 | — |
| PICRUSt2 | 0.030 | — |

- Most of prFBA's steep slope is falling abstention.
- At equal reference density, copying and parsimony gain at the same rate, so the gap of about
  0.034 does not narrow from 1,774 to 7,098 tips.
- prFBA's conditional mean barely moves (0.761 → 0.769). It is not a clean quality slope, because
  the answered set grows with density; nn1 is the clean one.
- **This sweep cannot apportion the as-shipped near-tie.** There the references differ about
  tenfold (~315k vs 27,870). At nn1's own slope, tenfold more reference is worth about +0.03 in
  copy quality, the size of the inference gap. That is an extrapolation far beyond the tested
  range, and the vocabulary asymmetry is also in play.

**e. Confidence ranking is equivalent; the predictions are not.** Ranking PICRUSt2's cells by
prFBA's rank-1 identity gives an AURC of 0.8133, against 0.8125 by its own NSTI. At every coverage
level PICRUSt2 still leads by 0.022–0.031:

| Coverage | PICRUSt2 | prFBA |
|---|---|---|
| 50% | 0.815 | 0.793 |
| 90% | 0.796 | 0.768 |

## 4. Room for improvement, ranked

**1. Predict the gene set by neighbourhood consensus for every cell, including n = 1. (Highest
value, cheapest test.)**
- Today prFBA *copies* (one genome in 86% of cells) or *unions*. Union is the wrong aggregator:
  `graduated_forced` adds near-tie genomes and moves recall to 0.826 but precision to 0.711.
- The candidate is the arm the Dec 7 answer proposed and did not run: thresholded E3 (q ≥ 0.5,
  with support expansion) as the predicted set, forced on all cells, with its rule written before it
  runs, against PICRUSt2 by paired cluster bootstrap with SESOI 0.02.
- It runs offline from the existing fold-restricted 200-hit records, with no realignment.
- **What it changes in a built genome:**
  - features are added from neighbours (mean +48.7 ECs, 29 of them true);
  - anchor features with q < 0.5 are dropped;
  - the reaction set changes, not only p;
  - added features need a donor sequence (for example, the highest-identity neighbour carrying
    the family).
- The flux consequence is untested.

**2. Make the consensus clade-aware, to capture PICRUSt2's precision. (Untested hypothesis.)**
- E3 weights *hits* by identity, so a densely sequenced sister genus can dominate the top 100.
  Parsimony weights the *tree*: each clade counts once and the attachment depth sets how core the
  prediction is.
- E3's anchor pruning gained only +0.006 at n = 1, which fits this hypothesis.
- **Clade-normalised weights.** Average prevalence within each genus or family first, then weight
  the clades by identity.
- **"Local HSP" (more direct).** Take the query's top 100–200 hits:
  - build a small tree from their full-length 16S plus the query;
  - run castor `hsp_max_parsimony` over those genomes' PGFam or EC sets.

  This keeps prFBA's 315k-genome BV-BRC reference and whole-genome vocabulary, and adds PICRUSt2's
  inference. It is the hybrid the evidence points to.
- Test either variant only after #1, as a second pre-declared arm.
- *Pilot (§6): above the 0.865 floor the vote (#1) beat local HSP; only a placement tree helped below it.*

**3. Offer a forced answer with a confidence score, instead of a hard abstention.**
- Abstention is 0.061 of the 0.092 gap and is only +0.021 better than random.
- Rank-1 identity is already as good a confidence score as NSTI (3e).
- A forced *copy* below the floor is weak (0.565 against 0.634), so this pays off only together
  with #1 or #2.
- Keep abstention as the default if the design goal still holds (no guessed metabolism in FBA).
  Expose `--forced-answer` with the tier and identity stamped on the genome.

**4. Stop investing in neighbour choice.**
- The four selection modes differ by ≤ 0.0022 in population F1, and nested CV picked legacy by 0.001–0.003 inner F1.
- The selector is within −0.002 to +0.004 of nn1 in every identity bin, and the oracle single genome caps out
  at 0.790.
- Phylogenetic placement finds no better donor (3a). Placement is worth adopting only as the
  scaffold for #2.

**5. Close the validation gaps that block claims about the shipped method.**
- **The weighting is unscored.** The controlled harness scores the *unweighted union*
  (`run_prfba_fold.py` `ecs.update`), so it validates the selector only. Shipped E3 is covered only
  by its own panel gate. Add the E3 arm from #1 to the harness.
- **The MAG arm was never controlled.** Running prFBA's ANI matching on the shared reference, with
  PICRUSt2 gated on 16S presence and its coverage reported separately, is where prFBA's matching
  most plausibly *wins*.
- **Reference size is unmeasured at the scale that matters.** The fold sweep stops at 7,098 tips.
  To know how much of the as-shipped result is reference size, rerun both methods at matched
  reference sizes beyond that.

## 5. Bottom line

- prFBA's matching is not where it loses:
  - identity ranking finds donors as good as phylogenetic placement does;
  - its confidence signal ranks cells as well as NSTI does;
  - in the fold sweep, a denser reference mostly buys it coverage; copy quality improves only as fast as PICRUSt2's.
- It loses in the **inference step**: it copies or unions genomes where PICRUSt2 reconstructs the
  ancestral state.
- The one consensus estimator already built, E3, ties PICRUSt2 on answered cells through recall
  but not precision. It is used only for p and only at n ≥ 2.
- The next decisive test is #1, cheap and offline. If it lands short on precision, #2 (local HSP)
  is the principled hybrid. *(Superseded by the pilot in §6.)*

## 6. Addendum: pilot result (2026-12-09, 11:14 PM CST)

The pilot of #1 and #2 ran on 400 genomes (2,900 cells) under `PILOT_RULE.md`; full results are in `PILOT_RESULTS.md`.
It is a post hoc pilot, so these are not citable accuracies.

- **Verdict: Go** for a full pre-registered run.
  - The identity-weighted vote (#1, tree-free) beats forced prFBA by +0.032 [0.024, 0.038] and ties PICRUSt2 (−0.001 [−0.008, +0.004]).
  - Local HSP (#2) beats forced prFBA by +0.028 [0.020, 0.037] and lands 0.005 below PICRUSt2.
- **This refines §5.** The loss is in the inference step, but what fixes it is *consensus over the neighbourhood*, not
  ancestral-state parsimony as such.
  - At or above the 0.865 floor, the vote beats local HSP (−0.0067 [−0.011, −0.002] for HSP) and matches PICRUSt2.
  - Only below the floor does parsimony on a placement tree beat the vote (+0.023 [0.005, 0.045]).
  - prFBA's top-100 neighbourhood costs nothing: PICRUSt2's own tree pruned to it ties PICRUSt2.
- The "if it lands short on precision" condition in §5 resolved as follows:
  - Above the floor, the vote is 0.02 short on precision (0.807 vs 0.827) but level on F1.
  - Below the floor, it is 0.11 short (0.543 vs 0.650), and F1 trails by 0.025.

## 7. Method elaboration (2026-12-09, 11:50 PM CST)

`METHOD_PROPOSAL.md` sets out the proposed consensus method. It covers how q relates to prFBA's gene probabilities, how
16S distance is weighted, and the expected flux effects, which are untested. Its numbers come from `elaborate_check.py`
(post hoc, descriptive, pilot cells).
