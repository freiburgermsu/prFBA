# Consensus gene content: full EC benchmark, two refinements, kernel extensions, flux harnesses (results)

Run 2026-12-11 under `CONSENSUS_RUN_RULE.md` (written ~12:32 PM CST, clarifications 1–8 at ~12:42 PM, 9–11 at ~1:22 PM, 12 at
~1:55 PM and 13 (Part 4b) at ~2:25 PM CST, from the session's tool-call times; the rule's own section headers give estimates
3–15 minutes later, see the correction appended to the rule). Each was written before the runs it governs: 1–8 before the
similarity build (12:48 PM) and the EC run (12:51 PM); 9–11 after the Part 1–3 scoring (finished 1:21 PM) and before any
consensus genome or model (the genome stage started at 1:22:52 PM, 26 s after the append, and finished at 1:42 PM; the first
consensus model run, a one-organism test, started at 1:52 PM; the 1:19 PM neighbourhood stage behind clarification 11 had
already computed the vote's q, family sets and q_r); 12 at 1:55 PM, during that test, and before the first R1 model: the test,
which carried the pre-amendment R1 arm, was stopped after 3 min 47 s and relaunched at 1:56 PM, and in the relaunch the FL
builds that precede R1 took about 6 minutes, so it very likely never reached R1; 13 before the Stage O population (started
2:25:55 PM, 47 s after the append; written 2:29 PM) and the rebuild control (launched 2:30 PM). Clarifications 14 and 14a (the tree
kernel outside the pilot, Part 3(c″)) were appended at 5:25 PM and 5:35 PM CST, after Andrew's go-ahead at ~5:22 PM and before
the tree run started (5:35:58 PM). Code and outputs are in `consensus/`. Nothing is committed.

## Controls

- **Pilot reproduction.** Rebuilt from the hit files by the new code: all 2,887 of 2,887 pilot neighbour lists, and all 2,887
  of 2,887 pilot-C predictions, are identical (`work/ec/run_meta.json`).
- **Reaction projection.** The reaction sets built from PGFam sets reproduce the stored `rxn_role` for all 223 sampled
  genomes.
- **Abstention.** It matches `exact_tie`'s predictions file for every query (0 mismatches). Answered cells never needed the
  reps fallback, and no answered cell lacked neighbours. Every neighbour had a PGFam set (excluded weight 0).
- **Forced route** (the 6,850 cells where `exact_tie` abstains; distinct queries, with cells in parentheses):
  - 6,427 queries (6,815 cells) used the floor-free stage 0;
  - 3 queries (3 cells) used the `legacy_forced` reps;
  - 32 queries (32 cells) had hits, but none passed the reliability gate and their `legacy_forced` selection was empty too, so
    they predict nothing (F1 0).
- **Similarity matrices for (c).** They match direct pairwise counts on 200 spot checks.

## Part 1. EC benchmark (63,871 cells, 2,376 holdout groups; `exact_tie` abstains on 10.7%)

Population F1 counts abstentions as 0. CIs come from a cluster bootstrap over holdout groups (`group_id`: connected components
of genomes linked by a shared genus, a shared amplicon or 16S identity; fold 0 is a single group of 15,953 cells).

| Arm | Population F1 | F1 on CV-answered cells (57,021) |
|---|---|---|
| **CV** (consensus, PGFam vote, shipped abstention) | 0.709 | 0.794 |
| CV_forced (forced to answer; coverage 0.9995, the 32 cells of the Controls predict nothing) | 0.773 | — |
| CV_ec (EC-unit vote) | 0.713 | 0.798 |
| `prfba_exact_tie` (shipped) | 0.685 | 0.767 |
| `prfba_legacy_forced` | 0.747 | 0.769 |
| `base_nn1` | 0.745 | 0.766 |
| PICRUSt2 | 0.779 | 0.796 |

| Endpoint | All cells | Outside the pilot's 263 groups (folds 1–4) |
|---|---|---|
| **P1** CV − `exact_tie`, population F1 | **+0.024** [0.022, 0.026] | +0.024 [0.021, 0.028] |
| **P2** CV − PICRUSt2, CV-answered cells | **−0.0022** [−0.0066, +0.0004] | −0.0035 [−0.0055, −0.0014] |
| CV − `legacy` (abstaining), population | +0.022 [0.020, 0.024] | +0.022 [0.020, 0.025] |
| CV_forced − PICRUSt2, population | −0.006 [−0.011, −0.003] | — |
| CV_forced − `legacy_forced`, population | +0.025 [0.024, 0.028] | — |
| CV_ec − CV, answered | +0.0045 [0.0036, 0.0052] | — |

- **P1 clears the SESOI** (0.02): the CI's lower bound is above it in both populations. Coverage is identical by construction,
  so the whole gain is inference: the vote over relatives beats copying the tied reps. Against the legacy reducer the gain is
  +0.022, its lower bound at the threshold.
- **The outside-pilot cells are not fresh evidence for P1.** E3's thresholded gain over the union (which CV_ec reproduces:
  +0.031 [0.028, 0.033] over `exact_tie` on answered cells) had been scored on every answered cell before the vote was proposed,
  so P1 was largely predictable from it.
- **P2: within the SESOI, slightly below PICRUSt2.** On the cells prFBA answers, the vote trails PICRUSt2 by 0.0022, and by
  0.0035 outside the pilot's groups, where the interval excludes 0. Every bound is inside ±0.02, but it is not a tie.
- **Most of PICRUSt2's population lead is the abstention.** CV trails PICRUSt2 by 0.070 [0.059, 0.086] in population F1,
  largely because it abstains, like the shipped selector, on 10.7% of cells; forced to answer, the vote still trails by 0.006
  [0.003, 0.011], so abstention accounts for about 0.064 of the gap.
- **Below the family floor** (rank-1 identity < 0.865, 6,775 cells, all abstained by the shipped selector), the forced vote
  scores 0.599 against PICRUSt2's 0.634 and `legacy_forced`'s 0.567. At ≥ 0.945 the forced vote is level with PICRUSt2
  (−0.0003 [−0.0028, +0.0016]); at 0.865–0.945 it is slightly below (−0.0042 [−0.0109, −0.0001]; outside the pilot's groups
  −0.0067 [−0.0095, −0.0041]). Of the forced vote's population gap to PICRUSt2, 61% lies below the floor and 37% in the
  0.865–0.945 band (outside the pilot's groups 58% and 45%; the ≥ 0.945 band is slightly negative there):

  | Rank-1 identity | n | CV_forced | PICRUSt2 | `exact_tie` |
  |---|---|---|---|---|
  | 0.865–0.945 | 33,554 | 0.774 | 0.778 | 0.745 |
  | ≥ 0.945 | 23,542 | 0.821 | 0.821 | 0.796 |

- **The family unit costs 0.0045 EC F1** against an EC-unit vote. This is the price of keeping gene families as the unit
  (Andrew's decision): the synthetic genome must carry genes, with function strings and weights, for the reconstruction and
  prFBA's objective to attach reactions and probabilities to.
- **Gene capture** (PGFam F1 against the truth genome, answered cells):
  - vote 0.590;
  - union of the `exact_tie` reps 0.520 (+0.070 [0.064, 0.073]);
  - `legacy_forced` reps 0.508;
  - the gain is precision: pooled precision 0.73 against 0.51, recall 0.48 against 0.51; median 1,142 families predicted per
    cell against 1,654 in the truth genome and 1,600 in the union.
- **Calibration** (Brier per candidate family, answered cells; candidates are families with q > 0 or k/n > 0):
  - q 0.025 against the reps' k/n 0.047 (−0.022 [−0.023, −0.021]);
  - most of that gap is calibration k/n could gain alone: k/n is 0 or 1 for 99% of the candidate weight, and a family at
    k/n = 1 is present 55% of the time; recalibrated out of fold by isotonic regression (100-family sample per cell, weighted to
    the full set), k/n reaches 0.033, and q still lowers Brier by 0.008 [0.007, 0.009];
  - log loss is not reported: it depends on the clip [0.005, 0.995] that k/n's zeros and ones need.
- **Consistency:** the gain over `exact_tie` holds in every fold (+0.022 to +0.025) and every region (+0.018 to +0.027).

## Part 2. Refinement 1, reaction-level consensus

- **It can only add reactions.** If a family has q ≥ 0.5, every relative carrying it also carries its reactions, so
  q_r ≥ q_p. R_rxn therefore contains R_fam, and removals are zero by construction.
- **Results** (57,021 answered cells):
  - reaction F1 0.790 (R_fam) → 0.796 (R_rxn), **+0.006 [0.005, 0.007]**;
  - outside the pilot groups +0.005 [0.004, 0.006];
  - each cell gains 29 reactions on average, 57% of them present in the truth (R_fam's pooled precision is 0.83).
- **Gate:** passed (CI excludes 0, |Δ| ≥ 0.005), so R1 models are built in the GEM harness (clarification 9). The gain is
  three-tenths of the SESOI.

## Part 3. Kernel gaps

### (a) Absolute distance: calibration (cross-fitted by fold)

| | Brier, raw q | Brier, calibrated | Δ |
|---|---|---|---|
| All answered cells | 0.0249 | 0.0239 | −0.0010 [−0.0014, −0.0007] |
| Outside the pilot groups | 0.0253 | 0.0238 | −0.0015 [−0.0017, −0.0012] |

- **Captured.** Calibration lowers Brier with a CI below 0. The coefficient on (1 − id₁) is large and negative in every fold
  (−15 to −17). The model has an interaction term, so read the distance effect from the reliability table below rather than
  from the coefficient alone.
- **The over-confidence is largest in the mid-identity tier** (observed presence 0.14–0.15 below mean q in each bin from 0.5 up
  at 0.865–0.945, against 0.03–0.04 below at ≥ 0.945; `work/ec/reliability_by_tier.txt`; observed presence rate by q bin,
  weighted to the full candidate population):

  | q bin | 0.865–0.945: mean q → observed | ≥ 0.945: mean q → observed |
  |---|---|---|
  | 0.5–0.7 | 0.59 → 0.44 | 0.60 → 0.56 |
  | 0.7–0.9 | 0.80 → 0.67 | 0.81 → 0.77 |
  | 0.9–1.0 | 0.98 → 0.83 | 0.97 → 0.93 |

- **Implication.** Membership stays raw q ≥ 0.5 (the decision). Raw q overstates probabilities for mid-identity matches;
  a distance-calibrated q describes those families better, but whether it would price prFBA's objective better is untested.

### (b) Sequencing density: genus-normalised weights

- **Selection:** β = 0.5 was selected on the pilot groups.
- **Confirmation** outside them: +0.0012 [0.0008, 0.0018] EC F1 over CV.
- **Verdict:** captured by the rule's criterion, but 6% of the SESOI.
- **The other β:**
  - β = 0.25: +0.0011;
  - β = 0 (each genus weighted as its highest-weight member): +0.0005 [−0.0003, 0.0014].

### (c) Tree shape: tree-free redundancy weights

- **Selection:** τ_r = 0.01 was selected on the pilot groups.
- **Confirmation** outside them: +0.0019 [0.0015, 0.0023].
- **Verdict:** captured, a tenth of the SESOI.
- **The other τ_r:**
  - 0.02 (not selected): +0.0026;
  - 0.005: +0.0010.

### (c′) Tree shape: patristic kernel on the pilot's local trees (descriptive)

- **Scope:** pilot cells only, on the pilot's own neighbourhoods (EC unit, one hit per genome, the query's true domain only,
  no family floor), so it is not
  paired against CV.
- **Selection:** τ_d = 0.08 was picked in all five leave-one-fold-out splits.
- **Result:** cross-validated F1 0.769 against pilot C's 0.765, **+0.0042 [0.0015, 0.0084]** (2,900 cells, 2,882 with a tree;
  `work/patristic_summary.json`).
- **Mostly not kernel width.** Tuned the same way (leave-one-fold-out over 0.005–0.08), the identity kernel picks τ = 0.015
  in every fold and reaches 0.7657. The tree kernel beats it by **+0.0035 [0.0005, 0.008]**: a small amount of information
  identity misses, with a CI that only just clears 0, on 400 genomes.
- **Gate:** the rule's confirmation gate passed (CI excludes 0), and Andrew asked for the confirmation (~5:22 PM CST,
  12-11). It ran under clarification 14 on every cell outside the pilot's groups, not only the answered ones: see (c″).

### (c″) Tree kernel outside the pilot (clarification 14; confirmation)

Run `consensus-trees` (`systemd-run --user`, FM, nice 10, 12 workers): started 5:35:58 PM CST 12-11, trees done ~9:03 PM,
scored 9:15 PM (EXIT=0); `work/trees/summary.json`, `work/trees/cells.csv.gz`. 30,307 FastTree trees, 0 failed: 30,267 for
the 30,415 queries outside the pilot's groups (the other 148 have fewer than 3 neighbours) and 40 rebuilt pilot trees for
control 3. FastTree has no GPU path, so it ran on FM's CPU (about 5 s per tree per worker); TF was saturated (load 41 on 24
threads) and poplar was under the weekend exception. "Outside the pilot's groups" is folds 1–4 only (14a). Pilot-style
neighbourhoods: the first 100 hits passing the reliability gate (200 when fewer than 3 neighbours survive), one per genome,
reference genomes of the query's true domain only (as PICRUSt2's arm), no family floor.

- **Controls (all pass):** (1) the vote recomputed by this code equals the stored vote on every answered cell, outside the
  pilot and on the pilot's cells (0 mismatches); (2) pilot-style neighbourhoods rebuilt for the pilot's keys equal the
  stored ones, 2,887 of 2,887; (3) 40 rebuilt pilot trees give the same query-to-tip distances as the stored trees (max
  difference 0); (4) the distance code equals `Bio.Phylo` on 40 pilot trees (max difference 3.3e-16).
- **Primary (EC unit, pilot-style neighbourhoods; widths fixed from the pilot):**

  | Arm | EC F1 (32,092 cells) |
  |---|---|
  | T, patristic kernel, τ_d = 0.08 | 0.7768 |
  | I, identity kernel, τ = 0.015 (the pilot's tuned pick) | 0.7730 |
  | C, identity kernel, τ = 0.02 | 0.7726 |

  - **T − I +0.0039 [0.0027, 0.0052]: confirmed** (the CI excludes 0 with T ahead); T − C +0.0042 [0.0030, 0.0055]. On the
    31,944 cells with a tree, +0.0039 [0.0027, 0.0052]; the 148 cells with fewer than 3 neighbours copy their neighbours'
    union in both arms.
  - Each kernel's grid outside the pilot peaks at the pilot's width (T at 0.08: 0.7768, 0.7649 at 0.16, 0.7680 at 0.04; I at
    0.015: 0.7730, 0.7726 at 0.02). T's prediction differs from I's on 96% of cells.
  - **By rank-1 identity tier:**

    | Tier | n | T | I | T − I |
    |---|---|---|---|---|
    | < 0.865 (below the family floor; all declined by the vote) | 3,650 | 0.623 | 0.604 | **+0.0188 [0.0127, 0.0253]** |
    | 0.865–0.945 | 17,018 | 0.773 | 0.771 | +0.0027 [0.0017, 0.0037] |
    | ≥ 0.945 | 11,424 | 0.831 | 0.830 | +0.0008 [−0.0007, +0.0025] |

  - By region, T − I ranges from +0.0009 (V7–V9) to +0.0060 (V1–V3); full-length 16S +0.0027.
- **Secondary (adoption into the vote: patristic weights inside CV's own neighbourhood and PGFam unit):**
  - τ_d chosen on the 2,514 CV-answered pilot cells: 0.08 (F1 0.7905 against CV's 0.7890); the identity control SI picks
    τ = 0.015 there (0.7892).
  - On the 28,405 CV-answered cells outside the pilot: S 0.7885, CV 0.7888, SI 0.7893.
    - **S − CV −0.0003 [−0.0009, +0.0003]: not captured.**
    - S − SI −0.0008 [−0.0016, +0.0001]; SI − CV +0.0005 [−0.00004, +0.0010].
    - Both tiers agree: S − CV −0.0003 at 0.865–0.945 and at ≥ 0.945, both CIs spanning 0.
  - 25,389 cells used the tree; 2,931 (10.3%) had a CV neighbour missing from the local tree and 85 had no tree, and those
    3,016 (10.6%) keep CV's prediction (contrast 0).
- **Post hoc, descriptive** (chosen 2026-12-12 after these results were read; `work/trees/posthoc_paired.json`, also in
  `consensus_constants.json` under `fp.trees.posthoc`):
  - below the floor (the 3,650 cells): T 0.623 against PICRUSt2 0.637 (−0.014 [−0.021, −0.006]) and CV_forced 0.597
    (+0.027 [0.020, 0.033]); but I already leads CV_forced there by +0.008 [0.005, 0.011], so part of T's lead is its
    unit and neighbourhood (EC numbers, one hit per genome, first 100 gated hits, the query's true domain only, which the
    forced vote does not use), not the tree;
  - all 32,092 cells, forced to answer: T 0.777 against PICRUSt2 0.775, +0.0022 [0.0003, 0.0043], within the SESOI; I
    −0.0016 [−0.0041, +0.0010]; T against CV_forced +0.010 [0.009, 0.012];
  - CV-answered cells: I − CV +0.0061 [0.0053, 0.0070], of which the EC unit (CV_ec − CV) is +0.0037 [0.0033, 0.0042];
    T − CV +0.0081 [0.0070, 0.0093]; T − PICRUSt2 +0.0045 [0.0027, 0.0064].
- **Reading.** The tree adds the most where relatives are distant: most of its gain is below the family floor, where the vote
  abstains (55% of T − I summed over the 32,092 cells, from 3,650 cells at +0.0188 each; 37% at 0.865–0.945 and 8% at
  ≥ 0.945), and per cell it fades with identity. Inside the vote's own neighbourhood (family floor, one per species, PGFam
  unit) it adds nothing. On the cells the vote answers, the pilot-style EC neighbourhoods are worth more than the kernel. T
  is an EC-number vote, so it yields no gene-associated genome for the objective. Using the tree below the floor would mean
  answering cells the vote now declines, which is the abstention decision, not a change to the vote.

## Part 4a. GEM flux harness

Run finished 5:49 PM CST (`consensus-gem-run`, EXIT=0); scored by `flux_gem_score.py` into `work/flux_gem/summary.json`.
200 organisms; 169 have a scoreable truth model (31 truth-gated by the harness's sanity gate, as in the harness).

- **Controls (all pass):**
  - the runner reproduces the stored truth and `s16_fl_excl` rows of 1005740.3: draft, gene-associated and final reaction
    sets, gapfill solution, Biolog vector and glucose growth (0.2251 and 0.7718; `work/flux_gem/control_1005740.3.json`);
  - the source genome and its taxon id never appear among the neighbours (asserted in `flux_gem.py` for all 400
    neighbourhoods);
  - stored 16S-arm models re-solved under the two-tier objective reproduce the stored internal glucose fluxes
    (Ruzicka 1 on 338 of 338);
  - empty gapfill scores reproduce the base consensus gapfill solution, Biolog vector and final reaction set on all 20
    control organisms (16 with a scoreable truth model);
  - the read-back penalty factor equals (2 − score)/2 to 1e-16 (2,304 reads);
  - every consensus family took its donor from the highest-weight carrier (rank 0, 298,326 FL and 283,348 V4 families);
    the global fallback was never used;
  - neighbours from the source's NCBI species carry up to 27% of the weight (FL, max) and 9.7% (V4); neighbours with no
    PGFam set carry on average 0.8% of the weight (FL, over the 199 organisms with a usable neighbour) and 1.4% (V4, all
    200). For the 200th FL organism, 3351349.3, the only neighbour (the shipped rep) has no PGFam set, so its consensus FL
    genome is the shipped genome (clarification 11); counting it, the FL mean is 1.3%.
- **Gene content improves.** Mean PGFam F1 against the truth genome (200 organisms): FL 0.718 vs the shipped genome's 0.694,
  **+0.024 [0.008, 0.041]**; V4 0.657 vs 0.567, **+0.090 [0.069, 0.112]**.
- **Primary (paired Wilcoxon, BH over 4): nothing significant.**

  | Contrast | n | Mean diff [95% CI] | Median diff | p | q (BH) |
  |---|---|---|---|---|---|
  | FL Biolog Jaccard, cons − `s16_fl_excl` | 142 | −0.037 [−0.067, −0.006] | 0 | 0.013 | 0.051 |
  | FL internal glucose Ruzicka | 151 | −0.024 [−0.056, +0.010] | −0.003 | 0.15 | 0.30 |
  | V4 Biolog Jaccard, cons − `s16_v4_excl` | 142 | −0.022 [−0.068, +0.022] | 0 | 0.76 | 0.76 |
  | V4 internal glucose Ruzicka | 152 | +0.015 [−0.018, +0.046] | 0 | 0.52 | 0.69 |

- **Secondary (uncorrected):** reaction content follows gene content for V4 only (final reaction Jaccard +0.035 [0.020, 0.053],
  gene-reaction Jaccard +0.036 [0.018, 0.057], FVA-required +0.031 [0.018, 0.044]). That comes with 12.8 [7.4, 17.9] more
  gapfilled reactions. FL Biolog MCC −0.028 [−0.058, +0.003].
- **Content × pricing (prFBA glucose-flux Ruzicka against the truth model; FL n = 151):**
  - content at two-tier −0.011 [−0.040, +0.020];
  - pricing at q instead of 1 lowers agreement on both sets (old −0.011 [−0.023, +0.001], p 0.002; consensus −0.012
    [−0.025, −0.001], p 0.001);
  - V4: content +0.022 [−0.012, +0.055]; pricing +0.002 [−0.010, +0.013] on the old set and −0.008 [−0.020, +0.003]
    (p 0.088) on the consensus set, neither significant.
- **Refinement 1 models** (FL, paired against the base consensus model):
  - a median of 6 additions per organism, each on a pseudo-gene priced at q_r;
  - Biolog +0.014 [0.003, 0.026] (p 0.052; Biolog Jaccard unchanged for 73% of the 147 organisms with Biolog data, though the
    gapfill solution changed in 130 of 169);
  - 1.9 fewer gapfilled reactions;
  - the share of gapfilled reactions the truth draft carries with a gene drops by 0.004.
- **Refinement 2 (gapfill scores from q_r, FL):** the gapfill solution changed on 168 of 169 organisms. Raw scores:
  - gapfill truth share +0.0055 [0.004, 0.007] and 0.9 fewer gapfilled reactions;
  - internal flux −0.011 [−0.027, +0.005] (p 0.017) and FVA-required −0.008 [−0.013, −0.002];
  - Biolog −0.008 (85% unchanged).

  ×2 scores move the same way, with a larger truth-share gain and a weaker flux loss: gapfill truth share +0.0087 [0.007, 0.011]
  and 0.8 fewer gapfilled reactions; internal flux −0.008 [−0.027, +0.012] (p 0.10) and FVA-required −0.010 [−0.016, −0.003];
  Biolog −0.007 (81% unchanged).
- **Reading.** The vote's gene-content gain is real on these organisms, but it does not reach the models' Biolog growth sets
  or glucose fluxes. If anything, full-length 16S consensus models agree slightly worse on Biolog growth.

## Part 4b. Stage O harness (360 amplicons)

Run finished 6:00 PM CST (`consensus-stage-o`, EXIT=0); `work/stage_o/summary.json`. 360 of 360 consensus models ok.
Contrasts are cons − union, paired by amplicon; B (population weights, primary here) and A (n ≥ 2) poolings. The values here
are rounded once from full precision (`consensus_constants.json` `fp.stage_o`); the summary's 5-dp values re-round two of them
(Q1 B's bound −0.0745 → −0.075, and the union's two-tier mean TAF 0.1415 → 0.142).

| Contrast (TAF mid) | B | A |
|---|---|---|
| **Q1** content at matched two-tier pricing | **−0.043 [−0.074, −0.017]** | −0.042 [−0.055, −0.030] |
| **Q2** each under the tuned objective | **−0.040 [−0.071, −0.016]** | −0.030 [−0.042, −0.018] |
| each under the released objective (k/n at exchange weight 100; equal to two-tier on the vote's models) | −0.042 [−0.074, −0.016] | −0.036 [−0.049, −0.024] |

- **Both clear the SESOI (0.01), with every bound beyond it.** Face min and max agree.
- **Why the TAF falls.** TAF divides each model's truth-absent gene-backed flux by its own D, and it charges only reactions the
  model has that the source lacks. It therefore credits the vote's precision and not its recall:
  - in A, the vote's models hold 123 fewer gene-backed reactions [99, 138] at a static precision +0.069 [0.057, 0.077] higher;
  - they are gapfilled with 7.0 [5.0, 8.8] more reactions;
  - in B (86.8% weight on single-rep amplicons) the gene-backed count is −14 [−44, +31] and gapfill −4.5 [−11.5, −0.03].
- **Pricing matters less on the vote's content, in A.** Tuned − two-tier is −0.011 [−0.014, −0.007] on cons (A), against
  −0.023 [−0.027, −0.019] on the union, a difference of 0.012 [0.007, 0.018]; in B the difference is 0.003 [−0.004, +0.009].
  Mean TAF (B): the union two-tier 0.141, tuned 0.131, oracle 0.123; the vote two-tier 0.099, tuned 0.091. The vote at
  two-tier pricing is below the union under oracle pricing in A (0.088 vs 0.105, −0.017 [−0.031, −0.005]); in B the gap
  (0.099 vs 0.123, −0.025 [−0.061, +0.003]) is not distinguishable from zero.
- **Rebuild control: 7 of 8 match.** The eighth (1017270.21, V4–V5) found a different gapfill solution of the same size: 45
  reactions, yield ratio 0.0062 against the stored 0.0045. Max biomass is 1.983 against 1.986, and two-tier TAF mid is 0.02934
  against 0.02886 (a difference of 0.0005, about a twentieth of the SESOI). The rebuild matches this amplicon's row from the
  first post-hoc test (`data/weighted_objective/per_amplicon.jsonl`) bitwise in D (656.27), yield ratio (0.0062), max biomass
  (1.983) and gapfill size (45), and in two-tier TAF mid to within 1e-11 (the face bounds are not bitwise); the stored Stage O row had already differed from that row (D 667.78), so the same harness and inputs gave two
  gapfill solutions of 45 reactions across runs. It is reported, not hidden.

## Decisions for Andrew

Nothing below is adopted; the shipped pipeline is unchanged.

1. **Adopt the vote as prFBA's gene content, or not.** For: P1 +0.024 over the shipped rule at identical coverage; answered
   cells within the SESOI of PICRUSt2 (P2 −0.0022, slightly below; −0.0035 outside the pilot, CI excluding 0); a family set
   about 30% smaller and more precise; Stage O truth-absent flux −0.043 (B). Against: in the GEM harness none of the four
   primary readouts improves, and FL Biolog is slightly worse (−0.037, q 0.051); the gene-family unit costs 0.0045 EC F1
   against an EC-number vote.
2. **Abstention.** About 0.064 of PICRUSt2's 0.070 population lead is cells the vote declines. Below the family floor the
   options score: the forced vote 0.597, a floor-free tree-weighted EC vote 0.623 (post hoc), PICRUSt2 0.637. Answering
   them is the larger lever, and it is a change to the selector's abstention rule, not to the vote. (Outside the pilot's
   groups, 3,650 cells; on all 6,775 below-floor cells the forced vote scores 0.599 and PICRUSt2 0.634.)
3. **Tree kernel.** It is confirmed (+0.0039 over the tuned identity kernel), but most of its gain (55%) is below the floor,
   and inside the vote's own neighbourhood it adds nothing (−0.0003). It is not worth adopting into the vote as it stands.
   Its per-cell gain is largest below the floor (+0.0188), so it matters most if those cells are to be answered. Local trees
   already exist (`work/trees/`) for 3,597 of those 3,650 cells (the other 53 have fewer than 3 pilot-style neighbours);
   they were built on the pilot-style neighbourhoods, so a forced family-unit vote's neighbours may be missing from them, as
   CV's were on 10.3% of the answered cells. An exploratory forced family-unit vote with patristic weights on those cells
   would still be cheap. It would be chosen after these results, so it is not run; it needs your go-ahead.
4. **The vote's neighbourhood.** Post hoc, on the 28,405 answered cells outside the pilot's groups, the pilot-style EC
   neighbourhoods (first 100 gated hits, one per genome, the query's true domain only, no family floor) at identity weights
   (τ = 0.015) score +0.0061 [0.0053, 0.0070] over the vote. Of that, +0.0037 is the EC unit (CV_ec − CV there; 0.0045 on
   all 57,021 answered cells, item 1); at CV's own width (τ = 0.02) the neighbourhood adds +0.0026 [0.0017, 0.0035] over
   CV_ec. A family-unit vote on floor-free neighbourhoods is untested.
5. **Calibrated pricing.** The distance calibration of q lowers Brier (−0.0010, mostly at 0.865–0.945), but no objective has
   been solved with it. In the GEM harness, pricing the vote's functions at q instead of 1 lowered FL glucose-flux
   agreement (−0.012 [−0.025, −0.001]).
6. **Refinements.** Genus flattening (+0.0012), redundancy weights (+0.0019) and the reaction-level vote (+0.006 reaction F1;
   in models FL Biolog +0.014, p 0.052) are all small. Gapfill scores from q_r raise the truth share of gapfilled reactions
   (+0.0055) at a small flux cost.
7. **Manuscript scope.** The vote is in Methods (`sec:consensus`) and Results (`sec:consensusres`), with pointers at the
   selection rules, the released estimate, the scope paragraphs and the controlled comparison. The abstract (lines 99–106)
   and the discussion (around lines 2108–2123 and 2181–2186) do not mention it. In particular, line 2114 ("PICRUSt2 is the
   more accurate predictor at every operating point") still holds for the vote itself: on its answered cells it trails
   PICRUSt2 by 0.0022 (CI spanning 0) and by 0.0035 outside the pilot's groups (CI excluding 0), and forced to answer it
   trails by 0.006. Of the post-hoc arms, the tree-weighted EC vote T, which yields no genome, leads PICRUSt2 on the vote's
   answered cells outside the pilot (+0.0045). Whether to mention the vote there is your call.
8. **Commit.** Nothing is committed:
   - the paper's `prFBA.tex` and `prfba_refs.bib` (FastTree reference) on main;
   - `presentations/make_deck.py`, the deck and `consensus_constants.json` on the `hardware-aware-alignment-dispatch` branch;
   - this directory (`picrust2_matching_review/`, untracked).
   A pre-edit backup of the 2026-12-12 changes is in `consensus/work/backup_pre_verify2_2026-12-12/`.
