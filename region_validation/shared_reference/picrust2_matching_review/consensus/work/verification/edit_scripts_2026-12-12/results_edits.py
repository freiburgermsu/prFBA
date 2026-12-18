import sys; sys.path.insert(0, '/tmp/claude-1000/-home-freiburger-Documents-prFBA/0d5f9fac-fbf1-57cf-b710-0be7653100ff/scratchpad/fix3')
from apply import apply
E = []
E.append(('''Run 2026-12-11 under `CONSENSUS_RUN_RULE.md` (written ~12:40 PM CST, clarifications 1–8 at ~12:55 PM, 9–11 at ~1:35 PM CST,
12 at ~1:58 PM and 13 (Part 4b) at ~2:40 PM CST, each before the numbers it governs). Code and outputs are in `consensus/`. Nothing is committed.''',
'''Run 2026-12-11 under `CONSENSUS_RUN_RULE.md` (written ~12:32 PM CST, clarifications 1–8 at ~12:42 PM, 9–11 at ~1:22 PM, 12 at
~1:55 PM and 13 (Part 4b) at ~2:25 PM CST, from the session's tool-call times; the rule's own section headers give estimates
3–15 minutes later, see the correction appended to the rule). Each was written before the runs it governs: 1–8 before the
similarity build (12:48 PM) and the EC run (12:51 PM); 9–11 after the Part 1–3 scoring (1:21 PM) and before any consensus
genome or model (1:42 PM and 1:56 PM; the neighbourhoods behind clarification 11 were built at 1:19 PM); 12 before the first R1
model (1:56 PM); 13 before the Stage O population and rebuild control (2:29–2:30 PM). Clarifications 14 and 14a (the tree
kernel outside the pilot, Part 3(c″)) were appended at 5:25 PM and 5:35 PM CST, after Andrew's go-ahead at ~5:22 PM and before
the tree run started (5:35:58 PM). Code and outputs are in `consensus/`. Nothing is committed.'''))
E.append(('''- **Forced route** (cells where `exact_tie` abstains):
  - 6,427 queries used the floor-free stage 0;
  - 3 used the `legacy_forced` reps;
  - 32 had hits, but none passed the reliability gate and their `legacy_forced` selection was empty too, so they predict
    nothing (F1 0).''',
'''- **Forced route** (the 6,850 cells where `exact_tie` abstains; distinct queries, with cells in parentheses):
  - 6,427 queries (6,815 cells) used the floor-free stage 0;
  - 3 queries (3 cells) used the `legacy_forced` reps;
  - 32 queries (32 cells) had hits, but none passed the reliability gate and their `legacy_forced` selection was empty too, so
    they predict nothing (F1 0).'''))
E.append(('''## Part 1. EC benchmark (63,871 cells, 2,376 genus groups; `exact_tie` abstains on 10.7%)

Population F1 counts abstentions as 0. CIs come from a cluster bootstrap over genus groups.''',
'''## Part 1. EC benchmark (63,871 cells, 2,376 holdout groups; `exact_tie` abstains on 10.7%)

Population F1 counts abstentions as 0. CIs come from a cluster bootstrap over holdout groups (`group_id`: connected components
of genomes linked by a shared genus, a shared amplicon or 16S identity; fold 0 is a single group of 15,953 cells).'''))
E.append(('''| CV_forced (answers every cell) | 0.773 | — |''',
'''| CV_forced (forced to answer; coverage 0.9995, the 32 cells of the Controls predict nothing) | 0.773 | — |'''))
E.append(('''| Endpoint | All cells | Outside the pilot's 263 groups |''', '''| Endpoint | All cells | Outside the pilot's 263 groups (folds 1–4) |'''))
E.append(('''- **PICRUSt2's population lead is the abstention.** CV's population F1 is lower than PICRUSt2's because CV, like the shipped
  selector, abstains on 10.7% of cells.''',
'''- **Most of PICRUSt2's population lead is the abstention.** CV trails PICRUSt2 by 0.070 [0.059, 0.086] in population F1,
  largely because it abstains, like the shipped selector, on 10.7% of cells; forced to answer, the vote still trails by 0.006
  [0.003, 0.011], so abstention accounts for about 0.064 of the gap.'''))
E.append(('''  | Rank-1 identity | n | CV | PICRUSt2 | `exact_tie` |
  |---|---|---|---|---|
  | 0.865–0.945 | 33,554 | 0.773 | 0.778 | 0.745 |
  | ≥ 0.945 | 23,542 | 0.821 | 0.821 | 0.796 |''',
'''  | Rank-1 identity | n | CV_forced | PICRUSt2 | `exact_tie` |
  |---|---|---|---|---|
  | 0.865–0.945 | 33,554 | 0.774 | 0.778 | 0.745 |
  | ≥ 0.945 | 23,542 | 0.821 | 0.821 | 0.796 |'''))
E.append(('''  quarter of the SESOI.''', '''  three-tenths of the SESOI.'''))
E.append(('''- **The over-confidence sits in the mid-identity tier** (`work/ec/reliability_by_tier.txt`; observed presence rate by q bin,
  weighted to the full candidate population):''',
'''- **The over-confidence is largest in the mid-identity tier** (observed presence 0.14–0.15 below mean q in each bin from 0.5 up
  at 0.865–0.945, against 0.03–0.04 below at ≥ 0.945; `work/ec/reliability_by_tier.txt`; observed presence rate by q bin,
  weighted to the full candidate population):'''))
E.append(('''- **Verdict:** captured by the rule's criterion, but a twentieth of the SESOI.''',
'''- **Verdict:** captured by the rule's criterion, but 6% of the SESOI.'''))
E.append(('''- **Result:** cross-validated F1 0.769 against pilot C's 0.765, **+0.004 [0.0015, 0.0084]** (2,900 cells, 2,882 with a tree;''',
'''- **Result:** cross-validated F1 0.769 against pilot C's 0.765, **+0.0042 [0.0015, 0.0084]** (2,900 cells, 2,882 with a tree;'''))
E.append(('''- **Gate:** the rule's confirmation gate passed (CI excludes 0). Confirming it outside the pilot's groups means one local
  FastTree tree per answered query there: about 27,000 trees (26,891 distinct queries), roughly 34 CPU-hours at the pilot's
  4.5 s per tree, with no GPU path (all answered queries would be about 51,000 trees, 64 CPU-hours). It is not launched;
  see "Decisions".''',
'''- **Gate:** the rule's confirmation gate passed (CI excludes 0), and Andrew asked for the confirmation (~5:22 PM CST,
  12-11). It ran under clarification 14 on every cell outside the pilot's groups, not only the answered ones: see (c″).

### (c″) Tree kernel outside the pilot (clarification 14; confirmation)

Run `consensus-trees` (`systemd-run --user`, FM, nice 10, 12 workers): started 5:35:58 PM CST 12-11, trees done ~9:03 PM,
scored 9:15 PM (EXIT=0); `work/trees/summary.json`, `work/trees/cells.csv.gz`. 30,307 FastTree trees, 0 failed: 30,267 for
the 30,415 queries outside the pilot's groups (the other 148 have fewer than 3 neighbours) and 40 rebuilt pilot trees for
control 3. FastTree has no GPU path, so it ran on FM's CPU (about 4.6 s per tree per worker); TF was saturated (load 41 on 24
threads) and poplar was under the weekend exception. "Outside the pilot's groups" is folds 1–4 only (14a).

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
    | < 0.865 (below the family floor; all declined by the vote) | 3,650 | 0.623 | 0.605 | **+0.0188 [0.0127, 0.0253]** |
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
    keep CV's prediction (contrast 0).
- **Post hoc, descriptive** (chosen 2026-12-12 after these results were read; `work/trees/posthoc_paired.json`, also in
  `consensus_constants.json` under `fp.trees.posthoc`):
  - below the floor (the 3,650 cells): T 0.623 against PICRUSt2 0.637 (−0.014 [−0.021, −0.006]) and CV_forced 0.597
    (+0.027 [0.020, 0.033]); but I already leads CV_forced there by +0.008 [0.005, 0.011], so part of T's lead is its
    unit and neighbourhood (EC numbers, one hit per genome, first 100 gated hits), not the tree;
  - all 32,092 cells, forced to answer: T 0.777 against PICRUSt2 0.775, +0.0022 [0.0003, 0.0043], within the SESOI; I
    −0.0016 [−0.0041, +0.0010]; T against CV_forced +0.010 [0.009, 0.012];
  - CV-answered cells: I − CV +0.0061 [0.0053, 0.0070], of which the EC unit (CV_ec − CV) is +0.0037 [0.0033, 0.0042];
    T − CV +0.0081 [0.0070, 0.0093]; T − PICRUSt2 +0.0045 [0.0027, 0.0064].
- **Reading.** The tree adds information where relatives are distant: almost all of its gain is below the family floor, where
  the vote abstains, and it fades with identity. Inside the vote's own neighbourhood (family floor, one per species, PGFam
  unit) it adds nothing. On the cells the vote answers, the pilot-style EC neighbourhoods are worth more than the kernel. T
  is an EC-number vote, so it yields no gene-associated genome for the objective. Using the tree below the floor would mean
  answering cells the vote now declines, which is the abstention decision, not a change to the vote.'''))
E.append(('''- **Controls (all pass):**
  - stored 16S-arm models re-solved under the two-tier objective reproduce the stored internal glucose fluxes
    (Ruzicka 1 on 338 of 338);
  - empty gapfill scores reproduce the base consensus gapfill solution, Biolog vector and final reaction set on 16 of 16
    scoreable control organisms;''',
'''- **Controls (all pass):**
  - the runner reproduces the stored truth and `s16_fl_excl` rows of 1005740.3: draft, gene-associated and final reaction
    sets, gapfill solution, Biolog vector and glucose growth (0.2251 and 0.7718; `work/flux_gem/control_1005740.3.json`);
  - the source genome and its taxon id never appear among the neighbours (asserted in `flux_gem.py` for all 400
    neighbourhoods);
  - stored 16S-arm models re-solved under the two-tier objective reproduce the stored internal glucose fluxes
    (Ruzicka 1 on 338 of 338);
  - empty gapfill scores reproduce the base consensus gapfill solution, Biolog vector and final reaction set on all 20
    control organisms (16 with a scoreable truth model);'''))
E.append(('''  - neighbours from the source's NCBI species carry up to 27% of the weight (FL, max) and 9.7% (V4); neighbours with no
    PGFam set carry 0.8% (FL) and 1.4% (V4) on average.''',
'''  - neighbours from the source's NCBI species carry up to 27% of the weight (FL, max) and 9.7% (V4); neighbours with no
    PGFam set carry on average 0.8% of the weight (FL, over the 199 organisms with a usable neighbour) and 1.4% (V4, all
    200). For the 200th FL organism, 3351349.3, the only neighbour (the shipped rep) has no PGFam set, so its consensus FL
    genome is the shipped genome (clarification 11); counting it, the FL mean is 1.3%.'''))
E.append(('''  - V4: content +0.022 [−0.012, +0.055], pricing ±0.''',
'''  - V4: content +0.022 [−0.012, +0.055]; pricing +0.002 [−0.010, +0.013] on the old set and −0.008 [−0.020, +0.003]
    (p 0.088) on the consensus set, neither significant.'''))
E.append(('''  - a median of 6 gene-less additions per organism;
  - Biolog +0.014 [0.003, 0.026] (p 0.052; 73% unchanged);''',
'''  - a median of 6 additions per organism, each on a pseudo-gene priced at q_r;
  - Biolog +0.014 [0.003, 0.026] (p 0.052; Biolog Jaccard unchanged for 73% of the 147 organisms with Biolog data, though the
    gapfill solution changed in 130 of 169);'''))
E.append(('''  ×2 scores behave the same.''',
'''  ×2 scores move the same way, with a larger truth-share gain and a weaker flux loss: gapfill truth share +0.0087 [0.007, 0.011]
  and 0.8 fewer gapfilled reactions; internal flux −0.008 [−0.027, +0.012] (p 0.10) and FVA-required −0.010 [−0.016, −0.003];
  Biolog −0.007 (81% unchanged).'''))
E.append(('''| **Q1** content at matched two-tier pricing | **−0.043 [−0.075, −0.017]** | −0.042 [−0.055, −0.030] |''',
'''| **Q1** content at matched two-tier pricing | **−0.043 [−0.074, −0.017]** | −0.042 [−0.055, −0.030] |'''))
E.append(('''Contrasts are cons − union, paired by amplicon; B (population weights, primary here) and A (n ≥ 2) poolings.''',
'''Contrasts are cons − union, paired by amplicon; B (population weights, primary here) and A (n ≥ 2) poolings. The values here
are rounded once from full precision (`consensus_constants.json` `fp.stage_o`); the summary's 5-dp values re-round two of them
(Q1 B's bound −0.0745 → −0.075, and the union's two-tier mean TAF 0.1415 → 0.142).'''))
E.append(('''- **Pricing matters less on the vote's content.** Tuned − two-tier is −0.011 [−0.014, −0.007] on cons (A), against −0.023
  [−0.027, −0.019] on the union. Mean TAF (B): the union two-tier 0.142, tuned 0.131, oracle 0.123; the vote two-tier 0.099,
  tuned 0.091. At flat pricing the vote's content is below the union's under oracle pricing.''',
'''- **Pricing matters less on the vote's content, in A.** Tuned − two-tier is −0.011 [−0.014, −0.007] on cons (A), against
  −0.023 [−0.027, −0.019] on the union, a difference of 0.012 [0.007, 0.018]; in B the difference is 0.003 [−0.004, +0.009].
  Mean TAF (B): the union two-tier 0.141, tuned 0.131, oracle 0.123; the vote two-tier 0.099, tuned 0.091. The vote at
  two-tier pricing is below the union under oracle pricing in A (0.088 vs 0.105, −0.017 [−0.031, −0.005]); in B the gap
  (0.099 vs 0.123, −0.025 [−0.061, +0.003]) is not distinguishable from zero.'''))
E.append(('''- **Rebuild control: 7 of 8 match.** The eighth (1017270.21, V4–V5) found a different gapfill solution of the same size: 45
  reactions, yield ratio 0.0062 against the stored 0.0045. Max biomass is 1.983 against 1.986, and two-tier TAF mid is 0.0293
  against 0.0289. This is run-to-run MILP variation, about a twentieth of the SESOI per amplicon. It is reported, not hidden.''',
'''- **Rebuild control: 7 of 8 match.** The eighth (1017270.21, V4–V5) found a different gapfill solution of the same size: 45
  reactions, yield ratio 0.0062 against the stored 0.0045. Max biomass is 1.983 against 1.986, and two-tier TAF mid is 0.02934
  against 0.02886 (a difference of 0.0005, about a twentieth of the SESOI). The rebuild reproduces this amplicon's row from the
  first post-hoc test (`data/weighted_objective/per_amplicon.jsonl`) bitwise (D 656.27, yield ratio 0.0062, max biomass
  1.983); the stored Stage O row had already differed from that row (D 667.78), so the same harness and inputs gave two
  gapfill solutions of 45 reactions across runs. It is reported, not hidden.'''))
apply('/home/freiburger/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/CONSENSUS_RESULTS.md', E, dry=('--dry' in sys.argv))
