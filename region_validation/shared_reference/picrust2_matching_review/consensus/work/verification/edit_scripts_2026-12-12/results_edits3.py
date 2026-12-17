import sys; sys.path.insert(0, '/tmp/claude-1000/-home-freiburger-Documents-prFBA/0d5f9fac-fbf1-57cf-b710-0be7653100ff/scratchpad/fix3')
from apply import apply
R='/home/freiburger/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/'
E = []
# #12 header timing
E.append(('''Each was written before the runs it governs: 1–8 before the
similarity build (12:48 PM) and the EC run (12:51 PM); 9–11 after the Part 1–3 scoring (1:21 PM) and before any consensus
genome or model (1:42 PM and 1:56 PM; the neighbourhoods behind clarification 11 were built at 1:19 PM); 12 before the first R1
model (1:56 PM); 13 before the Stage O population and rebuild control (2:29–2:30 PM).''',
'''Each was written before the runs it governs: 1–8 before the
similarity build (12:48 PM) and the EC run (12:51 PM); 9–11 after the Part 1–3 scoring (finished 1:21 PM) and before any
consensus genome or model (the genome stage started at 1:22:52 PM, 26 s after the append, and finished at 1:42 PM; the first
consensus model run, a one-organism test, started at 1:52 PM; the 1:19 PM neighbourhood stage behind clarification 11 had
already computed the vote's q, family sets and q_r); 12 at 1:55 PM, during that test, and before the first R1 model: the test,
which carried the pre-amendment R1 arm, was stopped after 3 min 47 s and relaunched at 1:56 PM, and in the relaunch the FL
builds that precede R1 took about 6 minutes, so it very likely never reached R1; 13 before the Stage O population (started
2:25:55 PM, 47 s after the append; written 2:29 PM) and the rebuild control (launched 2:30 PM).'''))
# #20
E.append(('''The gain is a
  three-tenths of the SESOI.''', '''The gain is
  three-tenths of the SESOI.'''))
# (c'') intro: truth-domain
E.append(('''threads) and poplar was under the weekend exception. "Outside the pilot's groups" is folds 1–4 only (14a).''',
'''threads) and poplar was under the weekend exception. "Outside the pilot's groups" is folds 1–4 only (14a). Pilot-style
neighbourhoods: the first 100 hits passing the reliability gate (200 when fewer than 3 neighbours survive), one per genome,
reference genomes of the query's true domain only (as PICRUSt2's arm), no family floor.'''))
# #11/#19
E.append(('''| < 0.865 (below the family floor; all declined by the vote) | 3,650 | 0.623 | 0.605 | **+0.0188 [0.0127, 0.0253]** |''',
'''| < 0.865 (below the family floor; all declined by the vote) | 3,650 | 0.623 | 0.604 | **+0.0188 [0.0127, 0.0253]** |'''))
# secondary fallback share
E.append(('''  - 25,389 cells used the tree; 2,931 (10.3%) had a CV neighbour missing from the local tree and 85 had no tree, and those
    keep CV's prediction (contrast 0).''',
'''  - 25,389 cells used the tree; 2,931 (10.3%) had a CV neighbour missing from the local tree and 85 had no tree, and those
    3,016 (10.6%) keep CV's prediction (contrast 0).'''))
# post hoc bullet: truth domain
E.append(('''    unit and neighbourhood (EC numbers, one hit per genome, first 100 gated hits), not the tree;''',
'''    unit and neighbourhood (EC numbers, one hit per genome, first 100 gated hits, the query's true domain only, which the
    forced vote does not use), not the tree;'''))
# #9/#17 reading
E.append(('''- **Reading.** The tree adds information where relatives are distant: almost all of its gain is below the family floor, where
  the vote abstains, and it fades with identity.''',
'''- **Reading.** The tree adds the most where relatives are distant: most of its gain is below the family floor, where the vote
  abstains (55% of T − I summed over the 32,092 cells, from 3,650 cells at +0.0188 each; 37% at 0.865–0.945 and 8% at
  ≥ 0.945), and per cell it fades with identity.'''))
# #9/#17 + #14 decision 3
E.append(('''3. **Tree kernel.** It is confirmed (+0.0039 over the tuned identity kernel), but almost all of its gain is below the floor,
   and inside the vote's own neighbourhood it adds nothing (−0.0003). It is not worth adopting into the vote as it stands.
   It matters only if the cells below the floor are to be answered. The local trees for those queries already exist
   (`work/trees/`), so an exploratory forced family-unit vote with patristic weights on those 3,650 cells would be cheap.''',
'''3. **Tree kernel.** It is confirmed (+0.0039 over the tuned identity kernel), but most of its gain (55%) is below the floor,
   and inside the vote's own neighbourhood it adds nothing (−0.0003). It is not worth adopting into the vote as it stands.
   Its per-cell gain is largest below the floor (+0.0188), so it matters most if those cells are to be answered. Local trees
   already exist (`work/trees/`) for 3,597 of those 3,650 cells (the other 53 have fewer than 3 pilot-style neighbours);
   they were built on the pilot-style neighbourhoods, so a forced family-unit vote's neighbours may be missing from them, as
   CV's were on 10.3% of the answered cells. An exploratory forced family-unit vote with patristic weights on those cells
   would still be cheap.'''))
# #13/#18 decision 4
E.append(('''4. **The vote's neighbourhood.** On the cells the vote answers, the pilot-style EC neighbourhoods (first 100 gated hits,
   one per genome, no family floor) at identity weights score +0.0061 over the vote, of which +0.0037 is the EC unit. A
   family-unit vote on floor-free neighbourhoods is untested.''',
'''4. **The vote's neighbourhood.** Post hoc, on the 28,405 answered cells outside the pilot's groups, the pilot-style EC
   neighbourhoods (first 100 gated hits, one per genome, the query's true domain only, no family floor) at identity weights
   (τ = 0.015) score +0.0061 [0.0053, 0.0070] over the vote. Of that, +0.0037 is the EC unit (CV_ec − CV there; 0.0045 on
   all 57,021 answered cells, item 1); at CV's own width (τ = 0.02) the neighbourhood adds +0.0026 [0.0017, 0.0035] over
   CV_ec. A family-unit vote on floor-free neighbourhoods is untested.'''))
# #10 decision 7
E.append(('''In particular, line 2114 ("PICRUSt2 is the
   more accurate predictor at every operating point") stays true of prFBA as shipped, but not of the post-hoc vote on its
   answered cells. Whether to mention the vote there is your call.''',
'''In particular, line 2114 ("PICRUSt2 is the
   more accurate predictor at every operating point") still holds for the vote itself: on its answered cells it trails
   PICRUSt2 by 0.0022 (CI spanning 0) and by 0.0035 outside the pilot's groups (CI excluding 0), and forced to answer it
   trails by 0.006. Of the post-hoc arms, the tree-weighted EC vote T, which yields no genome, leads PICRUSt2 on the vote's
   answered cells outside the pilot (+0.0045). Whether to mention the vote there is your call.'''))
# #16
E.append(('''The rebuild reproduces this amplicon's row from the
  first post-hoc test (`data/weighted_objective/per_amplicon.jsonl`) bitwise (D 656.27, yield ratio 0.0062, max biomass
  1.983);''',
'''The rebuild matches this amplicon's row from the
  first post-hoc test (`data/weighted_objective/per_amplicon.jsonl`) bitwise in D (656.27), yield ratio (0.0062), max biomass
  (1.983) and gapfill size (45), and in two-tier TAF mid to within 1e-11 (the face bounds are not bitwise);'''))
# #24
E.append(('''| each under the shipped objective | −0.042 [−0.074, −0.016] | −0.036 [−0.049, −0.024] |''',
'''| each under the released objective (k/n at exchange weight 100; equal to two-tier on the vote's models) | −0.042 [−0.074, −0.016] | −0.036 [−0.049, −0.024] |'''))
apply(R + 'CONSENSUS_RESULTS.md', E)
# #15 rule note (my own disclosure note of 6:12 PM; completed in place, marked)
E2 = [('''- **Post hoc, not in this rule.** After the clarification-14 results were read, the tree arm T was also compared, paired by
  cell, with PICRUSt2 and CV_forced (below the family floor and over all cells) and with CV on CV-answered cells
  (`consensus/work/trees/posthoc_paired.json`). These comparisons are descriptive.''',
'''- **Post hoc, not in this rule.** After the clarification-14 results were read, further paired comparisons were computed
  (`consensus/work/trees/posthoc_paired.json`): T against PICRUSt2 and against CV_forced, below the family floor and over all
  cells; T against PICRUSt2 in the 0.865–0.945 and ≥ 0.945 tiers; I (τ = 0.015) against CV_forced below the floor and over
  all cells, and against PICRUSt2 over all cells; and, on the CV-answered cells, T against CV and against PICRUSt2, I at
  τ = 0.015 and at 0.02 against CV, CV_ec against CV, and I at τ = 0.02 against CV_ec. These comparisons are descriptive.
  (This list was completed at ~6:55 PM CST the same day, after a verification pass found the first version incomplete.)''')]
apply(R + 'CONSENSUS_RUN_RULE.md', E2)
