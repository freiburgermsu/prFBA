# Refining bins before choosing them, with a second binning round: pilot on ten samples

Written 2026-12-23, 1:18 PM CST, by the taxfold session. Nothing has been adopted: no production MAG, run or DAS output was changed.
Andrew's direction (12-22): refine all serious candidate bins before GUNC and DAS Tool, let bins that still fail go, add a second binning round, pilot first.

## In short

- **Refining first works.** With all of today's MAGs kept, it adds **87 genomes over ten samples, against 58** in today's order (choose first, refine afterwards).
- **It holds everywhere:** more genomes in 9 of 10 samples, equal in the tenth, and the same in the five samples used before (43 against 27) as in five fresh ones (44 against 31).
- **An independent check agrees.** By CheckM1, which played no part in choosing, 79 of the 87 pass, against 48 of the 58.
- **Starting from scratch is worse:** it loses 9 of the 259 MAGs we have, for no extra genomes.
- **Few of the added genomes are high quality:** 4 of 87. They are about 72% complete with 4% contamination (medians).

**Recommendation:** run "refine first, then DAS Tool, with today's MAGs kept" on the other 29 samples.

## The options

A serious candidate is a bin of at least 250 kb, 50% complete and under 50% contaminated. All options but the last keep today's 259 MAGs untouched.

| Option | Genomes kept | Added | Today's MAGs lost | Added genomes: completeness / contamination |
|---|---|---|---|---|
| Today | 259 | – | – | – |
| Second round, choose, then refine | 317 | 58 | 0 | 73% / 3.5% |
| Second round without refining, wider candidates | 321 | 62 | 0 | |
| **Second round, refine first, then DAS Tool** | **346** | **87** | **0** | **72% / 3.9%** |
| The same, chosen by CheckM2 + GUNC instead of DAS Tool | 408 | 149 | 0 | 62% / 3.5% |
| From scratch: refine all, DAS Tool, then the second round | 337 | 87 | 9 | 69% / 3.4% |

- Of the 29 extra genomes, about 25 come from refining and 4 from offering more candidates.
- Counted once across the ten samples, the recommended option adds 56 species to today's 171.
- Refinement turned 78 of 764 failing candidates into passing ones. 349 of the 764 have no reference genome.

## Why not the option with the most genomes

Choosing directly by CheckM2 and GUNC gives 149, but the number misleads:
- **14 of them are probably not bacteria or archaea at all.** They have almost no single-copy marker genes, although CheckM2 calls them 53 to 68% complete. Phage or other mobile DNA is the likely explanation. DAS Tool lets none of them in.
- With a CheckM1 check added, its lead shrinks to 107 against 79, and most of the extra genomes are only 50 to 60% complete.

## Why not from scratch

Most lost MAGs are good pieces that DAS Tool had cut out of merged bins. The merged bins are too contaminated to be candidates, so the good piece is never offered.

## Checks

- The pilot code gave production's exact contigs for 365 of 368 MAGs, and the same keep decision for all 368.
- A second agent rebuilt all options with separate code: 1,170 of 1,170 values match.
- 15 random genomes rescored without the hit cache all pass, within 0.6 points of completeness.
- The advantage stays between 23 and 29 genomes when any one sample is left out.

## Limits

- Ten samples of 39: five from the earlier test and five drawn at random, one per sample group.
- 8 of the 87 added genomes fail CheckM1, all near the limits.
- One usable genome type is missed: a bin that becomes clean only after another genome is taken out of it.
- **A better refinement rule is under study** (`limits/`). Its cautious form rescued 96 of 252 failing production bins in a replay, against 3 for today's rule. It was not used here and still needs a test on unseen bins.

## Cost

- About 5 hours per sample: 155 minutes of binning, 88 of scoring, 57 of refining and choosing.
- **For the other 29 samples: about 2 days** with three samples at once on 24 threads. The later MAG pipeline steps on the changed samples are not included.
- All on CPU: none of these tools has a GPU version.

## Decisions for Andrew

1. Adding these genomes to production, which means rerunning the later pipeline steps on the changed samples.
2. Should the keep rule also require marker genes? One 115 kb fragment (R2A_B_H2O maxbin2.Bin.005) is kept today only because CheckM2 alone passed it.
3. The better refinement rule, once it is tested on unseen bins.

Data: `results/pilot_*.tsv`; run folders in `~/magp_refine_first/pilot/`; verification in `verify/` and `~/magp_refine_first/verify/`.
