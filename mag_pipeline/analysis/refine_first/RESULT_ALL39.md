# Refining bins before choosing them: all 39 salterns samples

Written 2026-12-25, 5:25 AM CST, by the taxfold session. **Nothing has been added to production.**
This extends the ten-sample pilot (`RESULT.md`) to all 39 samples.

## In short

- **265 more genomes pass the keep rule,** and adding them changes none of today's MAGs. The set would grow from 1,051 to 1,316, or 25%.
- **They are 202 species, 84 of them new to the whole set** (406 to 490). The other 176 genomes are species that today's MAGs already have from another sample.
- **They are weaker than today's MAGs:** 72% complete against 92%, and 4% contaminated against 2% (medians). 8 are high quality.
- **A second tool largely agrees:** by CheckM1, 226 of the 265 are also at least 50% complete and under 10% contaminated (85%; today's MAGs: 94%).
- **Adding them is several days of work,** including a merge step that has to be written first.

**Recommendation:** add them, and do it once, together with the other changes that are waiting.

## Result

| | Pilot, 10 samples | Other 29 samples | All 39 |
|---|---|---|---|
| Genomes added by the method | 87 | 180 | 267 |
| Fail GUNC at production's setting | 0 | 1 | 1 |
| Under 30% complete by CheckM1 | 0 | 1 | 1 |
| **Pass the keep rule** | **87** | **178** | **265** |
| High quality | 4 | 4 | 8 |
| Also pass 50% / 10% by CheckM1 | 79 | 147 | 226 |

- **Keep rule** (Andrew, 12-24): at least 50% complete and under 10% contaminated by CheckM2, GUNC pass, at least 30% complete by CheckM1. High quality: at least 90% and under 5% by CheckM2.
- Production still lists 1,054 MAGs. Three of them fail the new CheckM1 limit and are not counted here.
- **135 of the 265 are organisms whose bin fails the rule today.** For the other 130, their sample has no such bin.
- **24 of the 265 are at least 10% contaminated by CheckM1.** The rule sets no limit on that, so they stay in.
- The genome removed by CheckM1 (R2_A_D2 `mb1500_Q.bin.24`) is probably real. CheckM1 scored it with markers of the wrong archaeal family; with general archaeal markers it is 52% complete.
- 38 of 39 samples gain genomes. SF2_C_D1 gains none, because none of its 26 candidates passed.

## One genome to swap

R2_restored_D_shore `mb1500_Q.bin.11_sub` is a real organism, but about 18% of its DNA is in contigs that mostly don't belong to it. A cleaner version exists, `mx1000_Q.Bin.046`:

| | Chosen by DAS Tool | Cleaner version |
|---|---|---|
| Size | 4.00 Mbp | 3.24 Mbp |
| CheckM2 complete / contaminated | 83% / 6.4% | 90% / 1.3% |
| CheckM1 complete / contaminated | 84% / 7.0% | 85% / 1.2% |
| GUNC score (limit 0.45) | 0.31 | 0.10 |

- DAS Tool took the mixed one because a single foreign contig carries seven of its marker genes.
- The cleaner version scores 0.41 in DAS Tool, under its limit of 0.5, so the method would not pick it by itself. **The swap would be a choice by hand.**
- I recommend it. The cleaner version passes the whole keep rule and shares DNA with no other genome in the set. The count stays at 265.

Five other chosen genomes also have a version that looks better by CheckM2. Those versions have not been through CheckM1 or production's GUNC setting.

## What adding them involves

1. **A merge step has to be written and tested,** about a day of work. The pipeline stops at a MAG that has no refinement record from its own run.
2. **194 failing bins have to be withdrawn first.** They share DNA with 197 of the 265, and the pipeline still assigns reads and contigs to them. Their leftover contigs go back into the pool.
3. **The pipeline then runs again on 38 samples** from recruitment on, about 140 hours of run time. FM's memory allows about two samples at once, so that takes roughly 2.5 to 3.5 days, plus a contig search on poplar.
4. **Disk space:** the rerun needs about 570 GB. `/mnt/hot` has 200 GB free, so old outputs have to be archived or deleted first. Andrew decides which.
5. **Changes that should go in at the same time:** taking out the three MAGs under the CheckM1 limit, and the corrected calls of 5,151 genes in the database of self-annotated MAGs.
6. New genomes without any reference need their own gene annotation. The paper and the slides quote today's numbers and change afterwards.

The MAG pipeline session checked this list against its code and run records on 12-25. It also sees a way to reuse the reference search for everything that doesn't change, which could save much of the longest step. That isn't built or tested.

## Checks

- **Counts:** rebuilt with separate code, the 29 samples three times and the final totals once. All match.
- **Scores:** for 137 of the 180 new genomes the tools' own tables had been deleted, so their scores were checked against the run's summary. The code that reads those tables was right in 15,332 of 15,332 rows elsewhere.
- **Audit:** each sample used its own assembly and bins, the settings equal the pilot's, and all steps succeeded. No contig is in two kept genomes, and all sequences match their assembly.
- **GUNC in both directions:** the run used a faster setting than production. At production's setting one added genome fails, and none of 20 narrowly rejected ones passes.
- **Repeatability:** the run's code gave the same keep decision as production for 1,025 of 1,026 MAGs. The one difference is noise in CheckM2.

## Limits

- **What refining alone adds is known only from the pilot** (87 genomes against 58 in today's order). The 29 samples had no comparison run without it.
- **The yield is lower than in the pilot:** 6 genomes per sample against 9. No technical fault was found, and the difference could be chance (p = 0.11).
- **100 of the 265 have no reference genome,** so nothing closely related confirms them.
- The number of new species depends on the definition: 84 if at least 50% of one genome aligns, 71 at 30%.
- 11 of the 265 are under 600 kb. Most belong to lineages where small genomes are normal.
- The three MAGs that leave were still held fixed in this run. Freeing their DNA changes no other first-round bin's result; the second round was not repeated.

## Cost

The 29 samples took 34 hours on FM (12-23, 1:26 PM to 12-24, 11:16 PM CST). All on CPU: none of these tools has a GPU version.

## Decisions for Andrew

1. Add the 265 genomes to production, with the work above?
2. Use the cleaner version of the one mixed genome?

## Per sample

| Sample | Today | Added | Total | Sample | Today | Added | Total |
|---|---|---|---|---|---|---|---|
| R1_A_D1 | 57 | 17 | 74 | R2_A_H2O | 23 | 3 | 26 |
| R1_A_D2 | 56 | 12 | 68 | R2_B_D1 | 35 | 11 | 46 |
| R1_A_H2O | 10 | 4 | 14 | R2_B_D2 | 75 | 14 | 89 |
| R1_B_D1 | 55 | 9 | 64 | R2_B_H2O | 22 | 2 | 24 |
| R1_B_D2 | 58 | 9 | 67 | R2_C_D1 | 50 | 12 | 62 |
| R1_B_H2O | 17 | 6 | 23 | R2_C_D2 | 33 | 10 | 43 |
| R1_C_D1 | 36 | 12 | 48 | R2_C_H2O | 21 | 1 | 22 |
| R1_C_D2 | 36 | 7 | 43 | R2_restored_C_black | 43 | 11 | 54 |
| R1_C_H2O | 20 | 10 | 30 | R2_restored_D_shore | 27 | 5 | 32 |
| R2A_A_D1 | 18 | 4 | 22 | R2_restored_H2O | 4 | 2 | 6 |
| R2A_A_D2 | 18 | 3 | 21 | SF2_A_D1 | 5 | 2 | 7 |
| R2A_A_H2O | 20 | 7 | 27 | SF2_A_D2 | 15 | 1 | 16 |
| R2A_B_D1 | 5 | 3 | 8 | SF2_A_H2O | 17 | 6 | 23 |
| R2A_B_D2 | 16 | 6 | 22 | SF2_B_D1 | 8 | 2 | 10 |
| R2A_B_H2O | 13 | 8 | 21 | SF2_B_D2 | 12 | 5 | 17 |
| R2A_C_D1 | 23 | 4 | 27 | SF2_B_H2O | 19 | 8 | 27 |
| R2A_C_D2 | 38 | 9 | 47 | SF2_C_D1 | 8 | 0 | 8 |
| R2A_C_H2O | 15 | 3 | 18 | SF2_C_D2 | 23 | 4 | 27 |
| R2_A_D1 | 62 | 14 | 76 | SF2_C_H2O | 17 | 9 | 26 |
| R2_A_D2 | 21 | 10 | 31 | | | | |

Data: `results/all39_final.tsv` (these counts), `all39_keep.tsv` (every added genome with all scores), `all39_summary.tsv`, `all39_checks.tsv`. Code: `all39/`. Run folders, recounts and the two reviews: `~/magp_refine_first/all39/` (`check/recount`, `check/report_review`).
