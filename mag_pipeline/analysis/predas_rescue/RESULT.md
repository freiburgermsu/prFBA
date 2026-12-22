# Dropped DAS Tool bins: which pass, and which refinement rescues

Written 2026-12-22, 1:36 AM CST, by the taxfold session. Rules fixed before scoring: `DESIGN.md` (9592a6c, 12-21).
Nothing has been adopted: no MAG set, run or DAS output was changed.

> **UNDER CORRECTION (2026-12-22, 12:40 PM CST). Do not use the refinement numbers below (9 of 111 rescued, 8 of the 17 genomes).** The refinement did not use the evidence production uses:
> - **no coverage evidence:** the sample's own read library was recorded as a path and never matched, so no contig had a coverage signal. Production has it for every contig;
> - **mixed GUNC evidence:** bins from different binners shared contigs within one run, and their contig taxonomy overwrote each other's;
> - **two step-1 files were newer** than production's.
>
> The 9 genomes that pass as they are do not depend on refinement. The refinement is being repeated with all three faults fixed (`scripts/refine_fix.py`), after a control in which production's own bins must give production's own results.

## In short

- **17 genomes come out of the 234 dropped bins:** 9 pass as they are, and 8 pass after refinement.
- **All 17 are new to their own sample.** 8 are species that no kept MAG has anywhere in the 39 samples; the other 9 are already represented in another sample.
- **None is high quality.** They are about 60% complete with 5% contamination (medians), 34.3 Mbp in all.
- **Refinement rescued few near misses:** 9 of 111, fewer than it rescues among DAS's own bins.

**Recommendation:** worth taking as a cheap extra, but not a substitute for the second binning round (`analysis/rebin_multi`), which adds about 5 genomes per sample against about 1 here.

## From 234 bins to 17 genomes

| Step | Bins |
|---|---|
| Dropped by DAS, at least 50% complete by its own estimate | 234 |
| Pass CheckM2 + GUNC as the binner made them | 16 |
| Pass once DNA already in a kept MAG is taken out (this decides) | **12** |
| Near misses refined | 111 |
| Pass after refinement | **9** |
| Passing in total | 21 |
| Left after removing the same genome found by two binners | **17** |

- DAS's own estimate was too generous: CheckM2 puts 97 of the 234 below 50% complete (54 of them below 40%).
- Of the 44 that DAS called clean, 4 pass as they are; of the 190 it called redundant, 8.

## Refinement, by how far a bin missed

| Failing because | Refined | Now pass | Rate here | Rate on DAS's own bins (39 samples) |
|---|---|---|---|---|
| GUNC only | 13 | 3 | 23% | 48% |
| Contamination 10 to 20% | 54 | 5 | 9% | 14% |
| Contamination 20 to 30% | 30 | 1 | 3% | 23% |
| Contamination 30 to 50% | 14 | 0 | 0% | 9% |
| **All** | **111** | **9** | **8%** | |

- **Your 10 to 20% range (contamination up to 30%, or GUNC alone): 9 of 97.** The wider group added nothing.
- **Why so few:** refinement typically removed only 0.7 points of contamination, and changed nothing in 29 bins. It mostly judges contigs against reference genomes, and 58 of the 111 have none.
- Of the 102 that still fail, 20 now fail only on GUNC, and 34 sit at 10 to 15% contamination.

## Bins that are too incomplete

36 bins are clean but only 40 to 50% complete. Removing DNA cannot help them, so each was merged with an overlapping bin of the same organism from another binner, where there was one.
- Only 6 had a partner (8 merges). None passed directly, and 5 merges were refined.
- One passes: 55.5% complete, 3.2% contaminated (R2A_C_D1). It is the same genome as one of the 17, slightly more complete, so it adds no genome.

## The 17 genomes

| Sample | Bin | How | Completeness | Contamination | Mbp | New species to all 39 samples |
|---|---|---|---|---|---|---|
| R2A_A_D1 | maxbin2.Bin.027 | refined | 68.4 | 7.5 | 1.8 | no |
| R2A_A_D1 | metabat2.bin.010 | as is | 58.2 | 1.3 | 1.5 | yes |
| R2A_B_H2O | maxbin2.Bin.071 | refined | 60.2 | 5.5 | 1.2 | no |
| R2A_B_H2O | maxbin2.Bin.076 | as is | 60.2 | 8.6 | 2.5 | yes |
| R2A_C_D1 | metabat2.bin.037 | refined | 52.2 | 3.0 | 1.8 | yes |
| R2A_C_D2 | metabat2.bin.005 | as is | 54.1 | 5.2 | 3.0 | yes |
| R2A_C_D2 | metabat2.bin.016 | refined | 52.5 | 1.1 | 1.7 | yes |
| R2A_C_D2 | maxbin2.Bin.099 | as is | 50.4 | 5.1 | 2.8 | yes |
| R2_A_H2O | maxbin2.Bin.054 | as is | 62.2 | 0.9 | 0.5 | no |
| R2_B_D1 | maxbin2.Bin.003 | refined | 67.8 | 5.3 | 1.6 | no |
| R2_B_D1 | metabat2.bin.043 | as is | 63.6 | 3.4 | 2.0 | no |
| R2_B_D1 | maxbin2.Bin.056 | refined | 54.3 | 6.7 | 2.0 | no |
| R2_B_D1 | concoct.bin.081 | as is | 51.3 | 2.7 | 0.4 | yes |
| R2_C_D1 | metabat2.bin.022 | refined | 83.6 | 4.3 | 3.2 | yes |
| R2_C_D2 | maxbin2.Bin.035 | refined | 77.1 | 9.9 | 2.9 | no |
| R2_C_D2 | maxbin2.Bin.004 | as is | 62.3 | 1.8 | 1.4 | no |
| R2_restored_C_black | maxbin2.Bin.046 | as is | 71.2 | 5.3 | 4.0 | no |

Six of the 15 samples give none: R2A_A_D2, R2A_B_D1, R2A_B_D2, R2_B_H2O, R2_C_H2O, R2_restored_H2O.

## Beside the re-binning test

| | Genomes gained | Kept MAGs lost | Samples |
|---|---|---|---|
| **Rescue dropped bins** (this test) | 17 (1.1 per sample) | 0 | 15 |
| Remove GUNC failures before DAS, on today's bins | 9 (1.8 per sample) | 8, plus 1 merged | 5 |
| Second binning round, GUNC then DAS | 27 / 26 for the two seeds (5.3 per sample) | 0 | 5 |

- So rescuing dropped bins afterwards avoids the losses that filtering before DAS causes.
- **The two sets overlap only partly.** Three samples are in both tests, with 4 rescued genomes between them. The recommended round (leftover plus failed-MAG contigs, GUNC then DAS) finds 1 of the 4, in one of its two seeds. Choosing by CheckM2 + GUNC on the same contigs finds 2. One of the 4 is found by no option.
- So doing both would add most, but not all, of the sum.

## Limits

- 15 of the 39 samples, all binned on FM. The other 24 are not covered.
- Each refinement run held only the near misses, not the sample's other MAGs, so some evidence production uses was missing. That may explain part of the lower rescue rate.
- "New to its sample" means no kept MAG there is the same species (ANI ≥ 95, half of either genome aligned).

## Cost

- About 3 hours for all 15 samples at 8 threads: 30 minutes of CheckM2, 60 of GUNC and 90 of refinement.
- All on FM's CPU. CheckM2, GUNC, skani and minimap2 have no GPU path in our stack.
- Adopting any of them changes the MAG pipeline's input for that sample (about 5 h per sample to rerun).

## Decisions for Andrew

1. Add these 17 genomes? If the second binning round goes ahead, I would fold them into that rerun instead of running the pipeline twice.
2. Run the same rescue on the other 24 samples?

Data: `/mnt/hot/prfba_taxfold_runs/explore_ab/predas/out/` (`accepted.tsv`, `candidates.tsv`, `pick.tsv`, `merge_pairs.tsv`).
