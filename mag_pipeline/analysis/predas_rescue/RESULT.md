# Dropped DAS Tool bins: which pass, and which refinement rescues

Written 2026-12-22 by the taxfold session; **corrected 2026-12-22, 9:31 PM CST** (see "What was corrected"). Rules fixed before scoring: `DESIGN.md` (9592a6c, 12-21).
Nothing has been adopted: no MAG set, run or DAS output was changed.

## In short

- **16 genomes come out of the 234 dropped bins:** 9 pass as they are, and 7 pass after refinement.
- **All 16 are new to their own sample.** 8 are species that no kept MAG has anywhere in the 39 samples; the other 8 are already represented in another sample.
- **None is high quality.** They are about 60% complete with 5% contamination (medians), 31.4 Mbp in all.
- **Refinement rescued few near misses:** 8 of 111, fewer than it rescues among DAS's own bins.

**Recommendation:** worth taking as a cheap extra, but not a substitute for the second binning round (`analysis/rebin_multi`), which adds about 5 genomes per sample against about 1 here.

## From 234 bins to 16 genomes

| Step | Bins |
|---|---|
| Dropped by DAS, at least 50% complete by its own estimate | 234 |
| Pass CheckM2 + GUNC as the binner made them | 16 |
| Pass once DNA already in a kept MAG is taken out (this decides) | **12** |
| Near misses refined | 111 |
| Pass after refinement | **8** |
| Passing in total | 20 |
| Left after removing the same genome found by two binners | **16** |

- DAS's own estimate was too generous: CheckM2 puts 97 of the 234 below 50% complete (54 of them below 40%).
- Of the 44 that DAS called clean, 4 pass as they are; of the 190 it called redundant, 8.

## Refinement, by how far a bin missed

| Failing because | Refined | Now pass | Rate here | Rate on DAS's own bins (39 samples) |
|---|---|---|---|---|
| GUNC only | 13 | 3 | 23% | 48% |
| Contamination 10 to 20% | 54 | 4 | 7% | 14% |
| Contamination 20 to 30% | 30 | 1 | 3% | 23% |
| Contamination 30 to 50% | 14 | 0 | 0% | 9% |
| **All** | **111** | **8** | **7%** | |

- **Contamination up to 30%, or GUNC alone: 8 of 97.** The wider group added nothing.
- **Why so few:** refinement typically removed only 0.7 points of contamination, and changed nothing in 29 bins. It mostly judges contigs against reference genomes, and 58 of the 111 have none.
- Of the 103 that still fail, 13 now fail only on GUNC, and 36 sit at 10 to 15% contamination.
- **One bin is a coin toss:** R2_C_D2 maxbin2.Bin.035 ends at 10.12% contamination (77.1% complete), just over the 10% limit. In the first run it ended at 9.94% and passed.

## Bins that are too incomplete

36 bins are clean but only 40 to 50% complete. Removing DNA cannot help them, so each was merged with an overlapping bin of the same organism from another binner, where there was one.
- Only 6 had a partner (8 merges). None passed directly, and 5 merges were refined.
- One passes: 55.5% complete, 3.2% contaminated (R2A_C_D1). It is the same genome as one of the 16, slightly more complete, so it adds no genome.

## The 16 genomes

| Sample | Bin | How | Completeness | Contamination | Mbp | New species to all 39 samples |
|---|---|---|---|---|---|---|
| R2A_A_D1 | maxbin2.Bin.027 | refined | 68.4 | 7.5 | 1.8 | no |
| R2A_A_D1 | metabat2.bin.010 | as is | 58.2 | 1.3 | 1.5 | yes |
| R2A_B_H2O | maxbin2.Bin.071 | refined | 59.9 | 5.0 | 1.1 | no |
| R2A_B_H2O | maxbin2.Bin.076 | as is | 60.2 | 8.6 | 2.5 | yes |
| R2A_C_D1 | metabat2.bin.037 | refined | 52.2 | 2.9 | 1.8 | yes |
| R2A_C_D2 | metabat2.bin.005 | as is | 54.1 | 5.2 | 3.0 | yes |
| R2A_C_D2 | metabat2.bin.016 | refined | 52.5 | 1.1 | 1.7 | yes |
| R2A_C_D2 | maxbin2.Bin.099 | as is | 50.4 | 5.1 | 2.8 | yes |
| R2_A_H2O | maxbin2.Bin.054 | as is | 62.2 | 0.9 | 0.5 | no |
| R2_B_D1 | maxbin2.Bin.003 | refined | 67.8 | 5.3 | 1.6 | no |
| R2_B_D1 | metabat2.bin.043 | as is | 63.6 | 3.4 | 2.0 | no |
| R2_B_D1 | maxbin2.Bin.056 | refined | 54.3 | 6.7 | 2.0 | no |
| R2_B_D1 | concoct.bin.081 | as is | 51.3 | 2.7 | 0.4 | yes |
| R2_C_D1 | metabat2.bin.022 | refined | 83.6 | 4.3 | 3.2 | yes |
| R2_C_D2 | maxbin2.Bin.004 | as is | 62.3 | 1.8 | 1.4 | no |
| R2_restored_C_black | maxbin2.Bin.046 | as is | 71.2 | 5.3 | 4.0 | no |

- R2A_C_D2 maxbin2.Bin.099 is within half a point of the 50% completeness limit.
- Six of the 15 samples give none: R2A_A_D2, R2A_B_D1, R2A_B_D2, R2_B_H2O, R2_C_H2O, R2_restored_H2O.

## Beside the re-binning test

| | Genomes gained | Kept MAGs lost | Samples |
|---|---|---|---|
| **Rescue dropped bins** (this test) | 16 (1.1 per sample) | 0 | 15 |
| Remove GUNC failures before DAS, on today's bins | 9 (1.8 per sample) | 8, plus 1 merged | 5 |
| Second binning round, GUNC then DAS | 27 / 26 for the two seeds (5.3 per sample) | 0 | 5 |

- So rescuing dropped bins afterwards avoids the losses that filtering before DAS causes.
- **The two sets hardly overlap.** Three samples are in both tests, with 3 rescued genomes between them. By shared DNA, the recommended round (leftover plus failed-MAG contigs, GUNC then DAS) finds none of the 3. Choosing by CheckM2 + GUNC on the same contigs finds one.
- So doing both would add nearly the full sum, judging by these few genomes.

## What was corrected

The first version (12-22, 1:36 AM CST) reported 17 genomes and 9 rescued near misses. Its refinement did not use the evidence that production uses:
1. **No coverage evidence.** The sample's own read library was recorded as a path and never matched, so no contig had a coverage signal.
2. **Mixed GUNC evidence.** Bins of different binners shared contigs within one run, and one bin's contig taxonomy overwrote another's.
3. **Two step-1 files were newer** than production's.

All three are fixed in `scripts/refine_fix.py`, which stops if any of them comes back. The sample's kept MAGs are now also in each run, as competitors for doubtful contigs.
**Control:** production's own bins of two samples (35 MAGs), put through the corrected code, gave production's exact contigs, GUNC results and keep decisions. CheckM2 values differed by up to 0.9 points of completeness and 0.3 of contamination.
**Effect:** 8 of the 9 earlier passes still pass, and nothing new does.

## Limits

- 15 of the 39 samples, all binned on FM. The other 24 are not covered.
- Bins of the three binners were refined in separate runs, because they share contigs.
- CheckM2 ran with a smaller DIAMOND block size than in production (0.5 instead of 2.0), which shifts some values. Bins within about a point of a limit could go either way.
- "New to its sample" means no kept MAG there is the same species (ANI ≥ 95, half of either genome aligned).

## Cost

- About 7 hours for the corrected refinement at 16 threads on a busy machine, plus 1.5 hours for the first scoring.
- All on FM's CPU. CheckM2, GUNC, skani and minimap2 have no GPU path in our stack.
- Adopting any of them changes the MAG pipeline's input for that sample (about 5 h per sample to rerun).

## Decisions for Andrew

1. Add these 16 genomes? If the second binning round goes ahead, I would fold them into that rerun instead of running the pipeline twice.
2. Run the same rescue on the other 24 samples?

Data: `/mnt/hot/prfba_taxfold_runs/explore_ab/predas/out_fix/` (`accepted.tsv`, `candidates.tsv`, `pick.tsv`) and `fix/` (refinement runs, control). The first run stays in `out/`.
