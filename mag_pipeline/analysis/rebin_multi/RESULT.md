# Re-binning leftover contigs, choosing bins with GUNC, and re-assembly: results

Written 2026-12-21, 10:37 PM CST, by the taxfold session. Five salterns samples, two seeds; plus one re-assembly and the clearinghouse table.
Rules fixed beforehand in `PREDECLARE.md` (487c6a1), with amendment 1 (9:57 AM CST) and amendment 2 (7:35 PM CST).
Nothing here has been adopted: no MAG set, run or DAS output was changed.

## In short

| Your question | Answer | Evidence (three judging samples) |
|---|---|---|
| Re-bin **all** contigs, or only those outside kept MAGs? | **Only those outside.** | Re-binning everything loses or merges 8 to 12 MAGs we keep now, and with DAS choosing it finds fewer genomes than the pool below. |
| Add the contigs of MAGs that **failed** quality? | **Yes.** This matters most. | Gains rise from 1.3 to 5.7–6.3 genomes per sample. |
| Pick bins by **CheckM2 + GUNC** instead of DAS Tool's score? | **Mixed.** Finds more, slightly dirtier. | On the pool above: 8.7–9.7 per sample against 5.7–6.3; median contamination 4.75 against 4.53. |
| Run **GUNC before DAS** on today's bins? | **About even: not worth it alone.** | Five samples: 9 genomes gained, 8 kept MAGs lost, 1 merged. All 8 were bins that refinement repairs later. |
| **Re-assemble** the leftover reads? | **No, not one sample at a time.** | At most 1 new organism in R2_C_D2. |

**Recommendation:** a second binning round on every contig outside the kept MAGs, failed MAGs included. Remove GUNC-failing bins, then let DAS Tool choose. It adds 6.0–6.7 genomes per judging sample at a median contamination of 4.0–4.5, and by construction it cannot change a MAG we keep.

**Which reading counts is your call.** Each sample first had to show that our scoring reproduces production's.
- Two of the three judging samples missed that check by one bin each: SF2_A_H2O by 0.51 against 0.5 points of contamination, and R1_A_D1 by 2.89 against 1.0 points of completeness.
- Both bins are too contaminated to be kept (13% and 17%), and all 178 keep decisions over the five samples agree with production.
- **Strict reading:** those two samples are not read, so no option can be judged.
- **Amended reading:** they are read and flagged. The rule was written before either sample's results were read, though after SF2_A_H2O's miss was known. Everything here uses this reading.

## What was compared

- **Contig pools:** N = contigs in no final MAG; Q = N plus contigs of MAGs that failed quality; A = all contigs. "Today" = production's own bins, with only the choosing step changed.
- **New bins:** MetaBAT2 from 1.5 kb, and MaxBin2 and CONCOCT from 1 kb (production uses 2.5 kb for MetaBAT2 and CONCOCT).
- **Choosing rules:** DAS (score ≥ 0.5, production's); DAS at 0.3; GUNC, then DAS; CheckM2 + GUNC directly.
- **A gain** passes the keep rule (completeness ≥ 50, contamination < 10, GUNC pass) and is a species that none of the sample's kept MAGs represents. It is *new*, or a *rescue* of a species whose only MAG failed quality. All gains counted here are distinct species.
- **Judging samples:** R2_restored_H2O, R1_A_D1, SF2_A_H2O. R2_C_D2 and R2A_B_H2O had been looked at before, and only support.

## Results: genomes gained

Judging samples, seed 1 / seed 2. "Per sample" is the mean over the three.

| Pool | Rule | Gained | Per sample | New species | Median contamination | Median completeness | Kept MAGs lost + merged |
|---|---|---|---|---|---|---|---|
| **N** | DAS | 4 / 4 | 1.3 / 1.3 | 4 / 4 | 3.99 | 66 | none |
| | DAS 0.3 | 7 / 7 | 2.3 / 2.3 | 7 / 7 | 4.44 | 62 | none |
| | GUNC, then DAS | 5 / 5 | 1.7 / 1.7 | 5 / 5 | 3.07 | 62 | none |
| | CheckM2 + GUNC | 9 / 12 | 3.0 / 4.0 | 9 / 12 | 3.89 | 57 | none |
| **Q** | DAS | 19 / 17 | 6.3 / 5.7 | 7 / 6 | 4.53 | 81 | none |
| | DAS 0.3 | 21 / 19 | 7.0 / 6.3 | 9 / 8 | 4.77 | 79 | none |
| | **GUNC, then DAS** | **20 / 18** | **6.7 / 6.0** | **7 / 6** | **4.42** | **81** | **none** |
| | CheckM2 + GUNC | 26 / 29 | 8.7 / 9.7 | 13 / 16 | 4.75 | 70 | none |
| **A** | DAS | 13 / 13 | 4.3 / 4.3 | 6 / 6 | 3.06 | 74 | 0 + 9 / 2 + 8 |
| | DAS 0.3 | 17 / 17 | 5.7 / 5.7 | 10 / 10 | 4.28 | 71 | 0 + 9 / 2 + 8 |
| | GUNC, then DAS | 16 / 17 | 5.3 / 5.7 | 5 / 6 | 2.71 | 79 | 3 + 9 / 3 + 8 |
| | CheckM2 + GUNC | 31 / 31 | 10.3 / 10.3 | 17 / 17 | 4.21 | 68 | 6 + 2 / 6 + 3 |
| **Today** | DAS 0.3 | 4 | 1.3 | 4 | 6.16 | 69 | none |
| | GUNC, then DAS | 8 | 2.7 | 1 | 1.38 | 76 | 4 + 1 |
| | CheckM2 + GUNC | 19 | 6.3 | 10 | 4.52 | 65 | 7 + 0 |

**It varies a lot by sample.** Pool Q, seed 1 / seed 2:

| Rule | R1_A_D1 | SF2_A_H2O | R2_restored_H2O | R2_C_D2 | R2A_B_H2O |
|---|---|---|---|---|---|
| DAS | 12 / 12 | 4 / 4 | 3 / 1 | 4 / 6 | 1 / 2 |
| GUNC, then DAS | 13 / 13 | 4 / 4 | 3 / 1 | 6 / 6 | 1 / 2 |
| CheckM2 + GUNC | 18 / 18 | 5 / 5 | 3 / 6 | 14 / 12 | 6 / 6 |

R1_A_D1 supplies about two thirds of the judging gains.
Few gains are high quality (completeness ≥ 90, contamination < 5): 2 or 3 of the 18 to 20 under "GUNC, then DAS".

## The proposed bar

It asked for at least 1 gain per sample, 60% of gains repeating between seeds, median contamination of 5 or less, and no kept MAG lost or merged.

- **Pass:** every N and Q option.
- **Fail:** every A option, and "GUNC, then DAS" and "CheckM2 + GUNC" on today's bins, because they lose or merge kept MAGs; and DAS 0.3 on today's bins, on contamination (6.16).
- **Repeat rate:** 75–86% in N and 83–85% in Q. It measures CONCOCT's randomness only, because MetaBAT2's seed has no effect and MaxBin2 was run once.

By the rules set for each choice:

| Choice | Outcome |
|---|---|
| All contigs over N | Not preferred: 3.0 more per sample, but it loses or merges kept MAGs |
| Failed MAGs' contigs added (Q over N) | **Preferred:** 3.7–4.0 more rescues per sample under DAS |
| CheckM2 + GUNC over DAS, pool N | Preferred: 1.7–2.7 more per sample, contamination no higher |
| CheckM2 + GUNC over DAS, pool Q | Not preferred, narrowly: 2.3–4.0 more per sample, but median contamination 0.22 points higher |
| GUNC before DAS, pools N and Q | **Preferred:** 0.3 more per sample, contamination lower |

## GUNC before DAS on today's bins: why it breaks even

| Five samples | Gained | Lost | Merged |
|---|---|---|---|
| GUNC, then DAS | 9 (8 in R1_A_D1, 1 in R2A_B_H2O) | 8 | 1 |
| CheckM2 + GUNC | 29 | 12 | 1 |

- **All 8 MAGs lost by "GUNC, then DAS", and 11 of the 12 lost by "CheckM2 + GUNC", failed GUNC or contamination at first and were repaired by refinement later.** Filtering first throws them away before they can be repaired.
- On leftover contigs (pools N and Q) there is nothing to lose, so the same filter only helps.
- **Correction:** on 12-21 at about 10:10 PM CST I told Andrew this filter had gained 1 genome and lost 7 MAGs in four samples. The fifth sample gained 8 and lost 1, which makes it even.

## Where the gained sequence comes from

Pool Q with "GUNC, then DAS", judging samples: 44.0 / 40.0 Mbp of gained genomes. Of that, 26.5 / 24.3 Mbp is not credited to any genome today; 17.5 / 15.7 Mbp would move from genomes that hold it now.

## Re-assembly of R2_C_D2's leftover reads

- MEGAHIT on the 12.2 M read pairs outside final MAGs gave 58,737 contigs (95.9 Mbp, N50 1.6 kb). 12.0 Mbp (12.5%) is sequence the original assembly lacks.
- Only 1.91 M of the pairs (15.7%) map back to it.
- DAS keeps 1 passing bin in either seed, a genome that re-binning already finds. CheckM2 + GUNC keeps 4 with one seed, one of them a new organism, and 1 with the other, none new.
- This tests one sample alone. It says nothing about co-assembling several samples, where published gains come from.

## Clearinghouse: how much would each permission add?

Contigs of all 39 samples that could be credited to a clearinghouse genome (basis 2026-12-17, before the 12-20 credit rule).

| | Without genomes built from these same samples | With them |
|---|---|---|
| **BV-BRC annotation only** (corrected 12-23) | 12,341 contigs / 20.2 Mbp | 41,743 / 75.7 Mbp |
| **Other annotation allowed** | up to 19,132 / 32.6 Mbp (7,079 / 12.9 Mbp surely independent; the rest of unknown origin) | 68,271 / 145.3 Mbp |

- **Correction, 2026-12-23, 11:31 AM CST:** the first version gave 5,389 contigs (7.3 Mbp) for BV-BRC alone, because it matched genomes by accession only. BV-BRC often holds the same assembly under another ID. Matching also by BioSample and genome length (within 5%, as in `funcvote_rast/F3_clearinghouse_rast_coverage.md`) gives the numbers above. The error was found by the manuscript session and recounted here from the raw tables.
- **MAGs that the pipeline found no BV-BRC reference for (485):** 150 have an independent reference in the clearinghouse. **For 67 of them (52 kept, 23 high quality) such a reference is already annotated in BV-BRC,** so they need no outside annotation. Another 258 have only references built from these samples, and 77 have none.
- **Reads (27 samples):** the clearinghouse search detected 20.7 M of 373.0 M no-hit pairs (5.55%). 21.8% of those are on BV-BRC genomes, and 54.7% on genomes built from these samples.
- **Annotation outside BV-BRC is now practical:** the public SEED pipeline reproduces BV-BRC's function strings at 99.6% and its PGFams at 98.9% (`funcvote_rast/VENUE_VALIDATION_RESULT.md`). The pass bar for such sources is still Andrew's to set.
- **Genomes built from the same samples add most of the sequence, but they are circular evidence:** they were assembled from the reads being credited.

## Limits

- Five samples of 39, not chosen at random. If they were typical, "GUNC, then DAS" on pool Q would add about 5 genomes per sample, or about 200 overall. That is a scale, not a forecast.
- Gains were not refined; some failing bins might be repairable. The dropped-bin test (`analysis/predas_rescue`) is measuring that for DAS's rejects.
- Judged at the binning stage. Reads and contigs were not re-credited.

## Cost of adopting

- **Binning pool Q:** 1 to 3.2 h per sample at 4 threads for the three binners (measured, one seed), plus CheckM2 and GUNC on the new bins. Scoring every pool here took 1.3 to 4.2 h per sample; pool Q alone would take less.
- **Everything after:** the new genomes change the MAG pipeline's input, so each changed sample needs its later steps rerun: about 5 h per sample, about 202 h for all 39 (the pipeline owner's estimate of 12-20).
- **Compute here:** all on FM's CPU. The binners, DAS Tool, CheckM2, GUNC, skani and MEGAHIT have no GPU path in our stack; bowtie2 was kept because the GPU mapper's depths differ too much per contig. During scoring the test briefly ran above its declared limit of about 26 threads.

## Decisions for Andrew

1. Accept the amended reading for the two samples that missed the scoring check by one bin?
2. Add a second binning round on pool Q with "GUNC, then DAS"? Or "CheckM2 + GUNC", which finds 2–4 more genomes per sample, less complete (median 70% against 81%) and slightly dirtier?
3. If yes, for all 39 samples or a first batch? The pipeline rerun is the larger cost.

Tables: `results/{arms,bar,decisions,per_sample,lost_by_origin,gains_distinct}.tsv`. Per-sample data: `/mnt/hot/prfba_taxfold_runs/explore_ab/multi/`.
