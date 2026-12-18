> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

**Re-binning pilot on R2_C_D2: lowering the floor to 1 kb, whether to re-bin everything (question b), and the 0.5 kb test**

Three results, all from one sample:
- **1 kb floor for re-binning the unbinned contigs:** it passes the pre-set bar, but the gain is 3 new kept bins. Two of them, and most of the bp, are species already credited to BV-BRC references.
- **1 kb floor across all contigs:** it fails the bar, because contamination rises.
- **Re-binning everything (b):** there is no evidence that removing MAG contigs helps.

Lowering only CONCOCT's floor passed the bar exploratorily, but the margin is inside seed noise. The 0.5 kb test is incomplete (one of three binners). MEGAHIT re-assembly was sized, not run. All steps ran on CPU.

Paths used below:
- P = `/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/R2_C_D2`
- SP = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/pilot`

Every number is measured from the files named unless it is marked "est." (estimated) or "unknown".

## 1. Setup and definitions (measured)

**Sample:** R2_C_D2.
- Rollout SPAdes 3.15.3 contigs: 98,027 at or above 1 kb, 260.95 Mbp, 12 site libraries.
- I chose it over R2A_B_H2O by a marker census. R2A_B_H2O's residual holds a median of 2 copies per marker, so it could not reach MQ at any floor.
- Contig labels are frozen from `rebin/R2_C_D2/labels.parquet`, built 10:19 AM CST 12-17 (the landing-1 crediting labels).
- The R arm equals landing 2's residual query set exactly (27,546 of 27,546 contigs).

**Pre-declaration:** `/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/PREDECLARE.txt`, written 3:40 PM CST 12-17, before any pilot bin was scored. It holds the bar, the arms, the definitions and the seed plan.

**Arms** (contigs of at least 1 kb):

| Arm | Contigs | Mbp | N50 | Notes |
|---|---|---|---|---|
| F | 98,027 | 260.95 | 3,202 | all contigs |
| U | 72,456 | 131.83 | 1,792 | all non-MAG contigs |
| R | 27,546 | 46.89 | 1,610 | residual only; 2,333 contigs at or above 2.5 kb hold 24.6% of its bp; median depth 12.6 |

- The 0.5 kb floor adds 232,326 scaffolds of 500–999 bp (157.30 Mbp). Their depth came from new bowtie2 mapping of all 12 libraries.
- **"MAG" label:** a contig in any of the 42 production final bins. That is 25,571 contigs and 129.12 Mbp (`final/membership.tsv`).
  - It includes the 12 bins production QC rejected (12,832 contigs, 38.17 Mbp).
  - U and R therefore never contain the rejected bins' contigs; only F does.
  - Side observation, not checked against pipeline code: if production also treats those 38 Mbp as MAG, they never reach steps 6–8 credit.

**Floors:**
- Production MaxBin2 is already at 1,000 bp, so the 1 kb floor changes only MetaBAT2 (2,500 to 1,500, its minimum) and CONCOCT (2,500 to 1,000).
- The 0.5 kb floor was tested only through MaxBin2 at 500 bp.

**Cells:** each cell is DAS Tool 1.1.7 over that arm's own three bin sets, with rollout flags and a score threshold of 0.5.

**QC and classes:**
- CheckM2 1.1.0 on every DAS bin, and on raw bins of at least 250 kb.
- MQ = completeness ≥50 and contamination <10. HQ = completeness ≥90 and contamination <5. MQ+ = MQ or HQ.
- GUNC 1.1.1 on MQ+ DAS bins. KEEP = MQ+ and GUNC pass, the production criterion.
- New bin: under 50% of its bp in any production DAS bin.
- Duplicate: skani ANI ≥95 to one of the 42 production bins, with aligned fraction (AF) ≥50 both ways.
- Credit agreement: bin-to-credited-reference ANI ≥95 is species, ≥85 is genus. It is weighted by bp.

**Pilot bins are DAS Tool output, before production's refinement step** (`final/removed_contigs.tsv`). This is the same stage at which production makes its keep decision.

## 2. Per-cell results (P/eval/cells.tsv, bins.tsv, agree_cells.tsv)

How to read the table:
- Completeness and contamination are MQ+ medians.
- "%pool" is the share of the arm's ≥1 kb bp that sits in MQ+ bins.
- "cred/resid/short" is the Mbp of credited, residual and 500–999 bp contigs inside MQ+ bins.
- "dup/ovl/dist" counts MQ+ bins that duplicate, overlap or are distinct from the 42 production bins.

| Cell | Bins | MQ | HQ | MQ+ | KEEP | Compl. | Contam. | MQ+ Mbp | %pool | cred/resid/short | New MQ+ | dup/ovl/dist |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F_orig (production sets) | 42 | 19 | 17 | 36 | 30 | 86.3 | 2.39 | 104.33 | 39.98 | 1.45/0.35/0 | 0 | 36/0/0 |
| F_orig_s1 (MetaBAT2 re-run) | 42 | 19 | 16 | 35 | 30 | 88.3 | 2.28 | 102.01 | 39.09 | 1.58/0.37/0 | 0 | 35/0/0 |
| F_1.0 | 50 | 23 | 18 | 41 | 36 | 86.0 | 3.72 | 124.65 | 47.77 | 14.43/4.30/0 | 6 | 35/1/5 |
| F_1.0_ccs2 (CONCOCT seed 2) | 50 | 20 | 18 | 38 | 33 | 87.2 | 3.42 | 115.06 | 44.09 | 9.12/4.46/0 | 3 | 35/0/3 |
| F_1.0cc (only CONCOCT lowered) | 50 | 22 | 18 | 40 | 36 | 86.4 | 2.89 | 121.76 | 46.66 | 9.28/3.72/0 | 4 | 36/0/4 |
| F_1.0cc_s2 | 50 | 22 | 18 | 40 | 36 | 87.3 | 3.04 | 119.27 | 45.71 | 9.46/4.50/0 | 4 | 36/0/4 |
| F_1.0mb (only MetaBAT2 lowered) | 44 | 18 | 17 | 35 | 27 | 88.3 | 3.77 | 109.63 | 42.01 | 7.15/3.71/0 | 1 | 34/1/0 |
| U_orig | 2 | 1 | 0 | 1 | 0 | 63.5 | 1.79 | 1.74 | 1.32 | 1.60/0.14/0 | 1 | 0/0/1 |
| U_1.0 | 9 | 5 | 0 | 5 | 3 | 58.6 | 1.79 | 8.60 | 6.52 | 7.47/1.13/0 | 5 | 0/0/5 |
| U_1.0_ccs2 | 7 | 5 | 0 | 5 | 3 | 58.8 | 1.79 | 8.61 | 6.53 | 7.48/1.13/0 | 5 | 0/0/5 |
| U_1.0cc | 9 | 4 | 0 | 4 | 3 | 61.1 | 2.41 | 5.22 | 3.96 | 4.75/0.46/0 | 4 | 0/0/4 |
| U_1.0mb | 4 | 3 | 0 | 3 | 1 | 57.4 | 1.79 | 6.63 | 5.03 | 5.80/0.84/0 | 3 | 0/0/3 |
| U_0.5mx (MaxBin2 at 500) | 13 | 8 | 0 | 8 | 2 | 59.1 | 6.08 | 16.11 | 12.22 (5.57 of ≥500 pool) | 9.25/3.17/3.69 | 8 | 0/0/8 |
| R_orig | 0 | 0 | 0 | 0 | 0 | – | – | 0 | 0 | – | 0 | – |
| R_1.0 and R_1.0cc | 2 | 0 | 0 | 0 | 0 | – | – | 0 | 0 | – | 0 | – |
| R_1.0mb | 0 | 0 | 0 | 0 | 0 | – | – | 0 | 0 | – | 0 | – |
| R_0.5mx | 2 | 0 | 0 | 0 | 0 | – | – | 0 | 0 | – | 0 | – |

- Full completeness and contamination quartiles for all bins and for MQ+ bins are in cells.tsv.
- U_1.0_mbs2 equals U_1.0 in every column. MetaBAT2's seed-2 partition is identical to seed 1 (61 bins, 23,588 contigs, same clusters), so that seed gave no variation and is not evidence of robustness. MetaBAT2 seed 3, which was pre-declared, was not run.

## 3. Bar verdicts (P/eval/bar.tsv; the bar was set before scoring)

The bar compares a lower floor with the next-higher floor in the same arm. It passes if (a) or (b) holds, and (c) holds too:
- (a) at least max(1, 10%) more MQ+ bins;
- (b) at least 5 percentage points (pp) more of the arm's ≥1 kb pool in MQ+ bins;
- (c) median MQ+ contamination no more than 1 point higher.

**Pre-declared comparisons:**

| Comparison | (a) MQ+ | (b) pp | (c) contam. | Verdict |
|---|---|---|---|---|
| R: orig to 1 kb | 0 to 0, fails | 0, fails | – | not meaningful |
| U: orig to 1 kb | 1 to 5 (needed +1), met | +5.21, met | 1.79 to 1.79, met | **meaningful**; identical with CONCOCT seed 2 |
| F: orig to 1 kb | 36 to 41 (needed +4), met | +7.78, met | 2.39 to 3.72 (+1.33), **fails** | not meaningful |
| F: orig to 1 kb, CONCOCT seed 2 | 36 to 38, fails | +4.11, fails | +1.03, fails | not meaningful |

- The U result is small in absolute terms: KEEP goes from 0 to 3, with no HQ bin and MQ+ completeness of 57–64%.

**0.5 kb floor (partial: only MaxBin2 was lowered):**
- U, 1 kb to 0.5 kb: not meaningful.
  - (a) 5 to 8, met.
  - (b) +5.70 pp of the ≥1 kb pool, met under the pre-declared denominator, but −0.95 pp of the ≥500 bp pool.
  - (c) 1.79 to 6.08, fails.
  - KEEP fell from 3 to 2. 6 of the 8 MQ+ bins fail GUNC, including all 4 MQ+ bins that contain MaxBin2-500 output (clade separation score, CSS, 0.56–0.72).
- R, 1 kb to 0.5 kb: 0 to 0, not meaningful.
- CONCOCT at 500 bp is infeasible on FM within 8 threads:
  - 41 min of single-threaded start-up, then about 4 min per iteration at 6 threads, so about 33 h for 500 iterations (est.).
  - I stopped it at 1:00 AM CST 12-18.
  - Untested guess: the 400 × 73² working set (17 MB) exceeds Zen 2's 16 MB L3 cache per CCX.
- MetaBAT2 cannot go below 1,500 bp.
- Conclusion for 0.5 kb: not shown to help, with one of three binners tested.

**Exploratory comparisons (not pre-declared):**

*Only CONCOCT lowered to 1 kb, MetaBAT2 kept at production 2.5 kb (F_orig to F_1.0cc):*
- Seed 1: 36 to 40 MQ+ (exactly the +4 needed), +6.68 pp, contamination +0.50. Meets the bar.
- Seed 2: 36 to 40, +5.72 pp, +0.65. Meets the bar.
- KEEP goes from 30 to 36 in both seeds.
- **The margin is within seed noise.** On F_1.0 the CONCOCT seed alone moved MQ+ by 3 bins and bp by 3.7 pp. Here (a) passes at the threshold exactly and (b) by only 0.7–1.7 pp. Under the pre-declaration this is reported as within seed spread.

How the KEEP 36 splits (seed 1 / seed 2):

| Part | Seed 1 | Seed 2 |
|---|---|---|
| Production kept MAGs re-found | 28 | 29 |
| Re-binned versions of production bins that QC rejected | 4 | 3 |
| Distinct organisms | 4 | 4 |
| Production kept MAGs lost | 2 | 1 |

**Lost MAGs:**
- `metabat2.bin.065` (production MQ, 80.71% complete, 8.39% contaminated) merges into a 3.9–4.4 Mbp chimera (95–96% complete, 40–47% contaminated) in all five F cells at 1 kb, including both only-CONCOCT cells.
- `concoct.bin.047_sub` merges into a chimera in F_1.0cc seed 1 (85.34% / 24.47%). It is kept in seed 2 (66.22% / 1.07%).
- `metabat2.bin.042_sub` is lost to a GUNC failure (86.00% / 2.01%), but only when MetaBAT2 runs at 1,500 bp.

**Rescued bins:** these come from production bins that QC rejected. All are at 100% ANI to the production bin:
- `maxbin2.Bin.067_sub` was rejected for contamination 17.7 and a GUNC fail. Its re-binned version scores 69–70% complete, 4.5–5.3% contaminated, and passes.
- `maxbin2.Bin.029_sub` was rejected for contamination 13.68. The new version scores 83.32% / 7.3–7.7% and passes.
- `maxbin2.Bin.023` was rejected for a GUNC fail. The new version scores 82.96% / 2.47% and passes.
- `concoct.bin.059_sub` was rejected for contamination 18.88. DAS Tool now picks `maxbin2.Bin.016` instead, at 74.29% / 5.52%.

These rescues come from the 38 Mbp that U and R never see.

*Only MetaBAT2 lowered to 1,500 bp:*
- F: 36 to 35 MQ+, KEEP 30 to 27. This is harmful.
- U: 1 to 3 MQ+, KEEP 1.

## 4. What the new bins are: credit agreement, duplicates, novelty (P/agree/, P/eval/agree_bins_by_cell.tsv)

**Credited contigs in MQ+ bins, by agreement tier (Mbp):**

| Cell | Credited total | Species | Genus | None | Target missing |
|---|---|---|---|---|---|
| U_1.0 | 7.47 | 6.10 (82%) | 0.14 | 1.21 | 0.02 |
| U_0.5mx | 9.25 | 7.16 | 0.16 | 1.90 | 0.03 |
| F_1.0 | 14.43 | 8.20 (57%) | 0.75 | 5.45 | 0.03 |

- In F_1.0, credited contigs in distinct bins mostly agree with their credit: 6.18 of 8.11 Mbp at species level.
- Credited contigs that the lower floor pulls into existing MAGs mostly disagree: 3.26 of 5.24 Mbp have no species or genus match. Those bins' median contamination rises from 2.39 to 3.72.
- U's MQ+ bins are mostly credited contigs: in U_1.0, 5.74 of 8.60 Mbp are own-genome (S7) credits and 1.13 Mbp are residual.

**Distinct KEEP organisms**, with their best credited BV-BRC reference (IDs read as strings):

| Organism | Reference | ANI | AF bin/ref | Found in |
|---|---|---|---|---|
| Woeseiaceae | 2026806.103 | 99.58 | 91.9 / 57.9 | U only |
| Pelovirga | 2913515.3 | 99.70 | 75 / 50 | U and F |
| Roseovarius | 1486281.57 | 99.21 | 71.9 / 64.8 | F only (79–80% complete, 9.3–10.0% contaminated, at the edge) |
| Halanaerobiales | 2094029.11 | 98.98 | 68.4 / 58.4 | F only; U_1.0cc has a Halanaerobiales bin at 99.50 to 215776.5 |
| Balneolaceae | 2053516.107 | 97.41 | 44.4 / 53.1 | F seed 1 only |
| ~0.3 Mbp organism | none | – | – | all arms (see below) |

- Five of the six distinct organisms are the same species as a reference already credited to most of their contigs. Re-binning rebuilds organisms that the credit step already names.
- **The ~0.3 Mbp organism is the only one without a credited reference.**
  - 0.29–0.30 Mbp in 159–168 contigs, about 450–465 genes, GC 35–36%.
  - CheckM2 general model: 64.2–64.5% complete, 6.0–6.8% contaminated.
  - GUNC passes, with 384–399 genes mapped and mean hit identity 0.51.
  - It appears in U and F at 1 kb in both CONCOCT seeds, and in R as `cc.45` at 49.01% completeness, just under MQ.
  - Hypothesis, not tested: an ultrasmall genome such as a DPANN- or CPR-like organism. CheckM2 is less reliable for those. It has no taxonomy.

**Duplicates of production MAGs:**
- U: 0 at every floor.
- F at 1 kb: 34–36 MQ+ bins duplicate production bins; this includes the rescues.
- The test compares against all 42 production bins, kept or not.

**R arm:**
- No MQ+ bin at any floor.
- DAS Tool's 0.5 score threshold dropped two to three raw bins that CheckM2 called MQ. They are small genomes of 0.4–0.7 Mbp with DAS scores of 0.37–0.43.

## 5. Question (b): does re-binning everything, credited contigs included, give better results because fewer contigs means less confusion?

No evidence for it in this sample.

- **Like for like** (distinct KEEP bins, non-MAG bp):
  - U_1.0: 3 bins, 4.40 Mbp.
  - F cells at 1 kb: 3–5 bins, 3.83–8.71 Mbp.
  - The ranges overlap across CONCOCT seeds.
- **Neither arm finds everything the other does.**
  - The Woeseiaceae bin (611 contigs) is recovered only in U. In F, at most 28 of its contigs fall in any one bin, and that bin is LQ.
  - Balneolaceae, Roseovarius and Halanaerobiales (2094029.11) are recovered only in F.
- F also has costs: it loses 1–3 production MAGs to chimeras or GUNC failures and raises median contamination.
- F's rescues are excluded from this comparison, because U never receives the rejected bins' contigs.

## 6. Validating the cached QC path (measured)

The CheckM2 and GUNC runs used a DIAMOND sequence cache, block size 0.5 and `--resume`.

**CheckM2** (P/eval/cm2_validation.tsv), on all 42 F_orig bins against production `keep/bins.tsv`:
- Maximum completeness difference 0.70 and maximum contamination difference 0.31.
- 13 bins match exactly; no bin changes quality class.

**GUNC** (P/eval/gunc_validation.tsv):
- All 36 of 36 production MQ+ bins agree on pass or fail.
- Maximum CSS difference 0.01; the taxonomic level is the same for all 36.
- F_orig KEEP is 30, equal to production's 30 kept bins.

**300-protein tests:**
- The cache's output was identical to real DIAMOND's.
- Block 0.5 against block 2.0: the same KO for 90 of 90 hits, though 5 hits named a different UniRef member.

**Redundancy removed by the cache:**
- CheckM2: 1.97M proteins became 345k unique.
- GUNC: 369,677 proteins became 151,565 unique.

**Depth** (P/map/concordance.json):
- New bowtie2 depth against production depth on contigs ≥1 kb, 7 libraries: Pearson 0.9997–0.99999, bp-weighted ratio 0.9995–1.0005, and 0.05–0.5% of contigs off by more than 10%.
- Filtered and unfiltered short-contig depth were identical on the R2_C_D2 library. Six libraries were mapped with the BBDuk prefilter and six without.

## 7. MEGAHIT re-assembly: sized, not run

**Read pool:** 12,203,034 pairs (24.4M reads, about 3.63 Gbp) of the library's 17,737,687 pairs.
- By read status: UNCLASSIFIED 10,766,141; LOW_IDENTITY 1,191,108; DECOY 150,887; RECRUITED 93,394; AMBIGUOUS 1,504.

**Estimate:**
- From wetland MEGAHIT runs on poplar at 24 threads (measured):

| Reads | Wall | Peak memory |
|---|---|---|
| 11.76M | 2,338 s | 4.25 GB |
| 14.76M | 3,104 s | 5.3 GB |
| 28.9M | 5,550 s | 10.4 GB |

- For this pool (est.): about 4,750 s and about 9 GB at 24 threads, or 4–6 h on FM at 8 threads.
- One assembly with `--min-contig-len 500` covers both floors.
- Then mapping (about 16,000 s, measured here at 4 threads) plus binning and QC (1–2 h, est.).
- Total about 10–12 h of FM at 8 threads (est.).
- MEGAHIT 1.2.9 is already on FM, so nothing needs installing: `/home/freiburger/Documents/metag_env/megahit/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit`.

**Why it was not run:** this was my call.
- The pilot's 8-thread budget was in use by binning and QC until 1:46 AM CST.
- FM's available memory dipped to 14–17 GB, below the 20 GB floor, at about 5:48 PM, 9:07 PM and 1:21 AM CST.
  - The 5:48 PM dip coincided with this pilot's own CheckM2 DIAMOND at block size 2.0 (about 13 GB per process). I stopped that and reran at 0.5.
- At 1:58 AM CST FM had 37 GB available, with load 53 on 64 threads, so it could start now.
- Production assembled with SPAdes, so a MEGAHIT arm would mix assemblers.

## 8. Compute

**All steps ran on CPU.**
- No GPU path in our stack: MetaBAT2, MaxBin2, CONCOCT, DAS Tool, CheckM2 and GUNC (both through DIAMOND), skani, bowtie2 and BBDuk.
- Swapping bowtie2 for seedmap would change the depth method and would first need a concordance check against the CPU path.
- No GPU binner is installed.

**Run conditions:**
- systemd-run units with `MemoryMax=24G` and `nice -n 10`, at most 8 threads in total.
- First timed job 3:41 PM CST 12-17; last 1:46 AM CST 12-18.
- Disk: 13 GB of the 60 GB cap.

**Totals:**
- 61 jobs carry a timing record, totalling 40.5 CPU-hours.
- That is a lower bound. It leaves out the stopped CONCOCT 500 bp runs, the stopped block-2.0 CheckM2 runs, and the earlier MetaBAT2 and DAS runs at ≥1 kb, which had no timing wrapper (their memory is unknown).
- The 12 `map_lib.sh` entries of 8–10 s are aborted attempts, not mappings.
- Largest recorded peak memory: 7.9 GB (BBDuk-filtered mapping). The unrecorded peak was about 13 GB per process (block-2.0 DIAMOND).

**Wall times (measured):**

| Step | Wall time | Threads | Peak memory |
|---|---|---|---|
| bowtie2-build | 414 s | – | – |
| Mapping, per library, filtered | 764–1,975 s | 4 | 7.9 GB |
| Mapping, per library, unfiltered | 568–2,583 s | 4 | 0.7–2.4 GB |
| MaxBin2 U, 1 kb | 1,079 s | 2 | – |
| MaxBin2 R, 1 kb | 197 s | 2 | – |
| MaxBin2 R, 500 bp | 5,632 s | 2 | 0.76 GB |
| MaxBin2 U, 500 bp | 8,696 s | 2 | 1.06 GB |
| CONCOCT U, 1 kb (seed 1 / seed 2) | 2,314 / 4,176 s | – | – |
| CONCOCT R, 1 kb | 1,222 s | – | – |
| CONCOCT F, 1 kb, seed 2 | 6,452 s | 2 | 1.0 GB |
| MetaBAT2 U, 1,500 bp | 827 s | – | – |
| CheckM2, 762 bins (cache) | 962 + 169 s | 4 | ≤3.5 GB |
| GUNC, 121 bins | 7,730 s | 2 | 2.7 GB |
| GUNC, 27 bins | 614 s | 8 | – |
| DAS Tool, per cell | 16–73 s | – | – |

## 9. Caveats

- **One sample only.**
- **Labels** were frozen at 10:19 AM CST 12-17.
- **Arm definitions:**
  - U and R exclude the 38 Mbp in the 12 rejected production bins.
  - Bins are not passed through production's refinement step.
- **Seeds and threads:**
  - MetaBAT2's seed made no difference, and seed 3 was not run.
  - The CONCOCT seed matters in F.
  - CONCOCT 1 kb runs hit the rollout's `-i 500` iteration cap.
  - F's CONCOCT 1 kb seed-1 run was reused from an earlier exploration at 4 threads; the seed-2 runs used 2 threads.
- **QC scope:** GUNC ran on MQ+ DAS bins only, so raw bins have no KEEP status.
- **DAS Tool:** its 0.5 score threshold drops small-genome bins.
- **0.5 kb results:** they cover MaxBin2 only.
- **MaxBin2 U 500 bp contig-to-bin table:** rebuilt from its own output after I edited `run_binner.sh` in place while the run was going. The table was truncated; no other side effects.
- **QC settings:** the DIAMOND block size was 0.5, not production's 2.0; the validation in section 6 covers this.
- **Duplicate test:**
  - It cannot see a bin that splits a MAG below AF 50; those are reported as overlaps.
  - 17 credited targets had no FASTA, which leaves 0.02–0.03 Mbp untested.
- **Memory:** FM's memory floor was breached during the run, once by this pilot's own DIAMOND.

## 10. Decisions for Andrew

1. **Adopt "only CONCOCT at 1 kb"?**
   - For: +6 KEEP and +4 distinct bins in both seeds.
   - Against: the margin is inside seed noise. It always loses `metabat2.bin.065` to a chimera. Three of the four distinct organisms are already credited at species level.
   - A multi-sample test would settle it.
2. **Rejected production bins:** should the 12 rejected bins' contigs (38 Mbp) stay labelled MAG, and so out of U, R and credit? This needs a check against the pipeline.
3. **Annotation of the new bins:** under the BV-BRC-only rule, annotating non-BV-BRC genomes is your call.
4. **MEGAHIT:** run it, and where? FM now with the existing binary (about 10–12 h), or wait.
5. **CONCOCT at 500 bp:** run it elsewhere? TF and poplar are outside this pilot's write scope.
6. **GPU binner:** install one?

**Files:**
- `P/eval/cells.tsv`, `bins.tsv`, `bar.tsv`, `agree_cells.tsv`, `agree_bins_by_cell.tsv`, `cm2_validation.tsv`, `gunc_validation.tsv`
- `P/map/concordance.json`
- `P/agree/agree_pairs.tsv`, `P/c2b/PROVENANCE.txt`
- `/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/PREDECLARE.txt`
- Scripts in `SP/`: `dmnd_cache.py`, `run_binner.sh`, `agree.py`, `eval.py`, `timings.py`