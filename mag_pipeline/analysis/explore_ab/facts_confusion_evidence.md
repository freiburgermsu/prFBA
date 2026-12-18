> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

EXPLORE (b): RE-BINNING THE LEFTOVER CONTIGS, AND LOWERING THE BINNING FLOOR TO 1 KB

I tested this on three salterns samples (R2_C_D2, R2A_B_H2O, R2_B_D2) on 2026-12-17, between 10:18 AM and 2:35 PM CST. I only read production files, committed nothing, and no exploration job is still running.

Paths:
- OUT = /mnt/hot/prfba_taxfold_runs/explore_ab/rebin
- SCR = /tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/rebin
- ROLL = ~/Documents/salterns_rollout_local/rollout

All quality counts are DAS Tool marker estimates, not CheckM. MQ (medium quality) means completeness ≥50% and redundancy <10%. HQ (high quality) means ≥90% and <5%.

Contig sets used throughout (all ≥1 kb):
- **ALL:** every contig.
- **NONMAG:** every contig not in a final MAG. This is your set, so it includes contigs already credited to other sources.
- **RES:** only the uncredited leftover contigs (step-8 "no hit").

=====================================================================
1. ANSWER
=====================================================================
1) **Removing the MAG contigs before re-binning does not reduce confusion enough to help.** I added one extra bin set, built from ALL or from NONMAG, beside the production bin sets. Values are MQ/HQ counts.

| Extra set | R2_C_D2 NONMAG | R2_C_D2 ALL | R2A_B_H2O NONMAG | R2A_B_H2O ALL |
|---|---|---|---|---|
| CONCOCT at 1 kb | 44/15 | 45/17 | 23/9 | 23/10 |
| MetaBAT2 at 1.5 kb | 41/15 | 38/16 | 22/9 | 25/9 |
| Both | 46/15 | 44/17 | 23/9 | 26/10 |
| Production only (baseline) | 39/15 | | 22/9 | |

- ALL ties or beats NONMAG on MQ in 4 of 6 pairs and on HQ in all 6.
- ALL also puts more leftover sequence into MQ bins in all 6 pairs.
- NONMAG wins on MQ only in the two R2_C_D2 runs that include MetaBAT2. There, ALL lets DAS Tool swap 2 existing MQ bins for versions with 11.8–13.2% redundancy.
- The same organisms come out either way:
  - 4 of the 5 NONMAG CONCOCT bins reappear (≥95% of their sequence) in ALL clusters that hold at most 0.01 Mbp of MAG sequence.
  - Each design merges one different organism into a chimera that the other design keeps clean.
- At the signal level:
  - MAG contigs make up only 2–9% of a leftover contig's 10 nearest neighbours.
  - Removing them raises the share of same-organism neighbours by just 1–6 points.

2) **Re-binning only the uncredited leftovers splits genomes. Don't do it.**
- Leftover-only bin sets added 0 credible new bins in both samples.
- The marker genes that complete these genomes sit on credited contigs:
  - The one new genome made mostly of leftovers drops from 53% to 35% complete without its 11% of step-8 contigs.
  - Another drops from 67% to 18%.

3) **Lowering CONCOCT to 1 kb is the useful part of your request.** Added to DAS Tool as an extra set built from ALL:
- R2_C_D2 goes from 39/15 to 45/17.
- R2A_B_H2O goes from 22/9 to 23/10.
- That gives 6 credible new genomes (5 + 1); 11 and 5 existing bins change.
- Built from NONMAG instead (credited contigs included) it gives 44/15 and 23/9, and no existing R2_C_D2 MAG changes.
- None of the new genomes is the same species as a MAG in its sample. skani ANI is under 95% to every MAG; the closest hit is 90.7%.
- Most of them are organisms the pipeline already credits to a reference:
  - Apart from ncc.66, 32–87% of each bin's sequence is step-7 contigs, mostly at the species tier.
  - 52–97% of that step-7 sequence sits on a single BV-BRC genome.
- Leftover sequence moved into the new credible bins:
  - R2_C_D2: 1.6–3.1 of its 49.9 Mbp, depending on the design.
  - R2A_B_H2O: about 0.06–0.09 Mbp.

4) **MetaBAT2 cannot go below 1.5 kb.**
- Version 2.12.1 with `-m 1000` exits with "[Error!] Contig length < 1500 is not allowed to be used for binning."
- 1.5 kb gives mixed results:
  - Replacing the production 2.5 kb set: 36/15 (−3 MQ) and 24/8 (+2 MQ).
  - Adding it as an extra ALL set: 38/16 and 25/9.

5) The assembly floor and MaxBin2 are already at 1 kb.

6) **Going below 1 kb isn't supported** for binning by sequence composition (TNF) plus coverage:
- TNF separation keeps falling as contigs get shorter.
- There is no depth data below 1 kb. The BAMs were deleted, so every library would have to be remapped.
- The binny paper found that contigs under 1 kb rarely add more than 5% to a MAG.
- If you want a test anyway, BinSPreader on the existing SPAdes graph is the cheap one.

=====================================================================
2. QUESTION AND DESIGN
=====================================================================
Your question (verbatim): "for exploring b), would re-binning/assembling all of the non-binned/assembled reads/contigs, including those that are credited to others, lead to better results because the removal of many contigs/reads reduces the ability to confuse with source of reads/contigs?"

Your request (verbatim): "lower the threshold for binning/assembling to 1kb, possibly lower for these residual fragments if it meaningfully improves results"

The three contig sets in detail:
- ALL: every contig ≥1 kb.
- NONMAG: every contig outside a final MAG. It includes step-7 own-genome contigs, step-8 greedy and unclustered contigs, A1 contigs, and DECOY and LOW_IDENTITY contigs.
- RES: step-8 no-hit contigs only, A1 included. R2_C_D2 has 29,030 of them.

What each comparison tests:
- ALL vs NONMAG tests confusion.
- NONMAG vs RES tests splitting.
- 2.5 vs 1.5 vs 1 kb tests the length floor.

I binned each set with MetaBAT2 at 1.5 kb and CONCOCT at 1 kb. The new bins were then offered to the production DAS Tool beside the production MetaBAT2, MaxBin2 and CONCOCT sets.

=====================================================================
3. HOW THE PRODUCTION BINNERS USE TNF, COVERAGE AND LENGTH
=====================================================================
Flags come from ROLL/scripts/tasks/<step>__R2_C_D2.1.sh.

**Assembly**
- SPAdes 3.15.3 (asm/asm_meta.json).
- asm/contigs.fa holds the scaffolds of at least 1,000 bp. The command is `asm-stats final/scaffolds.fasta 1000 contigs.fa` (contigs__R2_C_D2.1.sh line 18).
- Shorter scaffolds remain in asm/final/scaffolds.fasta:
  - R2_C_D2: 232,326 scaffolds of 500–1,000 bp (157.3 Mbp), against 260.9 Mbp at ≥1 kb.
  - R2A_B_H2O: 156,859 such scaffolds (105.0 Mbp).

**MetaBAT2 2.12.1**
- Flags: `--minContig 2500 --maxEdges 500`.
- Depth comes from per-library jgi depth tables cut at 2,500 bp.
- Its `--help` says the minimum contig length "should be >=1500".
- I measured:
  - `-m 1000` fails with exit code 1 (log: OUT/R2_C_D2/mb/out_RES_1000_floortest/metabat2.log).
  - Even with depth supplied down to 1 kb, it binned 0 contigs below the floor, at both 2,500 and 1,500.
- How it works:
  - A TNF probability and an abundance probability are combined into an edge score.
  - Abundance gets more weight as the number of samples grows.
  - Each contig keeps its top-k edges, and the graph is clustered.

**CONCOCT**
- Flags: `-l 2500` on 10 kb cut-ups, `-c 400`, `--total_percentage_pca 90`.
- It combines k=4 composition with coverage, reduces them by PCA, then clusters with a variational Gaussian mixture.
- The production split_contigs.fa and coverage_table.tsv already cover every contig ≥1 kb, so `-l 1000` needs no remapping.

**MaxBin2**
- Flag: `-min_contig_length 1000`.
- In R2_C_D2, 61,102 contigs shorter than 2.5 kb sit in MaxBin2 bins, and every MAG contig in that length range came through MaxBin2. No production MetaBAT2 or CONCOCT bin holds one.

**DAS Tool 1.1.7**
- Flags: `--score_threshold 0.5 --duplicate_penalty 0.6 --megabin_penalty 0.5`.
- It scores bins on 51 bacterial and 38 archaeal single-copy marker genes.
- Every DAS Tool bin became a final MAG: 42 and 28 bins, equal to the MAG counts.

**Length**
- TNF variance falls as contigs get longer, and coverage noise falls with length × depth.
- Short contigs therefore carry less signal, and the binner faces more near-ties.

=====================================================================
4. LITERATURE
=====================================================================
**Sources I read**

- **Kang et al. 2019, MetaBAT 2,** PeerJ 7:e7359 (PMC6662567).
  - Combines TNF and abundance, weighting abundance more as samples are added.
  - Recruits small 1–2.5 kb contigs when there are at least 3 samples.
  - Quote: "More samples ... better accuracy".
  - Our 2.12.1 runs did not recruit any small contigs (section 3).
- **Hickl et al. 2022, binny,** Brief Bioinform (PMC9677464).
  - This is the published form of your idea: it repeatedly re-embeds the leftover contigs, which "lowers the complexity of each clustering task".
  - Its length floor steps from 2,250 bp down to 500 bp in 500 bp steps.
  - Contigs under 1,000 bp "rarely made up >5%" of a MAG.
  - Using all depth files gave 20.4% more recall in co-assemblies.
  - No experiment isolates the leftover-only step.
- **Mattock & Watson 2023,** Nat Methods 20:1170–1173.
  - Binning with coverage from many samples reduces contamination.
  - The figures I recorded: 22.5% vs 3.5% of bins with contamination ≥5%, and 931 vs 1,660 bins after filtering. My notes did not keep which arm each figure belongs to.
- **Alneberg et al. 2014, CONCOCT,** Nat Methods 11:1144 (read as arXiv 1312.4038 via ar5iv).
  - Uses a 1,000 bp filter.
  - Accuracy drops below about 16 samples.
- **Rodriguez-R, Tsementzi, Luo & Konstantinidis,** bioRxiv 10.1101/826941, iterative subtractive binning.
  - Reads of recovered MAGs are removed. The rest are regrouped (Mash/MCL), co-assembled (IDBA-UD) and binned (MaxBin).
  - MAGs rose from 199 to 1,126, and read capture from 11.5% to 43.2%.
  - The gain comes from new assembly, not from re-binning the same contigs.
- **Tolstoganov et al. 2022, BinSPreader,** iScience 25:104770. Spreads bin labels to short contigs along the assembly graph, with no remapping.
- **Internal note,** ~/Documents/salterns/reassembly_2026/binning_experiments/dastool_min_contig/README.md (2026-11-11):
  - Higher floors only lose MAGs.
  - Filtered copies offered as extra DAS Tool candidates gave about +6% projected MAGs (line 16).
  - The lost MAGs sit in chimeric or split raw bins (lines 29–32 and 91–94).
  - A flat 81% of DAS-MQ bins passed KBase CheckM (line 117).
  - DAS Tool "badly underestimates contamination in chimeric bins" (line 113).

**Sources I could not read**
- MetaBAT 1 full text: PeerJ returned 403, and PMC showed a reCAPTCHA.
- CONCOCT full text in Nature Methods: paywalled, so I used the arXiv version.
- The PubMed page for CONCOCT.

=====================================================================
5. DATA AND METHODS
=====================================================================
**Contig labels:** OUT/<S>/labels.parquet, built at 10:19 AM CST.
- That was before R2_C_D2 was rewritten for landing 2 between 11:03 and 11:59 AM. All later scripts read only labels.parquet and run.json.
- Landing 2's uncredited set matches my RESIDUAL category exactly: 27,546 of 27,546 contigs in runs/salterns_all/R2_C_D2.combined_031/clearinghouse/contigs/queries.fa (OUT/extras.json, "landing2_vs_RESIDUAL").
- Categories:
  - MAG.
  - S6_RECRUITED.
  - S7_OWN: credited to a BV-BRC reference.
  - S8_GREEDY.
  - S8_UNCLUSTERED.
  - RESIDUAL_A1: placed on a MAG with ≥500 alignment columns.
  - RESIDUAL.

**Features (OUT/<S>/features.npz)**
- 136 canonical TNF values.
- log2(depth + 0.1) per library, from the production ≥1 kb per-library depth tables (12, 9 and 12 libraries).

**Truth:** the S7 own-genome groups and S8 greedy-genome groups. They come from alignment, so they are independent of TNF and coverage.

**Signal tests (GPU)**
- Triplet AUC and 10-nearest-neighbour tests with a length-aware noise model (report.json, knn.npz).
- Centroid tests (extra.json).
- TNF separation by window length (tnf_windows.json).

**Binner pilots:** production flags except the floor, one random seed each.
- MetaBAT2: mb_prep.py and mb_run2.sh.
- CONCOCT: cc_prep.py and cc_run.sh.
- Scoring: mb_eval.py → OUT/<S>/mb/eval.json and eval_bins.tsv. Here redundancy = extra marker copies ÷ marker-set size.

**DAS Tool runs** (das_prep.py, das_run.sh, das_eval.py → OUT/<S>/das/D*/ and OUT/das_eval_<S>.jsonl)
- Same DAS Tool 1.1.7 binary and flags as production. The production proteins and marker calls were reused (`--resume`).
- D0 (production sets only) reproduces production exactly: 42 and 28 bins.
- I computed exact completeness and redundancy from DAS Tool's unique_SCGs and redundant_SCGs counts. DAS Tool prints rounded integers: 5/51 = 9.8% prints as "10", which would wrongly fail an MQ bin.
- A bin is **new** if less than 50% of its sequence falls in any D0 bin.
- A new bin is **credible** if its implied genome size (bin size ÷ completeness) is at least 1.0 Mbp and it is not a missing piece of an existing MAG.

**Checks on the new bins**
- das_check.py: the MAG with the closest coverage profile, and the raw ALL cluster each bin falls in.
- das_union.py: the split-genome test. It looks for a MAG whose union with the bin raises completeness by ≥10 points while redundancy rises by ≤6.
- das_newbins.py: make-up by contig category.
- skani 0.3.2 distance from each new bin to every MAG in its sample (skani_newbins.py → OUT/<S>/skani/new_vs_mags.tsv).
- das_extras.py → OUT/extras.json: bin swaps, marker tracing, the 047_sub union, step-6 neighbour shares, and the landing-2 check.

=====================================================================
6. RESULTS
=====================================================================
**6.1 The leftover pool** (report.json category_bp; extra.json)

| | R2_C_D2 | R2A_B_H2O | R2_B_D2 |
|---|---|---|---|
| Contigs | 29,030 | 25,704 | 71,985 |
| Mbp | 49.9 | 54.1 | 120.5 |
| A1 contigs (Mbp) | 1,484 (3.06) | 525 (1.95) | 2,931 |
| Share of assembly | 19% | 30% | 20% |
| Contigs <1.5 kb | 43% | 32% | 43% |
| Contigs <2.5 kb | 74% | 56% | 76% |

Depth is low and flat across libraries for the leftovers:
- Median depth in their own library: 3.7 / 3.8 / 3.9x for leftovers, against 5.3 / 6.2 / 6.2x for MAG contigs.
- Maximum over libraries: 4.65 / 4.12 / 4.37 for leftovers, against 14.4 / 7.0 / 8.8 for MAG contigs.

Bacterial marker genes on leftover contigs:
- R2_C_D2: 284 hits covering 50 of the 51 markers, median 6 copies per marker. MAG contigs: 1,825 hits, median 36.
- R2A_B_H2O: 127 hits, median 2 copies.

**6.2 Signal against contig length**

Triplet AUC as TNF / coverage / combined (report.json A_triplet_auc):

| Sample | 1–1.5 kb | 2.5–5 kb | ≥5 kb |
|---|---|---|---|
| R2_C_D2 | .898/.845/.916 | .922/.891/.926 | .916/.901/.939 |
| R2A_B_H2O | .903/.657/.829 | .884/.701/.848 | .875/.772/.865 |
| R2_B_D2 | .880/.762/.873 | .902/.827/.897 | .901/.861/.907 |

TNF AUC by window length (tnf_windows.json):

| Window | 300 | 500 | 750 | 1,000 | 1,500 | 2,500 bp |
|---|---|---|---|---|---|---|
| R2_C_D2 | .795 | .839 | .854 | .868 | .896 | .913 |
| R2A_B_H2O | .743 | .779 | .803 | .818 | .826 | .861 |

Share of a truth contig's 10 nearest neighbours that belong to its own group (extra.json truth_knn_by_bin):
- 1–1.5 kb contigs: .365 / .280 / .196.
- ≥5 kb contigs: .397 / .385 / .311.

Two given contigs can still be told apart at 1 kb. Among roughly 100,000 contigs, though, most neighbours of a short contig come from other organisms.

**6.3 What a leftover contig sits next to** (report.json C_residual_knn_ALL and C_residual_close_neighbours; extras.json s6_neighbours_*)

| Share of the 10 nearest neighbours | R2_C_D2 | R2A_B_H2O | R2_B_D2 |
|---|---|---|---|
| Leftover | .644 | .734 | .650 |
| MAG | .085 | .024 | .046 |
| DECOY | .020 | .015 | .009 |
| LOW_IDENTITY | .072 | .046 | .054 |

| Close neighbours are | R2_C_D2 | R2A_B_H2O | R2_B_D2 |
|---|---|---|---|
| Only credited contigs | 7.0% | 3.5% | 5.6% |
| Both credited and leftover | 47.7% | 37.5% | 58.7% |
| Only leftover | 21.7% | 35.0% | 24.8% |

- DECOY and LOW_IDENTITY contigs make up 23 / 23 / 19% of the neighbours drawn from S7/S8, but 38 / 38 / 33% of all S7/S8 contigs.
- A majority vote of neighbours for one credited group would cover 7.9 / 1.2 / 3.7% of leftover sequence. Tested on truth contigs of 1–1.5 kb, that vote is right only 32 / 22.5 / 13% of the time.

**6.4 Does removing MAG contigs reduce confusion? (ALL vs NONMAG)**

At the signal level, the same-group share of nearest neighbours rises only slightly:
- 1–1.5 kb: .365 → .383, .280 → .292, .196 → .207.
- ≥5 kb: .397 → .456, .385 → .417, .311 → .324.

MetaBAT2 at 1.5 kb:
- Leftover contigs that ALL bins together, NONMAG also bins together with precision .86 and recall .87, weighted by sequence length (OUT/R2_C_D2/mb/compare_mb_ALL_1500_vs_mb_NONMAG_1500.json).
- One real confusion case:
  - NONMAG's nmb1500.bin.25 (55/2) lies 45% inside ALL's mb1500.bin.33 (65/2).
  - bin.33 also holds 0.97 Mbp of the MAG concoct.bin.047_sub (60.8/3.9).
  - The MAG plus nmb.25 scores 86.3/35.3 (extras.json union_047sub_nmb25), so they are two organisms. bin.33 only looks clean because each half carries different markers.

CONCOCT at 1 kb: where each NONMAG bin lands among the raw ALL clusters (das_check.py; extras.json)

| NONMAG bin | ALL cluster | Share of the NONMAG bin in it | MAG sequence in the ALL cluster |
|---|---|---|---|
| ncc.46 | cc.143 | 98% | none |
| ncc.79 | cc.14 | 99% | 0.01 Mbp |
| ncc.66 | cc.41 | 95% | 0.01 Mbp |
| ncc.116 | cc.61 | 100% | none |
| ncc.97 | cc.11 | 75% | 0.14 Mbp |

- **NONMAG did better once:** ncc.66 scores 53/0. In ALL, 6 of its 27 markers went into a chimera, cc.144 (6.4 Mbp, 78/98), leaving cc.41 at 41/0.
- **ALL did better once:** ALL's cc.86 (2.52 Mbp) scores 76/0. NONMAG put all of its non-MAG part into ncc.64, a chimera (4.15 Mbp, 84/33).

DAS Tool results as MQ/HQ, with leftover Mbp inside MQ bins in brackets (OUT/das_eval_<S>.jsonl):

| Extra sets added | R2_C_D2 | R2A_B_H2O |
|---|---|---|
| None (D0) | 39/15 [0.39] | 22/9 [0.19] |
| CONCOCT 1 kb, NONMAG (D7) | 44/15 [3.02] | 23/9 [0.20] |
| CONCOCT 1 kb, ALL (D9) | 45/17 [6.03] | 23/10 [0.43] |
| MetaBAT2 1.5 kb, NONMAG (D6) | 41/15 [1.14] | 22/9 [0.19] |
| MetaBAT2 1.5 kb, ALL (D5) | 38/16 [4.24] | 25/9 [0.61] |
| Both, NONMAG (D3, D3b) | 46/15 [3.77] | 23/9 [0.20] |
| Both, ALL (D10) | 44/17 [4.96] | 26/10 [0.79] |
| Leftover-only sets (D8; D2) | 40/15 [0.63] | 22/9 [0.19] |
| MetaBAT2 replaced by 1.5 kb ALL (D1) | 36/15 | 24/8 |

Existing bins changed by each run (extras.json swaps_*):
- NONMAG runs:
  - R2_C_D2: 0 of 42 changed.
  - R2A_B_H2O: 2–3 of 28 changed, through contigs that refinement had removed. No MQ bin was lost.
- ALL runs:
  - R2_C_D2: 11–22 of 42 changed (D9 11, D5 19, D10 22).
  - R2A_B_H2O: 5–10 of 28 changed. No MQ bin was lost.
- MQ bins lost in R2_C_D2, each replaced by a more redundant version:
  - D5 lost 2:
    - maxbin2.Bin.082 went from 65.8/0 to 84.2/13.2 (scored on the archaeal marker set).
    - metabat2.bin.065 went from 70.6/5.9 to 90.2/11.8.
  - D9 lost 1: metabat2.bin.065 went to 92.2/17.6.
  - D1 lost 4.
- One split-genome case: R2A_B_H2O's ALL MetaBAT2 bin mb1500.bin.24_sub (1.14 Mbp, 73/0) is the missing piece of the MAG concoct.bin.031_sub. Their union goes from 66.7/0 to 80.4/0, and skani ANI is 99.74%. I did not count it as new.

**6.5 Does excluding credited contigs split genomes? (NONMAG vs RES)**
- Leftover-only DAS Tool sets added 0 credible bins:
  - R2_C_D2 D8 added only rcc1000.cc.84 (0.24 Mbp, implied genome 0.43 Mbp).
  - R2_C_D2 D2 added only tcc1000.cc.26 (0.44 Mbp, implied genome 0.77 Mbp).
  - R2A_B_H2O D2 added none.
- NONMAG, by contrast, added 7 new bins in R2_C_D2, 6 of them credible.
- Following NONMAG genomes into the leftover-only CONCOCT run:
  - ncc.66 (53/0; 88% leftover, 11% S8) went 99% into rcc.67, which scores only 35.3/0.
  - ncc.97 (67/6) went 82% into rcc.70, which scores only 17.6/0.
- MetaBAT2 ALL at 1.5 kb (resid_in_magbins_ALL_1500.json):
  - 4.95 Mbp of leftovers (2,197 contigs) sit in 44 bins anchored on MAGs.
  - 77% of that sequence passes the strict composition-and-coverage test, but only 3.8% aligns to the MAG.
  - In the leftover-only 1.5 kb run, those contigs form bins of only 2–4% completeness.

**6.6 The new genomes**

Credible new MQ bins in R2_C_D2 (from D3, NONMAG, and D9, ALL). "Credited share" is the S7 share of the bin, with the share of that S7 sequence on the top BV-BRC genome in parentheses.

| Bin | Mbp | Compl/red | Implied size (Mbp) | Leftover | Credited share |
|---|---|---|---|---|---|
| ncc1000.cc.66 (D3) | 2.04 | 53/0 | 3.85 | 88% | S8 11% |
| ncc1000.cc.97 (D3) | 2.16 | 67/6 | 3.23 | 22% | S7 57% (88% on BV-BRC 2094029.11) |
| ncc1000.cc.79 (D3) | 1.68 | 63/0 | 2.66 | 3% | S7 81% (88% on 2913515.3) |
| ncc1000.cc.46 (D3) | 0.71 | 55/0 | 1.30 | 7% | S7 83% (86% on 2497619.486) |
| nmb1500.bin.25 (D3) | 2.43 | 55/2 | 4.42 | 30% | S7 44% (92% on 215776.5) |
| nmb1500.bin.7 (D3) | 2.39 | 51/0 | 4.68 | 0% | S7 87% (97% on 2026806.103) |
| cc1000.cc.11_sub (D9) | 1.81 | 74.5/9.8 | 2.43 | 8% | S7 70% (86% on 2094029.11); holds 89% of ncc.97 |
| cc1000.cc.143_sub (D9) | 0.71 | 55/0 | | | same bin as ncc.46 (99%) |
| cc1000.cc.14_sub (D9) | 1.68 | 67/0 | | | same bin as ncc.79 (99%) |
| cc1000.cc.86 (D9) | 2.52 | 76.5/0 | 3.29 | 6% | S7 39%, S8 49% |
| maxbin2.Bin.061_sub (D9) | 3.96 | 62.7/7.8 | 6.31 | 51% | S7 32% |

maxbin2.Bin.061_sub is a production MaxBin2 bin that was freed when other bins swapped. Its 7.8% redundancy needs a CheckM2 check.

Credible new bins in R2A_B_H2O:
- cc1000.cc.94_sub (D9, ALL): 1.60 Mbp, 66.7/9.8, 4% leftover, S7 34%.
- mb1500.bin.5_sub (D5, ALL): 1.55 Mbp, 62.7/5.9, S7 79%.
- The NONMAG runs found none.

Are they distinct organisms?
- None has a complementary MAG (das_union.py). Joining any of them with its coverage-closest MAG adds 39–63 points of redundancy.
- skani against every MAG in the sample (OUT/<S>/skani/new_vs_mags.tsv) found only two hits, both under 95% ANI:
  - nmb1500.bin.7 vs concoct.bin.059_sub: 90.67% ANI, covering 49% of the query.
  - cc.94_sub vs maxbin2.Bin.036: 89.98%.
- So none is the same species as an existing MAG. Because most of them are S7-credited, they are probably close relatives (strains) of a reference-credited organism.

Totals:
- Leftover sequence in credible new bins:
  - R2_C_D2: 3.13 Mbp with D3 (6 bins, 11.4 Mbp in total), 2.45 Mbp with D9 (5 bins, 10.7 Mbp), 1.56 Mbp with D10.
  - R2A_B_H2O: 0.06 Mbp (D9) or 0.09 Mbp (D10).
- If the 81% CheckM pass rate from the 11-11 note holds, about 5 of the 6 D9 bins would pass. I did not measure this.

**6.7 Single-binner pilots** (mb/eval.json; redundancy = extra copies ÷ marker-set size)

R2_C_D2:

| Binner | Set and floor | Bins | MQ | HQ | Leftover binned | Truth purity |
|---|---|---|---|---|---|---|
| MetaBAT2 | production, 2,500 | 69 | 33 | 14 | 5.08 Mbp | .59 |
| MetaBAT2 | ALL, 2,500 | 68 | 31 | 15 | 5.02 Mbp | .59 |
| MetaBAT2 | ALL, 1,500 | 88 | 34 | 13 | 14.6 Mbp | .48 |
| MetaBAT2 | NONMAG, 2,500 | 31 | 0 | | | |
| MetaBAT2 | NONMAG, 1,500 | 58 | 3 | | | |
| MetaBAT2 | RES, 2,500 | 9 | 0 | | | |
| MetaBAT2 | RES, 1,500 | 20 | 0 | | | |
| CONCOCT | production, 2,500 | 91 | 25 | 12 | | .51 |
| CONCOCT | ALL, 1,000 | 156 | 34 | 13 | | .39 |
| CONCOCT | NONMAG, 1,000 | 130 | 6 | 0 | | |
| CONCOCT | RES, 1,000 | 88 | 1 | | | |

R2A_B_H2O:

| Binner | Set and floor | Bins | MQ | HQ |
|---|---|---|---|---|
| MetaBAT2 | production, 2,500 | 54 | 14 | 6 |
| MetaBAT2 | ALL, 1,500 | 60 | 14 | 6 |
| MetaBAT2 | NONMAG, 1,500 | 43 | 0 | |
| MetaBAT2 | RES, 1,500 | 15 | 0 | |
| CONCOCT | production, 2,500 | 103 | 10 | 4 |
| CONCOCT | ALL, 1,000 | 161 | 9 | 3 |
| CONCOCT | NONMAG, 1,000 | 151 | 1 | 0 |

Runtimes, at 4 threads each with runs overlapping on a loaded FM (indicative only):
- CONCOCT on R2_C_D2: NONMAG 1,538 s, ALL 5,988 s.
- CONCOCT on R2A_B_H2O: NONMAG 2,795 s, ALL 4,207 s.
- MetaBAT2 at 1.5 kb: 379–863 s.
- DAS Tool, reusing the marker calls: 9–65 s.
- CONCOCT memory was about 0.4 GB, read once from the R2_C_D2 ALL run.

**6.8 Re-binning only the chimeric, leftover-rich production bins** (CONCOCT `-l 1000 -c 50`)
- R2_C_D2: maxbin2.Bin.087, 089, 085, 071 and 048 (12.9 Mbp) gave 29 clusters.
  - The best clusters scored 67/16 and 73/16.
  - The only MQ-like cluster is 0.44 Mbp.
- R2A_B_H2O: 7.5 Mbp gave 22 clusters and 0 MQ bins (best 65/24).
- Redundancy fell only as completeness fell.

**6.9 A1 contigs** (extra.json)
- Counts by identity band (≥.95 / .90–.95 / .80–.90 / <.80):
  - R2_C_D2: 15 / 270 / 1,017 / 182.
  - R2A_B_H2O: 25 / 82 / 285 / 133.
  - R2_B_D2: 120 / 456 / 1,427 / 930.
- Share passing the strict composition-and-coverage test against the MAG they align to, same bands:
  - R2_C_D2: 40 / 39 / 31 / 47%.
  - R2A_B_H2O: 20 / 34 / 36 / 35%.
  - R2_B_D2: 65 / 44 / 39 / 32%.
- True MAG members pass at about 90%, so most A1 contigs are not missing pieces of their MAG.
- A1 contigs add about 0 bp to the new genomes.

=====================================================================
7. VERDICT ON YOUR HYPOTHESIS
=====================================================================
- Excluding credited contigs splits genomes.
- Removing MAG contigs does not remove meaningful confounders:
  - ALL ties or beats NONMAG on most counts.
  - The same organisms come out either way.
  - The gains come from CONCOCT at 1 kb, and from re-clustering contigs that production had left in chimeric or rejected bins.
  - NONMAG's one real advantage is that it leaves existing MAGs untouched.

I did not test the read-level version of the idea: re-assembling the uncredited reads.
- That is where the published gain comes from (Rodriguez-R et al.).
- 58.6% of R2_C_D2's reads do not map to the ≥1 kb assembly (bam/R2_C_D2.bowtie2.log: 41.41% mapped).
- The unassembled-read GPU campaign already covers part of that pool.

=====================================================================
8. RECOMMENDATIONS ON 1 KB AND BELOW
=====================================================================
a) **Assembly:** keep the 1 kb floor.

b) **Add a CONCOCT `-l 1000` run as an extra DAS Tool candidate set:**
   - Built from ALL, if existing MAGs may change: R2_C_D2 +6 MQ / +2 HQ, R2A_B_H2O +1 / +1.
   - Built from NONMAG (credited contigs included), to keep existing MAGs frozen: +5 / +0 and +1 / +0.
   - Gate the new bins on implied genome ≥1 Mbp, then run CheckM2 and GUNC on them as for MAGs.

c) **MetaBAT2 at 1.5 kb:** use it only as an optional extra set. Never replace the production 2.5 kb set (36/15 vs 39/15 in R2_C_D2).

d) **MaxBin2:** leave it as is; it is already at 1 kb.

e) **Below 1 kb:** no.
   - The cheapest test would be BinSPreader on asm/spades/assembly_graph_with_scaffolds.gfa (the file exists) for one sample.
   - Depth below 1 kb would need every library remapped. gpusw.seedmap is the GPU route, after a concordance check against bowtie2.

f) Don't re-bin the leftovers alone, and don't re-bin only the chimeric bins.

=====================================================================
9. DECISIONS FOR YOU
=====================================================================
1. **Should bins made mostly of step-7-credited contigs become MAGs?** Step-7 contigs are credited to a BV-BRC reference at the species tier, and this covers most of the new genomes.
   - Promoting them moves credit from the reference genome to a new MAG.
   - New MAGs are not BV-BRC genomes, so they would need annotation. I did not check how the current MAGs are annotated.
   - Under the BV-BRC-only annotation rule, the annotation route is your call.
2. **ALL or NONMAG?**
   - ALL gives more HQ bins and more leftover credit, but changes 5–22 existing bins.
   - NONMAG keeps existing MAGs frozen.
3. **What should I run before adoption?** Options:
   - CheckM2 on the new bins.
   - 3–5 more samples, because the gain varies a lot by sample (+6 vs +1).
   - A second random seed.
4. **Adoption route:** KBase writes per unit (new BinnedContigs, extract, CheckM, GTDB-Tk; 11-11 README line 151), or a local stage in mag_pipeline.
5. **Placement:**
   - CONCOCT at 1 kb is CPU-bound and low-RAM, so it suits TF.
   - poplar takes no new CPU jobs under the current exceptions.

=====================================================================
10. COMPUTE USED
=====================================================================
- **GPU:** FM's RTX 5070 Ti via torch, at a 0.30 memory fraction. It ran the pairwise distances, nearest-neighbour searches and centroid tests (analyze.py, extra.py).
- **CPU:** FM, through systemd-run (MemoryMax 8–24 GB, nice 10, 2–8 threads).
  - MetaBAT2, CONCOCT, DAS Tool and skani stayed on CPU because they have no GPU path.
  - Feature building and marker scoring also ran on CPU.
  - DAS Tool's DIAMOND step was skipped because the production marker calls were reused.
- **poplar:** not used.
- **FM memory:** at least 27 GB available at every check.
- **Disk:** about 3.1 GB under /mnt/hot/prfba_taxfold_runs/explore_ab.

=====================================================================
11. CAVEATS AND UNKNOWNS
=====================================================================
- **Quality calls**
  - Every quality call is a marker estimate. In the 11-11 calibration, 81% of DAS-MQ bins passed KBase CheckM.
  - DAS Tool underestimates contamination in chimeras.
  - Two new bins (cc1000.cc.11_sub and cc1000.cc.94_sub) sit at 9.8% redundancy, just under the MQ cut.
- **Sample coverage**
  - The DAS Tool and binner work used only 2 samples.
  - R2_B_D2 (on poplar) lacks ≥1 kb depth tables, raw binner outputs and marker tables, so it got only the neighbour and TNF analyses.
  - R2A_B_H2O has no leftover-only CONCOCT run.
- **Seeds:** each binner ran with one random seed. Differences of 1–2 bins may be seed noise; I did not measure this.
- **Thresholds and labels**
  - The 1 Mbp implied-genome filter is a heuristic. It could drop real small genomes such as DPANN or CPR.
  - The single-binner redundancy (extra copies) and DAS Tool redundancy (markers seen more than once) differ slightly.
  - Truth groups are reference-defined and mix taxonomic tiers, so the purity numbers are relative, not absolute.
- **Inputs:** leftover numbers use the version-1 no-hit pool (A1 included). Landing 2's uncredited set equals the RESIDUAL category.

=====================================================================
12. FILES
=====================================================================
Final draft of this report:
- /tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/rebin/REPORT_final_draft.txt

Scripts, all in /tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/rebin/:
- build_features.py, analyze.py, extra.py, tnf_windows.py
- mb_prep.py, mb_run2.sh, mb_eval.py, mb_compare.py, mb_resid_in_magbins.py
- cc_prep.py, cc_run.sh, cc_targeted_prep.py, cc_targeted.sh
- das_prep.py, das_run.sh, das_eval.py, das_newbins.py, das_check.py, das_union.py, das_extras.py, skani_newbins.py

Per-sample outputs, in /mnt/hot/prfba_taxfold_runs/explore_ab/rebin/<S>/:
- labels.parquet, features.npz, report.json, extra.json, knn.npz, tnf_windows.json
- mb/ and cc/: pilot bins, eval.json, eval_bins.tsv
- das/: sets.tsv, c2b_*.tsv, and D*/ folders with eval_bins.tsv
- skani/new_vs_mags.tsv
- mb/out_RES_1000_floortest/metabat2.log

Run-level files, in /mnt/hot/prfba_taxfold_runs/explore_ab/rebin/:
- extras.json
- das_eval_R2_C_D2.jsonl, das_eval_R2A_B_H2O.jsonl
- das_runs.log, cc_*.log, cc_targeted.log, mb_batch2.log

Check outputs:
- /tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/das_check_out.jsonl
- /tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/das_check_out2.jsonl