> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

# Options (a) and (b) for the uncredited fragments: report for Andrew

Written 2026-12-18 at about 2:15 AM CST. It draws on five fact reports (12-17, 10:00 AM to 2:35 PM CST) and the re-binning pilot (12-17 3:41 PM to 12-18 1:46 AM CST). All work was read-only: no commits, and no writes to `runs/`, the live tree or any worktree.

**Source keys.** Every number carries one of these keys; each key's directory holds its scripts and outputs.
- **AUD**: BV-BRC dependency audit, `.../scratchpad/explore_ab/audit_bvbrc/`
- **GAIN**: value of the clearinghouse calls, `.../scratchpad/explore_ab/ch_value/`
- **SIZE**: clearinghouse size and overlap, `/mnt/hot/prfba_taxfold_runs/explore_ab/ch_size/overlap.json` and `pgfam_spot.json`
- **INV**: binning inventory over 39 samples, `.../scratchpad/explore_ab/binning_inventory/per_sample.tsv` and `totals.json`
- **REBIN**: confusion tests and the runs that added one extra bin set to DAS Tool, `/mnt/hot/prfba_taxfold_runs/explore_ab/rebin/` (`report.json`, `extra.json`, `extras.json`, `das_eval_<S>.jsonl`)
- **PILOT**: pre-declared contig-length sweep on R2_C_D2, `/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/R2_C_D2/eval/` (`cells.tsv`, `bar.tsv`, `bins.tsv`, `agree_*.tsv`) and `/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/PREDECLARE.txt`
- **THIS**: checks run while writing this report, over `runs/salterns_all/*/final/{manifest.json,refine_summary.tsv}`, PILOT `bins.tsv` and `DESIGN.md`.

`...` stands for `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`.

**Quality classes:**
- MQ+: CheckM2 completeness ≥ 50 and contamination < 10.
- HQ: completeness ≥ 90 and contamination < 5.
- KEEP: MQ+ plus a GUNC pass, the production rule.
- REBIN counts are DAS Tool marker estimates, not CheckM2, and are labelled where used.

---

## 1. Short answers

### Your request: lower the binning/assembly threshold to 1 kb, and lower still for the residual fragments if that clearly helps

**Already at 1 kb:**
- Assembly output: SPAdes scaffolds of at least 1 kb become `asm/contigs.fa` (`reassembly_2026/WORKFLOW.md:194`; INV).
- MaxBin2: `-min_contig_length 1000` (WORKFLOW:208-212).

**What can still move:**
- CONCOCT, from 2.5 kb down to 1 kb.
- MetaBAT2, from 2.5 kb down to 1.5 kb and no lower. MetaBAT2 2.12.1 rejects `-m 1000` with "Contig length < 1500 is not allowed" (REBIN `R2_C_D2/mb/out_RES_1000_floortest/metabat2.log`).

**Pilot on R2_C_D2, judged against the pre-declared bar** (PILOT `bar.tsv`):

| Arm | Floor change | Result | Verdict |
|---|---|---|---|
| R: residual only | to 1 kb | MQ+ 0 → 0 | Not meaningful |
| U: all non-MAG contigs | to 1 kb | MQ+ 1 → 5; +5.21 pp of the pool in MQ+ bins; contamination 1.79 → 1.79 | Meets the bar, but small: KEEP 0 → 3, no HQ |
| F: all contigs | to 1 kb | MQ+ 36 → 41; +7.78 pp | Fails: contamination +1.33 against a limit of +1.0 |
| F, CONCOCT only (exploratory) | to 1 kb | MQ+ 36 → 40 in both CONCOCT seeds | Meets the bar exactly at the threshold, within seed spread |

- **The U result confirms something already seen; it is not a fresh test.** Before the bar was written, REBIN had already scored a non-MAG CONCOCT 1 kb set on this sample (D7: 44/15 against 39/15, DAS estimates).

**Below 1 kb: not shown to help, with only one of three binners tested.**
- MaxBin2 at 500 bp on U: MQ+ 5 → 8, but contamination 1.79 → 6.08, so it fails. KEEP drops from 3 to 2 (PILOT).
- R at 500 bp: still 0 → 0.
- CONCOCT at 500 bp: about 33 h on FM (est.). I stopped it.
- MetaBAT2 cannot go there.

**Verdict:** no production change yet. The one candidate is CONCOCT `-l 1000` as an extra DAS Tool input set (section 3.7), and it needs a test on several samples with two seeds first.

### (a) Is the clearinghouse bigger than BV-BRC?

**By count, yes.**
- Clearinghouse: 5,610,043 released genomes, about 5.17 M distinct sequences (est.) (SIZE).
- BV-BRC: 1,338,449 live bacterial and archaeal genomes (SIZE, BV-BRC API, 12-17). The clearinghouse is about 4.2× larger.

**It does not contain all of BV-BRC:**
- At least 57.2% of live BV-BRC genomes are present as the same assembly (a lower bound).
- 11,238 NCBI species in BV-BRC have no clearinghouse genome (SIZE).

**PATRIC annotation exists today for:**
- about 14.5% of its distinct sequences (est.);
- 54.1% of its 278,055 representatives (SIZE).

### (a) What clearinghouse matches would add

Little that can be annotated under the PATRIC-only rule.
- **Step 1:** 99.8% of GTDB hits already translate to BV-BRC; 58 of 27,268 do not (AUD, GAIN). 150 of the 485 abstained MAGs gain an independent hit, but none of those hits is usable in BV-BRC (GAIN).
- **No-hit fragments:**
  - The clearinghouse calls 4.97% of no-hit contigs (6.10% of their bp) and 5.55% of no-hit read pairs (GAIN).
  - Only about 0.3% of no-hit bp has a BV-BRC-annotated reference.
  - At least 72% of credited contigs match genomes that others binned from these same samples (GAIN).

### (a) The clearinghouse as the only reference database

**Not without two decisions from you:** to annotate non-BV-BRC genomes (which breaks the 11-13 PATRIC-only rule) and to replace PGFams.
- Swapping only the search database gains about nothing: r232-new hits map to BV-BRC only about 10% of the time (AUD).
- Full scope means about 5.5 M genomes to annotate, about 210 days of RAST-service time (est.), and rebuilding every calibration and deployment (AUD).
- The staged route is in section 2.6; it starts with steps that need no rule change.

### (b) What re-binning or re-assembly recovers

**Re-binning recovers a few genomes per sample: KEEP +3 on U in R2_C_D2** (PILOT).
- Five of the six distinct organisms are the same species (97.4–99.7 ANI) as the BV-BRC reference that already credits most of their contigs (PILOT section 4).
- So the gain is mostly a change of attribution, not new gene content (inference; section 3.6).

**Re-assembly of the reads is untested, and it is the bigger pool.**
- 55.8% of all read pairs end as residual no-hit (INV).
- It is also where the published gains come from (REBIN section 4).

### (b) Does removing MAG contigs reduce confusion?

**Not supported.**
- MAG contigs make up only 2–9% of a leftover contig's 10 nearest neighbours. Removing them raises the share of same-organism neighbours by 1–6 points (REBIN 6.3–6.4).
- Re-binning ALL contigs ties or beats re-binning only NONMAG contigs on MQ in 4 of 6 pairs, and on HQ in 6 of 6 (REBIN, DAS estimates).
- Pilot, like for like: U gives 3 distinct KEEP bins, F gives 3–5 (PILOT section 5).
- NONMAG's real advantage is different: it leaves existing MAGs untouched. F loses `metabat2.bin.065` to a chimera in all five of its 1 kb cells.
- Re-binning only the uncredited residual splits genomes, because the marker genes that complete them sit on credited contigs.

---

## 2. Option (a): the clearinghouse

### 2.1 Size

| | Clearinghouse | BV-BRC (Bacteria + Archaea) | Source |
|---|---|---|---|
| Genomes | 5,610,043 released (5,824,533 archive slots, with double counts) | 1,338,449 live (WGS or Complete); 1,422,178 records including deprecated and plasmid¹ | SIZE; `genomes_by_source.tsv` |
| Distinct sequences | about 5.17 M (est.) | – | SIZE |
| Largest sources | ATB 2.76 M (pathogen-skewed); SPIRE 1.12 M; GTDB 0.93 M; MGnify 0.50 M; BV-BRC 0.29 M | – | SIZE |
| Species | GTDB r232: 199,923, plus about 55,500 novel (est.) | 92,368 NCBI species (defined differently, so no ratio) | SIZE |
| PATRIC-annotated | about 14.5% of distinct sequences (est.); 54.1% of representatives (r232 reps 73.3%; r232-new 10.3%; novel reps 4.95%) | all | SIZE; AUD's 29/300 r232-new (9.7%) agrees |
| PGFams | only through BV-BRC | all live genomes | SIZE `pgfam_spot.json` |

¹ AUD counted 1,422,253 at 10:11 AM CST with a slightly different query. The difference is not material.

**Missing from the clearinghouse:**
- 122,382 BV-BRC genomes that have an accession.
- 276,107 BV-BRC genomes that have no key to test against.
- A 16S reference set built from the clearinghouse alone would lose at least 22,808, and up to 97,225, of today's 314,557 selectable 16S reference genomes (SIZE section 5).

### 2.2 What it would gain

**Step 1, abstained MAGs** (GAIN section 1; `novel_mags/RESULT.md:146-171`):
- 485 MAGs abstain:
  - 150 (class B) gain an independent hit: 85 at species tier, 62 genus, 3 family.
  - 258 (B-self) gain only self-derived hits.
  - 77 (C) have no hit.
- Annotatable today: 0 of the 150 through the r226 map. A direct BV-BRC lookup finds 2, and both fail QC.

**Step 1, built MAGs** (GAIN, q234 task 3):
- The median best-hit ANI rises by 0.16 points (by 0.0 counting only independent genomes).
- These MAGs already use BV-BRC references.

**No-hit contigs, 39 samples** (GAIN sections 2–3; `p2_contigs.json`, `p34_refs.json`):
- 1,356,655 contigs, 2,380.7 Mbp.
- Called: 4.97% of contigs and 6.10% of bp (6.00% at species level). Per sample, 0.26–13.41%.
- Annotatable today: 7.9% of credited contigs and 5.0% of their bp, which is about 0.3% of no-hit bp.

**No-hit read pairs, 27 samples** (GAIN, `p2r_reads.json`):
- 5.55% come from detected r232 species. Adding the novel representatives raises this 1.3–1.9× in the 4 samples where it was tested.
- 21.8% of detected pairs come from BV-BRC genomes.

**16S deployments** (SIZE section 6):
- Gain not measured.
- 16S call rates by source: SPIRE 6–11%, MGnify 2–22%, ATB 100%, GTDB 61–100%.
- A clearinghouse-only set loses at least 22,808 current reference genomes.

**Who the credited contigs belong to** (GAIN sections 3–4):
- Self-derived (other groups' bins of our own reads): at least 72.0% of credited contigs and 77.6% of bp.
- Independent: 10.4%. Unknown: 17.7%.

**How much is already in our MAGs:**
- 15.3% of credited bp is the same species as a MAG of the same sample.
- 32.2% is the same species as a MAG of another sample; a search across samples' MAGs could credit these with no new reference.
- 52.4% is new, but 72% of that new bp sits on 22 references, mostly self-derived. The largest is a probably chimeric 21.9 Mbp SPIRE bin.

### 2.3 What using it as the only reference database would take

Component by component (AUD sections 2–4 unless noted).

**Search databases (step 1, E2, §9.1)**
- Today: skani against GTDB r226.
- Needed: the r232 and novel-representative skani databases, which are already on FM (`novel_db.py` DBS).
- Difficulty: cheap in itself, but it forces a rerun of steps 1–9 for all 39 samples.

**Id translation**
- Today: `refs.translate_hits`, with checks for the numeric `taxid.N` form at about 9 sites:
  - refs 142 and 187
  - refdb 196
  - fragsearch 158
  - fragments 1025
  - pfunc 315
  - converter 100
  - edlib 144
  - select_references 379
  - the upload gate
- Needed: a map from clearinghouse id to an annotated genome.
- Difficulty: a code change. Today a non-BV-BRC id silently becomes a genome with zero features through `bvbrc_only()`.

**Gene content**
- Today: PATRIC features only (`build_synthetic_genomes.py:138-183`). The merge is keyed on function strings, and the GEMs read them as RAST terms.
- Needed: an annotator for non-BV-BRC genomes.
- Difficulty: needs your decisions D1 and D2.

**PGFams** (used by E3, the vote, the P3 tie-break, the clade catalogue and validation truth)
- Today: the PGFam cache (5.12 GB, 159,573 genomes); about 23.5k genomes with PGFam sets are needed per deployment (AUD).
- Needed: a replacement, because non-BV-BRC genomes have no PGFams (SIZE). The vote now also applies to the MAG pipeline (`VOTE_MAG_ARMS_PREDECLARE.md:7-9`).
- Difficulty: needs your decision D3.

**Reference DNA / REFDB**
- Today: 12,844 BV-BRC FASTAs, 44.32 Gbp.
- Needed: DNA from the KBDL archives (reachable from FM only through the poplar tunnel), or the 60,154 hit genomes already kept on FM (56 GB).
- Difficulty: all r232 representatives come to about 650 Gbp (est.), at least 15× today. A REFDB of hit genomes plus kin would be much smaller (size unknown).

**Gene DNA**
- Today: `/mnt/hot/mag_gene_seqs`, 8,321 files, 15 GB.
- Needed: gene-caller output. KBDL gene-call sets cover 58,594 of the 59,141 archives with pyrodigal coordinates, but no functions (SIZE).
- Difficulty: the easiest piece.

**Taxonomy**
- Today: NCBI, taken from the taxid prefix. It is used by REFDB, the E3 clade, 16S deduplication and template choice.
- Needed: GTDB r232.
- Difficulty: needs your decision D4, and touches the L* calibration.

**16S database**
- Today: 460,116 unique BV-BRC 16S sequences.
- Needed: 16S cut from the archives. The KBDL gene-call sets already hold barrnap coordinates (SIZE). Re-embedding runs on GPU (3,006.8 s for 460k sequences on the 5070 Ti).
- Difficulty: the extraction cost is unknown, and every 16S calibration would rerun.

**Calibrations**
- Today: L*, cluster_sim, the read-credit tiers, the 16S panels, the E3 gate and the vote benchmark.
- Needed: all rerun.
- Difficulty: needs your decision D8.

**KBase objects**
- Today: the upload gate requires `fig|<gid>.` ids and has no override (`upload_kbase_genomes.py:25-48`).
- Needed: a new provenance stamp, or keeping these genomes off KBase.
- Difficulty: needs your decision D7. Rebuilt genomes would not be comparable to the uploaded versions or to the paper.

### 2.4 Decisions for you (option a)

**D1. Annotation.** May non-BV-BRC references be annotated at all under the 11-13 rule? Does your 12-06 "use their own annotations" (given for the novel MAGs) extend to references? The routes:
- (i) Clearinghouse calls only, plus BV-BRC genomes where a call maps to one.
- (ii) BV-BRC's annotation service. Whether it assigns PGFams to private genomes, and what its quotas are, is unknown.
- (iii) The SEED RAST service, as `novel_db` used: function strings, no PGFams.
- (iv) Local RASTtk, which is not installed.
- (v) Bakta: BERDL has 2.44 M Bakta file pointers for ATB. It is another vocabulary and would need a mapping to ModelSEED roles.

**D2.** May two annotators coexist in one probabilistic genome? This is how the 11-13 PATRIC+RefSeq problem arose.

**D3. How to replace PGFams.** Options:
- PGFams from BV-BRC's service;
- a new protein-family namespace, with E3 and the vote re-benchmarked;
- or BV-BRC-only neighbours, disclosed.

**D4.** Should taxonomy move from NCBI to GTDB r232?

**D5.** May self-derived genomes ever serve as references? This covers the 258 B-self MAGs and at least 72% of credited contigs. A self-derived reference is circular evidence.

**D6.** Which scope (S1, S2 or S3 below)? Do the 16S deployments move too, or only the MAG pipeline?

**D7.** The KBase upload policy for non-BV-BRC genomes.

**D8.** Which validations rerun?

### 2.5 Cost (AUD section 5)

**S1: swap the search databases and keep the BV-BRC translation.**
- About 90% of new hits would be dropped (est., from 29 of 300).
- The gain is near zero, and it still costs a full cascade rerun.

**S2: annotate on demand only the clearinghouse genomes that get selected.**
- About 3.3 s per genome at the measured 1,130 proteins/s (SEED RAST, `annotate_iter0.log`, 12-06) (est.).
- By scope:
  - the 163 references of the B MAGs: about 10 min;
  - about 12,265 genomes at REFDB scale: about 11 h;
  - about 25,000 genomes per deployment: about 23 h.
- This route gives no PGFams, and the external service is untested at this scale.

**S3: a fully annotated single database, 16S included.**
- About 2×10¹⁰ proteins, about 210 days at that rate (est.). Deduplicating identical proteins would cut this by an unknown amount.
- Plus 16S extraction, recalibration, and rebuilding every deployment and MAG run.

### 2.6 Staged plan

**a0. No rule change.**
- Add a search against other samples' MAGs for no-hit contigs. It would cover 38.6% of credited contigs and 32.2% of their bp (GAIN section 4).
- Those MAGs are either built or, for the 335 abstained B-self and C MAGs, have genomes in the novel database. The other 150 abstained MAGs (class B) have no genome yet; they are what a2 below targets.
- The clearinghouse stays call-only.

**a1. No rule change.**
- Send clearinghouse calls whose best reference is a live BV-BRC genome through the existing builder: 635 references, 5,389 contigs, 7.3 Mbp (GAIN).
- That is about 0.3% of no-hit bp.

**a2. Pilot, which needs D1–D3.**
- A same-genome concordance test, never run so far (AUD): annotate about 50 GTDB r232 representatives that already have PATRIC annotation with the chosen route. Compare function strings, PGFam assignment, E3 and vote output, and GEM growth against PATRIC.
- Only if it passes: annotate the 163 independent references of the 150 B MAGs, and build step-1 genomes for those MAGs.

**a3. Whole pipeline.**
- Only after a2, and with your answers to D4–D8.
- Treat it as a new pipeline version, not a patch.

---

## 3. Option (b): re-binning and re-assembly

### 3.1 The pool (39 samples, INV)

**Contigs:**
- Unbinned contigs of at least 1 kb: 6,024.6 Mbp, 61.3% of the ≥1 kb assembly.
  - Residual no-hit (no credit, no target): 2,193.0 Mbp. 72.7% of it is in contigs under 2.5 kb; 140.4 Mbp is in contigs of at least 10 kb.
- In 15 samples, 74.7% of residual bp was already in a raw binner bin that DAS Tool dropped (`rawbins.tsv`).
- SPAdes scaffolds of 500–999 bp: 6,689.7 Mbp, 40.3% of all scaffold bp. They are not in `contigs.fa`, and no depth exists for them except the pilot's R2_C_D2 mapping.
- Final MAGs that fail KEEP:
  - 340 MAGs, 826.6 Mbp.
  - 233 are built as probabilistic genomes (551.5 Mbp) and 107 abstained (275.1 Mbp) (THIS; the total matches INV).
  - Production counts them as binned. Its unbinned pool is "assembly contigs ≥ 1 kb not in any final MAG" (`DESIGN.md:985`), so their contigs never enter the pools for steps 6–8.

**Reads:**
- 581.2 M of 1,042.1 M pairs (55.8%) are residual no-hit (INV).
- 44.4% of all pairs have no hit to any salterns MAG at 80% identity over 80% of the read (`unassembled_gpu/results/tiers_by_sample.tsv`).

**R2_C_D2 residual, by report.** The reports define it differently; this report uses the pilot's.

| Report | Contigs | Mbp | Includes |
|---|---|---|---|
| PILOT R | 27,546 | 46.89 | Exactly landing 2's `clearinghouse/contigs/queries.fa` |
| REBIN RES | 29,030 | 49.9 | Adds the A1 contigs (1,484; 3.06 Mbp) |
| INV | – | 45.0 | Also excludes the 1.75 Mbp placed on a MAG below the A1 bar |

### 3.2 The two experiments use different designs; their numbers are not pooled

| | REBIN (10:18 AM – 2:35 PM CST) | PILOT (pre-declared; `PREDECLARE.txt` stamped about 3:20 PM CST) |
|---|---|---|
| Samples | R2_C_D2 and R2A_B_H2O for the binners; R2_B_D2 for the signal tests only | R2_C_D2 |
| Design | One extra bin set offered to DAS Tool beside the three production sets | Each arm's own three sets (MetaBAT2, MaxBin2, CONCOCT) through DAS Tool |
| Quality | DAS Tool marker estimates; the MQ count includes HQ | CheckM2 1.1.0 plus GUNC 1.1.1. The cached-DIAMOND path was validated: completeness differs by at most 0.70, and GUNC agrees on 36 of 36 |
| R2_C_D2 baseline | 39 MQ / 15 HQ (D0 = production) | 36 MQ+ (17 HQ), 30 KEEP (F_orig = production at the DAS stage) |

- DAS markers underestimate contamination in chimeras.
- Example: the bins that replace `metabat2.bin.065` in comparable 1 kb CONCOCT runs score 92.2/17.6 by DAS markers (REBIN D9), but 95.5/40.4 by CheckM2 (PILOT F_1.0cc, `cc1000_F.cc.65`, which holds 53% of the production bin).
- So the bar is judged on the pilot only.

### 3.3 Contig-length sweep against the pre-set bar (PILOT `cells.tsv`, `bar.tsv`)

**The bar.** A lower floor counts as meaningful if (a) or (b) holds, and (c) holds as well:
- (a) MQ+ bins rise by at least max(1, 10%);
- (b) or the share of the arm's ≥1 kb bp in MQ+ bins rises by at least 5 pp;
- (c) median MQ+ contamination rises by no more than 1.0 point.

| Arm (≥1 kb pool) | Floor | MQ+ (HQ) | KEEP | % pool in MQ+ | Median contamination | Bar vs the next-higher floor |
|---|---|---|---|---|---|---|
| R, residual only (46.89 Mbp) | original | 0 | 0 | 0 | – | – |
| R | 1 kb | 0 | 0 | 0 | – | **Not meaningful** |
| R | 0.5 kb (MaxBin2 only) | 0 | 0 | 0 | – | **Not meaningful** |
| U, all non-MAG (131.83 Mbp) | original | 1 (0) | 0 | 1.32 | 1.79 | – |
| U | 1 kb | 5 (0) | 3 | 6.52 | 1.79 | **Meaningful** (+4 bins, +5.21 pp). Identical with CONCOCT seed 2. MetaBAT2's seed gave no variation |
| U | 0.5 kb (MaxBin2 only) | 8 (0) | 2 | 12.22 (−0.95 pp of the ≥500 bp pool) | 6.08 | **Fails (c).** 6 of the 8 MQ+ bins fail GUNC |
| F, all (260.95 Mbp) | original | 36 (17) | 30 | 39.98 | 2.39 | – |
| F | 1 kb | 41 (18) | 36 | 47.77 | 3.72 | **Fails (c):** +1.33 |
| F | 1 kb, CONCOCT seed 2 | 38 (18) | 33 | 44.09 | 3.42 | Fails (a), (b) and (c) |
| F | 1 kb, CONCOCT only (exploratory) | 40 (18) in both seeds | 36 in both seeds | 46.66 / 45.71 | 2.89 / 3.04 | Meets the bar exactly at the threshold (+4 bins; +6.68 / +5.72 pp). **Within seed spread** |
| F | 1 kb, MetaBAT2 only (1.5 kb) | 35 (17) | 27 | 42.01 | 3.77 | Harmful |

**On the CONCOCT-only F row:**
- Seed spread: the CONCOCT seed alone moved F at 1 kb by 3 MQ+ bins and 3.7 pp.
- The KEEP rise from 30 to 36 at the DAS stage breaks down as:
  - 4 production bins that QC had rejected, now passing (3 in seed 2);
  - 4 distinct organisms;
  - minus 1–2 kept MAGs lost: `bin.065` in both seeds, and `bin.047_sub` in seed 1.
- Production's own refinement already takes KEEP from 30 to 33 (THIS: `refine_summary.tsv`, `keep_0` → `keep_final`). It rescues `maxbin2.Bin.023` (also one of the pilot's rescues), `Bin.025` and `bin.040_sub`.
- Against production's final 33, the pilot's 36 is +3. The pilot bins were not refined, so the gain after refinement is unknown.

**Below 1 kb:**
- MetaBAT2 cannot go there.
- CONCOCT at 500 bp: about 33 h on FM at 6 threads (est.). I stopped it at 1:00 AM CST.
- Tetranucleotide (TNF) separation keeps falling as contigs get shorter. In R2_C_D2 the AUC is 0.868 at 1 kb, 0.839 at 500 bp and 0.795 at 300 bp (REBIN `tnf_windows.json`).
- binny found that contigs under 1 kb "rarely made up > 5%" of a MAG (REBIN section 4).
- Depth below 1 kb needs every library remapped. In the pilot that took 568–2,583 s per library at 4 threads, and the depths agreed with production at Pearson ≥ 0.9997.

### 3.4 Residual only vs all unbinned vs all contigs

**Residual only (R): don't use it.**
- 0 MQ+ bins at every floor (PILOT), and 0 credible new bins in REBIN.
- It splits genomes. Without its credited contigs, NONMAG bin ncc.66 drops from 53% to 35% complete, and ncc.97 from 67% to 18% (REBIN 6.5).

**All non-MAG contigs (U): passes the bar at 1 kb, and changes no existing MAG.**
- But 87% of its MQ+ bp is already credited: 7.47 of 8.60 Mbp, of which 5.74 Mbp is step-7 own-genome credit.
- The residual it recovers is 1.13 Mbp, which is 2.4% of R's 46.89 Mbp (PILOT).
- On R2A_B_H2O, REBIN gave +1 MQ and +0 HQ.
- R2_C_D2 was chosen because the floor could matter there (marker census, `PREDECLARE.txt`), and REBIN had already seen it, so treat U as the favourable case.

**All contigs (F):**
- More residual bp lands in MQ+ bins (4.30 Mbp).
- But F fails the contamination bar and loses kept MAGs to chimeras.
- Its unique gain is rescuing production bins that QC rejected. U never sees those contigs.

**The arm nobody ran:** U plus the contigs of the non-KEEP final MAGs (INV set c).
- It would draw on the same source as F's rescues without putting kept MAGs at risk.
- It is the recommended next test (section 5).

### 3.5 Your confusion hypothesis: verdict and evidence

**Not supported.** Removing MAG contigs does not measurably reduce confusion.

**Signal level, 3 samples** (REBIN `report.json`, `extra.json`):
- MAG contigs make up 8.5%, 2.4% and 4.6% of a leftover contig's 10 nearest neighbours.
- In R2_C_D2, removing them raises the share of same-group neighbours from 0.365 to 0.383 for 1–1.5 kb contigs, and from 0.397 to 0.456 for contigs of at least 5 kb. In the other samples it moves by 1–3 points.

**Binner level:**
- REBIN (DAS estimates): ALL ties or beats NONMAG on MQ in 4 of 6 pairs and on HQ in 6 of 6. Four of the five NONMAG CONCOCT bins reappear (at least 95% of their bp) in ALL clusters that hold at most 0.01 Mbp of MAG sequence.
- PILOT (CheckM2): U gives 3 distinct KEEP bins (4.40 Mbp of non-MAG bp), F gives 3–5 (3.83–8.71 Mbp). The ranges overlap across seeds.

**Each design finds organisms the other misses:**
- Woeseiaceae appears only in U.
- Balneolaceae, Roseovarius and Halanaerobiales appear only in F.
- Each design also merges one different organism into a chimera that the other keeps clean (REBIN).

**What removing MAG contigs does buy is stability:**
- NONMAG changed 0 of 42 bins in R2_C_D2 (REBIN).
- ALL changed 11–22 of 42, and lost `bin.065` to a chimera.

**Where the gain comes from:** in every design it comes from CONCOCT at 1 kb, and from re-clustering contigs that production left in dropped or rejected bins. It does not come from removing confounders.

### 3.6 What the new genomes are (PILOT section 4)

| Organism | Best credited BV-BRC reference | ANI | Found in |
|---|---|---|---|
| Woeseiaceae | 2026806.103 | 99.58 | U |
| Pelovirga | 2913515.3 | 99.70 | U, F |
| Roseovarius | 1486281.57 | 99.21 | F (9.3–10.0% contamination, at the edge) |
| Halanaerobiales | 2094029.11 | 98.98 | F |
| Balneolaceae | 2053516.107 | 97.41 | F, seed 1 only |
| ~0.3 Mbp organism (64% complete, 6–7% contaminated, GUNC pass) | none | – | U and F in both seeds; R at 49% |

- None is the same species as a MAG of its sample: skani ANI is under 95 to every MAG (REBIN `skani/new_vs_mags.tsv`).
- **Inference, not run.** Step 1 builds a MAG from references at ≥ 83% ANI and AF ≥ 15 (`DESIGN.md:272-273`).
  - So the five organisms with a reference would probably be built from the same BV-BRC reference (or its species representative) that already credits their contigs through step 7.
  - Their gene content would barely change; the credit would move from fragments to a MAG.
  - They need no annotation decision. REBIN's "new MAGs would need annotation" applies only to bins that abstain.
- **The ~0.3 Mbp organism is the only one without a reference.**
  - It would probably abstain and go the novel-database route (Prodigal + SEED RAST), which your 12-06 decision covered for novel MAGs.
  - It may be an ultrasmall genome (DPANN- or CPR-like). That is untested, and CheckM2 is less reliable for such genomes.
  - REBIN's 1 Mbp implied-genome filter would throw it away, so don't use that filter as a gate.

### 3.7 Recommended design and threshold

**Keep the current floors:**
- Assembly: keep 1 kb.
- MaxBin2: keep 1 kb.
- MetaBAT2: keep production at 2.5 kb. At 1.5 kb it hurts F: MQ+ 36 → 35, KEEP 30 → 27.

**Candidate, not yet for adoption:** CONCOCT `-l 1000` as an extra DAS Tool input set.
- Input: non-MAG contigs plus the contigs of non-KEEP final MAGs, with kept MAGs frozen.
- Gate new bins on the CheckM2 + GUNC KEEP rule, then run them through the production refinement loop. Use no 1 Mbp size filter.
- Adopt only if it passes the same pre-declared bar across several samples and two CONCOCT seeds.

**Don't:**
- re-bin the residual alone;
- bin below 1 kb. If you want a sub-1 kb test anyway, the cheapest is BinSPreader on `asm/spades/assembly_graph_with_scaffolds.gfa`, which exists and needs no remapping.

**Reads:** test re-assembly of the residual read pool. This is the route with published gains:
- Rodriguez-R et al. went from 199 to 1,126 MAGs with iterative subtractive co-assembly (REBIN section 4).
- *Methanolobus* reads stay unassembled per sample but assemble in co-assemblies (campaign README).

### 3.8 Cost

**CONCOCT 1 kb arm** (PILOT):
- CONCOCT: 2,314–4,176 s per sample for U and up to 6,452 s for F, at 2–4 threads and about 1 GB RAM.
- DAS Tool: 16–73 s. CheckM2 with the cache: minutes. GUNC: 614 s for 27 bins at 8 threads.
- About 1–2 h per sample, or about 40–80 lane-hours for all 39 (est.), plus rerunning steps 6–9 for the samples that change (unknown).
- CONCOCT coverage tables are on FM for only 15 samples; the other 24 are on poplar (INV).

**MEGAHIT re-assembly of one sample's step-6 read pool** (R2_C_D2: 12.2 M pairs):
- About 4–6 h at 8 threads and about 9 GB of RAM. With mapping, binning and QC, about 10–12 h of FM in total (est., scaled from the wetland runs).
- MEGAHIT 1.2.9 is already on FM.
- A site-level co-assembly has not been sized.

**Where it can run:**
- All CPU. MEGAHIT, the binners, CheckM2 and GUNC (both through DIAMOND) and DAS Tool have no GPU path in our stack.
- FM, within the 8-thread cap.
- TF: DAS Tool and MetaBAT2 were not found where INV searched, so running there means an environment change, which is your call.
- poplar takes no new CPU jobs while Bakta runs.
- No GPU binner (SemiBin2, VAMB, COMEBin) is installed anywhere; installing one is your call.

### 3.9 How it interacts with credits (no double counting)

**One owner per contig.** An adopted bin becomes a final MAG, so:
- its contigs leave the unbinned pool;
- steps 6–9 rerun for that sample, which drops those contigs from the step-7 own genomes, the greedy genomes, A1 and the clearinghouse queries;
- reads that map to them move out of the step-6 read pool.

**Report the change as two numbers, never as a sum of before and after credits:**
- moved credit (for U at 1 kb, the 7.47 Mbp that was already credited);
- newly credited bp (for U at 1 kb, the 1.13 Mbp of residual).

**A1 contigs:**
- They add about 0 bp to the new genomes (REBIN 6.9).
- When a re-binned contig had been A1-credited to MAG m, the new bin takes it and the A1 credit is withdrawn.

**Overlap with option (a):**
- 15.3% of the clearinghouse-credited bp is the same species as a MAG of the same sample, which overlaps A1.
- 32.2% is the same species as a MAG of another sample.
- So any rollout of (a) should only take fragments that are still uncredited after (b) and A1.

---

## 4. Measured, estimated, unknown; caveats

**Measured:**
- All counts in 2.1–2.2 except those marked est.
- The step-1 recount (27,268 hits, 58 untranslatable, 4 MAGs whose best hit is untranslatable), reproduced independently by AUD and SIZE.
- The INV pool totals; the fates sum exactly in every sample.
- The PILOT cells, the bar verdicts, the CheckM2 and GUNC validation, and the depth concordance.
- The REBIN signal tests and DAS Tool runs.
- From THIS: 340 non-KEEP final MAGs (233 built, 107 abstained); R2_C_D2 KEEP goes from 30 (`keep_0`) to 33 (`keep_final`); and which bins replace `bin.065`.

**Estimated:**
- The clearinghouse's distinct sequences (about 5.17 M) and PATRIC share (about 14.5%).
- About 55,500 novel species.
- The S1–S3 annotation times.
- REFDB at about 650 Gbp.
- CONCOCT at 500 bp, about 33 h.
- MEGAHIT, about 10–12 h.
- The cost of the CONCOCT arm across 39 samples.

**Unknown:**
- The re-assembly yield.
- KEEP of the pilot bins after refinement.
- Seed spread beyond two CONCOCT seeds; MetaBAT2 seed 3 was not run.
- The gain on samples other than R2_C_D2 and R2A_B_H2O.
- The 16S yield for the deployments.
- Whether BV-BRC's service gives PGFams for private genomes.
- Any other tables in BERDL `genome_clearhouse` (access denied, 403).
- Bakta coverage of the clearinghouse's ATB ids.
- Self-derived status for 17.7% of credited contigs.
- Whether the MGnify and ATB references are in BV-BRC.
- Read profiles for the 12 greedy samples.

**Caveats:**
- **Scope of the pilot:**
  - The pilot covers one sample, and the 0.5 kb arm tested only one of three binners.
  - Labels were frozen at 10:19 AM CST on 12-17, before landing 2 rewrote R2_C_D2. R still equals landing 2's query set.
- **The pilot was not blind on this sample.** REBIN had already produced and DAS-scored the NONMAG CONCOCT 1 kb set (D7) and the ALL one (D9) on R2_C_D2 before `PREDECLARE.txt` was written. So the U verdict and the F cells confirm earlier results rather than testing independently. The pilot report gives the pre-declaration time as 3:40 PM; the file says about 3:20 PM CST.
- **Stage of the bins:** the pilot bins were scored at the DAS Tool stage, before refinement. DAS Tool's 0.5 score threshold drops bins of 0.4–0.7 Mbp that CheckM2 calls MQ.
- **Unreconciled report differences:**
  - Depth tables: REBIN says R2_B_D2 lacks ≥1 kb depth tables, but INV says all 39 samples have them, and 24 d1000 files sit in `rollout_poplar/R2_B_D2/depth/` (THIS).
  - PGFam share of CDS: 70.7% in AUD (200 cached genomes) against medians of 0.51 and 0.46 in SIZE (40 representatives through the API). These are different samples and measures, and I have not reconciled them.
- **FM memory:** the 20 GB floor was breached three times during the pilot, with 14–17 GB available at about 5:48 PM, 9:07 PM and 1:21 AM CST. The first time was the pilot's own CheckM2 DIAMOND at block size 2.0, which was stopped and rerun at 0.5.
- **Delivery:** this report is returned as text, not saved to `.../scratchpad/explore_ab/REPORT.md`, because the harness refuses report files written by subagents. The orchestrator can save it.

**Compute used:**
- GPU: only REBIN's nearest-neighbour and centroid tests (torch, RTX 5070 Ti, 0.30 memory fraction).
- CPU on FM (systemd-run, nice 10, at most 8 threads): all binners, CheckM2 and GUNC, skani, bowtie2 and the table work, because none of these has a GPU path in our stack.
- poplar: read-only SIZE queries through the existing ControlMaster, and no jobs.
- The pilot recorded 40.5 CPU-hours (a lower bound) and used 13 GB of disk.

---

## 5. Recommended next steps, in order

1. **Your decisions that unblock the rest:**
   - Option b: ALL or NONMAG (NONMAG keeps existing MAGs frozen), and whether to test the arm "non-MAG plus non-KEEP-MAG contigs".
   - Option a: D1 (annotation) and D5 (self-derived references).
2. **(b) Test CONCOCT `-l 1000` on several samples.**
   - Input: non-MAG plus non-KEEP-MAG contigs, offered to DAS Tool as an extra set with kept MAGs frozen.
   - Samples: R2_C_D2, R2A_B_H2O, R2_restored_H2O, plus one R1 and one SF2 sample. The R1 and SF2 inputs are on poplar and would need a read-only copy.
   - Two CONCOCT seeds, then CheckM2 and GUNC, then refinement.
   - Write the bar before scoring. Run on FM within 8 threads.
3. **(b) One MEGAHIT re-assembly** of R2_C_D2's step-6 read pool on FM (about 10–12 h, est.), binned and QC'd the same way. This tests the read route. Size a site-level co-assembly only if it yields genomes.
4. **(a) Steps a0 and a1**, which need no rule change:
   - a search against other samples' MAGs for no-hit contigs;
   - sending clearinghouse calls that map to BV-BRC genomes through the existing builder.
5. **(a) The a2 concordance pilot**, only if D1–D3 allow it; then the 150 B MAGs.
6. **Don't pursue:**
   - re-binning the residual alone;
   - binning below 1 kb;
   - MetaBAT2 at 1.5 kb in place of 2.5 kb;
   - S1 (swapping only the search database).