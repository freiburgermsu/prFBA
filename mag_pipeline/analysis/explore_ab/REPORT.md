> **Correction, 2026-12-23, 11:31 AM CST.** Counts of clearinghouse references "in BV-BRC" in this file are too low: they were looked up by accession only, and BV-BRC often holds the same assembly under another ID. Matched also by BioSample and genome length (within 5%), 53 of the 163 independent class-B references are annotated in BV-BRC, so 67 of the 485 abstained MAGs (52 KEEP, 23 HQ) have an independent annotated reference (not 0 or 2). No-hit contigs whose best reference is annotated there: 41,743 (75.7 Mbp), not 5,389 (7.3 Mbp); 12,341 of them (20.2 Mbp) are not known or inferred to be self-derived. Method: `funcvote_rast/F3_clearinghouse_rast_coverage.md`.

> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

# Options (a) and (b) for the uncredited fragments: report for Andrew

Written 2026-12-18 at about 2:15 AM CST and corrected by an independent check at 2:40 AM CST. It draws on five fact reports (12-17, 10:00 AM to 2:35 PM CST) and the re-binning pilot (12-17 3:16 PM to 12-18 1:46 AM CST). All work was read-only: no commits, and no writes to `runs/`, the live tree or any worktree.

**Source keys** (`...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`):
- **AUD:** BV-BRC dependency audit, `.../scratchpad/explore_ab/audit_bvbrc/`. Only two JSONs are saved; other AUD numbers are marked "not re-checked".
- **GAIN:** value of the clearinghouse calls, `.../scratchpad/explore_ab/ch_value/`.
- **SIZE:** `/mnt/hot/prfba_taxfold_runs/explore_ab/ch_size/overlap.json`, `pgfam_spot.json`.
- **INV:** `.../scratchpad/explore_ab/binning_inventory/` (`per_sample.tsv`, `totals.json`, `rawbins.tsv`).
- **REBIN:** `/mnt/hot/prfba_taxfold_runs/explore_ab/rebin/` (`<S>/report.json`, `<S>/extra.json`, `extras.json`, `das_eval_<S>.jsonl`).
- **PILOT:** `/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/R2_C_D2/eval/` (`cells.tsv`, `bar.tsv`, `bins.tsv`, `raw.tsv`, `agree_*.tsv`), `.../R2_C_D2/agree/skani.tsv`, `.../pilot/PREDECLARE.txt`.
- **THIS:** checks during writing or verification. Inputs: `runs/salterns_all/*/final/{manifest.json,refine_summary.tsv}`, `*/iter*/hits_mapped.json`, the PILOT tables, `DESIGN.md`, the BV-BRC API.

**Quality classes:**
- **MQ+:** CheckM2 completeness ≥ 50 and contamination < 10.
- **HQ:** completeness ≥ 90 and contamination < 5.
- **KEEP:** MQ+ plus a GUNC pass, the production rule.
- REBIN counts are DAS Tool marker estimates, and are labelled where used.

---

## 1. Short answers

### Your request: lower the binning/assembly threshold to 1 kb, and lower still for residual fragments if that clearly helps

**Already at 1 kb:**
- Assembly output: SPAdes scaffolds ≥ 1 kb become `asm/contigs.fa` (`reassembly_2026/WORKFLOW.md:194`).
- MaxBin2: `-min_contig_length 1000` (WORKFLOW:209).

**What can still move:**
- CONCOCT can go from 2.5 kb to 1 kb.
- MetaBAT2 can go from 2.5 kb to 1.5 kb and no lower. MetaBAT2 2.12.1 rejects `-m 1000` ("Contig length < 1500 is not allowed"; REBIN `R2_C_D2/mb/out_RES_1000_floortest/metabat2.log`).

**Pilot on R2_C_D2, judged against the pre-declared bar** (PILOT `bar.tsv`, `cells.tsv`):

| Arm | Floor change | Result | Verdict |
|---|---|---|---|
| R: residual only | to 1 kb | MQ+ 0 → 0 after DAS Tool | Not meaningful (small raw bins exist, see 3.3) |
| U: all non-MAG contigs | to 1 kb (MetaBAT2 1.5, MaxBin2 1, CONCOCT 1) | MQ+ 1 → 5; +5.21 pp of pool in MQ+; contamination 1.79 → 1.79 | Meets the bar, but small: KEEP 0 → 3, no HQ |
| U, one binner lowered (exploratory) | CONCOCT only / MetaBAT2 only | MQ+ 1 → 4 / 1 → 3; KEEP 3 / 1 | Each meets the bar alone |
| F: all contigs | to 1 kb | MQ+ 36 → 41; +7.78 pp | Fails: contamination +1.33 vs limit +1.0 |
| F, CONCOCT only (exploratory) | to 1 kb | MQ+ 36 → 40 in both CONCOCT seeds | Meets the bar exactly at threshold, within seed spread |

- **U and F confirm earlier results; they are not fresh tests.**
  - REBIN had already scored a non-MAG CONCOCT 1 kb set on this sample before the bar was written (D7: 44/15 vs 39/15, DAS estimates).
  - F's 1 kb sets are REBIN's runs, reused.
- **DAS Tool selection may be the bottleneck.**
  - Before DAS Tool, U's 1 kb binner outputs hold 21 CheckM2-MQ bins in about 15 distinct groups, against 2 at the original floors (PILOT `raw.tsv`; THIS grouping). DAS Tool keeps 5.
  - DAS Tool's own marker estimates for the dropped bins are much lower, and GUNC was not run on them. Whether they are genomes is unknown.

**Below 1 kb: not shown to help; only one of three binners was tested.**
- MaxBin2 at 500 bp on U: MQ+ 5 → 8, but contamination 1.79 → 6.08, so it fails; KEEP falls from 3 to 2 (PILOT).
- R at 500 bp: 0 → 0 after DAS Tool.
- CONCOCT at 500 bp could not finish on FM within 8 threads, and both runs were stopped:
  - R arm: about 33 h at 6 threads (est.), stopped 1:00 AM CST;
  - U arm: about 13 h at 2 threads (est.), stopped 10:21 PM CST.
- MetaBAT2 cannot go below 1.5 kb.

**Verdict:** no production change yet.
- Candidate: extra DAS Tool input sets built from non-MAG contigs, at CONCOCT 1 kb and MetaBAT2 1.5 kb, with kept MAGs frozen (section 3.7).
- It needs a multi-sample, two-seed test first. Also test selecting bins by CheckM2 + GUNC instead of by DAS Tool score (verifier's addition).

### (a) Is the clearinghouse bigger than BV-BRC?

**By count, yes, on every measure.**
- Clearinghouse: 5,610,043 released genomes; about 5.17 M distinct sequences (est.) (SIZE; THIS).
- BV-BRC: 1,338,449 live bacterial and archaeal genomes (SIZE; re-queried by THIS 12-18).
- Ratios:
  - about 4.2× by released genomes;
  - about 3.9× by distinct sequences;
  - about 1.8× without AllTheBacteria (2.76 M, 49% of the clearinghouse, pathogen-skewed; 2.41 M distinct non-ATB sequences).

**It does not contain all of BV-BRC:**
- At least 57.2% of live BV-BRC genomes are present as the same assembly. This is a lower bound: 276,107 BV-BRC genomes have no key to test.
- For up to 11,238 NCBI species, no BV-BRC genome could be matched. 5,903 of them have no testable genome, and the clearinghouse may hold them under GTDB names (SIZE).

**PATRIC annotation exists today for:**
- about 14.5% of distinct sequences (est.);
- 54.1% of its 278,055 representatives (SIZE).

### (a) What clearinghouse matches would add

Little that can be annotated under the PATRIC-only rule.
- **Step 1:**
  - 99.8% of GTDB hits already translate to BV-BRC; 58 of 27,268 do not (AUD, GAIN; recounted by THIS).
  - 150 of 485 abstained MAGs gain an independent hit, but none is usable in BV-BRC (GAIN).
- **No-hit fragments:**
  - The clearinghouse calls 5.03% of no-hit contigs (4.97% at species level), 6.10% of their bp, and 5.55% of no-hit read pairs (GAIN).
  - Only about 0.3% of no-hit bp has a BV-BRC-annotated reference.
  - 72% of credited contigs match genomes others binned from these same samples (GAIN).

### (a) The clearinghouse as the only reference database

**Not without two decisions from you:** whether to annotate non-BV-BRC genomes (which breaks the 11-13 PATRIC-only rule), and how to replace PGFams.
- Swapping only the search database gains about nothing. r232-new hits map to BV-BRC about 9–10% of the time (AUD sample 27/300; SIZE 10.3% of r232-new reps).
- Full scope means annotating about 4.4–5.5 M genomes, about 165–210 days of RAST time (est.), and rebuilding every calibration and deployment (AUD).
- The staged route is in 2.6. It starts with steps that need no rule change.

### (b) What re-binning or re-assembly recovers

**Re-binning recovers a few genomes per sample: KEEP +3 on U in R2_C_D2** (PILOT).
- U_1.0's three are Woeseiaceae, Pelovirga and a ~0.3 Mbp organism. Two are the same species (99.6–99.7 ANI) as the BV-BRC reference that already credits most of their contigs.
- Across all pilot cells, 6 of 7 distinct KEEP organisms have such a reference (97.4–99.7 ANI, aligned fraction 44–92%) (PILOT; THIS).
- So the gain is mostly a change of attribution, not new gene content (inference; 3.6).
- In U's 3 KEEP bins, 4.11 Mbp of credit would move and only 0.29 Mbp of residual would be newly credited (THIS).

**Re-assembly of the reads is untested, and it is the bigger pool.**
- 55.8% of all read pairs end as residual no-hit (INV).
- It is where the published gains come from (REBIN section 4).

### (b) Does removing MAG contigs reduce confusion?

**No net gain was measured. Confusion of the kind you describe does occur, in both directions.** One sample, two seeds, read post hoc.
- **Signal:** MAG contigs are only 2–9% of a leftover contig's 10 nearest neighbours. Removing them raises the same-organism purity of credited contigs by about 1–6 points (REBIN). Measurable, but small.
- **Genomes:**
  - ALL ties or beats NONMAG on MQ in 4 of 6 pairs and on HQ in 6 of 6 (REBIN, DAS estimates).
  - Pilot, same seeds: U gives 3 distinct KEEP bins in each seed; F gives 5 (seed 1) and 3 (seed 2).
- **Where removal helps:** in F, kept MAG `bin.065` merges with about 2 Mbp of non-MAG contigs in every 1 kb cell. Kept MAG `047_sub` is lost in three cells, twice merged with a second organism. U avoids both.
  - The freed contigs give a KEEP genome after DAS Tool in only one U cell.
  - The contigs merged with bin.065 form a CheckM2-MQ raw bin in U, which DAS Tool dropped.
- **Where it doesn't:** one Halanaerobiales is GUNC-clean in F but GUNC-failed in U.
- **Stability:** NONMAG's clear advantage is that it leaves existing MAGs untouched.
- **Residual only:** re-binning only the uncredited residual splits genomes, because the marker genes that complete them sit on credited contigs.

---

## 2. Option (a): the clearinghouse

### 2.1 Size

| | Clearinghouse | BV-BRC (Bacteria + Archaea) | Source |
|---|---|---|---|
| Genomes | 5,610,043 released (5,824,533 archive slots, with double counts) | 1,338,449 live (WGS or Complete); 1,422,178 records incl. deprecated and plasmid | SIZE; THIS (API 12-18, 2:17 AM CST) |
| Distinct sequences | about 5.17 M (est.: 2.41 M non-ATB distinct + 2.76 M ATB); 2.41 M without ATB | – | SIZE |
| Largest sources | ATB 2.76 M (pathogen-skewed); SPIRE 1.12 M; GTDB 0.93 M; MGnify 0.50 M; BV-BRC 0.29 M | – | SIZE |
| Species | GTDB r232: 199,923, plus about 55,500 novel (est.) | 92,368 NCBI species (defined differently, no ratio) | SIZE |
| PATRIC-annotated | about 14.5% of distinct sequences (est.); 54.1% of representatives (r232 reps 73.3%; r232-new 10.3%; novel reps 4.95%) | all live genomes | SIZE; AUD's 27/300 r232-new (9.0%) agrees |
| PGFams | only through BV-BRC | every live genome carries some, but the share of CDS with a PGFam is partial: median 0.51 (20 r226-universe reps), 0.46 (20 r232-new reps), minimum 0.11 | SIZE `pgfam_spot.json`; 3 reproduced by THIS |

**Missing from the clearinghouse:**
- 122,382 BV-BRC genomes that have an accession.
- 276,107 BV-BRC genomes with no key to test against.
- A clearinghouse-only 16S reference set would lose at least 22,808, and up to 97,225, of today's 301,909 live selectable 16S reference genomes (314,557 listed) (SIZE section 5).

### 2.2 What it would gain

**Step 1, abstained MAGs** (GAIN section 1; `novel_mags/RESULT.md:146-171`):
- 485 MAGs abstain:
  - 150 (B) gain an independent hit: 85 species, 62 genus, 3 family.
  - 258 (B-self) gain only self-derived hits.
  - 77 (C) have no hit.
- Annotatable today: 0 of 150 through the r226 map.
  - A direct BV-BRC lookup finds 2 genomes, which BV-BRC rates "Good" (CheckM 87.5/8.7 and 33.3/0.0; THIS).
  - The report's "both fail QC" names no rule, so it is unverified.

**Step 1, built MAGs** (GAIN, q234 task 3; not re-checked):
- Median best-hit ANI rises 0.16 points (0.0 counting only independent genomes).
- These MAGs already use BV-BRC references.

**No-hit contigs, 39 samples** (GAIN; `p2_contigs.json`, `p34_refs.json`):
- 1,356,655 contigs, 2,380.7 Mbp.
- Called: 68,271 contigs, which is:
  - 5.03% of contigs (4.97% species);
  - 6.10% of bp (6.00% species);
  - 0.26–13.41% of contigs per sample.
- Annotatable today: 7.9% of credited contigs and 5.0% of their bp, about 0.3% of no-hit bp.

**No-hit read pairs, 27 samples** (GAIN `p2r_reads.json`):
- 5.55% come from detected r232 species.
- The novel representatives raise the detected share 1.31–1.62× in the 4 samples tested (q234 `C/reads_report.json`).
- 21.8% of detected pairs come from BV-BRC genomes.

**16S deployments** (SIZE section 6):
- The gain was not measured.
- 16S call rates by source (not re-checked): SPIRE 6–11%, MGnify 2–22%, ATB 100%, GTDB 61–100%.
- A clearinghouse-only set loses at least 22,808 current reference genomes.

**Who the credited contigs belong to** (GAIN):
- Self-derived (others' bins of our own reads): 72.0% of credited contigs, 77.6% of bp.
- Independent: 10.4%. Unknown: 17.7%.

**How much is already in our MAGs:**
- 15.3% of credited bp is the same species as a MAG of the same sample.
- 32.2% is the same species as a MAG of another sample. A cross-sample MAG search could credit these with no new reference.
- 52.4% (76.1 Mbp) is new, but 68% of it (51.5 Mbp) sits on 22 references, 83% of that self-derived. The largest is a probably chimeric 21.9 Mbp SPIRE bin, `spire_mag_00520927` (GAIN `p4_newrefs.txt`).

### 2.3 What using it as the only reference database would take

Component by component (AUD sections 2–4; AUD line citations and cache sizes not re-checked beyond `build_synthetic_genomes.py:159` `bvbrc_only` and `refs.py:28` `NUMERIC_GID`).

**Search databases (step 1, E2, §9.1)**
- Today: skani against GTDB r226.
- Needed: the r232 and novel-representative skani databases, already on FM (`novel_db.py` DBS).
- Difficulty: cheap in itself, but forces a rerun of steps 1–9 for all 39 samples.

**Id translation**
- Today: `refs.translate_hits`, with numeric `taxid.N` checks at about 9 sites:
  - refs 142 and 187; refdb 196; fragsearch 158; fragments 1025;
  - pfunc 315; converter 100; edlib 144; select_references 379;
  - the upload gate.
- Needed: a map from clearinghouse id to an annotated genome.
- Difficulty: a code change. Today a non-BV-BRC id silently becomes a genome with zero features through `bvbrc_only()`.

**Gene content**
- Today: PATRIC features only (`build_synthetic_genomes.py:138-183`). Merged on function strings, which GEMs read as RAST terms.
- Needed: an annotator for non-BV-BRC genomes.
- Difficulty: needs D1 and D2.

**PGFams** (used by E3, the vote, the P3 tie-break, the clade catalogue, validation truth)
- Today: the PGFam cache (5.12 GB, 159,573 genomes; not re-checked). About 23.5k genomes with PGFam sets are needed per deployment.
- The PGFam share of CDS is partial even in BV-BRC: about 0.5 median in SIZE, against 70.7% in AUD's 200 cached genomes. These are different populations.
- Needed: a replacement, because non-BV-BRC genomes have no PGFams. The vote now also applies to the MAG pipeline (`VOTE_MAG_ARMS_PREDECLARE.md:7-9`, not re-checked).
- Difficulty: needs D3.

**Reference DNA / REFDB**
- Today: 12,844 BV-BRC FASTAs (checked), 44.32 Gbp (not re-checked).
- Needed: DNA from the KBDL archives (FM reaches them only through the poplar tunnel), or the 60,154 hit genomes already on FM (56 GB).
- Difficulty: all r232 representatives come to about 650 Gbp (est.), at least 15× today. A REFDB of hit genomes plus kin would be much smaller (size unknown).

**Gene DNA**
- Today: `/mnt/hot/mag_gene_seqs`, 8,321 files, 15 GB (checked).
- Needed: gene-caller output. KBDL gene calls cover 58,594 of 59,141 archives with pyrodigal coordinates, without functions (SIZE).
- Difficulty: the easiest piece.

**Taxonomy**
- Today: NCBI, from the taxid prefix. Used by REFDB, the E3 clade, 16S deduplication and template choice.
- Needed: GTDB r232.
- Difficulty: needs D4; touches the L* calibration.

**16S database**
- Today: 460,116 unique BV-BRC 16S sequences.
- Needed: 16S cut from the archives; KBDL gene-call sets already hold barrnap coordinates.
- Re-embedding runs on GPU: 3,006.8 s for 460k sequences on the 5070 Ti (not re-checked).
- Difficulty: extraction cost unknown, and every 16S calibration reruns.

**Calibrations**
- Today: L*, cluster_sim, read-credit tiers, 16S panels, the E3 gate, the vote benchmark.
- Needed: all rerun.
- Difficulty: needs D8.

**KBase objects**
- Today: the upload gate requires `fig|<gid>.` ids, with no override (`upload_kbase_genomes.py:25-48`).
- Needed: a new provenance stamp, or keeping these genomes off KBase.
- Difficulty: needs D7. Rebuilt genomes would not be comparable to uploaded versions or the paper.

### 2.4 Decisions for you (option a)

**D1. Annotation.** May non-BV-BRC references be annotated at all under the 11-13 rule? Does your 12-06 "use their own annotations" for novel MAGs extend to references? Routes:
- (i) Clearinghouse calls only, plus BV-BRC genomes where a call maps to one.
- (ii) BV-BRC's annotation service. Whether it gives PGFams to private genomes, and its quotas, are unknown.
- (iii) SEED RAST as `novel_db` used it: function strings, no PGFams.
- (iv) Local RASTtk, which is not installed.
- (v) Bakta. BERDL has 2.44 M Bakta file pointers for ATB, but it is another vocabulary and needs a mapping to ModelSEED roles.

**D2.** May two annotators coexist in one probabilistic genome? This is how the 11-13 PATRIC+RefSeq problem arose.

**D3.** How to replace PGFams:
- BV-BRC's service;
- a new protein-family namespace, with E3 and the vote re-benchmarked;
- or BV-BRC-only neighbours, disclosed.

**D4.** Should taxonomy move from NCBI to GTDB r232?

**D5.** May self-derived genomes ever be references? This covers the 258 B-self MAGs and 72% of credited contigs, and it is circular evidence.

**D6.** Which scope, S1, S2 or S3? Do the 16S deployments move too?

**D7.** KBase upload policy for non-BV-BRC genomes.

**D8.** Which validations rerun?

### 2.5 Cost (AUD section 5)

**S1: swap the search databases and keep the BV-BRC translation.**
- About 90% of new hits would be dropped (est., from 27/300 in AUD and 10.3% in SIZE).
- Near-zero gain, at the cost of a full cascade rerun.

**S2: annotate on demand only the selected clearinghouse genomes.**
- About 3.3 s per genome at 1,130 proteins/s (est.). Rate from SEED RAST, `runs/novel_mag_db/annotate_iter0.log`, 12-06: 916,596 proteins in about 13.5 min.
- By scope:
  - the 163 B-MAG references: about 10 min;
  - about 12,265 genomes at REFDB scale: about 11 h;
  - about 25,000 per deployment: about 23 h.
- No PGFams, and the external service is untested at this scale.

**S3: a fully annotated single database, 16S included.**
- About 4.4 M (distinct, not yet PATRIC-annotated) to 5.5 M genomes.
- That is about 1.6–2×10¹⁰ proteins, about 165–210 days at that rate (est.). Deduplicating proteins would cut this by an unknown amount.
- Plus 16S extraction, recalibration, and rebuilding every deployment and MAG run.

### 2.6 Staged plan

**a0. No rule change.**
- Search no-hit contigs against other samples' MAGs: this would cover 38.6% of credited contigs and 32.2% of their bp (GAIN).
- Those MAGs are either built or, for the 335 abstained B-self and C MAGs, have genomes in the novel database. The 150 B MAGs have no genome yet; a2 targets them.
- The clearinghouse stays call-only.

**a1. No rule change.** Send clearinghouse calls whose best reference is a live BV-BRC genome through the existing builder: 635 references, 5,389 contigs, 7.3 Mbp (GAIN), about 0.3% of no-hit bp.

**a2. Pilot (needs D1–D3).**
- First a same-genome concordance test, never run so far: annotate about 50 PATRIC-annotated GTDB r232 representatives with the chosen route.
- Compare function strings, PGFams, E3 and vote output, and GEM growth against PATRIC.
- Only if it passes, annotate the 163 B references and build step-1 genomes for the 150 B MAGs.

**a3. Whole pipeline.** Only after a2 and D4–D8. Treat it as a new pipeline version, not a patch.

---

## 3. Option (b): re-binning and re-assembly

### 3.1 The pool (39 samples, INV)

**Contigs:**
- Unbinned contigs ≥ 1 kb: 6,024.6 Mbp, 61.3% of the ≥1 kb assembly.
- Residual no-hit: 2,193.0 Mbp. 72.7% of it is in contigs under 2.5 kb; 140.4 Mbp is in contigs ≥ 10 kb.
- In the 15 FM-local samples, 74.7% of residual bp sits in some raw binner bin yet ended outside every final MAG (`rawbins.tsv`).
  - That is mostly MaxBin2, which assigns most ≥1 kb contigs to a bin: MaxBin2 69.0%, CONCOCT 24.0%, MetaBAT2 9.1%.
  - Either DAS Tool did not select the bin, or DAS Tool or refinement removed the contig.
- SPAdes scaffolds of 500–999 bp: 6,689.7 Mbp, 40.3% of scaffold bp. They are not in `contigs.fa`, and no depth exists for them except the pilot's R2_C_D2 mapping.
- Final MAGs that fail KEEP: 340 MAGs, 826.6 Mbp.
  - 233 built (551.5 Mbp) and 107 abstained (275.1 Mbp) (THIS).
  - Production counts them as binned. The unbinned pool is "assembly contigs ≥ 1 kb not in any final MAG" (`DESIGN.md:985`), so their contigs never enter steps 6–8.

**Reads:**
- 581.2 M of 1,042.1 M pairs (55.8%) are residual no-hit (INV).
- 44.4% of all pairs are unassembled with no hit to any salterns MAG at ≥80% identity over ≥80% of the read (U tier; assembled pairs not tested) (`unassembled_gpu/results/tiers_by_sample.tsv`).

**R2_C_D2 residual, by report** (this report uses the pilot's):

| Report | Contigs | Mbp | Includes |
|---|---|---|---|
| PILOT R | 27,546 | 46.89 | Exactly landing 2's `clearinghouse/contigs/queries.fa` (re-checked by THIS) |
| REBIN RES | 29,030 | 49.9 | Adds the A1 contigs (1,484; 3.06 Mbp) |
| INV | 26,649 | 44.95 | Excludes 1.75 Mbp placed on a MAG below the A1 bar; the other 0.19 Mbp is R2_C_D2's 100 B1 contigs (185,613 bp), which INV counted as greedy members and landing 2 returns to the queries (`format.b1_counts` in the landing-2 gate); 797 + 100 = 897 contigs, the whole gap |

### 3.2 The two experiments use different designs; their numbers are not pooled

| | REBIN (10:18 AM – 2:35 PM CST) | PILOT (`PREDECLARE.txt`: text says about 3:20 PM CST, file last written 3:40 PM CST) |
|---|---|---|
| Samples | R2_C_D2 and R2A_B_H2O for the binners; R2_B_D2 for signal tests only | R2_C_D2 |
| Design | One extra bin set offered to DAS Tool beside the three production sets | Each arm's own three sets through DAS Tool. F reuses the production sets at the original floors and REBIN's ALL runs at 1–1.5 kb (`c2b/PROVENANCE.txt`) |
| Quality | DAS Tool marker estimates; MQ includes HQ | CheckM2 1.1.0 + GUNC 1.1.1. The cached-DIAMOND path was validated: completeness within 0.70; GUNC agrees on 36/36 |
| R2_C_D2 baseline | 39 MQ / 15 HQ (D0 = production) | 36 MQ+ (17 HQ), 30 KEEP (F_orig = production at the DAS stage) |

- **DAS markers underestimate contamination in chimeras.**
  - The bin replacing `metabat2.bin.065` in comparable 1 kb CONCOCT runs scores 92.2/17.6 by DAS markers (REBIN D9).
  - By CheckM2 it scores 95.5/40.4 (PILOT F_1.0cc, `cc1000_F.cc.65`), which holds 99.8% of the production bin plus 1.96 Mbp of non-MAG contigs.
  - So the bar is judged on the pilot only.
- **Timing.** The pilot's R and U binner runs started at 3:16 PM, before the file's last write, but those were binning, not scoring. All pilot DAS Tool cells (from 3:43 PM) and CheckM2 scoring (from 4:44 PM) came after.

### 3.3 Contig-length sweep against the pre-set bar (PILOT `cells.tsv`, `bar.tsv`)

**The bar.** A lower floor is meaningful if (a) or (b) holds, and (c) holds as well:
- (a) MQ+ bins rise by at least max(1, 10%);
- (b) or the arm's ≥1 kb bp in MQ+ bins rises by at least 5 pp;
- (c) median MQ+ contamination rises by no more than 1.0.

| Arm (≥1 kb pool) | Floor | MQ+ (HQ) | KEEP | % pool in MQ+ | Median contamination | Bar vs next-higher floor |
|---|---|---|---|---|---|---|
| R, residual only (46.89 Mbp) | original | 0 | 0 | 0 | – | – |
| R | 1 kb | 0 | 0 | 0 | – | **Not meaningful** (after DAS Tool) |
| R | 0.5 kb (MaxBin2 only) | 0 | 0 | 0 | – | **Not meaningful** (after DAS Tool) |
| U, all non-MAG (131.83 Mbp) | original | 1 (0) | 0 | 1.32 | 1.79 | – |
| U | 1 kb | 5 (0) | 3 | 6.52 | 1.79 | **Meaningful** (+4 bins, +5.21 pp). Same counts with CONCOCT seed 2 (6.53%); MetaBAT2 seed 2 gave no variation |
| U | 1 kb, CONCOCT only (exploratory) | 4 (0) | 3 | 3.96 | 2.41 | Meets (a), (c): +3 bins, +2.64 pp, +0.62 |
| U | 1 kb, MetaBAT2 only (1.5 kb, exploratory) | 3 (0) | 1 | 5.03 | 1.79 | Meets (a), (c): +2 bins, +3.71 pp, +0.00 |
| U | 0.5 kb (MaxBin2 only) | 8 (0) | 2 | 12.22 (−0.95 pp of the ≥500 bp pool) | 6.08 | **Fails (c).** 6 of 8 MQ+ bins fail GUNC |
| F, all (260.95 Mbp) | original | 36 (17) | 30 | 39.98 | 2.39 | – |
| F | 1 kb | 41 (18) | 36 | 47.77 | 3.72 | **Fails (c):** +1.33 |
| F | 1 kb, CONCOCT seed 2 | 38 (18) | 33 | 44.09 | 3.42 | Fails (a), (b), (c) |
| F | 1 kb, CONCOCT only (exploratory) | 40 (18) both seeds | 36 both seeds | 46.66 / 45.71 | 2.89 / 3.04 | Meets the bar exactly at threshold (+4; +6.68 / +5.72 pp). **Within seed spread** |
| F | 1 kb, MetaBAT2 only (1.5 kb) | 35 (17) | 27 | 42.01 | 3.77 | Harmful on F |

**On the F rows:**
- Seed spread: the CONCOCT seed alone moved F at 1 kb by 3 MQ+ bins and 3.7 pp.
- KEEP 30 → 36 in the CONCOCT-only cells (THIS, `bins.tsv`):
  - +4 production bins QC had rejected, now passing (3 in seed 2);
  - +4 distinct organisms;
  - minus 1–2 kept MAGs lost: `bin.065` in both seeds, `047_sub` in seed 1.
- Production's own refinement takes KEEP from 30 to 33 (THIS: `refine_summary.tsv`). It rescues `maxbin2.Bin.023` (also a pilot rescue), `Bin.025` and `bin.040_sub`.
- Against production's 33, the pilot's 36 is +3. Pilot bins were not refined, so the gain after refinement is unknown.
- F_1.0 (all three lowered) also reaches KEEP 36. That count includes `mb1500_F.bin.33_sub`, which passes CheckM2 and GUNC (63.1/9.6) yet holds kept MAG `047_sub` merged with a second organism. REBIN scores the MAG plus that organism's NONMAG bin at 86.3/35.3.

**Raw binner output before DAS Tool** (pre-declared; PILOT `raw.tsv`; grouping by THIS):
- **U at 1 kb:** 21 CheckM2-MQ bins ≥ 250 kb (CONCOCT 10, MetaBAT2 9, MaxBin2 2).
  - They form 15 groups (same at 10/30/50% bp-overlap cut-offs), holding 29.8 Mbp, 5.09 Mbp of it residual. The original floors give 2 groups.
  - DAS Tool's 5 MQ+ bins cover 5 groups. It dropped 10 groups of 0.47–2.75 Mbp.
  - For the 9 dropped-group bins checked, DAS Tool's estimates are 8–80% complete and 0–33% redundant (scores 0.08–0.42 < 0.5). CheckM2 says 50.7–69.3% (`das/U_1.0/R2_C_D2_allBins.eval`).
  - Raw bins had no GUNC. Their KEEP status is unknown, as is which estimator is right for short-contig bins.
- **R:** DAS Tool dropped raw MQ bins, none of them the ~0.3 Mbp organism:
  - `mx1000_R.Bin.009`, 0.63 Mbp, 67.3/7.0, original floor;
  - `cc1000_R.cc.54`, 0.70 Mbp, 67.8/2.3, 1 kb;
  - `mx500_R05.Bin.047`, 0.39 Mbp, 53.6/8.2, 0.5 kb.

**Below 1 kb:**
- MetaBAT2 cannot go there.
- CONCOCT at 500 bp could not finish on FM within 8 threads:
  - R: about 33 h at 6 threads (est.), stopped 1:00 AM CST;
  - U: about 13 h at 2 threads (est.), stopped 10:21 PM CST.
- Tetranucleotide (TNF) separation falls with length. R2_C_D2 AUC: 0.868 at 1 kb, 0.839 at 500 bp, 0.795 at 300 bp (REBIN `tnf_windows.json`).
- binny: contigs under 1 kb "rarely made up > 5%" of a MAG (REBIN section 4).
- Depth below 1 kb needs every library remapped: 568–2,583 s per library at 4 threads in the pilot. Depth matched production at Pearson ≥ 0.9997 (`map/concordance.json`).

### 3.4 Residual only vs all unbinned vs all contigs

**Residual only (R): don't use it.**
- 0 MQ+ after DAS Tool at every floor (PILOT), and 0 credible new bins in REBIN. Before DAS Tool there are three small MQ bins (0.39–0.70 Mbp).
- It splits genomes. Without its credited contigs, NONMAG bin ncc.66 drops from 53% to 35% complete, and ncc.97 from 67% to 18% (REBIN 6.5; draft).

**All non-MAG contigs (U): passes the bar at 1 kb and changes no existing MAG.**
- Most MQ+ bp is already credited:
  - Over 5 MQ+ bins: 7.47 of 8.60 Mbp (87%), 5.74 Mbp of it step-7 own-genome credit. Residual recovered 1.13 Mbp, 2.4% of R.
  - Over the 3 KEEP bins: 4.11 of 4.40 Mbp credited. Residual recovered 0.29 Mbp (0.6% of R), 0.25 Mbp of it the ~0.3 Mbp organism (THIS).
- Both lowered binners contribute: CONCOCT 1 kb gives Pelovirga and the ~0.3 Mbp organism; MetaBAT2 1.5 kb gives Woeseiaceae.
- R2A_B_H2O: REBIN's non-MAG sets gave +1 MQ, +0 HQ. The +1 is a production MaxBin2 bin re-scored by DAS Tool, not a new genome; the non-MAG CONCOCT set contributed 0 MQ bins (`das_eval_R2A_B_H2O.jsonl` D7).
- R2_C_D2 was chosen because the floor could matter there (marker census, `PREDECLARE.txt`), and REBIN had already seen it. Treat U as the favourable case.

**All contigs (F):**
- More residual bp lands in MQ+ bins: 4.30 Mbp.
- But F fails the contamination bar and loses kept MAGs to mergers.
- Its unique gain is rescuing production bins QC rejected, which U never sees.

**The arm nobody ran:** U plus the contigs of the non-KEEP final MAGs (INV set c). It draws on the same source as F's rescues without risking kept MAGs. This is the recommended next test (section 5).

### 3.5 Your confusion hypothesis: verdict and evidence

**Verdict: no net gain measured.**
- Removing MAG contigs reduces confusion slightly at the signal level and prevents mergers with existing MAGs.
- It does not yield more or cleaner new genomes after DAS Tool.
- One organism is GUNC-clean in F but GUNC-failed in U.
- One sample, two seeds, post hoc.

**Signal level, 3 samples** (REBIN `report.json`, `extra.json`):
- MAG contigs make up 8.5%, 2.4% and 4.6% of a leftover contig's 10 nearest neighbours.
- Purity of credited (truth) contigs, R2_C_D2: 0.365 → 0.383 for 1–1.5 kb contigs, and 0.397 → 0.456 for ≥ 5 kb (draft).
- In the other samples it moves by about 1–3 points.

**Binner level:**
- REBIN (DAS estimates): ALL ties or beats NONMAG on MQ in 4 of 6 pairs and on HQ in 6 of 6. Four of five NONMAG CONCOCT bins reappear (≥ 95% of their bp) in ALL clusters with ≤ 0.01 Mbp of MAG sequence (draft).
- PILOT (CheckM2 + GUNC), same seeds:

| Seed | U distinct KEEP bins | F distinct KEEP bins |
|---|---|---|
| 1 | 3 (4.40 Mbp non-MAG) | 5 (8.71 Mbp) |
| 2 | 3 | 3 (3.83 Mbp) |

**Confusion occurs in both directions** (PILOT; THIS):
- **With MAG contigs present (F):**
  - In all five F 1 kb cells, kept MAG `bin.065` merges with 1.6–2.1 Mbp of non-MAG credited contigs (95–96% complete, 40–47% contaminated).
    - In U no DAS Tool bin holds more than 10% of those contigs.
    - In U's raw output, MetaBAT2 1.5 kb makes a CheckM2-MQ bin of them (`mb1500_U.bin.16`, 1.69 Mbp, 53.6/6.7, holding 75%), which DAS Tool dropped (its estimate: 8% complete).
  - Kept MAG `047_sub`:
    - In the two F cells with MetaBAT2 1.5 kb, it merges with a second Halanaerobiales (215776.5).
    - In F_1.0cc it is lost to `cc1000_F.cc.88_sub` (3.31 Mbp, 85.3/24.5; the rest of that bin was not checked).
    - In U the 215776.5 organism is KEEP in one cell (`cc1000_U.cc.0`, U_1.0cc) and GUNC-failed in the others.
- **Without MAG contigs (U):**
  - The Halanaerobiales close to 2094029.11 is GUNC-clean in F but GUNC-failed in every U cell, including the original floor.
  - REBIN: Balneolaceae cc.86 is clean in ALL (76.5/0), but in NONMAG all of its non-MAG part goes into a chimera (ncc.64, 84.3/33.3). ncc.66 shows the reverse.

**What removing MAG contigs does buy is stability.** NONMAG changed 0 of 42 bins in R2_C_D2. ALL changed 11–22 of 42 and lost `bin.065` (REBIN `extras.json`).

**Where the gain comes from:** lowering CONCOCT to 1 kb and, in U, MetaBAT2 to 1.5 kb, plus re-clustering contigs that production left in dropped or rejected bins. Not from removing confounders.

### 3.6 What the new genomes are (PILOT; THIS)

| Organism | Best credited BV-BRC reference | ANI (AF ref / query) | Bin bp with that reference as a credit target | KEEP in |
|---|---|---|---|---|
| Woeseiaceae (MetaBAT2 1.5 kb bin) | 2026806.103 | 99.58 (57.9 / 91.9) | 92% | U (cells with MetaBAT2 at 1.5 kb) |
| Pelovirga | 2913515.3 | 99.70 (50.4 / 75.1) | 81% | U, F |
| Roseovarius | 1486281.57 | 99.21 (64.8 / 71.9) | 74% | F (9.3–10.0% contamination, at the edge) |
| Halanaerobiales | 2094029.11 | 98.98 (58.4 / 68.4) | 72% | F; MQ+ but GUNC-failed in U |
| Balneolaceae | 2053516.107 | 97.41 (53.1 / 44.4) | 63% (S7 39%, rest S8 greedy) | F, seed 1 only |
| Uncultured Halanaerobiales | 215776.5 | 99.50 (50.7 / 81.0) | 86% | U_1.0cc only. In U_1.0 its MetaBAT2 version fails GUNC; in F it merges with MAG 047_sub |
| ~0.3 Mbp organism (64% complete, 6–7% contaminated, GUNC pass) | none | – | 0% (86% residual, 14% S8) | U and F, both seeds; R at 49% |

- None is the same species as a MAG of its sample: skani ANI < 95 to every MAG (PILOT `agree_bins_by_cell.tsv`; REBIN `skani/new_vs_mags.tsv`).
- **Inference, not run.** Step 1 builds a MAG from references at ≥ 83% ANI and AF ≥ 15 (`DESIGN.md:272-273`).
  - The six referenced organisms clear this easily (AF 44–92%, THIS). They would probably be built from the same BV-BRC reference (or its GTDB species representative) that already credits their contigs through steps 7–8.
  - Their gene content would barely change; the credit would move from fragments to a MAG.
  - They need no annotation decision. REBIN's "new MAGs would need annotation" applies only to bins that abstain.
- **The ~0.3 Mbp organism is the only one without a reference.**
  - It would probably abstain and take the novel-database route (Prodigal + SEED RAST), which your 12-06 decision covers.
  - It may be ultrasmall (DPANN- or CPR-like). That is untested, and CheckM2 is less reliable there.
  - REBIN's 1 Mbp implied-genome filter would discard it, so don't use that filter as a gate. The three small raw R bins (0.39–0.70 Mbp) are further small candidates.

### 3.7 Recommended design and threshold

**Production floors unchanged:**
- Assembly: 1 kb.
- MaxBin2: 1 kb.
- MetaBAT2: keep the production set at 2.5 kb. Replacing it with 1.5 kb hurts F (MQ+ 36 → 35, KEEP 30 → 27).

**Candidate, not yet for adoption:** extra DAS Tool input sets from non-MAG contigs plus non-KEEP-MAG contigs, with kept MAGs frozen.
- CONCOCT `-l 1000` and MetaBAT2 `--minContig 1500`. Both contributed KEEP bins on U; adding MetaBAT2 is the verifier's addition.
- Gate new bins on CheckM2 + GUNC KEEP, then the production refinement loop. No 1 Mbp size filter.
- Also test choosing bins by CheckM2 + GUNC instead of by DAS Tool score (verifier's addition).
- Where MAG contigs are included, add a merge check such as REBIN's union test, because KEEP passed one merged bin (verifier's addition).
- Adopt only if it passes the same pre-declared bar across several samples and two CONCOCT seeds.

**Don't:**
- re-bin the residual alone;
- bin below 1 kb. If a sub-1 kb test is wanted anyway, the cheapest is BinSPreader on `asm/spades/assembly_graph_with_scaffolds.gfa`, which exists and needs no remapping.

**Reads:** test re-assembly of the residual read pool, the route with published gains.
- Rodriguez-R et al.: 199 → 1,126 MAGs with iterative subtractive co-assembly (REBIN section 4).
- *Methanolobus* reads stay unassembled per sample but assemble in co-assemblies (campaign README).

### 3.8 Cost

**CONCOCT 1 kb arm (PILOT):**
- CONCOCT: 2,314–4,176 s per sample for U and up to 6,452 s for F, at 2–4 threads and about 1 GB RAM.
- DAS Tool: 16–73 s. CheckM2 with the cache: minutes. GUNC: 614 s for 27 bins at 8 threads.
- MetaBAT2 1.5 kb: 379–863 s (REBIN draft).
- About 1–2 h per sample, or about 40–80 lane-hours for 39 samples (est.), plus rerunning steps 6–9 where samples change.
  - For scale (pipeline owner): the step-7/8 lane of 12-11 to 12-16 took about 4.7 days of FM for 38 runs, and a landing-2 greedy redo adds about 0.5–1.5 h per sample.
- CONCOCT coverage tables are on FM for only 15 samples. FM's `rollout_poplar/` copies of the other 24 hold ≥1 kb depth but no coverage table and no raw binner output (THIS). The tables would come from poplar (not checked) or need remapping.

**MEGAHIT re-assembly** of one sample's step-6 read pool (R2_C_D2: 12.2 M pairs, INV):
- About 4–6 h at 8 threads and about 9 GB RAM. With mapping, binning and QC, about 10–12 h of FM in total (est., scaled from wetland; not re-checked).
- MEGAHIT 1.2.9 is on FM (`~/Documents/metag_env/megahit/`).
- A site-level co-assembly has not been sized.

**Where it can run:**
- All CPU: MEGAHIT, the binners, CheckM2 and GUNC (through DIAMOND) and DAS Tool have no GPU path in our stack.
- FM, within the 8-thread cap.
- TF: DAS Tool and MetaBAT2 were not found where INV searched (not re-checked); running there means an environment change, which is your call.
- poplar takes no new CPU jobs while Bakta runs.
- No GPU binner (SemiBin2, VAMB, COMEBin) is installed; installing one is your call.

### 3.9 How it interacts with credits (no double counting)

**One owner per contig.** An adopted bin becomes a final MAG, so:
- its contigs leave the unbinned pool;
- steps 6–9 rerun for that sample, removing them from step-7 own genomes, greedy genomes, A1 and the clearinghouse queries;
- reads that map to them leave the step-6 read pool.

**Report the change as two numbers, never as a sum of before and after credits:**
- **Moved credit:** U at 1 kb, 4.11 Mbp over the 3 KEEP bins (7.47 Mbp over all 5 MQ+ bins).
- **Newly credited bp:** U at 1 kb, 0.29 Mbp over KEEP (1.13 Mbp over MQ+).

**A1 contigs** add about 0 bp to the new genomes (REBIN 6.9, draft). If a re-binned contig was A1-credited to MAG m, the new bin takes it and the A1 credit is withdrawn.

**Overlap with option (a):**
- 15.3% of clearinghouse-credited bp is the same species as a same-sample MAG, which overlaps A1.
- 32.2% is the same species as a MAG of another sample.
- So any rollout of (a) should take only fragments still uncredited after (b) and A1.

---

## 4. Measured, estimated, unknown; caveats

**Measured:**
- All counts in 2.1–2.2 except those marked est.
- Step-1 recount: 27,268 hits, 58 untranslatable (reproduced by THIS); the 4 MAGs with an untranslatable best hit were not re-checked.
- INV pool totals; the fates sum exactly in every sample.
- PILOT: cells, bar verdicts, raw-bin CheckM2 scores, CheckM2 and GUNC validation, depth concordance.
- REBIN: signal tests and DAS Tool runs.
- THIS:
  - 340 non-KEEP final MAGs (233 built, 107 abstained);
  - R2_C_D2 KEEP 30 → 33;
  - the composition of the bins replacing `bin.065` and `047_sub`;
  - KEEP-level credit;
  - skani AFs;
  - the BV-BRC counts on 12-18.

**Estimated:**
- Clearinghouse distinct sequences (about 5.17 M) and PATRIC share (about 14.5%).
- About 55,500 novel species.
- S1–S3 annotation times.
- REFDB at about 650 Gbp.
- CONCOCT at 500 bp: about 33 h (R) and about 13 h (U).
- MEGAHIT about 10–12 h.
- The CONCOCT-arm cost across 39 samples.
- The raw-bin grouping (an overlap heuristic).

**Unknown:**
- The re-assembly yield.
- KEEP of pilot bins after refinement, and of the raw bins DAS Tool dropped.
- Seed spread beyond two CONCOCT seeds; MetaBAT2 seed 3 was not run.
- The gain on samples other than R2_C_D2 and R2A_B_H2O.
- 16S yield for the deployments.
- Whether BV-BRC's service gives PGFams for private genomes.
- Other BERDL `genome_clearhouse` tables (access denied, 403).
- Bakta coverage of the ATB ids.
- Self-derived status for 17.7% of credited contigs.
- Whether the MGnify and ATB references are in BV-BRC.
- Read profiles for the 12 greedy samples.
- Which QC rule the two B-class BV-BRC genomes fail.

**Caveats:**
- **Pilot scope:**
  - One sample, and the 0.5 kb arm tested one of three binners.
  - Labels were frozen at 10:19 AM CST 12-17, before landing 2 rewrote R2_C_D2; R still equals landing 2's query set exactly.
- **Not blind:**
  - REBIN produced and DAS-scored the NONMAG (D7) and ALL (D9) CONCOCT 1 kb sets on R2_C_D2 before `PREDECLARE.txt` was written.
  - F's 1–1.5 kb sets are those REBIN runs, so the U and F results confirm earlier ones rather than testing independently.
  - The file text says about 3:20 PM CST; it was last written at 3:40 PM CST, before any pilot DAS Tool or CheckM2 scoring.
- **Stage:**
  - Pilot bins were scored at the DAS Tool stage, before refinement.
  - DAS Tool's 0.5 threshold dropped raw bins of 0.39–2.75 Mbp that CheckM2 calls MQ, and the two estimators disagree strongly on them.
- **The KEEP gate is not a merge detector:** one F bin made of a kept MAG plus a second organism passed it.
- **Report differences:**
  - Depth: settled. R2_B_D2 has ≥1 kb depth on FM (`rollout_poplar/R2_B_D2/depth/`, 24 d1000 files). It lacks the raw binner output and the CONCOCT coverage table there.
  - PGFam share: 70.7% in AUD (200 cached genomes) vs medians 0.51 / 0.46 in SIZE (40 representatives; 3 reproduced by THIS). Different populations; not resolved.
- **FM memory:** the 20 GB floor was breached three times during the pilot (14–17 GB available at about 5:48 PM, 9:07 PM and 1:21 AM CST; not re-checked). The first breach was the pilot's own CheckM2 DIAMOND at block size 2.0, stopped and rerun at 0.5.
- **Delivery:** returned as text. Saving it to `.../scratchpad/explore_ab/REPORT_verified.md` was refused by the harness, so the orchestrator can save it.

**Compute used:**
- GPU: only REBIN's nearest-neighbour and centroid tests (torch, RTX 5070 Ti, 0.30 memory fraction).
- CPU on FM (systemd-run, nice 10, ≤ 8 threads): all binners, CheckM2, GUNC, skani, bowtie2 and table work. None of these has a GPU path in our stack.
- poplar: read-only SIZE queries through the existing ControlMaster; no jobs.
- The pilot recorded 40.5 CPU-hours (a lower bound; not re-checked) and used 13 GB of disk.
- The verification used short CPU table reads on FM and ten BV-BRC API GETs.

---

## 5. Recommended next steps, in order

1. **Your decisions that unblock the rest.**
   - Option b:
     - ALL or NONMAG? NONMAG keeps existing MAGs frozen, and neither yields more new genomes in the pilot.
     - Test the arm "non-MAG plus non-KEEP-MAG contigs"?
     - Test CheckM2 + GUNC selection in place of the DAS Tool score (verifier's addition)?
   - Option a: D1 (annotation) and D5 (self-derived references).
   - Adoption, when it comes: new final MAGs write `mags_kept/` and the run's `final/`, which need your explicit OK. They would also change samples in the middle of switch-over B's old-vs-new comparison, so adopt nothing until that comparison is closed.
2. **(b) Test CONCOCT `-l 1000` and MetaBAT2 `--minContig 1500` on several samples.**
   - Input: non-MAG plus non-KEEP-MAG contigs, as extra DAS Tool sets with kept MAGs frozen. Also score the raw bins directly with CheckM2 + GUNC.
   - Samples: R2_C_D2, R2A_B_H2O, R2_restored_H2O, plus one R1 and one SF2 sample. R1 and SF2 coverage tables are not on FM and need a read-only copy from poplar.
   - Two CONCOCT seeds, then CheckM2 + GUNC, a merge check, then refinement.
   - Write the bar before scoring; run on FM within 8 threads.
   - Timing: the owner's redo lanes are rewriting these run dirs (`greedy/`, `pool/`, `clearinghouse/`). Start only after `lane.status` shows "gate ok" for each sample used (all expected around the night of 12-18/19); R2_C_D2 and R2_restored_H2O are already done. Reading only `final/`, depth and binner inputs is safe now, since the lanes never touch them.
3. **(b) One MEGAHIT re-assembly** of R2_C_D2's step-6 read pool on FM (about 10–12 h, est.), binned and QC'd the same way. Size a site-level co-assembly only if it yields genomes.
4. **(a) Steps a0 and a1**, which need no rule change:
   - a cross-sample MAG search for no-hit contigs;
   - routing clearinghouse calls that map to BV-BRC genomes through the existing builder.
5. **(a) The a2 concordance pilot**, only if D1–D3 allow it; then the 150 B MAGs.
6. **Don't pursue:**
   - re-binning the residual alone;
   - binning below 1 kb;
   - MetaBAT2 1.5 kb in place of the production 2.5 kb set (as an extra non-MAG set it helped);
   - S1 (swapping only the search database).