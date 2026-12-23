> **Correction, 2026-12-23, 11:31 AM CST.** Counts of clearinghouse references "in BV-BRC" in this file are too low: they were looked up by accession only, and BV-BRC often holds the same assembly under another ID. Matched also by BioSample and genome length (within 5%), 53 of the 163 independent class-B references are annotated in BV-BRC, so 67 of the 485 abstained MAGs (52 KEEP, 23 HQ) have an independent annotated reference (not 0 or 2). No-hit contigs whose best reference is annotated there: 41,743 (75.7 Mbp), not 5,389 (7.3 Mbp); 12,341 of them (20.2 Mbp) are not known or inferred to be self-derived. Method: `funcvote_rast/F3_clearinghouse_rast_coverage.md`.

> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

## Clearinghouse matches: what they would add to prFBA (39 salterns samples, from existing outputs)

All times are CST, 2026-12-17. Every step ran on FM's CPU: this was table parsing of existing skani/sylph/novel-db outputs, so there was no alignment step and no GPU path. No new searches ran. The only external calls were public BV-BRC genome GET lookups by accession: 2,280 accessions, generic client name, no personal data.

### Summary
- **Abstained MAGs:** the 38-of-491 claim is right, with 24 MAGs moving to self-derived references only. In the final bins, 408 of 485 abstained MAGs have a qualifying clearinghouse hit, but only 150 have an independent one. None of those 150 has a best independent reference in BV-BRC, and only 2 low-quality MAGs have any BV-BRC-annotated independent reference.
- **No-hit fragments:** the clearinghouse calls 4.97% of step 8's no-hit contigs (6.10% of bp) across all 39 samples, almost all at species level. Read pairs: 5.55% at species level in 27 samples (GTDB r232 sylph only). Adding the novel reps raised that by roughly 1.3–1.9x in the 4 samples where it was tested.
- **Annotatable now:** only 7.9% of credited contigs (5.0% of bp) have a best reference in BV-BRC. At least 72% of credited contigs (77.6% of bp) match genomes that other groups binned from these same 39 metagenomes.
- **New genomes vs existing ones:** about half the credited contig bp would attach to an organism we already have as a MAG (15.3% same sample, 32.2% another sample). 52.4% would be new, but 72% of that new bp is held by 22 references, mostly self-derived. The largest is a probably chimeric 21.9 Mbp SPIRE bin.

### 1. Step 1: MAGs that abstain on GTDB r226
**The 38-of-491 claim checks out** (iteration 0, comparing `runs/novel_mag_db/iter0/classes.gtdb_r232+novel_reps.tsv` with `iter0/classes.full_2026-12-07.tsv`; script `p1_step1.py`).
- Representatives only: B 138 / B-self 245 / C 108. Full 5.8 M search: B 152 / B-self 260 / C 79.
- 38 moved: 24 C→B-self, 9 B-self→B, 5 C→B. None moved toward C.
- So "24 to self-derived references only" is C→B-self. The other 14 gained an independent hit. This matches `analysis/novel_mags/RESULT.md` and `ORCHESTRATOR_TODO.md:1644`.
- Class key: A = a hit with a BV-BRC genome; B = independent hit(s), none in BV-BRC; B-self = only hits to genomes binned from our own reads; C = no hit.

**Final bins (count of record, `runs/novel_mag_db/final/classes.tsv` and `summary.json`):** 485 abstained of 1,394 MAGs (909 built). Rechecked from the final iterations' `hits_mapped.json`: 196 MAGs have no r226 hit at all; 27,268 r226 hits, of which 58 (0.21%) are BV-BRC `length_rejected`. This matches the owner's pointer.

| Class | MAGs | KEEP | HQ | Best reference |
|---|---|---|---|---|
| A (BV-BRC via the r226 map) | 0 | – | – | – |
| B (independent hit) | 150 | 117 | 64 | species 85, genus 62, family 3; 71 at species level with MAG AF ≥ 50 |
| B-self (self-derived only) | 258 | 218 | 117 | species 256, genus 2 |
| C (no hit) | 77 | 43 | 3 | – |

- **Where B's best independent reference comes from:** GTDB r232 representatives 47, SPIRE novel reps 48, other SPIRE genomes 21, `spire_novel` 14, wetland MAG sets 12, MGnify 4, GTDB non-representatives 4.
  - KEEP split: species 68 / genus 49. HQ split: species 39 / genus 25.
- **Where B-self's best reference comes from:** the earlier KBase DASTool bins of these same samples (`kbasemag.Salterns`) 79, SPIRE novel reps 59, GTDB r232 reps (Bin Chicken) 50, SPIRE 29, `spire_novel` 16, wetland 14, MGnify 11.
- **BV-BRC check of B's independent references:** 163 distinct references, 56 of them GCA accessions, none in the r226 map.
  - A direct BV-BRC lookup found 2 that the map route misses: GCA_031581415.1 (= 2080321.10) and GCA_041687615.1 (= 2093808.99).
  - They are the only qualifying independent hits for 2 B MAGs that fail QC. R1_C_H2O maxbin2.Bin.071 is at family tier (83.57 ANI, MAG AF 15.28). R2_B_D1 maxbin2.Bin.078_sub is at genus tier (92.02, AF 15.01).
  - With direct lookup, class A would be 2, not 0. Neither is usable.
- **Neighbouring ponds:** 34 of the 150 B MAGs (17 HQ) have only independent hits from neighbouring South Bay salt ponds, and 26 more have some (`evidence/indep/independent_refs.tsv`).
- **B-self and C already have genomes:** these 335 MAGs are the novel database built on 12-08 from their own RAST annotation. A self-derived reference would add a second binning of the same reads, not independent gene content.
- **Built MAGs:** existing Q3 output (`q234/B/out_main_core.json`, `task3`, group `built_903`) shows the full clearinghouse moves their best hit by a median of 0.16 ANI points over the representatives (0.0 counting only independent genomes). 59 built MAGs reach species level only through a non-representative genome (21 independent).

### 2. No-hit contigs and read pairs (step 8 `no_hit`, then the clearinghouse call rule)
**Inputs (script `p2_contigs.py`):**
- 27 shadows (`/mnt/hot/prfba_taxfold_runs/_cpg_pool/<S>/shadow/clearinghouse`, 2026-12-12).
- 12 greedy-B lanes (`/mnt/hot/magp_greedyB/hits_saved/<S>` plus `/mnt/hot/magp_runs/<S>/clearinghouse/contigs/queries.fa`, 2026-12-16).
- Checks: all 12 greedy query files match their saved `queries.fa.sha256`. The 27 shadow counts match each `summary.json` exactly, and the pooled 27 match `q234/C/contig_report.txt` exactly.

**Contigs, all 39 samples:**
- 1,356,655 no-hit contigs (2,380.7 Mbp).
- Calls: species 67,392 (4.97%), genus 878, family 1, low coverage 1,551, no hit 1,286,833 (94.85%).
- Credited bp: 6.10% (species 6.00%).
- Per sample: median 3.46% of contigs (range 0.26–13.41) and median 3.30% of bp (range 0.36–23.94).
- By habitat: H2O 2.49% (2.11% of bp), D1 7.09% (10.29%), D2 5.64% (6.88%).
- Highest samples: R2_A_D1 13.24% (23.94% of bp), R2_B_D2 13.41%, R2_B_D1 12.94%. Lowest: R1_A_H2O 0.26%.
- Per-sample table: `p2_table.txt`.

**By contig length:**

| Length | Contigs | No hit | Species call |
|---|---|---|---|
| 1–2 kb | 1,110,840 (61% of no-hit bp) | 95.7% | 4.23% |
| 2–3 kb | 150,284 | 91.5% | 8.18% |
| 3–5 kb | 61,128 | 90.2% | 8.93% |
| 5–10 kb | 25,163 | 90.5% | 7.75% |
| 10–20 kb | 6,869 | 89.3% | 7.48% |
| ≥ 20 kb | 2,371 | 86.2% | 10.04% |

**Scale against all of step 8:**
- Of 2,116,427 contigs entering step 8, 64.1% are no-hit. Clearinghouse credit is 3.23% of step 8's contigs and 3.29% of its contig bp.
- 85.6% of the credited contigs are at ≥ 99 ANI.
- The R2A_B_H2O pilot's 26.1% (32.8% of bp) is not comparable: it queried step-7 contigs ≥ 2 kb that still had relatives in REFDB. Step 8's no-hit set is what remains after REFDB.

**Read pairs (27 shadows, `p2r_reads.py`):**
- 373.0 M no-hit pairs from the step-8 subsamples; 5.55% (20.7 M) come from detected GTDB r232 species.
- Per sample: median 6.11% (range 0.81–11.75).
- GTDB r232 plus novel reps (`q234/C/reads_report.json`, 4 samples): R2_C_D2 11.75→16.14%, R2_restored_C_black 6.28→10.01%, SF2_A_H2O 6.58→8.62%, R2_restored_H2O 0.84→1.36%.
- Not known: reads for the 12 greedy samples. They were exported but never profiled.

### 3. Matched references: BV-BRC coverage and self-derived share
**Contigs** (68,271 credited, 145.3 Mbp, 1,991 distinct best references; `p34_refs.py`, `p34_refs.json`):
- **Source of the best reference:** GTDB r232 representatives 62% of contigs (1,282 references), SPIRE 37% (692), MGnify 92 contigs, ATB 7 contigs.
- **In BV-BRC (annotatable now):** 635 references (612 through the r226 map, 23 found only by the API). They cover 5,389 contigs (7.9%) and 7.3 Mbp (5.0%).
- **Not in BV-BRC:** 647 GCA accessions (37,218 contigs) and all SPIRE references (25,565 contigs; SPIRE MAGs have no INSDC assembly). MGnify and ATB references were not checked, because their API is not on the allowed list.
- **Self-derived status, by contigs:**
  - Self-derived: 72.0% (112.7 Mbp, 77.6%). That is 41,095 contigs from `provenance.tsv` or SPIRE v1 `derived_from_sample`, plus 8,044 inferred.
  - Independent: 10.4% (12.9 Mbp).
  - Unknown: 17.7%.
- **The inference:** it uses Bin Chicken co-assembly ids. Every looked-up genome from co13 (35) and co218 (12) is self-derived, and other genomes from those co-assemblies were labelled the same way. This is inferred, not looked up.
- **No self-derived or independent best reference is in BV-BRC.** The BV-BRC references are all "unknown" because their provenance was never looked up.

**Reads** (931 detected genomes, 27 samples):
- 21.8% of detected pairs are from BV-BRC genomes; 78.2% are not.
- Self-derived ≥ 54.7% (37.3% looked up, 17.4% inferred), independent 4.8%, unknown 40.5%.
- 57% of detected pairs come from Bin Chicken MAGs.

**Why self-derived matters:**
- It is our own reads assembled again by Bin Chicken, SPIRE, MGnify or KBase. It gives no independent evidence of gene content, so a probabilistic genome built on it is circular.
- Counting it inflates "capture".
- These genomes have no PATRIC annotation.
- Their quality varies. The largest case, spire_mag_00520927, is a 21.9 Mbp "Wukongarchaeia" bin (80.3% complete, 8.9% contaminated, translation table 4, from SAMN06266228). It takes 24.4 Mbp of our no-hit contigs across R2_A_D1, R2_B_D2 and R1_C_H2O, and is probably chimeric.
- A self-derived match is still useful evidence for option (b): it shows another binner recovered that organism from our reads.

### 4. New greedy-style genomes or attachment to existing ones
Rule for "same species as one of our MAGs": the best reference has ANI ≥ 95 and AF ≥ 50 (on either side) to an iteration-0 MAG, using the full-search rows. A looser rule (ANI ≥ 95, MAG AF ≥ 15) moved under 1%.

| Outcome | Contigs | bp |
|---|---|---|
| Same species as a MAG in the same sample (overlaps landing 2's A1) | 9,315 (13.6%) | 22.2 Mbp (15.3%) |
| Same GTDB species as a production greedy genome's reference (lower bound: only 53.4% of greedy references resolve to a GTDB species) | 86 | 0.12 Mbp |
| Same species as a MAG of another sample (a cross-sample MAG search could credit these without the clearinghouse) | 26,353 (38.6%) | 46.8 Mbp (32.2%) |
| None: would be new | 32,517 (47.6%) | 76.1 Mbp (52.4%) |

**The "new" group, by sample and reference:**
- 3,418 sample–reference pairs. 832 meet step 8's eligibility rule (≥ 20 members or ≥ 5 kb, counting contigs only); they hold 71.1 Mbp and 398 distinct references.
- Status of those 398: 16 self-derived (45.8 Mbp), 158 independent (9.0 Mbp), 124 unknown and not in BV-BRC (10.7 Mbp), 100 in BV-BRC (198 pairs, 5.6 Mbp).
- 50 pairs with ≥ 100 contigs hold 51.5 Mbp (72% of the new bp), from only 22 references. 29 of the 50 are self-derived (42.8 Mbp).

### 5. What this means for option (a)
- **Clearinghouse as the single reference database:** step 1 gains no annotatable reference for abstained MAGs, and BV-BRC already holds 99.8% of step 1's hits.
- **No-hit fragments:**
  - Ceiling: about 5% of contigs and 6% of their bp, plus about 5.6% of read pairs (more with the novel reps).
  - Annotatable now: about 5–8% of that, which is about 0.3% of no-hit bp.
  - About half of the credited contig bp belongs to species we already have as MAGs.
  - The largest "new" blocks are self-derived bins of our own reads, which point toward re-binning (option b) rather than outside references.

### 6. Decisions for Andrew
1. Building probabilistic genomes from non-BV-BRC clearinghouse genomes (SPIRE, Bin Chicken TPA assemblies, MGnify, wetland) would need non-PATRIC annotation. That is a break from the 11-13 rule (BV-BRC PATRIC annotation only) and changes the PGFam vocabulary.
2. Whether a self-derived genome may ever serve as a reference.
3. Whether to first add a cross-sample MAG/novel-database search: it would cover 38.6% of the credited contigs without the clearinghouse.

### 7. Not measured or not checked
- Self-derived status for 1,180 references (17.7% of credited contigs), looked up only by inference.
- Whether the MGnify and ATB references are in BV-BRC.
- Read profiles for the 12 greedy samples, and novel reps in read profiles beyond 4 samples.
- The 27 shadows predate the greedy lanes. Their no-hit set matches production in R2_C_D2 (29,030 contigs both times); I did not check the other samples.

Everything is in `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/ch_value/`:
- p1_step1.py
- p1_step1.json
- p1_B_refs.tsv
- p1_B_gca_bvbrc.json
- p2_contigs.py
- p2_contigs.json
- p2_table.txt
- p2_credited_contigs.tsv
- p2r_reads.py
- p2r_reads.json
- p2r_bvbrc_api.json
- p34_refs.py
- p34_refs.json
- p34_contigs_annot.tsv
- p34_bvbrc_api.json
- p4_newrefs.txt