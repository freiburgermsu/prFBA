> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

CLEARINGHOUSE SIZE AND COMPOSITION, COMPARED WITH BV-BRC AND THE PIPELINE'S REFERENCE DATABASES
(2026-12-17. BV-BRC API queried 10:10–10:46 AM CST; BERDL queried 10:16–10:55 AM CST; poplar KBDL read-only from 10:23 AM CST. This part covers option (a) only. The relayed request to lower the binning threshold to 1 kb belongs to option (b) and is not addressed here.)

== 1. Answer ==
- **By genome count, yes, the clearinghouse is bigger.** It has 5,610,043 released genomes, about 5.17 M of them distinct sequences (an estimate). BV-BRC has 1,338,449 live bacterial and archaeal genomes, so the clearinghouse is about 4.2 times larger, or about 3.9 times by distinct sequence.
- **BV-BRC's total of 17,872,348 genomes is mostly viruses (16,441,402).**
- **Half of the clearinghouse is AllTheBacteria (ATB), which is heavily pathogen-skewed.**
- **The clearinghouse is not a superset of BV-BRC.**
  - At least 57.2% of live BV-BRC genomes are present as the same assembly. Counting ATB genomes from the same BioSample raises this to 70.2%.
  - 122,382 BV-BRC genomes that have NCBI accessions are absent.
  - Up to 276,107 BV-BRC-only assemblies have no key to test against.
  - 11,238 NCBI species in BV-BRC have no genome in the clearinghouse.
- **PATRIC annotation exists today for a minority of the clearinghouse.**
  - About 14.5% of all its distinct sequences (estimated).
  - 31.2% of its distinct sequences outside ATB.
  - 54.1% of its 278,055 representatives: 73.3% of the GTDB r232 representatives and 5.0% of the novel representatives.
- **Annotating the rest is a decision for you.** It means either annotation that is not BV-BRC's (Bakta exists for ATB) or running a RAST-type annotation ourselves.

== 2. Denominators (measured unless marked) ==
**Clearinghouse**
- **Archive slots:** 5,824,533 in 59,123 archives (sum of `mag_pipeline/runs/novel_mag_db/evidence/full_checks/genomes_by_source.tsv`). Subsets such as spire_novel, mgnify_novel and arch are counted twice.
- **genome_quality snapshot:** 7,244,868 rows (KBDL dataset `genome_clearhouse.genome_quality`, snapshot of 2026-12-04, `MANIFEST.json`), of which 5,610,043 are `released=true`.
  - ATB 2,763,297
  - SPIRE 1,121,639, plus 1,634,825 bins SPIRE did not release
  - GTDB 926,680 (r214 14,570 / r220 589,634 / r232 322,476)
  - MGnify 503,846
  - BV-BRC 292,380
  - GROW 2,093
  - ANME 108
- **Not in genome_quality:** wetland 13,164, Salterns 310, GeorgeWells 291 and MUCC slots.
- **Ids with a skani row:** 5,612,145 (`q234/verify_A_novel_construction/census2.txt`).
- **BV-BRC counts that differ slightly by source:** 292,380 (genome_quality), 292,363 (skani), 292,310 (slots), and 292,380 distinct ids in BERDL `refdata.bvbrc.bvbrc_genome_wide` (292,530 rows).
- **Distinct sequences outside ATB:** 2,405,879 content hashes over 2,986,708 members read (`members_all.tsv.gz`; about 1% of archives were unread). Adding the 2,763,297 ATB ids gives about 5.17 M (estimate).

**BV-BRC, live API**
- 1,422,178 bacterial and archaeal records: WGS 1,265,694, Complete 72,755, Deprecated 66,429, Plasmid 15,690, no status 1,610.
- Live (WGS or Complete): 1,338,449 (Bacteria 1,302,201, Archaea 36,248). 1,338,444 have PATRIC CDS; 1,038,331 are quality Good; 904,349 have an NCBI assembly accession.
- 92,368 NCBI species among live genomes (local `nodes.dmp`; 1,333,020 of 1,338,444 resolved).

**Diversity**
- GTDB r232 has 199,923 species; 198,930 of them are present in the clearinghouse GTDB loads (`final_tables_tail.out`).
- The novel representatives add about 55,500 species beyond r232 (estimate: 78,132 × (1 − 0.29)).
- NCBI and GTDB species are defined differently, so I give no ratio.

== 3. Overlap ==
**BV-BRC side** (1,338,444 live genomes with PATRIC annotation; `overlap.json` `split_bvbrc_all`):
- **Same assembly in the clearinghouse: 765,271 (57.2%), lower bound.** These are 746,788 distinct accession cores.
  - Routes: BV-BRC id 280,654; GTDB accession exact 418,555 or core with any version 346,146 (no length gate, so "same assembly", not "same sequence"); MGnify genome content-identical to GTDB.
- **Accession present, no clearinghouse match, no ATB link:** 122,382 (9.1%).
- **Shares a BioSample with an ATB genome:** 174,684 (17,251 with an accession and 157,433 without). Same sample, independent assembly.
- **No accession and no ATB link:** 276,107 (20.6%). There is no key to test these. They cannot be GTDB/NCBI assemblies; identity with MGnify or SPIRE MAGs would need hashes.
- **Species missing entirely:** 11,238. Of these, 5,335 have a genome with an accession, so they are likely truly absent; 5,903 have only genomes without an accession.

**Clearinghouse side**
- **BV-BRC ids (292,380):** today 280,654 are live, 9,180 deprecated, 2,119 plasmid, 44 absent from the API. 92.9% of the BV-BRC members are content-identical to a GTDB genome (`q3_per_source.tsv`).
- **GTDB ids (926,680):** 764,701 have a live PATRIC genome for the same assembly. By release: r214 14,250/14,570, r220 588,825/589,634, r232 161,626/322,476 (50.1%; BV-BRC lags on r232-new genomes).
- **MGnify:** 140,158 of 499,046 members are identical to a GTDB genome, and 129,406 of those have live PATRIC annotation.
- **SPIRE:** 0 of 1,112,846 are identical to a GTDB genome, so 0 have same-assembly PATRIC annotation.
- **ATB:** 0 same assembly; 302,548 of 2,763,297 (10.9%) share a BioSample with a live BV-BRC genome.
- **Distinct sequences outside ATB:** 751,511 of 2,405,879 (31.2%) have same-assembly PATRIC annotation.
  - By source: bvbrc 288,124/290,616; gtdb r214/r220 loads 363,607/364,289 and 235,488/235,815; gtdb.r232_new 162,926/321,981; mgnify 129,524/499,046; spire and spire_novel 0.
  - Overall about 14.5%, or about 20% counting ATB same-sample links (estimate).

== 4. PATRIC coverage of the clearinghouse representatives today ==
**GTDB r232 representatives: 146,466 of 199,923 (73.3%).**
- 140,321 of the 140,432 that are also in the r226 universe (99.92%), using the r226→BV-BRC map builder's full rule. 103 are unresolved and 8 were resolved but are no longer live.
- 6,145 of the 59,491 representatives new in r232 (10.3%). This is an accession-only lower bound: on the r226 representatives, accession matching missed 1,526 of the map's 143,509 (about 1.1%), mostly through the BioSample pass.
- Accession-only by domain: Archaea 7,027 of 10,122; Bacteria 138,130 of 189,801.

**Novel representatives: 3,870 of 78,132 (4.95%) by same assembly.**
- BV-BRC 11 of 11.
- MGnify 3,859 of 9,844, through an identical GTDB r232 genome (8,184 are identical to a GTDB genome).
- SPIRE 0 of 64,161 by exact hash. The census counts 12,883 SPIRE representatives at 95% ANI or more to a GTDB genome, so relatives exist but have no same-assembly annotation.
- ATB 0 by same assembly; 945 of 4,116 share a BioSample.

**All representatives:** 150,336 of 278,055 (54.1%); 151,281 counting ATB same-sample links.

**PGFams (spot check, 20 + 20 random matched representatives, BV-BRC API, `pgfam_spot.json`):**
- Every one of the 40 has PATRIC CDS with PGFams.
- Median share of CDS with a PGFam: 0.51 (r226-universe) and 0.46 (r232-new). Minimum: 0.23 and 0.11.
- The local PGFam cache is non-empty for 36,607 of the r226 representatives' mapped genomes (map stats of 2026-10-20). The rest are fetched on demand.

== 5. The pipeline's other reference databases against the clearinghouse ==
**GTDB r226 (steps 1 and 7)**
- 143,614 species representatives (skani index) out of 732,475 r226 genomes (`reference_maps/gtdb_r226_acc_to_bvbrc.stats.json`).
- 143,509 map to BV-BRC; 143,501 are still live today.
- r226 is not one of the clearinghouse's loads, but 143,536 of its representatives (99.95%) are present by accession core (142,677 exact).
- The salterns MAGs hit 4,577 distinct accessions across all iterations; 4,573 are present by core.

**Owner's pointers**
- Reproduced exactly on the final accepted-iteration records: 1,394 MAGs, 196 with no hit, 27,268 top-20 hits, 58 untranslatable (all length_rejected), 4 MAGs whose best hit is untranslatable.
- 485 abstentions reproduced: `final/selection.json` tier "below", flag `abstain_below_family`.
- Iteration 0 alone gives 182 / 28,344 / 59 / 4 instead.
- 5,824,533 slots and 908,238 GTDB assemblies confirmed (`census3.txt`). The 29% of novel representatives now inside r232 species is consistent with the census figures of 29.1–29.6%.

**REFDB (step 8)**
- 12,844 BV-BRC genomes, 44.3 Gbp: panel 9,997, cache 948, sludge 1,899 (`mag_pipeline/cache/refdb/manifest.tsv`, read as a file; manifest dated 2026-12-11 10:28 AM CST).
- Today 12,435 are live PATRIC and 370 are deprecated.
- Same assembly in the clearinghouse: 10,071 (cache 935/948, panel 7,409/9,997, sludge 1,727/1,899). 697 have an accession with no match, 130 have an ATB same-sample link, 1,537 have no key.

**BV-BRC 16S set (deployments)**
- 1,428,909 records from 781,283 genomes, reduced to 459,301 unique sequences of at least 200 bp.
- Each unique sequence maps to one representative genome (`16S_md5_ID.json`; `edlib_biopython_hits.py:15-18`). Equivalent genomes are only recorded; the gene set is unchanged (`select_references.py:364-369`).
- That gives 314,557 selectable genomes, which is where the decks and paper get "~315,000". The phrase "genomes behind the 459,301 sequences" undercounts: 780,567 genomes carry them.
- Today 301,909 of the 314,557 are live PATRIC (12,253 deprecated).
- In the clearinghouse by same assembly: 204,684 (67.8% of the live ones), 73,224 of them as BV-BRC ids. 22,808 have an accession with no match, 11,272 have an ATB same-sample link, and 63,145 have no key.
- So a clearinghouse-only reference would drop at least 22,808 and up to 97,225 of the current 16S reference genomes.

== 6. Annotation, protein-family and 16S data for clearinghouse genomes ==
**Annotation and protein families**
- **PATRIC with PGFams:** only through BV-BRC, for live BV-BRC genomes (API).
  - The BERDL mirror `refdata.bvbrc` covers only the 292,380 clearinghouse BV-BRC genomes.
  - Its `bvbrc_feature_fact` table has 1,895,015,043 rows mixing RefSeq and PATRIC.
  - PATRIC rows carry PGFams in `family_ids_json` (in one genome checked, 2,586 of 3,829 PATRIC CDS).
  - Under your annotation rule, only the `PATRIC.%` rows can be used.
- **BERDL `kbaseincubator.genome_clearhouse`:** access denied ("Access denied. Ensure your account has the BERDL user role"; 403 on the table list). KBDL holds only two published snapshots of it: genome_quality (quality metrics plus `total_cds`) and skani_distances (13,141,124 rows). Whether the namespace has other tables is not known.
- **KBDL gene-call sets:** 58,594 objects (101.9 GB), one for each of 58,594 of the 59,141 archives (the wetland_mags archives are missing).
  - They hold pyrodigal 3.7.1 CDS coordinates, pybarrnap rRNA and pyaragorn tRNA calls.
  - They carry no functions and no protein families.
- **KBDL `Genome` objects:** 17,987. The one I inspected has features with DNA and protein sequences but no functions.
- **KBDL clearinghouse entity and result tables:** 0 rows. The Bakta DB (6.0-full) and KofamProfiles (2025-11-03) are registered, but nothing has been run on clearinghouse genomes.
- **ATB:** BERDL `refdata.all_the_bacteria.bakta_file_index` has 2,440,376 Bakta file pointers (2,438,287 PASS). Overlap with the clearinghouse's ATB ids was not measured. This is not PATRIC annotation, so it is a decision for you.
- **SPIRE:** `refdata.spire` has no annotation tables.
- **MGnify:** no BERDL database, and no annotation found in BERDL or KBDL.
- **`globalusers.protein_clearing_house`:** a pilot of 330 proteins with 369 annotation results (Bakta 290, InterProScan 59, BLAST 20).
- **KE pangenome:** `feature`, `protein` and `name` tables with no PGFam column. Which genomes it covers was not checked.

**16S**
- No 16S table exists for clearinghouse genomes.
- The barrnap calls give only coordinates; the sequences would have to be cut out of the archives.
- In a sample of 2 archives per family (100 genomes each), the share of genomes with a 16S call was:

| Family | Genomes with a 16S call |
|---|---|
| GTDB | 61–100% |
| BV-BRC | 100% |
| ATB | 100% |
| MGnify | 2–22% |
| SPIRE | 6–11% |
| spire_novel | 8–40% |
| mgnify_novel (500-genome archives) | 66–69% |

== 7. What is measured, estimated, or unknown ==
- **Measured:** everything above unless marked.
- **Estimated:**
  - The about 5.17 M distinct sequences and the about 14.5% overall PATRIC share (members file partial; ATB counted by id).
  - The about 55,500 novel species beyond r232.
  - The r232-new coverage, which is a lower bound.
- **Not known:**
  - Other tables in the BERDL clearinghouse namespace.
  - Whether the 276,107 BV-BRC genomes without a key are identical to MGnify or SPIRE MAGs.
  - Bakta coverage of the clearinghouse's ATB ids.
  - PGFam coverage beyond the 40-genome spot check.
- **Samples:** the 16S rates come from 2 archives per family, and the PGFam check from 40 genomes.
- **Source caveats:**
  - `members_all.tsv.gz` comes from another session's scratchpad, so I copied it.
  - KBDL's sqlite was read with `immutable=1` from a live database, so writes after it was opened are not seen.

== 8. Compute ==
- **CPU only:** API calls, parquet reads and pandas joins. None of these steps has a GPU path.
- **FM:** joins ran under `systemd-run --user --wait --collect -p MemoryMax=24G nice -n 10`, single-threaded.
- **poplar:** read-only Python and sqlite queries under nice 10, through the existing ControlMaster. No writes and no new jobs.

== Files (FM) ==
In `/mnt/hot/prfba_taxfold_runs/explore_ab/ch_size/` (229 MB):
- `overlap.json`: all overlap numbers
- `pgfam_spot.json`
- `s16_genomes.json`, `s16_rep.json`, `s16_genomes_ge200.txt`, `s16_rep_genomes_ge200.txt`
- `bvbrc_prok_genomes.tsv.gz`: BV-BRC dump, 1,422,178 rows, downloaded 10:24–10:28 AM CST
- `bvbrc_dump2.log`
- `ch_genome_quality_ids.tsv.gz`
- `scripts/`
- `inputs_copied/members_all.tsv.gz`

Working copies are in `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/ch_size/`.