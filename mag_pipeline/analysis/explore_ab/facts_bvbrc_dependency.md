> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

BV-BRC DEPENDENCY AUDIT OF PROBABILISTIC-GENOME GENERATION
(Option a: use the clearinghouse as the only reference database. Done read-only on 2026-12-17, about 10:00 to 10:30 AM CST.)

Labels used below:
- [M] I measured it today; the command or file is given.
- [R] Read from a file or log; not recomputed.
- [E] Estimate.
- [U] Not known.

The relayed request to lower the binning/assembly floor to 1 kb belongs to option b and is not analysed here. One point from this audit touches it; see section 8.

======================================================================
1. BOTTOM LINE
======================================================================

1. **The search database is the easy part.**
   - Step 1 already searches GTDB, not BV-BRC (`synth.py:156-170`).
   - The clearinghouse skani databases are already on FM:
     - GTDB r232: `~/Documents/gtdbtk_data/release232/skani/database`
     - novel reps: `/mnt/warm/clearinghouse_db/novel_reps_skani`
     - Both are listed in `novel_db.py` DBS [R].
   - BV-BRC comes in after the search, at seven points: id translation, PATRIC features, PGFams, reference DNA, gene DNA, taxonomy taken from the genome id, and the KBase upload gate.

2. **The dependency that decides option a is the annotation, not the database.**
   - The merge joins genes by their PATRIC function string, and feature probability is k/n (`bvbrc_to_kbase_genome.py:1415-1510`).
   - The GEMs read each string as a RAST term (`gem_flux_validation/scripts/gf_core.py:9-15, 165-172`).
   - E3, the consensus vote, the P3 tie-break, the E3 clade catalogue and the validations' truth all use PGFams.
   - `bvbrc_only()` (`build_synthetic_genomes.py:138-183`) keeps only features whose PATRIC_id starts with `fig|<gid>.`. A genome dict from any other annotator therefore becomes a genome with zero features. It does not raise an error.
   - `refs.ensure_genome` and `ensure_ref_contig` refuse any id that is not BV-BRC's numeric `taxid.N` (`refs.py:142-143, 187-188`).

3. **The new genomes the clearinghouse would add are almost all outside BV-BRC.**
   - The owner's figures concern r226 hits. I recomputed them [M]: over 1,394 final MAGs (909 built, 485 abstained), 27,268 GTDB hits, 58 untranslatable (all `length_rejected`), and 4 MAGs whose best hit is untranslatable. Script over `runs/salterns_all/*.combined_031/final/manifest.json` and `iter*/hits_mapped.json`.
   - The clearinghouse's gain is in r232-new representatives and the novel reps (`ORCHESTRATOR_TODO.md:1638-1643`).
   - GTDB r232 has 199,923 species representatives. 140,432 were already r226 reps, so 59,491 are new by accession (56,309 net growth over r226's 143,614) [M; `gtdbtk_data/release232/taxonomy/gtdb_taxonomy.tsv` vs `reference_maps/raw/gtdb_r226_reps_meta.tsv.gz`].
   - Only 29 of 300 random r232-new reps (9.7%, Wilson 95% 6.8–13.5%) have a live BV-BRC genome record [M, BV-BRC GET by `assembly_accession`, versions 1–4, GCA and GCF, 10:20 AM CST].
   - Positive control on 300 random r226 reps: 295 of 300 (98.3%, 96.2–99.3%) [M, 10:25 AM CST]. The query works.
   - Of the 78,132 novel reps, only 11 are BV-BRC-sourced [R, `analysis/clearinghouse_capture/README.md`].
   - Of the 485 abstained MAGs:
     - class A (has a BV-BRC genome): 0
     - B: 150
     - B-self: 258
     - C: 77
     - Source: `analysis/novel_mags/RESULT.md:146-171` [R]. So every MAG the clearinghouse would rescue needs a non-BV-BRC annotation.
   - Option a therefore comes down to Andrew's annotation decision. Swapping only the search database adds almost nothing, because the new hits are dropped at the id-translation step.

4. **"Bigger than BV-BRC" holds by count, but the clearinghouse is not a superset of BV-BRC.**
   - Clearinghouse: 5,824,533 genomes. By source: ATB 2,786,736, SPIRE 1,121,730, GTDB 928,585, MGnify 503,846, BV-BRC 292,310, SPIRE novel 143,795, others smaller [R, `runs/novel_mag_db/evidence/full_checks/genomes_by_source.tsv`].
   - BV-BRC: 1,384,798 Bacteria plus 37,455 Archaea records, so 1,422,253 [M, BV-BRC API counts with `eq(taxon_lineage_ids,2|2157)`, 10:11 AM CST]. This includes 15,510 records with status Plasmid. The 17,872,348 public records are all taxa, mostly viruses.
   - Only 292,310 clearinghouse genomes (about 21% of BV-BRC's prokaryote records) are BV-BRC-sourced. How much of the rest the GTDB slots cover is unknown [U].

======================================================================
2. MAG PIPELINE, MODULE BY MODULE
======================================================================

**common.py**
- Uses:
  - `GTDB_SKANI_DB`, `GTDB_DB_NAME 'gtdb_r226'`, r226 taxonomy (lines 59-62)
  - `ACC_MAP` = `reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz` (63)
  - `SHARED_GENOME_CACHE` = `bvbrc_cache/kbase_genome_cache` (64)
  - `GENE_SEQS_STORE` (74)
  - the converter as an external module (347-350)
  - reference contigs named `<bvbrc gid>|<accession>` (11)
- Clearinghouse needs: new database, taxonomy and id-namespace constants, and an annotated-genome store in place of the BV-BRC caches.
- Breaks: every importer of these constants.

**synth.py (step 1)**
- Uses: skani vs GTDB r226 (156-170), `refs.translate_hits` (360), the fast builder `build_for_asv` with BV-BRC PATRIC features (270-332), `gene_seqs.ensure` (294), `refs.ensure_ref_contigs` (380), and the annotation stamp in the manifest (390).
- [M] The 909 built MAGs use 250 distinct BV-BRC references; 908 have n=1 and one has n=2.
- Clearinghouse needs:
  - The database swap, which is cheap: the databases are on FM.
  - Id translation replaced by clearinghouse id → annotated genome.
  - The 150 B MAGs would gain references. The 258 B-self hits are our own reads re-binned by SPIRE or Bin Chicken, which Amendment 2 sets aside (decision D5).
- Cost: step 1 plus the refine loop for all 39 samples, because the step 2–5 audit panel is built from step-1 references (DESIGN 4.1). That cascades into steps 6–9.

**refs.py**
- Uses:
  - `acc_map` (35-38)
  - `translate_record` drops any id that does not match `^\d+\.\d+$` into `unmapped_hits` (48-89)
  - `taxon_id` = `gtdb_ncbi_taxid`
  - `ensure_genome`: ValueError on a non-numeric id, else a link to the shared cache or a BV-BRC fetch of the genome plus genome_feature, PATRIC only (142-158)
  - `ensure_ref_contig`: BV-BRC genome_sequence (187-209)
- Clearinghouse needs:
  - An id-namespace check in place of `NUMERIC_GID`.
  - Genome dicts from an annotation store.
  - DNA from KBDL archives, reachable from FM only over the poplar tunnel [R memory], or from the FM copy of 60,154 kept hit genomes (`/mnt/warm/clearinghouse_full_2026-12-06/keep`, 56 GB) [R memory].
- Breaks: every cache, stamp and digest keyed by BV-BRC id.

**refdb.py (REFDB, steps 7–9)**
- REFDB is local BV-BRC FASTAs from three sources: the panel (9,997), the pipeline cache, and the sludge set (1,899) (124-128).
- [M] Manifest of 12-11 10:28 AM CST, read directly without calling refdb: 12,844 genomes, 44.32 Gbp (panel 33.14, cache 948 genomes / 2.96, sludge 8.23).
- Lineage:
  - NCBI namespace, from the gid's taxid prefix (`_taxon`, 196-197) through taxopy.
  - GTDB names only through the reverse ACC_MAP (598-612).
  - [M] `lineages.tsv`: 6,274 genomes with r226 GTDB names, 1,164 with pre-r226 sludge names, 5,406 with none.
- Clearinghouse needs:
  - REFDB FASTAs from KBDL.
  - Lineage from GTDB, because clearinghouse ids carry no NCBI taxid prefix. That moves E1/E2 species deduplication from NCBI to GTDB, which the docstring ties to the L* calibration (51-58).
- Cost [E] if REFDB became all representatives:
  - The r226 reps sum to 465.5 Gbp (143,614 × 3.24 Mbp mean) [M, `reference_maps/raw/gtdb_r226_reps_meta.tsv.gz`].
  - r232 would be about 199,923 × 3.24 Mbp ≈ 650 Gbp [E]. The novel reps' bp is unknown [U].
  - That is at least 15× today's 44 Gbp.
  - Today's largest-pool read map took 79 min and peaked at 42.7 GB [R memory, sizing run]. Peak RAM per `-I 4G` part stays the same while time grows with the number of parts, so about 20 h or more per such sample [E].
  - A REFDB built the way it is today (hit genomes plus kin) would be far smaller [U].
- Breaks:
  - Changing REFDB means rerunning the step-6 and cluster validations (`clearinghouse.py` docstring 6-9).
  - CALIBRATION.json and PREREGISTRATION.json bind the sha256 of cluster.py and fragsearch.py [R memory].

**fragsearch.py**
- Uses: `taxon_of` = int(gid prefix) (158-160); the BV-BRC panel (92); E2 sketch database file → gid (705); `to_record` with Family/Genus/Species (752-775).
- Breaks: any edit relabels genomes "uncalibrated". Andrew has not approved fragsearch.py edits [R memory, 12-10].

**fragments.py (step 7)**
- E2 is skani vs GTDB r226, translated through the r226 map (73-76, 845-852).
- Raises ValueError on non-BV-BRC ids (1025-1027).
- Builds through `synth.build` (89).
- The L* floor was calibrated on the BV-BRC panel.

**recruit.py, contig_audit.py**
- Both use the reference DNA store: recruit.py 27 and 1037; contig_audit.py 765-792 (the own/competitor panel).
- Breaks: the read-credit tiers (t_P 0.98 / t_L 0.96) and the gate were calibrated with the current references [R memory].

**cluster.py, cluster_merge.py, cluster_reads.py**
- cluster.py and cluster_merge.py use REFDB targets and `refdb.lineage` (cluster 2847-2850, merge 204); cluster.py builds through `synth.build` (125).
- cluster_reads.py has no BV-BRC dependency.
- Breaks: cluster_sim CALIBRATION and nbhd-pre-85 were measured on REFDB.

**greedy.py (with cpg_algos, taxfold, cpg_pool)**
- The genus fold reads the gtdb_* columns of `lineages.tsv` (greedy 531-536, 879-890; cpg_algos 598; taxfold 59-60). The 5,406 REFDB genomes with no GTDB name end as `no_gtdb_lineage`.
- [M] The 39 greedy manifests hold 263,657 entries, all `object_status 'deferred'` with `genome_path None`, so no genome objects exist. They cover 15,571 distinct reference sets over 12,265 distinct REFDB genomes. That is what would need annotating and building; it is not a rebuild count.
- A GTDB namespace would give lineages to more genomes. ATB lineages are unknown [U].

**cluster_pgenome.py, cluster_pool.py**
- cluster_pgenome builds from the pipeline cache, then the shared BV-BRC cache. A missing source is dropped, never fetched (200-210, 235-275).
- cluster_pool states that both genome kinds are BV-BRC PATRIC k/n (27-31).

**gene_seqs.py**
- Uses BV-BRC PATRIC CDS rows plus feature_sequence by md5 (42, 50-93), attached by PATRIC_id alias.
- [M] The store `/mnt/hot/mag_gene_seqs` holds 8,321 files, 15 GB.
- This is the easiest piece to replace: a gene caller gives DNA and protein directly, as `novel_db.build_genome` already stores (746-770).

**novel_db.py (precedent)**
- 335 C and B-self MAGs were annotated with Prodigal (`-p meta -g 11`) plus the SEED RAST service: modelseedpy RastClient → `tutorial.theseed.org`, stages `annotate_proteins_kmer_v2` and `annotate_proteins_similarity` (novel_db 660-702; rast_client 55-68).
- [M from log] 916,596 distinct proteins between 12:48 and 1:01 PM CST on 12-06 (`annotate_iter0.log`), about 1,130 proteins/s.
- It returns function strings only: no PGFam, and aliases are `prodigal_id` (758). `bvbrc_only` would strip every feature.
- Andrew's 12-06 "use their own annotations" covered this database of novel MAGs. It did not cover reference genomes.

**clearinghouse.py**
- Records calls only (1-35); no BV-BRC dependency.

======================================================================
3. 16S PATH
======================================================================

**Reference 16S database**
- `codiffusion model_inputs/BV_BRC_16S.json`: 1,428,909 BV-BRC 16S sequences, 460,116 unique [R, `prFBA/manifest.json`; M `index.parquet` has 460,116 rows].
- Each unique sequence maps to one representative BV-BRC genome; `taxon_id` = int(gid prefix) (`edlib_biopython_hits.py:15-17, 58-59, 144`).
- Clearinghouse needs 16S extraction:
  - For GTDB genomes: GTDB metadata carries SSU calls (`mag_gtdb_ssu.py` reads `ssu_count`/`ssu_length`). No GTDB SSU FASTA is on FM [M find].
  - For ATB, SPIRE and MGnify: nhmmer (in the PICRUSt2 env; barrnap is not installed [M]). This is CPU only, with no GPU path in our stack.
  - Expected yield, transferred from GTDB r232: MAGs carry any 16S 25.5% of the time and a 16S of at least 1,200 bp 15.4%; isolates 97.4% (`region_validation/picrust2_comparison/README.md:384-396`) [R]. So the 1.12 M SPIRE MAGs add little; ATB adds many sequences, mostly from redundant pathogen species [R memory].
  - The one representative kept per unique sequence must prefer annotated genomes.
  - Re-embedding and the alignment database run on GPU (`embed_16s.py`: 3,006.8 s for 460,116 sequences on the 5070 Ti [R manifest.json]; gpusw).
- Cost: per-genome extraction time was not measured [U]. A full pass over all 59,123 archives took about a day on poplar at 32 threads on 12-06 (`RESULT.md:74-85`) [R]. Poplar takes no new CPU jobs now.
- Breaks: every 16S calibration was benchmarked on this database and BV-BRC truth genomes: tiers, reliability gate, self-recovery panels, and the E3 and vote constants.

**select_references.py**
- Species deduplication by BV-BRC Species name, falling back to taxon_id, then genome_id (100-112, 379).
- The P3 tie-break gets gene counts from the PGFam cache (360-374, 440-442; `bvbrc_gene_provider` 692-717).

**build_synthetic_genomes.py (and _parallel), plus the converter**
- BV-BRC API (118).
- `fast_build_genome` takes the genome row plus PATRIC CDS product and figfam/pgfam/plfam (240-292).
- `bvbrc_only` runs on every load (138-183).
- The converter's `taxid_of` takes the id prefix unless the dict carries a `taxon_id` key (100-110). Its lineage feeds template choice (the GRAM_POS rule).
- Breaks: mixing annotators repeats the 11-13 PATRIC+RefSeq failure. Two vocabularies were merged, with about 1% of product strings shared [R memory].
- [M] On 200 random shared-cache genomes (seed 17): median 3,718 CDS; median 59.2% named (not "hypothetical protein"); median 70.7% with a PGFam alias. The 70.7% disagrees with the docstring's "~90%" and is not reconciled.
- The novel MAGs' RAST share (median 40–42% named, `RESULT.md:128`) comes from different genomes. A same-genome concordance test of RAST service vs PATRIC has not been run.

**pfunc_estimator.py (E3)**
- Uses the PGFam cache `bvbrc_cache/genome_gene_families.json` (80; 5.12 GB [M]; 159,573 genomes [R, `deployment_d100/README`]).
- The clade catalogue (81) is built from that cache with the taxid taken from the gid prefix (`_taxid_of` 315-317, 340-387).
- [M] The BV-BRC-only d100 builds:

  | Deployment | Built | Abstained | Distinct source genomes | Genomes needing PGFam sets |
  |---|---|---|---|---|
  | codiffusion | 3,225 | 51 | 4,551 | 23,318 |
  | EmilyKin | 3,755 | 195 | 4,545 | 23,734 |

  PGFam demand is about 5× reference demand.
- Neighbours without a PGFam set count as missing, so non-BV-BRC neighbours would be dropped silently.

**consensus_vote.py (prFBA-vote, 19ea8ac)**
- The keep filter drops neighbours with no PGFam set (138-166).
- The donor must be a BV-BRC PATRIC dict holding that pgfam_id (docstring 28-35; loader 397-406).
- Pending: Andrew, 12-17, says the vote applies to "every implementation of prFBA, including the MAG pipeline" (`gem_flux_validation/VOTE_MAG_ARMS_PREDECLARE.md:7-9`). PGFam is therefore coming into the MAG path.

**deployment_d100 and upload_kbase_genomes.py**
- The tie-set PGFam cache and prefetch come from BV-BRC (`tieset_gene_cache.py:25, 89`).
- The upload feature gate refuses any feature lacking a `fig|<g>.` PATRIC_id of the ASV's sources, and has no override (`upload_kbase_genomes.py:25-48, 396-415`).
- A clearinghouse rebuild is a new build. It is not comparable to the uploaded KBase versions or the paper's numbers.

======================================================================
4. THINGS THAT BREAK ACROSS THE CODE
======================================================================

a) **Id namespace.** The numeric `taxid.N` form is assumed at:
   - `refs.py` 142, 187
   - `refdb._taxon` 196
   - `fragsearch.taxon_of` 158
   - `fragments.py` 1025
   - `pfunc._taxid_of` 315
   - converter `taxid_of` 100
   - `edlib_biopython_hits.py` 144
   - `select_references.py` 379
   - the upload gate

b) **Taxonomy namespace.** These use NCBI: refdb lineage, 16S species deduplication, the E3 clade, the converter. These use GTDB: the greedy fold, step 1. The clearinghouse forces GTDB.

c) **Vocabulary.** Function strings are used by the merge and the GEMs. PGFams are used by E3, the vote, P3, the catalogue and validation truth.

d) **Calibrations tied to BV-BRC references:** L*, cluster_sim, the read-credit tiers, the 16S panels, the E3 gate, the vote benchmark.

e) **Provenance gates:** `ANNOTATION_STAMP`, `bvbrc_only`, the upload gate.

======================================================================
5. COST BY SCOPE
======================================================================

**S1. Swap the search databases and keep BV-BRC for annotation through translation.**
- r232-new reps map at about 10%, so roughly 90% of the new hits would be dropped [E from 29/300].
- Net gain is close to zero; `best_hit_unmapped` becomes common.
- Compute: step 1 plus a cascade rerun.

**S2. Annotate on demand only the clearinghouse genomes that get selected.**
- Demand:
  - Up to 150 B-MAG references.
  - Up to 12,265 REFDB-scale references.
  - About 4.5k source plus about 23.5k PGFam genomes per deployment, if PGFams can be produced at all.
- At about 1,130 proteins/s and 3,718 CDS per genome: about 3.3 s per genome, about 1 h per 1,000 genomes, about 23 h per 25,000 [E]. This rests on an external service whose throughput and limits are untested at that scale.

**S3. A fully annotated single database, including the 16S database.**
- About 5.5 M non-BV-BRC genomes × about 3,700 proteins ≈ 2×10^10 proteins before deduplication. At about 1,130/s that is about 210 days [E]; md5 deduplication would cut it by an unknown amount [U].
- Plus 16S extraction [U], re-embedding (GPU), full recalibration, and rebuilds of every deployment and MAG run.

======================================================================
6. DECISIONS FOR ANDREW
======================================================================

- **D1.** May non-BV-BRC reference genomes be annotated at all under the PATRIC-only rule (11-13)? Does "use their own annotations" (12-06) extend to references? The options:
  - (i) Keep PATRIC-only, and use the clearinghouse only for calls or where it maps to a BV-BRC genome.
  - (ii) Submit selected genomes to BV-BRC's own annotation service. I have not verified that it assigns PGFams to private genomes, or its throughput or quotas [U].
  - (iii) The SEED RAST service, as novel_db used: strings, no PGFam.
  - (iv) Local RASTtk; not installed [U].
  - (v) Bakta or KBDL GeneCallSets [U contents]. These are other vocabularies and would need a mapping to ModelSEED roles (inferred, not tested).
- **D2.** May two annotators coexist in one probabilistic genome? This is the 11-13 mixing problem.
- **D3.** How should PGFams be replaced for E3, the vote, P3, the catalogue and truth? Options: BV-BRC-service PGFams; a new protein-family namespace with E3 and the vote re-benchmarked; or BV-BRC-only neighbours, disclosed.
- **D4.** Should taxonomy move from NCBI to GTDB r232 for deduplication, the E3 clade and templates? This touches L* and 16S selection.
- **D5.** Should self-derived genomes in the clearinghouse be references? They include kbasemag (601), wetland (13,164), emilykin (291) [R genomes_by_source.tsv] and the 258 B-self.
- **D6.** Which scope (S1/S2/S3), and do the 16S deployments move at all, or only the MAG pipeline?
- **D7.** Should the upload gate be relaxed with a new provenance stamp, or should non-BV-BRC genomes stay off KBase?
- **D8.** Which validations should rerun (step-6 gate, read tiers, cluster_sim, length study, 16S self-recovery, E3 gate, vote benchmark)?

======================================================================
7. MEASURED, ESTIMATED, UNKNOWN; COMPUTE
======================================================================

- **Measured [M]:**
  - The step-1 translation recount and reference counts.
  - REFDB and lineage counts.
  - Greedy entries, reference sets and refs.
  - Deployment source genomes and PGFam-store sizes.
  - The cache sample.
  - BV-BRC counts and the r232 and r226 accession samples.
  - The RAST throughput, from the log.
  - Store sizes.
- **Estimated [E]:** REFDB scale-up and map time; annotation time at S2 and S3; the S1 drop rate.
- **Unknown [U]:**
  - Annotation already held in KBDL/BERDL for clearinghouse genomes. The KBBERDLUtils table list returned 404, and I did not retry.
  - ATB lineages.
  - The novel reps' bp.
  - 16S extraction cost and the unique-sequence count.
  - Whether the REFDB panel and sludge genomes are in the clearinghouse.
  - BV-BRC-service PGFams for private genomes.
- **Compute:** everything here was small CPU work on FM under `nice`: JSON/TSV reads, ls/du, about 20 public BV-BRC GETs with a generic User-Agent. None of it has a GPU path. Nothing touched poplar or KBase, and nothing was written outside `scratchpad/explore_ab/audit_bvbrc/`.

======================================================================
8. ONE POINT FOR THE 1 KB REQUEST (option b belongs to another agent)
======================================================================

- The clearinghouse contig route is skani only. skani skips sequences under 500 bp and has a hard floor near 520–550 bp.
- Against the panel sketch, it resolved 3%, 13% and 23% of 1, 2 and 3 kb windows (`fragsearch.py` docstring, lines 12-15).
- So fragments at or below 1 kb are mostly unplaceable there as currently wired.

Files are in `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/audit_bvbrc/`:
- `r232_new_sample300.json`
- `r232_new_sample300_bvbrc.json`