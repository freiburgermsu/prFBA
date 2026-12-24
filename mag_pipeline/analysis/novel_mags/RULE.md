# Abstained MAGs against the clearinghouse: the rule, declared before any hit

Written 2026-12-06 at 11:21 AM CST. No clearinghouse search of these MAGs had run when this was written.

Andrew asked on 2026-12-06: "yes, if constructed MAGs have no reference genomes in even the expansive clearinghouse database, use their own annotations to create a new database and then report how many of these such MAGs exist".

## Queries

The MAGs for which step 1 abstained. That is every name in `step1.json['abstained']`: no reference reaches 83% ANI with AF_query ≥ 15% (DESIGN 3).

* **Provisional count:** iteration 0 of the 39 samples in `runs/salterns_all/<S>` (`<S>/iter0/step1.json`, bins in `<S>/iter0/bins`).
* **The count of record:** each `<S>.combined_031` run after its gate-check reads 'applied'.
  - That count uses its final iteration's `step1.json` and `final/bins`.
  - Abstention changes during refine: R1_A_D1 has 22 abstained at iteration 0 and 20 from iteration 1 on.
* The pilot (`runs/R2A_B_H2O*`) is not counted again; R2A_B_H2O is one of the 39.

## Search

skani 0.3.2 (`prFBA/bin/skani`) with step 1's own command (`mag_skani_hits.py search`):

`skani search -d <db> --ql <list> -o <tsv> -t <threads> -n 100 --min-af 0`

It is run against two databases:

* **gtdb_r232:** `~/Documents/gtdbtk_data/release232/skani/database`. This is GTDB-Tk r232's skani database, 199,923 species representatives. Its `index.db` and `metadata.tsv` md5s equal those of poplar's `/scratch1/afreiburger/kbdl_refs/gtdb_r232_skani`, which the clearinghouse capture used.
* **novel_reps:** `/mnt/warm/clearinghouse_db/novel_reps_skani`. This is a copy of poplar's `/scratch1/chenry/kbdl/skani_dbs/ad1c32979e1b4cc897c5f32631e2cc9e`, the clearinghouse's 78,132 `novel_all_representatives`. File sizes are checked on arrival: `markers.bin` 2,241,892,749 bytes, `sketches.db` 25,070,462,147, `index.db` 8,286,796.

Searches are cached by the sha256 of the query FASTA, so a final bin identical to its iteration-0 version is not searched again.

## The rule

**A qualifying hit** has ANI ≥ 83.0 and AF_query ≥ 15.0, in either database. This is step 1's abstention test (`refs._best_identity`, af_min 15; tiers 0.95/0.85/0.83 in `ANI_KNOBS`).

Each queried MAG falls into exactly one class:

* **A: a reference with a PATRIC genome.** At least one qualifying hit resolves to a BV-BRC genome id, in one of two ways:
  * a gtdb_r232 hit whose accession has a non-empty `bvbrc_genome_id` in step 1's map, `reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz`;
  * a novel_reps hit whose name is a numeric BV-BRC genome id.
* **B: a reference without a PATRIC genome.** It has qualifying hits, but none resolves as in A. Examples: a GTDB r232 accession missing from the r226 map, or a SPIRE, MGnify or AllTheBacteria representative. Neither route gives such a MAG a genome: step 1 builds only from BV-BRC PATRIC annotation, and B has no self-annotation under this request.
* **C: no reference in the clearinghouse.** No qualifying hit in either database. Only class C goes into the self-annotated database.

Each MAG also gets these columns, which are reported but play no part in the classes:

* its best qualifying hit (database, name, ANI, AF_query, AF_ref);
* that hit's tier (species ≥ 95, genus ≥ 85, family ≥ 83);
* whether any hit passes the clearinghouse contig rule (ANI ≥ 80, AF_query ≥ 50; `clearinghouse.py`).

Counts are reported three ways:

* all queried MAGs;
* the MAGs that pass the QC gate (`keep`, from the same iteration's QC);
* the high-quality ones (`hq`).

## The self-annotated database (class C)

1. **Genes:** Prodigal 2.6.3 `-p meta -g 11`, the salterns modelling recipe (`salterns/reassembly_2026/modelling_2026/rast_service`).
2. **Functions:** the RAST annotation service through ModelSEEDpy's `RastClient`, with the stages that client sends (`annotate_proteins_kmer_v2`, then `annotate_proteins_similarity` on hypotheticals only).
   * Proteins are sent under their md5, with no sample or bin names.
   * Functions are cached by protein md5.
3. **Per MAG:** a genome in the step-1 genome schema (`iter<k>/synth/<mag>.json`).
   * One feature per called gene, with its real location and protein.
   * Probability 1.0 for every feature.
   * `source` 'MAG self-annotation (RAST service)'; `n_references` 0.
   * CheckM2 completeness recorded with it.
   * This is the MAG's observed gene content, not a completed genome. A function missing from it may be missing from the MAG's bins, not from the organism.
4. **Database:**
   * the genomes;
   * a skani sketch database of the class-C bins;
   * their species clusters across samples. Clusters are greedy, in order of CheckM2 completeness − 5 × contamination, and join at ANI ≥ 95 with AF ≥ 50 in both directions. They are recorded, with no pooling across members.
5. **Where it is written:** only under `runs/novel_mag_db/`. Nothing is written into `cache/`, a run's `iter*/synth`, the pool manifests or any shared cache.

## Amendment 1 (2026-12-06, 12:03 PM CST, before any brute-force result)

1. **The search is brute force.**
   * skani 0.3.2 loads a lossy marker index when a call has more than 100 query files ("load index if > 100 query files or using the --qi option"). The wetland skani sweep measured that it loses hits (MicrobiomeNotebooks/wetland/kbdl_build/kbdl_skani_sweep.py, 2026-11-17).
   * Step 1 searches one sample's MAGs per call (at most 90 here), so it never used the index.
   * The first gtdb_r232 search (11:23–11:28 AM CST) sent all 491 queries in one call. It is superseded and kept as `search_cache.gtdb_r232.indexed_superseded`.
   * Every search now passes `--no-marker-index`.
   * Before this amendment I looked at a gtdb_r232-only split of the superseded search (237 with a qualifying hit, 254 without, no class A). That look did not change the rule.
2. **"The clearinghouse" means all of its genomes.** Andrew, 2026-12-06 ~12:00 PM CST: "i mean hit against the 5.7M clearinghouse, not just GTDB and the novel database".
   * The two representative databases are a first pass. A MAG with a qualifying hit there has a clearinghouse reference whatever the full search finds.
   * A MAG without one may still have a qualifying hit among the non-representative genomes. A representative stands for its species at 95% ANI, so a member can be up to about 5 ANI points closer to a MAG than its representative is.
   * The class of record therefore comes from a search against every clearinghouse genome. That is KBDL's 59,123 GenomeArchive objects, 1.49 TB on poplar: AllTheBacteria, SPIRE, GTDB, MGnify, BV-BRC and the smaller sets.
   * The full search uses the same thresholds and resolution for class A:
     * a qualifying hit has ANI ≥ 83 with the MAG's aligned fraction ≥ 15;
     * a GCA/GCF accession resolves through step 1's map;
     * a numeric id resolves as a BV-BRC genome.
   * The classes from the representative databases alone are reported as the first pass.

## Amendment 2 (2026-12-06, 12:32 PM CST, before any hit of the full search was read)

The full search started on poplar at 12:31 PM CST (`/scratch1/afreiburger/clearinghouse_full_2026-12-06`, tmux `ch_full`, `tools/clearinghouse_full_remote.py`). Nothing from its `hits/` had been read when this was written.

1. **Self-derived genomes are not references.** The 39 salterns metagenomes are public SRA runs (`salterns/reassembly_2026/manifest.tsv`: SRR5209942–…, BioProjects PRJNA365331–…, released 2017-01-27). Other groups have binned genomes from these same runs. Such a genome is our own data assembled again, not an independent reference.
   * How this was found (disclosed):
     * In the FM driver test (12:12 PM CST), KBDL's `kbasemag.Salterns.group_003` (earlier DASTool bins of SF2_C_D2) hit our MAGs at 99.97% ANI with AF 94.9.
     * In the first-pass gtdb_r232 hits (already seen; Amendment 1), ENA records the best hit of one MAG, GCA_964393495.1 (Bin Chicken `binchicken_co218_264`), as "assembled from the metagenomic runs SRR5209944,SRR5468419". SRR5209944 is R1_A_D2.
     * A provenance pass over all 91 GTDB accessions with a qualifying first-pass hit found that 47 cite at least one of the 39 salterns runs or BioSamples. By MAG: 75 of the 237 have an independent qualifying hit; 162 have only hits to self-derived genomes; 254 have none.
   * **Definition.** A clearinghouse genome is self-derived if any of these holds:
     * (a) it comes from a KBDL archive named `kbasemag.Salterns.*`;
     * (b) its INSDC BioSample record (ENA browser XML, or NCBI BioSample when ENA has none) names any of the 39 salterns SRA runs or BioSamples, in its description or its "sample derived from" attribute;
     * (c) for SPIRE, MGnify and other MAG catalogues without INSDC assembly records, its catalogue metadata gives a source sample or run that is one of the 39.

     The check runs on hit genomes only, with qualifying hits looked up first. A genome whose provenance cannot be found counts as independent, and the number of such genomes is reported.
   * **Classes**, with self-derived hits set aside:
     * A: an independent qualifying hit that resolves to a BV-BRC genome;
     * B: an independent qualifying hit, none of which resolves;
     * B-self: only self-derived qualifying hits;
     * C: no qualifying hit.
   * **Both readings are reported.** The rule as declared at 11:21 AM CST counts every hit, so B-self falls in B. The self-derived reading reports B-self as no independent reference.
   * **Which reading decides membership of the self-annotated database is Andrew's call.** Until he answers, `build` uses C only, as declared, and B-self is annotated too (RAST is cheap), so either answer can be built at once.
2. **Bare FASTA objects.** The 104 KBDL objects named `Ga<digits>_contigs.fna.gz` are single gzip FASTA files (JGI IMG assemblies), not tar archives. Each is searched as one genome (kind `bare_fasta`). One above 15 Mbp is a metagenome assembly, not a reference genome. Its hits are reported but do not count.
3. **Final bins.** The MAG database holds all 1,394 iteration-0 bins (`magdb_iter0_all`; manifest with sha256 in `runs/novel_mag_db/clearinghouse_full/`), not only the 491 abstained ones. Every genome that gives any skani row (skani's own ≥ ~80% ANI screen, any AF) is kept, gzipped, in `out/keep/`. The final-stage count searches each final abstained bin against the kept genomes plus the two representative databases.
   * A final bin made only of iteration-0 contigs of its sample cannot have a qualifying hit outside the kept set. A hit needs ≥ 15% of the bin aligned, and those contigs were searched inside their iteration-0 bins.
   * Residual risk, reported: contigs that were unbinned at iteration 0 and that a refined bin gained.
4. **Acceptance checks**, declared before the results:
   1. Every archive is in `done/`, or is listed in the report with its error (`failed/`, refused files).
   2. Genome totals by source are reported. The grand total should be about 5.7 M.
   3. Every qualifying forward gtdb_r232 hit of the 491 abstained MAGs must reappear among the full-search rows whose genome carries the same accession. It must have the same ANI within 0.5 points and the same MAG aligned fraction within 2 points. Misses are listed. They mean the archives lack that representative, or the turned-around search lost the hit.
   4. The positive control: the four `kbasemag.Salterns` archives must give hits.

## Amendment 3 (2026-12-24, 4:05 PM CST: function names of the self-annotated genomes)

Andrew, 2026-12-24 2:55 PM CST, answering "Replace the old names of the 335 MAGs?" (recommended with the names of the weaker k-mer step marked): "yes, definitely use the new names for the MAGs."

1. **Functions** (replaces the source in item 2 of the self-annotated database): RASTtk run locally in a rootless container on poplar, with no network (`annotate_proteins_kmer_v2`, then `annotate_proteins_kmer_v1` on the proteins kmer_v2 left blank; no similarity step), for the 761,546 proteins of the final bins. The 155,050 proteins of earlier bins keep their SEED-server names of 2026-12-06. `rast_service.json` records this, and `rast_functions_stage.tsv` names the step for each protein.
2. **Marked names:** a feature named only by `kmer_v1` (36,030 genes, 29,869 proteins) carries the warning `function_stage:kmer_v1` (feature and CDS), and the manifest counts them in `n_function_kmer_v1`. They are used like any other name; an analysis can leave them out by that warning.
3. **`source`** is now 'MAG self-annotation (RASTtk)'.
4. **`annotate`** no longer sends proteins missing from the table to SEED's public server unless asked (`--allow-public-server`). It also leaves `rast_service.json` alone when it has nothing to send.
5. **Effect** (`build --stage final --include-b-self`, 4:04 PM CST): the median share of named genes per genome rises from 0.6387 to 0.6736, and the named genes from 593,646 to 629,676. No gene lost its name, and 64 genes changed name (kmer_v2). Species clusters (210), KEEP (261) and HQ (120) are unchanged. The old table and database are kept in `runs/novel_mag_db/pre_localrasttk_2026-12-24/`.
6. **Not changed:** the 5,151 genes called with the wrong genetic code. The 15 KBDL archives staged for Chris hold the FASTA files only, so they are unaffected.
