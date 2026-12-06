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
