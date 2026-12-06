# Abstained MAGs against the clearinghouse: results (in progress)

The rule is in RULE.md, declared at 11:21 AM CST 2026-12-06, with amendments 1 (12:03 PM) and 2 (12:32 PM). Outputs are in `runs/novel_mag_db/`. Times are CST.

## Checks of the method

* **skani is symmetric for this use.** The full search turns the search around: the MAGs are the skani database and the clearinghouse genomes are the queries.
  * Test: 80 iteration-0 MAGs and 63 GTDB r232 references, searched both ways with `--no-marker-index` (`runs/novel_mag_db/evidence/symmetry/`).
  * Result: 155 pairs each way, the same 155 pairs. All 155 have equal ANI, equal MAG aligned fraction and equal reference aligned fraction.
  * Consequence: in the turned-around search, the MAG's aligned fraction is the row's `Align_fraction_ref`.
* **The skani marker index loses hits.** skani 0.3.2 loads a marker index for a call with more than 100 queries. The first gtdb_r232 search (491 queries in one call) found qualifying hits for 414 MAGs and 4,478 rows. The brute-force rerun found 421 MAGs and 5,692 rows. The A/B/C split did not change: B 237 / C 254 under the rule as declared.
* **Driver test** (`tools/clearinghouse_full_remote.py`, FM, 12:12–12:45 PM): 10 KBDL archives plus one bare FASTA.
  * gtdb, spire, spire_novel, mgnify, atb, bvbrc and kbasemag archives all ran, in plain tar, gzip, bzip2 and xz.
  * Streaming in chunks gave the same rows as whole-archive unpacking.
  * The positive control, `kbasemag.Salterns.group_003`, gave 64 rows. The best was 99.97% ANI with MAG AF 94.9: these are earlier bins of the same reads.
  * An empty MAG database now stops the driver. Before that guard, an empty database gave every archive 0 rows and recorded it as done.

## First pass: GTDB r232 species representatives only (iteration 0)

* **Queries:** 491 of the 1,394 iteration-0 MAGs, across 39 samples, are abstained (no reference ≥ 83% ANI with AF ≥ 15% in step 1). Of these, 347 pass the QC gate and 179 are high quality.
* **Provenance** (`provenance.tsv`; NCBI assembly → BioSample → ENA or NCBI record): 91 GTDB genomes have a qualifying hit. 47 of them cite one or more of the 39 salterns SRA runs or BioSamples. Examples:
  * Bin Chicken co-assemblies, e.g. GCA_964393495.1, "assembled from the metagenomic runs SRR5209944,SRR5468419" (SRR5209944 is R1_A_D2);
  * the Rubrivirga GCA_964634545.1, from R2_A_D1 and R2_B_D2.
  * The other 44 are independent. None is unknown.

| reading | MAGs | A | B | B-self | C |
|---|---|---|---|---|---|
| Amendment 2 (self-derived set aside) | all 491 | 0 | 75 | 162 | 254 |
| | KEEP 347 | 0 | 54 | 135 | 158 |
| | HQ 179 | 0 | 27 | 88 | 64 |
| as declared (every hit counts) | all 491 | 0 | 237 | (in B) | 254 |

* **No abstained MAG reaches a BV-BRC PATRIC genome** (class A = 0). None of the 91 accessions is in step 1's r226 → BV-BRC map.
* **Tiers of the best hit.** B-self hits are species tier (160 of 162): our own organisms, binned again by others. Independent B hits are mostly genus tier (58 of 75).
* **The first pass is not the count of record.** The full search over all 59,123 KBDL GenomeArchives (about 5.7 M genomes) can only move MAGs from C or B-self into B or A.

## Full search (running)

* **Where:** poplar `/scratch1/afreiburger/clearinghouse_full_2026-12-06`, tmux `ch_full`, nice 19, 16 workers × 2 threads.
* **Database:** all 1,394 iteration-0 MAGs, so the final-bin count can reuse the kept hit genomes.
* **Started** 12:31 PM. **Restarted** 12:45 PM with worker processes instead of threads: Python's tar streaming under one GIL had held the run to one core.
* **Acceptance checks:** RULE.md amendment 2, item 4.
