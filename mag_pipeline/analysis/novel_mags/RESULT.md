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

## Second pass: GTDB r232 plus novel_reps (iteration 0, 4:09 PM)

* **novel_reps** is the KBDL clearinghouse's representative set of genomes outside GTDB (SPIRE and MGnify species representatives). Its search finished at 1:10 PM.
* **Provenance of the 136 novel_reps genomes with a qualifying hit** (128 SPIRE MAGs, 8 MGnify genomes):
  * SPIRE: the MAG's `derived_from_sample` (SPIRE v1 genome metadata) is a BioSample. **106 of the 128 were binned from our own 39 BioSamples**, so SPIRE re-binned these salterns runs, as Bin Chicken did. The other 22 are independent.
  * MGnify: the genome's ENA sample (MGnify API). All 8 are independent: MAG BioSamples of a 2021 Danish coastal study, derived from ERS samples that are not ours.
  * Over both databases, 227 hit genomes: 153 self-derived, 74 independent, 0 unknown.

| reading | MAGs | A | B | B-self | C |
|---|---|---|---|---|---|
| Amendment 2 (self-derived set aside) | all 491 | 0 | 138 | 245 | 108 |
| | KEEP 347 | 0 | 102 | 197 | 48 |
| | HQ 179 | 0 | 57 | 116 | 6 |
| as declared (every hit counts) | all 491 | 0 | 383 | (in B) | 108 |
| | KEEP 347 | 0 | 299 | (in B) | 48 |
| | HQ 179 | 0 | 173 | (in B) | 6 |

* **What moved from the first pass:** 116 MAGs went from C to B-self (a SPIRE re-binning of our samples), 30 from C to B, and 33 from B-self to B (an independent hit in novel_reps).
* **Tiers of the best independent hit (B):** species 60, genus 78.
* **Class C:** 108 MAGs, of which 48 pass the QC gate and 6 are high quality (median size 2.4 Mbp).
  * 19 have no hit at all.
  * 84 have a hit at ≥ 83% ANI (median 97.8%) that covers under 15% of the MAG: the median is 1.2% of the MAG, the 90th percentile 6.7%. Most of each of these MAGs aligns to no reference; a small part, such as a few contigs, is near-identical to one.
* **Disclosure: neighbouring salt ponds among the independent hits** (`analysis/novel_mags/indep_check.py`, output `runs/novel_mag_db/evidence/indep/`).
  * Of the 74 genomes counted as independent, 10 are SPIRE MAGs binned from JGI samples of other South San Francisco Bay salt ponds: Alviso pond A23 and Eden Landing pond 1C (BioProjects PRJNA337743, PRJNA336780, PRJNA366476 and PRJNA366548; not our 39 BioSamples, runs or BioProjects).
  * 33 of the 138 class-B MAGs (14 HQ) have only such hits as their independent hits, and 12 more have some.
  * None of the 74 cites our BioProjects, IMG or GOLD ids. 64 are from elsewhere or carry no location (39 have no geo_loc_name).
  * The declared rule counts these hits as independent, and that reading stands. Reading them as self-derived would move up to 33 MAGs from B to B-self and none into C.
* Copies: `iter0/classes.gtdb_r232+novel_reps.tsv`, `iter0/summary.gtdb_r232+novel_reps.json`.

## Full search (running)

* **Where:** poplar `/scratch1/afreiburger/clearinghouse_full_2026-12-06`, tmux `ch_full`, nice 19, 16 workers × 2 threads.
* **Database:** all 1,394 iteration-0 MAGs, so the final-bin count can reuse the kept hit genomes.
* **Started** 12:31 PM. **Restarted** 12:45 PM with worker processes instead of threads: Python's tar streaming under one GIL had held the run to one core.
* **Acceptance checks:** RULE.md amendment 2, item 4.
* **Progress at 4:13 PM:** 8,410 archives and 852,502 genomes done, 0 failed; 16 workers at 99% use.
  * A cost fit over the 8,193 archives done since the 1:20 PM restart: 6.8 s per archive + 19.8 s per unpacked GB + 0.06 s per genome, per worker.
  * Non-ATB rest (22,661 archives): about 4.4 h, so about 8:40 PM.
  * ATB (28,051 archives, 162 GB packed, no archive done yet): about 11 h if it unpacks to 13 TB (2.8 M genomes, which matches the 5.7 M total), 14 h at 18 TB. That is about 7:30 to 10:30 AM Monday 2026-12-07. The first ATB hour will show the real rate.
* **Progress at 10:16 PM:** 49,879 of 59,123 archives and 4,911,623 genomes done, 0 failed; 359,369 hit rows; 58,148 hit genomes kept.
  * The non-ATB archives all finished at 7:32 PM, earlier than the 8:40 PM estimate.
  * ATB in the last hour: 7,525 archives, 747,883 genomes and 3.37 TB unpacked (7.6 worker-seconds per archive). That is about 2.6 times faster per archive than the cost fit predicted.
  * ATB so far: 18,809 archives, 1.87 M genomes, 9.1 TB unpacked.
  * Remaining: 9,244 ATB archives (18.1 GB packed, about 0.9 M genomes), about 1.2 h at this rate. **The search should finish around 11:30 PM on 2026-12-06**, well before Monday's FM power-supply window, so the copy back has the poplar ControlMaster.
  * Total at the end: about 5.8 M genomes.
