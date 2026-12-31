# Novel-MAG database rebuilt from the adopted runs (Q1 b): RESULT, 2026-12-31

Written 2026-12-31 at about 10:10 AM CST. The plan (`PLAN.md`) was declared on 12-30 at about 11:15 PM CST, before any
step ran. The new folder is `runs/novel_mag_db_adopted/`; the 12-08 folder `runs/novel_mag_db/` is unchanged (C5).

**Result.**
- **The new database holds 390 genomes:** 108 class C and 282 class B-self, from 37 of the 39 runs. 340 are QC-passing
  and 123 HQ. On 12-08 it held 335.
- **The adopted runs abstain on 553 MAGs** (475 QC-passing, 187 HQ), against 485 on 12-08.
- **The full clearinghouse search** of the 99 new MAGs that hold sequence the 12-06 search never saw **moved no class.**
- **The checks hold, with one exception.** C0, C1, C2, C3, C5 and C6 pass. C4 holds for proteins: none went to a public
  server. Its write clause fails as written: three places outside the two named ones were written, all of them new
  folders or temporary space (below).
- **No reader was switched.** Downstream readers stay on `runs/novel_mag_db`, as the plan says.

## Classes of the 553 abstained MAGs

Self-derived reading (B-self = MAGs whose only references are earlier bins of the same reads):

| Set | Abstained | A | B | B-self | C |
|---|---|---|---|---|---|
| All | 553 | 0 | 163 | 282 | 108 |
| QC-passing (KEEP) | 475 | 0 | 135 | 263 | 77 |
| HQ | 187 | 0 | 64 | 119 | 4 |
| 12-08, all (for comparison) | 485 | 0 | 150 | 258 | 77 |

- **Declared reading** (every qualifying hit counts): A 0, B 445, C 108.
- **What the full search changed:** it added qualifying hits to 63 of the 99 searched MAGs (independent ones to 19),
  changed the best qualifying reference of 2 and the best hit of any strength of 7. It changed no class, and nothing
  outside the 99.
- **Provenance:** 612 genomes give a qualifying hit: 439 are self-derived, 169 independent and 4 unknown (counted as
  independent).
  - 27 were looked up for this rebuild (22 before the full search, 5 after), sending public accession and catalog ids
    only.

**The class-A second reading** (reported only; it decides no membership):
- The rule is the 12-23 gap sweep's (`analysis/map67_2026-12-30/gap_sweep_2026-12-23/classA.py`): the clearinghouse
  RAST table matches the reference to a BV-BRC genome by accession, BioSample plus length, or identical sequence. That
  genome must have the same length and PATRIC CDS.
- **Control:** on the 12-08 folder the same code gives the sweep's 67 MAGs (52 QC-passing, 23 HQ), from 53 of 163
  references and 41 BV-BRC genomes.
- **On the 553:** 76 of the 163 class-B MAGs (63 QC-passing, 23 HQ) have an independent reference that BV-BRC has
  annotated and step 1's map misses.
  - These are 59 of 173 independent references, matching 46 BV-BRC genomes: 43 by BioSample plus length, 3 by
    accession and 13 by identical sequence.

## The new database (classes C and B-self)

Computed as the paper's current numbers were. **Control:** the same code on the 12-08 database reproduces every number
of the paper's two paragraphs.

| | 12-08 (paper) | Adopted runs |
|---|---|---|
| Genomes (runs) | 335 (37) | 390 (37) |
| QC-passing / HQ | 261 / 120 | 340 / 123 |
| Median CheckM2 completeness; total size | 83.8%; 888 Mbp | 79.0%; 997 Mbp |
| Class C: genomes, median completeness, size | 77, 66.0%, 184 Mbp | 108, 65.2%, 249 Mbp (77 QC-passing, 4 HQ) |
| Class B-self: genomes, median completeness | 258, 90.1% | 282, 88.3% |
| Species clusters (with a QC-passing member; in 2 or more runs) | 210 (155; 51) | 249 (205; 56) |
| Clusters joining a C and a B-self member | 0 | 0 |
| Called genes | 929,755 | 1,061,951 |
| Function not labeled hypothetical / labeled hypothetical / none | 47.5% / 20.2% / 32.3% | 47.9% / 19.8% / 32.3% |
| Median genome, function not labeled hypothetical | 45.8% | 46.0% |
| Genes named only by the kmer_v1 step | 36,030 (3.9%) | 42,009 (4.0%) |
| GTDB-Tk: bacterial / archaeal | 304 / 31 | 357 / 33 (4 of the bacterial unplaced) |
| Deepest rank: species / genus / family / order / class | 128 / 144 / 41 / 18 / 4 | 144 / 167 / 51 / 19 / 5 |
| Species calls (all B-self); distinct GTDB species | 128; 38 | 144; 42 |
| Class C, deepest rank: genus / family / order / class / none | 55 / 9 / 9 / 4 / 0 | 74 / 16 / 10 / 5 / 3 |
| Contigs of code-11 genomes read with code 4 (genomes) | 1,051 (89) | 1,472 (110) |
| The one code-4 genome: contigs read with code 11 | 34 of 107 | 34 of 107 (the same genome) |
| Genes on contigs read with the other code | 5,151 (0.6%) | 6,537 (0.6%) |

- **Four new members are unplaced.** GTDB-Tk reports "Unclassified Bacteria": its alignments hold 0.2 to 5.3% of the
  amino acids it needs. Three are class C.
  - The build wrote that string as the genome's domain. That was fixed before the final build: `build_genome` now
    reads it as domain Bacteria with no lower ranks, with a test.
- **Function names:**
  - The 916,596 names already in the 12-08 table are copied unchanged.
  - The 203,404 new proteins of the 128 new MAGs were named by the local RASTtk container on poplar (offline, rootless
    podman): 101,971 named (9,135 of them only by kmer_v1), 34,198 hypothetical and 67,235 blank.
  - `novel-db annotate` then found every member protein in the table and sent nothing.

## Criteria (PLAN.md)

| | Result | Record |
|---|---|---|
| C0 inputs | pass: 553 queries in 39 runs; 425 carried, 128 new | `final/queries.tsv`, `final/adopted.json` |
| C1 carried classes | pass: all 425 keep their 12-08 class in both readings | checked after the final classify |
| C2 old members kept | pass: 289 of 335 keep their genome id; features, CDSs, proteins, names and taxonomy equal | `evidence/checks_c2_c5/` |
| C3 old members out | pass: 46 (29 withdrawn, 17 trimmed by the refine-first merge); none is a member | `c3_old_members_out.tsv` |
| C4 proteins | pass: none to a public server | `rast_service.json`, `annotate_final.log` |
| C4 writes | **fails as written** (below) | |
| C5 old folder | pass: tree hash unchanged (8,276 entries); `adopted verify` passes (39 runs, 1,316 / 514 / 7 / 0) | `old_tree_after.tsv.gz` |
| C6 K0 | pass: all 11,013 kept-genome ids and all 9,829 full-search ids are in `refs_archive.tsv` | |
| C6 K1 | pass: 44 excluded bare-FASTA genomes, no MAG with a qualifying hit to one; the new search's 7 bare FASTA with rows are all over 15 Mbp and were already excluded on 12-06 | `refs_excluded.tsv` (unchanged) |
| C6 K2 | pass: 425 of 425 carried keep caches give the same qualifying hits | `k2_keep.json` |
| C6 item 4 | pass: 59,123 of 59,123 archives done, 0 failed; 5,824,533 genomes; 48 of 48 forward GTDB hits reappear; all 4 Salterns archives give hits | `evidence/full_checks_q1/checks.json` |

- **C2, other differences:** two members lost their QC-passing flag: `SF2_C_H2O__metabat2.bin.058` and
  `SF2_B_H2O__maxbin2.Bin.006`.
  - Their CheckM2 values are unchanged, but their CheckM1 completeness is 15.4% and 18.6%, under the 30% CheckM1 keep
    floor of 2026-12-24, which the adopted runs apply.
  - No other field differs.
- **C4, writes:** the plan named the new folder and poplar scratch. These were also written:
  - `/mnt/warm/clearinghouse_full_2026-12-30_adopted/`: the FM copy of the full search's outputs (6.7 GB, new; the
    12-06 search has its copy beside it);
  - `/mnt/hot/novel_db_adopted_gtdbtk_scratch/`: GTDB-Tk's scratch folder (new; empty at the end, removed);
  - the scripts and records in this folder.
  - No existing data folder was written; C5 checks the old one.

## What ran

- **12-30, FM:** collect (C0), residual (99 of the 128 new MAGs hold 146,082,960 bp in contigs that none of the 1,394
  iteration-0 bins held), skani against `gtdb_r232` and `novel_reps` (11:35 to 11:38 PM), search-keep of all 553
  (done 11:47 PM), K2.
- **Poplar:**
  - local RASTtk on the 203,404 new proteins (4 containers, 11:50 to 11:51 PM);
  - the full search of the 99 against all 59,123 KBDL archives (16 workers × 2 threads, nice 19), 4:19 to 9:24 AM CST
    on 12-31;
  - bare-FASTA lengths counted where the kept copies live.
- **FM, 12-31:** GTDB-Tk 2.8.0 (r232) on the 128 new MAGs (12:06 to 2:11 AM), then ingest and checks, provenance,
  classify, the class-A reading, the GTDB-Tk merge, annotate, build and the checks (9:38 to 10:03 AM).
- **CPU only:** skani, Prodigal, GTDB-Tk's tools and RASTtk have no GPU path in our stack. Nothing ran on FF: the
  databases these steps read are on FM and poplar.

## What comes next

- The paper's lines on the 485 abstained MAGs and on the 335 genomes can move to these numbers. That is the paper
  session's edit; the numbers and their record paths are above.
- The KBase addendum (Q2) may start: the plan gates it on C1 to C6, which hold, apart from C4's write clause, which
  touches no data.
- Switching downstream readers to the new folder was not decided here.

## Files

- **Here:** `PLAN.md`, the scripts (`stage_full.py`, `copy_caches.py`, `copy_records.py`, `k2_keep.py`,
  `prep_annot.py`, `build_need_run.py`, `add_names.py`, `ingest_full.py`, `class_a2.py`, `gtdbtk_merge.py`,
  `checks.py`, `db_stats.py`, `tree_hash.py`, `residual.py`), `residual.{tsv,json}`, and `evidence/` (copies of the
  check records).
- **In `runs/novel_mag_db_adopted/` (not in git):**
  - `final/classes.tsv`, `final/summary.json`;
  - `final/provisional_before_full_search/`, the classes before the full search;
  - `db/manifest.tsv`, `db/genomes/`, `db/skani/`, `db/build.final.json`;
  - `evidence/` with `full_checks_q1`, `class_a2`, `checks_c2_c5` and `db_stats`;
  - `ingest_clearinghouse_all.json`, `gtdbtk/merge.json`.
