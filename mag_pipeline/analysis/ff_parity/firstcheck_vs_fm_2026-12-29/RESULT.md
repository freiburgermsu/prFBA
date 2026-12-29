# FF's first-trial copies against FM's finished runs: result

MAG pipeline session, 2026-12-29, 3:55 AM to 12:35 PM CST.

## What was compared

On 2026-12-28 the first FF trial ran two samples on FF, R2_restored_H2O (9:54 AM) and R2_B_H2O (11:04 AM). Each ran from step 6 up to the local clearinghouse stage. Neither was brought back to FM, because the trial was not validated, and both samples were kept off FF afterwards (`skip_rows`). FM's queue then ran both samples in full, finishing at 5:13 AM and 6:38 AM on 12-29.

That gives two runs of the same sample on two machines. Both used the same code: the snapshot `code_snapshots/rf_2026-12-28` (in both lane.env files), and pin lines equal over all 8 pinned files.

FF's copies, run folder and step-8 folder, were copied to a scratch folder on FM. Their links to the step-8 folders were pointed at the copies. The runs were then compared with `refine_first_merge/compare_runs.py`, the tool behind the earlier FF check verdicts.
- It compares every table as a multiset of rows, after dropping columns that name paths or times.
- It compares the gzipped PAF and TSV tables line by line.
- It compares step 7's genome files key by key: by sha256, then again with the converter's header fields masked.

All of this ran on the CPU (table comparison only; FM's GPU was idle).

## Result

| Stage | R2_restored_H2O | R2_B_H2O |
|---|---|---|
| Recruit (step 6): contig assignments, gated membership, call evidence, read assignments | equal (8,150,470 reads) | equal (8,853,243 reads) |
| Step 7: fragment pool, E1 and E2 hits, routing | equal | equal |
| Step 7 genomes | 97 keys: 86 byte-equal, 11 equal with the header masked, 0 content differs | 805 keys: 799 byte-equal, 6 equal with the header masked, 0 content differs |
| Step 8: contig map, targets | equal | equal |
| Greedy: MAG credit, clusters, map, fragment clusters, A1 and B1 | equal | equal |
| Pool QC (`pool/cluster_qc.tsv`) | equal (1,627 rows) | 2 of 1,336 rows differ (below) |
| Genus fold | equal | equal |
| Read profile, read taxonomy | equal | equal |
| Clearinghouse contig calls | not on FF (the FF part ends before the poplar search) | not on FF |

- **The masked-equal genome keys** are new step-7 builds, not genomes linked from production. They differ in no domain, scientific name or taxonomy, which points to the provenance record's key order. That order follows PYTHONHASHSEED, as shown in the 12-28 header pass.
- **The two pool QC rows** keep the same outcome, keep and HQ values on both machines:
  - `R2_B_H2O__greedy.0017`: CheckM2 completeness 16.54 on FM and 16.55 on FF. FAILED_QC on both.
  - `R2_B_H2O__greedy.0308`: GUNC CSS 0.43 on FM and 0.42 on FF. FAILED_QC on both.

FF ran these copies with stock CheckM2, before any of the three fixes (sorted listing, TensorFlow switches, L3 pin). So the CheckM2 row is the known FM/FF difference.

**The GUNC row is new.** No GUNC difference had been seen before. GUNC runs its own DIAMOND search, so the same L3-dependent algorithm choice may be the cause. That is untested, and nothing else here distinguishes it from another cause.

## What this means

- Apart from these two rows, FF reproduces FM in every table from step 6 to the read profile, on two samples and with the same code. Step 7 is equal on both, so no new reason against FF appears here.
- The CheckM2 fixes planned for after the lanes should be checked against GUNC as well. If the pin goes into `qc.run_checkm2`, a GUNC test on one FF sample shows whether GUNC needs the same pin.
- No outcome (pooled, keep, HQ) differed in either sample.

## Records

- `compare_R2_restored_H2O.json`, `compare_R2_B_H2O.json`: `compare_runs.py` output, with A = FM's run and B = FF's copy.
- FF's copies are still on FF (`~/fm_mirror`), kept with the other check copies until the FF lessons are in the manuscript and slides. The FM scratch copy (`/mnt/hot/magp_ffcmp_2026-12-29`, 22 GB) is deleted after this record.
