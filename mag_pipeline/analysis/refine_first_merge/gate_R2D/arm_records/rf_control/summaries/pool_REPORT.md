# Cluster genomes QC'd as MAGs: R2_restored_D_shore.rf_control

Created 2026-12-27 02:57:09 CST by `python -m mag_pipeline cluster-pool` (decision 8, 2026-12-05).

A cluster genome has no sequence of its own, so the MAG filters (CheckM2 completeness >= 50 and contamination < 10 with GUNC pass; HQ >= 90 / < 5) are applied to its member contigs, one bin per cluster. Read-only clusters cannot be scored.

* Built cluster genomes: 6,836; outcomes: POOLED_HQ 0, POOLED_MQ 2, FAILED_QC 3,179, NOT_ASSESSABLE 3,655.
* On a MAG's reference (flagged): 0; outcomes: POOLED_HQ 0, POOLED_MQ 0, FAILED_QC 0, NOT_ASSESSABLE 0.
* Pool: 27 KEEP MAGs (13 HQ) of 38, plus 2 cluster genomes (0 HQ; 0 flagged on a MAG's reference; 0 built from exactly a MAG's reference set).

## Pooled cluster genomes

| cluster | tier | member contigs | contig Mbp | read pairs | CheckM2 compl. | contam. | model | GUNC | outcome | flags |
|---|---|---|---|---|---|---|---|---|---|---|
| R2_restored_D_shore__greedy.0009 | genus | 128 | 3.52 | 10,993 | 89.2 | 4.91 | general | True | POOLED_MQ | – |
| R2_restored_D_shore__greedy.0003 | genus | 296 | 1.95 | 22,313 | 56.6 | 5.58 | general | True | POOLED_MQ | – |

## Largest cluster bins that failed

| cluster | tier | member contigs | contig Mbp | CheckM2 compl. | contam. | GUNC | on a MAG's reference |
|---|---|---|---|---|---|---|---|
| R2_restored_D_shore__greedy.0102 | genus | 113 | 3.70 | 86.71 | 22.2 | True | – |
| R2_restored_D_shore__greedy.2455 | genus | 61 | 1.67 | 36.59 | 3.98 | True | – |
| R2_restored_D_shore__greedy.0345 | genus | 36 | 0.99 | 31.92 | 0.23 | True | – |
| R2_restored_D_shore__greedy.0052 | genus | 254 | 0.82 | 31.96 | 0.54 | True | – |
| R2_restored_D_shore__greedy.0101 | genus | 185 | 0.75 | 27.38 | 0.73 | True | – |
| R2_restored_D_shore__greedy.6646 | genus | 231 | 0.70 | 13.42 | 0.22 | True | – |
| R2_restored_D_shore__greedy.0023 | genus | 247 | 0.55 | 17.0 | 0.22 | True | – |
| R2_restored_D_shore__greedy.0051 | genus | 271 | 0.54 | 10.76 | 0.0 | True | – |
| R2_restored_D_shore__greedy.0024 | genus | 133 | 0.54 | 20.53 | 0.99 | True | – |
| R2_restored_D_shore__greedy.0015 | species | 120 | 0.49 | 8.75 | 0.39 | True | – |

Caveats: a cluster bin holds the unbinned contigs whose top hits clustered together; it is not a binned genome, and its reads are not in it. A pooled cluster on a MAG's reference is the MAG's species or kin; with `same_references_as` its genome object carries the same functions as that MAG's.
