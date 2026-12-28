# Pipeline report: R2_restored_D_shore.rf_pinned_reuse

Run directory `/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_pinned_reuse`; written 2026-12-27 11:38:46 CST.

| stage | status | exit | started | wall | peak RSS | log |
|---|---|---|---|---|---|---|
| refine | done |  |  |  |  | `../R2_restored_D_shore.rf/merge.json` |
| checkm1-final | done |  |  |  |  | `../R2_restored_D_shore.rf/merge.json` |
| checkm1-fixed | done |  |  |  |  | `../R2_restored_D_shore.rf/merge.json` |
| recruit | done | 0 | 2026-12-26 23:44:17 CST | 0.6 min | 3.82 GB | `../R2_restored_D_shore.rf/logs/recruit.log` |
| recruit-qc | done | 0 | 2026-12-26 23:44:55 CST | 16.7 min | 9.45 GB | `../R2_restored_D_shore.rf/logs/recruit-qc.log` |
| fragments | done | 0 | 2026-12-27 11:18:40 CST | 20.1 min | 36.06 GB | `logs/fragments.log` |
| cluster | not run | | | | | |
| greedy | not run | | | | | |
| cluster-pool | not run | | | | | |
| clearinghouse | not run | | | | | |

## Steps 1-5: refinement (`final/REPORT.md`)

41 MAGs; KEEP 31 -> 32, HQ 13 -> 14; 1.69 Mbp removed; statuses ABSTAINED_NO_CHANGE 10, CONVERGED 28, FROZEN_QC 1, MINORITY_ANCHOR 2.

## Step 6: recruitment (`recruit/summary.json`)

* `stage`: mag_pipeline step 6 (recruit)
* `created`: 2026-12-26 23:44:54 CST
* `run_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf
* `sample`: R2_restored_D_shore
* `bins_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf/final/bins
* `out_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf/recruit
* `pool`: unbinned_assembly_contigs
* `db_key`: 8731ee4fd00961e58ff54a69ea4d90bdf8c536b2bd9d18430a07feec3a258e25

## Step 6: recruitment gate (`recruit/qc/gate.json`)

* `created`: 2026-12-27 00:01:38 CST
* `note`: prev = final MAG (accepted refine version), new = MAG + recruited contigs
* `membership_gated_sha256`: fb3ad3b3b34e33e4589ff59a0f2313357fe11b77143fb17aa0b676da83a8e3a9

## Step 7: fragments (`fragments/summary.json`)

* `stage`: mag_pipeline step 7 (fragments)
* `created`: 2026-12-27 11:38:45 CST
* `run_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_pinned_reuse
* `sample`: R2_restored_D_shore
* `pilot`: True
* `floor_source`: panel_length_study
* `transfer_assumption`: L* is measured against the 9,997-genome panel and applied against GTDB r226 (E2) and REFDB (E1), whose reference density differs (DESIGN.md 8.1)

## Step 8: top hits (`clusters/work/tophits.json`)

(not yet written)

## Greedy cover and genus fold (`greedy/summary.json`)

(not yet written)

## Pool: cluster genomes QC'd as MAGs (`pool/manifest.json`)

(not yet written)

## Clearinghouse: step 8's no-hits (`clearinghouse/summary.json`)

(not yet written)
