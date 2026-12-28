# Pipeline report: R2_restored_D_shore.rf_control

Run directory `/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control`; written 2026-12-27 03:05:53 CST.

| stage | status | exit | started | wall | peak RSS | log |
|---|---|---|---|---|---|---|
| refine | done |  |  |  |  | `merge.json` |
| checkm1-final | done |  |  |  |  | `merge.json` |
| checkm1-fixed | done |  |  |  |  | `merge.json` |
| recruit | done | 0 | 2026-12-26 23:17:56 CST | 0.9 min | 4.23 GB | `logs/recruit.log` |
| recruit-qc | done | 0 | 2026-12-26 23:18:50 CST | 23.3 min | 9.5 GB | `logs/recruit-qc.log` |
| fragments | done | 0 | 2026-12-27 00:48:30 CST | 27.9 min | 37.06 GB | `logs/fragments.log` |
| cluster | done | 0 | 2026-12-27 01:16:23 CST | 65.8 min | 53.67 GB | `logs/cluster.log` |
| greedy | done | 0 | 2026-12-27 02:22:13 CST | 14.8 min | 8.12 GB | `logs/greedy.log` |
| cluster-pool | done | 0 | 2026-12-27 02:37:02 CST | 20.1 min | 8.91 GB | `logs/cluster-pool.log` |
| clearinghouse | done | 0 | 2026-12-27 02:57:10 CST | 8.7 min | 11.05 GB | `logs/clearinghouse.log` |

## Steps 1-5: refinement (`final/REPORT.md`)

38 MAGs; KEEP 26 -> 27, HQ 12 -> 13; 2.38 Mbp removed; statuses ABSTAINED_NO_CHANGE 4, CONVERGED 31, FROZEN_QC 1, MINORITY_ANCHOR 2.

## Step 6: recruitment (`recruit/summary.json`)

* `stage`: mag_pipeline step 6 (recruit)
* `created`: 2026-12-26 23:18:48 CST
* `run_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control
* `sample`: R2_restored_D_shore
* `bins_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control/final/bins
* `out_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control/recruit
* `pool`: unbinned_assembly_contigs
* `db_key`: c5ce45db34d2174eb486d7248c000ca265fb3162e32d3f0a2ddef55e2e3d55ea

## Step 6: recruitment gate (`recruit/qc/gate.json`)

* `created`: 2026-12-26 23:42:05 CST
* `note`: prev = final MAG (accepted refine version), new = MAG + recruited contigs
* `membership_gated_sha256`: 9be3ce022a6fa37d9f7051b2ef69a97858d2b0c9d608ac8335c0fae8618aca57

## Step 7: fragments (`fragments/summary.json`)

* `stage`: mag_pipeline step 7 (fragments)
* `created`: 2026-12-27 01:16:22 CST
* `run_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control
* `sample`: R2_restored_D_shore
* `pilot`: False
* `floor_source`: panel_length_study
* `transfer_assumption`: L* is measured against the 9,997-genome panel and applied against GTDB r226 (E2) and REFDB (E1), whose reference density differs (DESIGN.md 8.1)

## Step 8: top hits (`clusters/work/tophits.json`)

* `stage`: tophits
* `fingerprint`: 5089d6e7b9684c71
* `finished`: 2026-12-27 02:22:12 CST
* `seconds`: 467.4

## Greedy cover and genus fold (`greedy/summary.json`)

* `stage`: greedy:format
* `key`: 419505ab7a4378b6
* `version`: 3
* `finished`: 2026-12-27 02:37:02 CST
* `sample`: R2_restored_D_shore
* `calibration`: uncalibrated
* `object_status`: deferred

## Pool: cluster genomes QC'd as MAGs (`pool/manifest.json`)

(no top-level numbers; see the file)

## Clearinghouse: step 8's no-hits (`clearinghouse/summary.json`)

* `stage`: clearinghouse summary
* `created`: 2026-12-27 03:05:51 CST
* `sample`: R2_restored_D_shore
