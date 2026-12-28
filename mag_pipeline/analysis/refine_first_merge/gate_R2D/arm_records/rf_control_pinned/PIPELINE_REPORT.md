# Pipeline report: R2_restored_D_shore.rf_control_pinned

Run directory `/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control_pinned`; written 2026-12-27 10:55:44 CST.

| stage | status | exit | started | wall | peak RSS | log |
|---|---|---|---|---|---|---|
| refine | done |  |  |  |  | `../R2_restored_D_shore.rf_control/merge.json` |
| checkm1-final | done |  |  |  |  | `../R2_restored_D_shore.rf_control/merge.json` |
| checkm1-fixed | done |  |  |  |  | `../R2_restored_D_shore.rf_control/merge.json` |
| recruit | done | 0 | 2026-12-26 23:17:56 CST | 0.9 min | 4.23 GB | `../R2_restored_D_shore.rf_control/logs/recruit.log` |
| recruit-qc | done | 0 | 2026-12-26 23:18:50 CST | 23.3 min | 9.5 GB | `../R2_restored_D_shore.rf_control/logs/recruit-qc.log` |
| fragments | done | 0 | 2026-12-27 08:32:41 CST | 27.5 min | 37.01 GB | `logs/fragments.log` |
| cluster | done | 0 | 2026-12-27 09:07:53 CST | 64.8 min | 47.12 GB | `logs/cluster.log` |
| greedy | done | 0 | 2026-12-27 10:12:44 CST | 14.6 min | 8.08 GB | `logs/greedy.log` |
| cluster-pool | done | 0 | 2026-12-27 10:27:18 CST | 19.7 min | 8.84 GB | `logs/cluster-pool.log` |
| clearinghouse | done | 0 | 2026-12-27 10:47:02 CST | 8.7 min | 11.05 GB | `logs/clearinghouse.log` |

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
* `created`: 2026-12-27 09:00:13 CST
* `run_dir`: /home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_control_pinned
* `sample`: R2_restored_D_shore
* `pilot`: True
* `floor_source`: panel_length_study
* `transfer_assumption`: L* is measured against the 9,997-genome panel and applied against GTDB r226 (E2) and REFDB (E1), whose reference density differs (DESIGN.md 8.1)

## Step 8: top hits (`clusters/work/tophits.json`)

* `stage`: tophits
* `fingerprint`: 79ba473ffcf11b53
* `finished`: 2026-12-27 10:12:42 CST
* `seconds`: 462.2

## Greedy cover and genus fold (`greedy/summary.json`)

* `stage`: greedy:format
* `key`: 834e5adee94f9b94
* `version`: 3
* `finished`: 2026-12-27 10:27:18 CST
* `sample`: R2_restored_D_shore
* `calibration`: uncalibrated
* `object_status`: deferred

## Pool: cluster genomes QC'd as MAGs (`pool/manifest.json`)

(no top-level numbers; see the file)

## Clearinghouse: step 8's no-hits (`clearinghouse/summary.json`)

* `stage`: clearinghouse summary
* `created`: 2026-12-27 10:55:42 CST
* `sample`: R2_restored_D_shore
