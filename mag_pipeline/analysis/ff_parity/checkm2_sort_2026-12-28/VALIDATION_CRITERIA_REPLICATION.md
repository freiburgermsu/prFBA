# CheckM2 parity, replication on a second sample: criteria (declared before it ran)

Written 2026-12-28 at 9:53 PM CST by the MAG pipeline session, before any arm of this replication ran.

## Why a second test

In the first test (`VALIDATION_CRITERIA.md`, result in `RESULT.md`), criteria 1 to 3 failed as declared. "Equal" was declared as byte-equal `quality_report.tsv`, and every compared pair differed only in row order.

CheckM2's row order follows the order in which its worker processes return results, so it is not reproducible even on one machine. Two stock runs on FM, on the same file system, hold the same rows in different orders: `.rf_merged` and `.rf_splitcheck` of the gate sample.

The pipeline reads the report by Name (`qc.parse_checkm2`), so row order never reaches its tables. The first test's verdict stands as declared. This replication tests the same recipe on new data, with "equal" defined before the run as below.

## Input and arms

- **Input.** R2A_C_D2's pool bins, `/mnt/hot/magp_rf/R2A_C_D2.rf_merged/pool/cluster_bins`: 4,011 bins, 17 DIAMOND chunks. That lane ran on FM (stock CheckM2) and finished at 7:57 PM. The input is read in place on FM and copied to FF outside `fm_mirror`'s run and cache paths.
- **Recipe.** Every directory listing sorted (`checkm2_sorted.py`), plus `TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2`.
- **Command.** `run_arm.sh`, the same as the first test and the pipeline's `qc.run_checkm2`: 8 threads, `--allmodels`. CPU only, as CheckM2 has no GPU path.
- **Arms:**

| Arm | Machine | Output file system | Recipe |
|---|---|---|---|
| R1 | FM | /mnt/hot | yes |
| R2 | FM | / | yes |
| R3 | FF | / (FF) | yes |

## Criteria

"Equal" means the same set of rows: the lines of `quality_report.tsv` as text, header included, compared as sorted lists, so every value of every bin must match exactly. Bytes and row order are not compared.

- **R-L:** R1 equals R2, and their DIAMOND chunk files (`DIAMOND_RESULTS_n.tsv`) are byte-equal, chunk by chunk.
- **R-C:** R3 equals R1, and their DIAMOND chunk files are byte-equal, chunk by chunk.

The recipe is called machine-independent on this sample only if both pass.

**Descriptive:**
- R1 against the lane's stock report (`R2A_C_D2.rf_merged/pool/qc/checkm2/out`, production's settings on FM): bins changed, the largest change, and pool-threshold crossings (KEEP is completeness >= 50 and contamination < 10; HQ is >= 90 and < 5).
- The time each arm took.

## Guards

Same as the first test: one arm at a time per machine. FM starts an arm only with at least 40 GB available; FF only with at least 75 GB. The raw outputs are deleted after the result; the reports and chunk lists are kept here.
