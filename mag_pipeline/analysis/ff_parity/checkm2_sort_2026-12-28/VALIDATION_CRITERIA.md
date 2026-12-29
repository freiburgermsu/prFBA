# CheckM2 parity test between FM and FF: criteria (declared before any arm ran)

Written 2026-12-28 at 9:21 PM CST by the MAG pipeline session, before any arm of this test ran.
Pre-registration rule: the criteria below are not changed after a result. If one fails, the failure is reported as is.

## Why

CheckM2 is the only stage of the refine-first lanes that FF cannot reproduce. It is why the FF split keeps CheckM2 and GUNC on FM (`analysis/refine_first_merge/FF_CHECK_RESULT.md`). Andrew wants FF used as much as FM for the jobs coming its way (2026-12-28, about 8:55 PM CST). So this tests whether a fixed recipe makes CheckM2 machine-independent.

There are two suspected causes:
- **Listing order.** CheckM2 1.1.0 lists its protein files with `os.listdir` (`checkm2/fileManager.py:182`). The order depends on the file system. It then runs DIAMOND with `--max-target-seqs 1` on chunks of 250 genomes, taken in that order.
- **CPU path.** In the 1:56 PM test, 10 clusters run alone gave one value 0.01 apart. On FF's Zen 4, TensorFlow 2.17 turns on its oneDNN custom operations by default ("oneDNN custom operations are on"; oneDNN at AVX-512). On FM's Zen 2 it does not, and oneDNN runs at AVX2. This was checked at 9:19 PM with `ONEDNN_VERBOSE=1`.

Recipe under test: sort every directory listing (`checkm2_sorted.py`), and on both machines set `TF_ENABLE_ONEDNN_OPTS=0` and `ONEDNN_MAX_CPU_ISA=AVX2`.

## Input and setup (checked before the arms)

- **Input.** The gate sample's pool bins: `/mnt/hot/magp_rf/R2_restored_D_shore.rf_merged/pool/cluster_bins`, 3,154 bins, 13 DIAMOND chunks. They are read in place on FM; FF gets a copy outside `fm_mirror`'s run and cache paths.
  - `members_sha256` f94497248cc5... is equal in the `qc/DONE.json` of `.rf_merged` (FM), `.rf_ffcheck` (made on FF) and `.rf_splitcheck` (FM).
  - So the stock reports already on disk are controls: FM stock = `.rf_merged/pool/qc/checkm2/out`; FF stock = `.rf_ffcheck/pool/qc/checkm2/out`.
- **Env.** These are equal on FM and in FF's mirror: the checkm2 package (sha256 over its .py files), `diamond`, `prodigal`, the DIAMOND database (3,082,500,605 bytes, sha256 1b86ef3e...) and TensorFlow's shared libraries.
- **Command.** Same as the pipeline's `qc.run_checkm2` (`run_arm.sh`): 8 threads, `--allmodels`, `OMP_NUM_THREADS=8`, `CUDA_VISIBLE_DEVICES=-1`, tmp inside the arm's folder, `nice 10`. CheckM2 has no GPU path; it stays on CPU.
- **Outputs.** Raw outputs go to scratch only, never into a run folder:
  - FM: `/mnt/hot/magp_checkm2_parity_2026-12-28/` (on /mnt/hot) and `/home/freiburger/magp_scratch/checkm2_parity_2026-12-28/` (on /);
  - FF: `/home/andrew/runs/checkm2_parity_2026-12-28/`, run through `fm_mirror/ff_bwrap.sh` so that FM's paths resolve.

## Arms

| Arm | Machine | Output file system | Listing | TensorFlow switches |
|---|---|---|---|---|
| A0 | FM | / | stock | none |
| A1 | FM | /mnt/hot | sorted | none |
| A2 | FM | / | sorted | none |
| A3 | FM | /mnt/hot | sorted | `TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2` |
| B1 | FF | / (FF) | sorted | none |
| B2 | FF | / (FF) | sorted | `TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2` |

## Criteria

"Equal" means `quality_report.tsv` is byte-equal. Every arm's report is also compared row by row, keyed by Name.

1. **L, listing order fixed:** A1 equals A2. Each of their DIAMOND chunks (`diamond_output/DIAMOND_RESULTS_n.tsv`) holds the same set of genomes, and the chunk files are byte-equal.
   - Positive control, descriptive: A0 against FM stock (`.rf_merged`) is expected to differ. If it does not, L is reported as untested for file-system order on FM, though A1 = A2 still holds.
2. **C, machine-independent with the recipe:** B2 equals A3.
   - Diagnostic: the chunk files of B2 and A3 are byte-equal. If they are not, the DIAMOND step itself differs between the machines.
3. **P, the switches leave FM unchanged:** A3 equals A1.
4. **Patch took effect:** the per-chunk genome sets of A1, A2, A3, B1 and B2 are all equal. They also differ from the FM stock chunks: at least one chunk's genome set differs.

The recipe is called machine-independent only if 1, 2, 3 and 4 all pass.

## Descriptive (no pass or fail)

- B1 against A1: the residual effect of the CPU path when only the listing is sorted. Reported as the number of bins changed and the largest |difference|.
- FF stock (`.rf_ffcheck`) against FM stock: the known difference, recounted on the report itself.
- **For Andrew's decision**, A1 against FM stock (production's numbers):
  - the number of bins with any change, and the largest change in completeness (both models and the one used) and in contamination;
  - how many bins cross the pool thresholds: KEEP is completeness >= 50 and contamination < 10; HQ is >= 90 and < 5. GUNC is not part of this test.
  - The step-6 gate (contamination change above 1.0 between a MAG and its refined form) is not measured here: these are pool bins, not MAGs.

Adoption of the recipe in the pipeline is Andrew's decision. It would change some CheckM2 numbers against production's, so it is not proposed for the running lanes.

## Guards

- The arms run one at a time on each machine.
- On FM, each arm starts only while FM has at least 40 GB available, and it does not delay the refine-first lanes: CheckM2 peaks at about 15 GB.
- On FF, an arm starts only while FF has at least 75 GB available, so a lane's heavy step (60 GB) still fits beside it.
- Raw outputs are deleted after the result is written. The reports, chunk genome lists and hashes are kept in this folder.
