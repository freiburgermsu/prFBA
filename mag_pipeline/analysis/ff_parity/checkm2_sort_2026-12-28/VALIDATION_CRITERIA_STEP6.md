# CheckM2 parity, step 6's call: criteria (declared before it ran)

Written 2026-12-28 at 10:22 PM CST by the MAG pipeline session, before any arm of this test ran.

## Why

The first two tests used pool bins: 13 and 17 DIAMOND chunks. The FM/FF difference that reached a decision in the first FF check was step 6's contamination gate: a rise of +2.20 on FM against +1.74 on FF for `maxbin2.Bin.024` (`FF_CHECK_RESULT.md`).

Step 6's CheckM2 call gets few genomes. In the gate sample it gets the 18 "changed" MAGs in `recruit/qc/input`, so a single DIAMOND chunk.
- Those 18 inputs are byte-equal in `.rf_merged` (FM) and `.rf_ffcheck` (FF).
- Yet the two runs' `DIAMOND_RESULTS.tsv` differ in 249 lines, and 4 of the 18 reports differ.
- `.rf_splitcheck` (FM) gives a byte-equal DIAMOND file to `.rf_merged`.

So inside one chunk the order of the genomes, which follows the listing, also changes DIAMOND's hits. The sorted listing fixes that order too, but this is untested.

## Input and arms

- **Input.** `runs/salterns_rf/R2_restored_D_shore.rf_merged/recruit/qc/input` (18 FASTAs). It is read in place on FM and copied to FF outside `fm_mirror`'s run and cache paths.
- **Recipe and command.** The recipe of the first two tests, run through `run_arm.sh` (8 threads, `--allmodels`, CPU only).
- **Arms:**

| Arm | Machine | Output file system |
|---|---|---|
| S1 | FM | /mnt/hot |
| S2 | FM | / |
| S3 | FF | / (FF) |

## Criteria

"Equal" means the same set of rows: the lines of `quality_report.tsv` as sorted lists.

- **S-L:** S1 equals S2, and their `DIAMOND_RESULTS.tsv` are byte-equal.
- **S-C:** S3 equals S1, and their `DIAMOND_RESULTS.tsv` are byte-equal.

The recipe is called machine-independent for step 6's call on this sample only if both pass.

## Descriptive

- Each arm and both stock reports (`.rf_merged` on FM, `.rf_ffcheck` on FF): completeness and contamination of the 18 MAGs.
- Step 6's gate decision for each MAG under each, using `before_after.tsv`'s "before" values and `gate.json`'s limits. A MAG is reverted when contamination rises by more than 1.0 or completeness drops by more than 2.0.
- Whether the recipe would change any of production's gate decisions on this sample.

## Guards

Same as before. The raw outputs are deleted after the result; the reports are kept in `reports/`.
