# CheckM2 recipe in `qc.run_checkm2`: implementation parity (declared 2026-12-30 ~7:45 PM CST, before any run)

**What changes.** `qc.run_checkm2` now runs CheckM2 under the recipe that the parity work validated
(`../checkm2_sort_2026-12-28`, `../diamond_ff_2026-12-29`), instead of the stock `checkm2` launcher:

1. `tools/checkm2_sorted.py` (every directory listing sorted; the same code as the parity wrapper);
2. `TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2`;
3. `tools/l3shim.c` (the same code as the parity shim), built per machine and checked with `getconf`, preloaded into the whole
   CheckM2 process with `L3SHIM_BYTES=16777216`;
4. the report's rows sorted by Name; `checkm2_recipe.json` beside the output.

Andrew adopted the sorted listing on 2026-12-29 ~12:30 AM CST and the L3 fix ("adopt the L3 cache fix", item 7) on
2026-12-30 ~7:07 PM CST ("7) yes proceed.").

**Question.** Does the pipeline's own code give the validated numbers? E1 (FF) and E2 (FM) ran the recipe by hand
(`run_arm.sh`), not through `qc.run_checkm2`.

**Input.** `runs/salterns_rf/R2_restored_D_shore.rf_merged/recruit/qc/input` (18 MAGs; `cat *.fa | sha256sum` =
`aa1e005b0ee1ace7…`, the same as at E1/E2 on 2026-12-29), read only. Outputs go to new folders on `/mnt/hot` (FM) and
under FF's mirror, never into a run.

**Arms** (8 threads, as at E1/E2; `nice 10`):
- **I1, FM:** `qc.run_checkm2(input, out, threads=8)` from the working tree that holds the change.
- **I2, FF:** the same code (a copy of the same files) inside `~/fm_mirror/ff_bwrap.sh`, on a copy of the input whose hash
  is checked first.

**Reference.** `../diamond_ff_2026-12-29/e2e/E2_fm.quality_report.tsv.gz` (E2, FM; E1 on FF has the same rows).

**Pass criteria** (each arm):
- P1. `out/quality_report.tsv` equals the reference's header plus the reference's rows sorted by Name, byte for byte.
- P2. its rows are in Name order (the recipe's step 4).
- P3. `checkm2_recipe.json` exists, with recipe 1, `L3SHIM_BYTES` 16777216, `LD_PRELOAD` naming the shim, both TF switches,
  and the machine's real L3 (FM 16777216; FF 33554432).

**Reported, not a criterion:** DIAMOND_RESULTS.tsv's sha256 against E2's (`3d707ee8…`).

**If an arm fails:** the change is not committed; the difference is reported and investigated. Criteria are not changed
after the result.
