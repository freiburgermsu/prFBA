# CheckM2 recipe in `qc.run_checkm2`: implementation parity, RESULT (2026-12-30, 7:42 PM CST)

**Result: PASS on both machines.** The pipeline's own `qc.run_checkm2` now runs the CheckM2 recipe, and gives E2's
numbers on FM and on FF. The criteria were declared in `PLAN.md` before the runs.

| Arm | Machine (real L3) | P1 report = E2, rows sorted | P2 rows in Name order | P3 recipe record | DIAMOND output = E2 (reported only) |
|---|---|---|---|---|---|
| I1 | FM, Threadripper 3970X (16 MB) | yes | yes | yes | yes, sha256 `3d707ee8…` |
| I2 | FF, Ryzen 9 7950X (32 MB) | yes | yes | yes | yes, sha256 `3d707ee8…` |

**What ran.**
- Input: R2_restored_D_shore's step-6 QC input, 18 MAGs (`cat *.fa | sha256sum` = `aa1e005b0ee1ace7…`, as at E1/E2).
- Code: one frozen copy of the working tree's package, 51 files (`evidence/code.sha256`; qc.py `d527dbe2…`). Each
  machine ran it with 8 threads at nice 10. FF ran inside `~/fm_mirror/ff_bwrap.sh`, on a hash-checked copy of the input.
- Each machine built the shim on first use (`~/.cache/mag_pipeline/l3shim-17cfc0c713995c03-x86_64.so`). Each checked
  the shim with `getconf` before CheckM2 started.
- Times: FM 3 min 39 s (7:38:55 to 7:42:34 PM CST); FF about 2 min 11 s (7:38:55 to 7:41:06 PM CST). Both CPU only:
  CheckM2, its DIAMOND and its TensorFlow models have no GPU path in our stack.

**What this shows.**
- The code path the pipeline will use (`checkm2_sorted.py` as the launcher, the TF switches and the L3 shim on the
  whole process, the report sorted) gives the numbers validated by hand on 2026-12-29: E1 on FF and E2 on FM.
- DIAMOND's own output is byte-equal on both machines. So FF's 32 MB L3 no longer changes DIAMOND's search mode.

**What this does not show.** Nothing about the CheckM2 numbers already stored in the 39 adopted runs. Those were made
with the stock launcher (unsorted listing), and their measurement is a separate step (see
`runs/ORCHESTRATOR_TODO.md`).

**Files.** `PLAN.md` (criteria), `run.sh`, `run_arm.py` and `check.py` (the driver), `result.json`, and
`evidence/` (run log; both reports, gzipped; both `checkm2_recipe.json` files; DIAMOND hashes; the code hashes). The
full outputs stay in `/mnt/hot/magp_checkm2_impl_2026-12-30` and under FF's `~/fm_mirror/home/` until the check
copies are cleaned up.
