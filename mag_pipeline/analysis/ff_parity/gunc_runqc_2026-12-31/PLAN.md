# Does the pipeline's own sorted GUNC reproduce the sorted test run? (plan, 2026-12-31)

Written at 8:58 AM CST on 2026-12-31 (file time 8:58:37 AM), before any run; arm R1 started at 8:59:27 AM CST.

*Correction, 9:02 AM CST: this line first said "about 12:05 AM", and commit adf560b repeated it. The session had lost track of about 9 hours. Only the time changed.*

**Why.** On 2026-12-30 at 10:51 PM CST Andrew answered "7) yes" to sorting GUNC's file list in the pipeline, like CheckM2's.
- Commit 5e47360 does it: `qc.run_gunc` now launches GUNC through `tools/gunc_sorted.py`.
- The test of 12-30 (`../gunc_order_2026-12-30`) showed that a sorted listing gives the same output on FM (G3) and FF (G4). That test ran its own copy of the wrapper, through `run_arm.sh`.
- This check shows that the landed code path, `qc.run_gunc` as the pipeline calls it, gives the same output.

**Input.** The same 594 pool genomes as on 12-30, read where they lie: `/mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/cluster_bins`.
- Their concatenated, sorted content must still hash to `daf2c650e7601cc7`, as it did on 12-30 on both machines.
- If it does not, the run stops before GUNC.

**Arms.**
- **R1, on FM:** `qc.run_gunc(input, out, threads=8)` from the live tree at its current head (which contains 5e47360), at nice 10. The output goes to the new folder `/mnt/hot/magp_gunc_runqc_2026-12-31/R1_fm`.
- **R2, on FF:** the same call inside `~/fm_mirror/ff_bwrap.sh`, once FF is free after the cold-link trial. The output goes to `~/fm_mirror/home/magp_gunc_runqc_2026-12-31/R2_ff`.

**Compared files.** The same set as 12-30's `hashes.py`: `gene_calls/*.faa`, `gene_counts.json` (as a mapping), `diamond_output/*`, `gunc_output/*` and the maxCSS table.

## Criteria

- **P1:** R1 equals G3 (12-30, FM sorted; `../gunc_order_2026-12-30/evidence/G3_fm_sorted.json.gz`) in every compared file, and in gene counts.
- **P2:** R2 equals G3 in the same way (G3 equals G4, so it also equals G4).
- **P3:** each arm writes `gunc_recipe.json` with recipe 1, and the wrapper's path and sha256 equal `mag_pipeline/tools/gunc_sorted.py` at 5e47360.

**Outcomes.**
- P1 to P3 pass: the landed code makes GUNC's numbers the same on FM and FF. That is recorded.
- Any one fails: the pipeline change is reported as not reproducing the tested result, with the differing files. Nothing is relaxed.

**Out of scope.**
- No stored GUNC value is changed.
- Rescoring the GUNC values already stored in the adopted runs would be a new question for Andrew.

CPU only: GUNC's Prodigal and DIAMOND have no GPU path in our stack.
