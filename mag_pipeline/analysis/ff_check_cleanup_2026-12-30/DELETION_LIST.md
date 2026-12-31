# FF check copies: what will be deleted, and when

Written 2026-12-30, about 11:59 PM CST. Nothing has been deleted yet.

**Andrew's answer.** At 10:51 PM CST on 2026-12-30 he answered "4) yes" to the manuscript session's question 4: "Delete the raw merged runs and the FF check copies?" (manuscript transcript, his queued turn). His conditions for deleting raw validation files were set on 2026-12-28:
- 1:09 AM, item 5: their results are documented in the manuscript and slides, and their residue is stored for later sessions.
- 9:00 PM, item 3: they have no further use.

The manuscript session wrote that the paper and slides now document them.

**Scope.** This list covers only copies made to check FF against FM.
- It keeps the 39 adopted runs, every record the paper cites, the rescored CheckM2 outputs (Q4 still needs them), and FF's environment, databases and input mirror. Andrew asked on 12-28 that FF stay set up for future jobs.
- "Raw merged runs" names nothing I can identify for certain, so it is a question for Andrew (below).

## When

1. After the FF cold-link trial has its verdict: it reads `R2_C_D2.rf_coldcheck` and FF's mirror.
2. After the GUNC parity check (`../ff_parity/gunc_order_2026-12-30`), which reads the GUNC order folders.
3. Then in one pass, with a log of each path, its size and its result record, saved in this folder.

## The list

| Path | Size | What it was | Its result is recorded in |
|---|---:|---|---|
| FM `runs/salterns_rf/R2_restored_D_shore.rf_ffcheck` | 1.6 GB | First FF check (whole lane on FF) | `refine_first_merge/FF_CHECK_RESULT.md`, `gate_R2D/ff_check/` |
| FM `/mnt/hot/magp_rf/R2_restored_D_shore.rf_ffcheck` | 23 GB | Its step-8 outputs | the same |
| FM `runs/salterns_rf/R2_restored_D_shore.rf_splitcheck` | 1.6 GB | FM/FF split check | `refine_first_merge/FF_SPLIT_CHECK_RESULT.md`, `gate_R2D/ff_split_check/`, `ff_waivers/` |
| FM `/mnt/hot/magp_rf/R2_restored_D_shore.rf_splitcheck` | 8.2 GB | Its step-8 outputs | the same |
| FM `runs/salterns_rf/R2_C_D2.rf_coldcheck` | 2.5 GB | Cold-link trial (running) | `../ff_parity/cold_link_2026-12-30/` (verdict pending) |
| FM `/mnt/hot/magp_rf/R2_C_D2.rf_coldcheck` | 0.3 GB | Its step-8 outputs | the same |
| FM `/mnt/hot/magp_checkm2_impl_2026-12-30` | 36 MB | CheckM2 recipe parity runs | `../ff_parity/checkm2_recipe_impl_2026-12-30/RESULT.md` |
| FM `/mnt/hot/magp_gunc_order_2026-12-30` | 119 MB | GUNC order runs (after the GUNC parity check) | `../ff_parity/gunc_order_2026-12-30/RESULT.md` |
| FF `~/fm_mirror/hot/magp_rf/R2_restored_D_shore.rf_ffcheck` | 23 GB | FF side of the first check | as above |
| FF `~/fm_mirror/hot/magp_rf/R2_restored_D_shore.rf_splitcheck` | 6.4 GB | FF side of the split check | as above |
| FF `~/fm_mirror/hot/magp_rf/R2_C_D2.rf_coldcheck` | 16 GB | FF side of the cold-link trial | as above |
| FF `~/fm_mirror/home/Documents/prFBA/mag_pipeline/runs/salterns_rf/*.rf_{ffcheck,splitcheck,coldcheck}` | 5.7 GB | FF copies of the three run folders | as above |
| FF `~/fm_mirror/home/magp_checkm2_impl_2026-12-30`, `magp_gunc_order_2026-12-30` | 0.2 GB | FF side of the two parity checks | as above |
| FF `~/fm_mirror/home/strace_*.txt` (5 files) | 82 MB | File-access traces of the FF runs | gaps summarized in `gate_R2D/ff_check/strace_gaps_*.tsv.gz` and the cold-link folder |

**Total:** about 89 GB, 37 GB on FM and 52 GB on FF.

**Kept on purpose:**
- `/mnt/hot/magp_checkm2_rescore_2026-12-30` on FM and its 104 MB FF copy: the Q4 swap would store these outputs.
- FF `~/fm_mirror/hot/magp_runs` (34 GB): production inputs mirrored for FF lanes.
- FF's venvs, tool environments and databases.

## Question for Andrew: what were the "raw merged runs"?

Two candidates. I'm deleting neither without his word.
- **(a) FF's working copies of three production lanes run on FF:** `~/fm_mirror/hot/magp_rf/{R2_B_H2O,R2_C_H2O,R2_restored_H2O}.rf_merged` (14 + 13 + 5.7 GB).
  - Their results were pulled into FM's adopted runs and checked there.
  - I recommend deleting them: the FM copies are the adopted ones.
- **(b) The 38 per-sample `*.rf_prep` and `*.rf_plan` folders in `runs/salterns_rf`:** the inputs the merged runs were built from.
  - The adopted runs' records point to them, so I recommend keeping them.

The 12-27 raw test runs (R2D.rf, .headerC, the controls) were already deleted on 12-28 (568f660), with their residue in `refine_first_merge/gate_R2D/raw_run_residue*.json`.

## Pass 1 done (2026-12-31, 10:10 AM CST)

- Both conditions held: the cold-link trial had its verdict (NOT VALIDATED, `../ff_parity/cold_link_2026-12-30/RESULT.md`)
  and the GUNC parity check had passed (`../ff_parity/gunc_runqc_2026-12-31/RESULT.md`).
- Before deleting: no symlink in the 39 adopted runs, production's run folders or the cold drive pointed into any of
  these copies. The step-7 files they shared with the adopted runs are hard links, so the adopted runs keep them.
  `adopted verify` passed afterwards (39 runs; 1,316 / 514 / 7 / 0).
- Deleted, each path with its size in `DELETED_2026-12-31.tsv`: the first FF check and the split check (FM and FF
  sides), the CheckM2 recipe and GUNC order runs (FM and FF sides), and 4 of the 5 FF strace files.
  - FM's `/mnt/hot` gained about 15 GB, because most of the step-8 outputs were hard links.
- **Held back:** the cold-link trial's copies (FM `runs/salterns_rf/R2_C_D2.rf_coldcheck`,
  `/mnt/hot/magp_rf/R2_C_D2.rf_coldcheck`; FF's mirror copies and `strace_R2_C_D2.rf_coldcheck.txt`) and the GUNC
  parity runs of 12-31 (`/mnt/hot/magp_gunc_runqc_2026-12-31`, FF `~/fm_mirror/home/magp_gunc_runqc_2026-12-31`).
  - Their results are only hours old. Andrew's 12-28 rule asks that the manuscript and the slides carry them first;
    both sessions were asked to say when they do.
  - The cold trial's strace gap list is saved in `../ff_parity/cold_link_2026-12-30/strace_gaps_attempt2.tsv.gz`.
- "Raw merged runs" is still Andrew's question (above). Nothing of (a) or (b) was deleted.
