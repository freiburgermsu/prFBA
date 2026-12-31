# Cut-over plan: which salterns run is current (declared 2026-12-30, before anything is executed)

This plan was written and committed before any step below was carried out.

## Authority

- **12-26, 10:44 PM CST** (Andrew, via taxfold; recorded in every `merge.json` "approval"): add the 265 refine-first genomes and the R2_restored_D_shore swap. A production bin is withdrawn when added genomes hold at least half of its bp, and trimmed otherwise.
- **12-28, 1:15 AM CST:** Andrew approved the rest. The 38 merged runs finished on 12-29 at 7:14 AM CST: 1,316 pool MAGs, 514 of them HQ, as planned.
- **12-29, 1:25 PM CST:** the read-tie fix went into all 39 runs (`analysis/read_tie_2026-12-29/RESULT.md`).
- **12-30, 7:07 PM CST:** Andrew answered "7) yes proceed." to the MAG pipeline follow-ups. One of them was "how the 38 refine-first merged runs replace the current production runs (no plan recorded)".
  - The audit session asked for the plan to be written and recorded before it is executed. This file is that record.

## What "current" means

| Samples | Current run (under `mag_pipeline/`) | Why |
|---|---|---|
| 38 | `runs/salterns_rf/<S>.rf_merged` | the refine-first merge |
| SF2_C_D1 | `runs/salterns_all/SF2_C_D1.combined_031` | gains no genome, so production's run stays |

- **Totals** (`pool/manifest.json`, and per sample `analysis/refine_first_merge/per_sample_totals/per_sample_totals.tsv`):
  - 1,316 pool MAGs, 514 of them HQ;
  - 7 pooled clusters, 0 of them HQ.
  - The rescore harness replayed every keep, HQ, gate and pool decision of the 39 runs from their stored files, and reproduced them all (criterion C0, `analysis/checkm2_rescore_2026-12-30/c0.json`).
- **The reference state is the one after the read-tie fix:**
  - the 38 merged runs: `analysis/read_tie_2026-12-29/after_manifests/<S>.tsv.gz`;
  - SF2_C_D1: `analysis/read_tie_2026-12-29/sf2_c_d1_after/SF2_C_D1.tsv.gz`.
  - It is not `final_manifests_2026-12-29`, which was hashed at 7:14 AM CST, before the read-tie fix.
- **SF2_C_D1's `final/` predates the CheckM1 floor (63fbe40).**
  - The floor replay (`analysis/keep_floor/floor_replay_39.json`) shows no change for it: 11 MAGs, 8 kept with the floor or without it, no difference.
  - It is adopted as it is. Re-finalizing it would write production's `final/` and change nothing, so it is not proposed.
- **Final MAGs (all bins, kept or not):** 1,394 in production's 39 runs, 1,532 in the current 39 runs.

## What will be done (the only executable part)

1. **A tracked table and resolver, `mag_pipeline/adopted.py`.**
   - It is a `.py` module so that code snapshots and the FF code copy (`*.py` and `tools/` only) both carry it.
   - `ADOPTED` holds 39 rows. Each row has:
     - the sample and its run folder, relative to `mag_pipeline/`, and the kind (`rf_merged` or `production`);
     - pool MAGs, HQ pool MAGs, pooled clusters and HQ pooled clusters;
     - the sha256 of `final/manifest.json`, `final/refine_summary.tsv` and `pool/manifest.json`;
     - the reference manifest it was checked against.
   - `run_dir(sample)` and `runs()` resolve absolute paths. An unknown sample raises an error. There is no fallback to `salterns_all`.
   - `verify()` checks four things and raises on any mismatch:
     - every folder exists;
     - each of the three files still hashes as recorded;
     - each sample's pool MAG and HQ counts, recounted from `pool/manifest.json`, equal the row;
     - the sums are 1,316 / 514 / 7 / 0.
   - The pooled counts are recorded, not recounted: they come from cluster outputs, and the `pool/manifest.json` fingerprint pins them.
   - A command-line entry: `python -m mag_pipeline adopted list|verify`.
2. **The rows are generated once** by `analysis/cutover_2026-12-30/make_table.py` from the current files. The script refuses to write unless:
   - each fingerprint equals its entry in the post-read-tie manifest;
   - each sample's counts equal `per_sample_totals.tsv` (`rf_mags`, `rf_mags_hq`, `rf_pooled`, `rf_pooled_hq`).
3. **Tests:**
   - the shape of the table: 39 unique samples, and SF2_C_D1 the only production row;
   - `verify()` on a synthetic tree, with three cases: a match, a changed file, a missing folder;
   - a live `verify()` test, skipped where the runs are absent.
   - Then the full suite.
4. **Documentation:** a short "Which run is current" section in `README.md`, and an entry in `runs/ORCHESTRATOR_TODO.md`.
5. **Owners are notified by message.** Nothing in their files is edited.

## What is not changed

- **Nothing is moved, renamed or deleted, and no link is changed,** in `runs/salterns_all/`, `runs/salterns_rf/` or `/mnt/{hot,cold}`.
- **Builders and provenance keep reading or writing `salterns_all`, by design:**
  - `rfmerge.py` `PROD_ROOT` (the merge's input);
  - `tools/rf_queue.sh`, `rf_ff.sh`, `refine_lane.sh`, `fix_gate_state_status.sh` and `step7_headers*.sh`;
  - `~/Documents/salterns/reassembly_2026/mag_pipeline_all/run_lane.sh`, the lane that wrote production's runs (12-04 to 12-06).
- **Dated analysis scripts (`analysis/*`)** are records and are not edited.
- **`novel_db.py`** is the only package module that reads the current set as a set. Its default stays on `salterns_all` until Andrew answers Q1.
- So no package code is repointed today. The resolver serves new code, and consumers that choose to use it.

## Hazard, until Andrew decides on the CheckM2 rescore

- **How the mix would happen:**
  - QC is reused when its input stamp (`QC_STAMP`) matches. The stamps record inputs, not code, and not the CheckM2 recipe.
  - Suppose refine, step 6 or pool QC were relaunched with today's code in any of the 39 current folders:
    - outputs whose inputs are unchanged would be reused, and those came from the stock launcher;
    - outputs whose inputs changed would be rewritten with the recipe.
  - One run would then mix two recipes without recording it.
- **It can be detected, not prevented:** outputs written with the recipe carry `checkm2_recipe.json`, and stock outputs do not.
- **The rule:** no refine, step-6 or pool relaunch in the 39 current folders until Andrew decides whether to store the rescored numbers (`analysis/checkm2_rescore_2026-12-30/PLAN.md`). `adopted.verify()` reports any write to the three pinned files.

## Owners to notify

I searched read-only for `salterns_all`, `combined_031`, `salterns_rf`, `rf_merged`, `novel_mag_db`, `magp_runs/` and `magp_rf/`:
- in `.py`, `.sh`, `.toml`, `.tex`, `.json`, `.md`, `.ipynb`, `.yaml` and `.yml` files;
- with `git grep --untracked` in `~/Documents/prFBA`, its 17 worktrees, `prFBA_paper`, `salterns`, `codiffusion_bioreactor`, `EmilyKin`, `MSCommunity` and `MicrobiomeNotebooks`;
- and in `job_watch`.

There were no hits in codiffusion_bioreactor, EmilyKin or MSCommunity. The worktree hits are copies of the live tree's files.

| Owner | Files | What they read from production's runs |
|---|---|---|
| Slides session | `presentations/sankey_counts.py` (and its `.json`), `mag_loop_counts.py`, footers in `overview_sankey.py`, a source note in `make_deck_overview.py` | MAG counts and refine loops from `salterns_all` (1,394 final MAGs; current: 1,532 final MAGs, 1,316 pool MAGs). `rf_merge_constants.py` already reads both. |
| Salterns session | `presentation/brief_2026-12/make_brief_pptx.py`, `read_routes.json`; `reassembly_2026/mag_pipeline_all/run_lane.sh` | the brief: production R2A_B_H2O's read routes. The lane: a writer whose default root is `salterns_all`; it must not be relaunched into the 39 runs. |
| Job-status session | `job_watch/purposes.toml` | descriptions only |
| Audit session (prfba-80) | the six 12-30 studies (xc04, xc09, xc10, xc17, cross_sample_credit, greedy_sim) | already hard-code the same 39-run mapping; they may switch to the resolver, but nothing has to change |
| Novel-DB consumers (the RASTtk and string sessions, the novel-MAG genome design) | `funcvote_rast/scripts/rasttk/mag335/*`, `novel_mag_pgenome/DESIGN_DRAFT.md`, `reference_maps/clearinghouse_self_derived.json`, `presentations/overview_clearinghouse.py` | read `runs/novel_mag_db`, the 335, not the run set; affected only through Q1 |
| Manuscript session | `prFBA.tex` lines ~119, 2841–2844, 3175 | 485 abstained MAGs and 335 self-annotated genomes are production's; affected only through Q1 |

## Questions for Andrew

**Q1. The novel-MAG database.**
- Today, the database (335 genomes: 77 class C and 258 B-self, built 2026-12-08) and its queries (485 abstained MAGs) come from production's runs.
- **The current runs have 553 abstained MAGs.** Compared with the 485 by FASTA sha256:
  - 425 have already been searched;
  - 128 are new and would need searching;
  - 60 of the 485 are no longer final MAGs: the approved merge rule withdrew 37 and trimmed 23.
- **Of the 335 database members, 289 are unchanged.** The other 46 are not in the current set (29 withdrawn, 17 trimmed). The same 46 are among the 335 members of the KBDL archives (Q2).
- **A repoint is more than changing a constant:**
  - `collect("final")` needs `status/<S>.refine.<tag>` to read DONE, and `salterns_rf` has no `status/` folder.
  - The stand-in I propose: `adopted.verify()` passing, in place of the lane status.
- **What depends on `runs/novel_mag_db`:** search, classify and provenance; GTDB-Tk (335); the local RASTtk names (12-24); the `novel_mag_pgenome` design; the KBDL archives; and the paper's numbers.
- **Options:**
  - (a) Keep the 335 as the 12-08 record and say that it predates the adoption.
  - (b) Rebuild from the current set into a new folder (e.g., `runs/novel_mag_db_adopted`) and keep the old one.

**Q2. KBase / KBDL.**
- 15 private GenomeArchives (uploaded 12-08) hold the 335. Nothing was built or registered in KBDL.
- 46 of their members are no longer in the current set, and there are up to 128 new candidates.
- **Options:**
  - leave the archives as they are;
  - after Q1(b), upload an addendum archive.
- Either way, nothing is built or registered without Andrew and Chris.

**Q3. `mags_kept/`.**
- `salterns_rollout_local/rollout/mags_kept` (326 FASTAs, 11-19) belongs to the earlier salterns rollout. `mag_pipeline` only reads it, and no current run writes it.
- Is an export of the 1,316 current pool MAGs wanted (a new folder with an md5 list, for sharing), or nothing?

**Q4. Storing the rescored CheckM2 numbers.** This waits for the rescore's own result.

## Order and pass criteria

1. This plan is committed and pushed before anything else.
2. `make_table.py` writes the rows of `adopted.py`. It refuses on any mismatch with the post-read-tie manifests or `per_sample_totals.tsv`.
3. The tests are added, then the full suite runs.
4. Commit and push; entry in `ORCHESTRATOR_TODO.md`.
5. Owners are notified.

**Pass:** all of the following hold:
- 39 rows;
- every fingerprint equals the post-read-tie manifests;
- `verify()` passes on the live tree;
- totals 1,316 / 514 / 7 / 0;
- the full suite passes.

Any failure stops the cut-over, and I report it.
