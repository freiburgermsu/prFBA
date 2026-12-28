# Refine-first merge: what was validated, for the manuscript and the slides

2026-12-28, MAG pipeline session. All times US Central (CST).

Andrew, 2026-12-28 1:09 AM: answering "may I remove my four test runs of the sample", the raw files of these validations may be deleted "as long as the results from those test are thoroughly documented in the manuscript and slides for this project, and the residue of their methods and results are stored for reference by future claude sessions".
This note is the hand-off for that: the results, sentences the manuscript can adapt, a slide proposal, the records that stay, and which raw runs may go once both sessions confirm (his answer covers the four test runs; the other four wait on him).
Naming: the step-7 genomes are probabilistic genomes of PrGR; nothing here is a prFBA (flux) result.

## What the validations show

The refine-first result itself (taxfold's, `prFBA-taxfold/mag_pipeline/analysis/refine_first/RESULT_ALL39.md`, adopted by Andrew on 2026-12-26): refining every serious bin before DAS Tool adds 265 genomes that pass the keep rule with the 30% CheckM1 floor, 1,051 -> 1,316 MAGs over the 39 salterns samples.
The validations below are about putting them into production without rerunning the samples from scratch.

| # | Test (gate sample R2_restored_D_shore unless stated) | Result |
|---|---|---|
| 1 | Today's code, production's MAGs and production's reference set (12,844 genomes), every stage from step 6 recomputed | identical to production in every table from step 6 to the clearinghouse: step-8 contig map 1,555,973 lines, read map 48,824,037, greedy 6,840 clusters and 13,985,618 fragment rows, 44,024 clearinghouse calls; only the step-7 genome labels differ (test 5) |
| 2 | The same with one extra reference genome (12,845; fetched into the shared cache while an added genome was refined) | 12% of the step-8 contig map's lines, 10 of 38 MAG credit rows and 17 of 44,024 clearinghouse calls change: hence the reference set is pinned to production's 12,844, and new fetches go to a separate folder |
| 3 | Step-7 reuse (production's unchanged probabilistic genomes linked, the rest rebuilt) against a full rebuild | 1,274 of 1,274 shared genomes identical with labels masked; the 11 rebuilt are byte-identical to the full rebuild's |
| 4 | Merged run (38 -> 41 MAGs: 32 unchanged, 4 trimmed, 2 withdrawn, 5 added) through the production lane, 2026-12-28 | steps 6 and 7 identical to the 12-27 test of reuse with the pinned set (13,848,699 read calls, 1,572,329 E1 hits, 83,084 routing rows; 1,279 genomes equal with labels masked); 20 of 20 reused genomes rebuilt byte-identical; 164 min, 8.6 GB new on disk |
| 5 | Step-7 label correction, all 39 samples | 44,626 genomes rebuilt one by one and compared: 44,599 identical to their rebuild once relabelled, 27 skipped (gene DNA rewritten since the build; the lanes rebuild them), 0 differ. On the gate sample the corrected files equal a full rebuild byte for byte for 1,280 of 1,281 genomes; a restore gave back every old byte, time and stamp |
| 6 | Every one of the 37 lanes | 20 reused genomes rebuilt and compared byte for byte after step 7 (so far 4 of 4 samples: 20/20); the per-sample results follow when the lanes finish (about 12-29 evening to 12-30) |

The label change itself (test 5): production's step-7 genomes were built on 2026-12-15 by the BV-BRC-to-KBase converter as it was before its domain fix of 2026-12-16, which labelled every genome Bacteria and cut lineages at their seventh element.

| Domain | Genomes |
|---|---|
| Bacteria, unchanged | 35,255 |
| Bacteria -> Archaea (old lineage already named Archaea) | 9,264 |
| Bacteria -> Archaea (old lineage "Unknown") | 64 |
| Bacteria -> Unknown (merged genome whose sources span both domains) | 16 |
| total | 44,599 |

Scientific names: 36,300 (81.4%) more specific, 4,762 (10.7%) replace a placeholder, 2,725 (6.1%) unchanged, 786 (1.8%) on another branch (NCBI reclassifications), 10 less specific, 16 Unknown.
Gene content, features and function weights are unchanged, and no pipeline table reads these labels (test 1 equals production although production was built with the old labels); they matter in KBase, where the domain can choose a model template.

## Suggested manuscript text (one sentence per line; adapt freely)

Where: the MAG pipeline section, replacing the sentence that says the second-round pilot "had not finished at the time of writing, nothing has been adopted" (prFBA.tex line ~2916), and the matching item in the next steps (~3114).

> Refining every serious candidate bin before DAS Tool chooses was adopted on 2026-12-26: on the 39 salterns samples it adds 265 genomes that pass the keep rule, including the 30\% CheckM1 floor, taking the set from 1{,}051 to 1{,}316 MAGs.
> The samples were not rebuilt from scratch.
> Each of the 37 samples that gains a genome received a merged run in which production's kept MAGs are unchanged and a failing production bin that shares contigs with added genomes is withdrawn when they hold at least half of its sequence and trimmed otherwise, and the pipeline was rerun from step~6.
> Step~7 links production's probabilistic genomes whose inputs are unchanged instead of rebuilding them, and steps~7 and~8 search production's own reference set of 12{,}844 genomes.
> On a gate sample, today's code given production's reference set reproduced production in every table from step~6 to the clearinghouse, including a step-8 read map of 48.8~million lines.
> A single extra reference genome changed 12\% of that sample's step-8 contig map, 10 of its 38 MAG credit rows and 17 of 44{,}024 clearinghouse calls, which is why the reference set was pinned.
> Linked genomes equal rebuilt ones (1{,}274 of 1{,}274 on the gate sample), and in every sample 20 linked genomes are rebuilt and compared byte for byte before step~8.
> Production's step-7 genomes had been built before a fix of the BV-BRC-to-KBase converter that takes each genome's domain and ranked lineage from the NCBI taxonomy, and all of them were labelled Bacteria.
> Before the merged runs linked them, their label fields were rewritten in place after each genome had been rebuilt and compared: of 44{,}626 genomes, 44{,}599 equal their rebuild once relabelled, 27 were left for the merged runs to rebuild, and none differs.
> The correction relabels 9{,}328 genomes (21\%) from Bacteria to Archaea and makes 81\% of scientific names more specific; it leaves gene content and function weights unchanged, and no table of the pipeline reads these labels.

The numbers of the merged runs themselves (MAGs, greedy genomes, clearinghouse calls per sample) follow when the 37 lanes finish.

## Slide proposal (one visual; details in the notes)

Title: "Adding 265 genomes without starting over".
Visual: a four-step check ladder, each with a tick and one number: (1) today's code = production, every table step 6 -> clearinghouse; (2) linked = rebuilt, 1,274/1,274; (3) labels corrected = rebuild, 44,599/44,599 (0 differ); (4) every lane: 20/20 linked genomes rebuilt identical.
A small inset: 9,328 genomes Bacteria -> Archaea (21%).
Speaker notes: why the reference set is pinned (one genome shifts 12% of the contig map), withdraw/trim rule, 1,051 -> 1,316 MAGs, the runs' ETA.

## Records kept (for future sessions)

- `GATE_R2D_REPORT.md/.pdf` (methods, time, disk, decisions; 12-28 addendum: the lane result) and `HEADER_PASS_REPORT.md/.pdf` (the label correction), this note and its PDF.
- `gate_R2D/`: every comparison table (`*_vs_*.json/.txt`), `gate_numbers.json`, `project_38.json`, `production_per_sample.json`.
- `header_pass/`: the 39 checks, applies and verifies, the gate-sample demonstration, `samples.tsv`, `totals.json`, `labels_old_new.tsv.gz` (old and new labels of every genome).
- Scripts: `compare_runs.py`, `gate_numbers.py`, `project_38.py`, `header_redo.py`, `header_vs_rebuild.py`, `header_restore_check.py`, `header_pass_report.py`; tools `rf_lane.sh`, `rf_queue.sh`, `rf_prep_all.sh`, `rf_ff.sh`, `step7_headers_apply_all.sh`; modules `rfmerge.py`, `step7_headers.py`.
- The label journals on /mnt/hot (`/mnt/hot/magp_rf/step7_headers`, 191 MB: the old bytes of every changed file) stay: they are what a restore needs.
- Memory: `refine-first-pilot.md`.

## Raw runs: what may be deleted, and when

All in `mag_pipeline/runs/salterns_rf/` (run folders on /) with their outputs in `/mnt/hot/magp_rf/<run>/`; sizes are apparent (files linked to production free nothing).
No run is deleted before both the manuscript and the slides sessions confirm that these results are documented (the manuscript session also asked that all of them stay until it has re-derived the numbers from them).

**Covered by Andrew's 1:09 AM answer.**
His question 5 asked "may I remove my four test runs of the sample (about 49 GB on /mnt/hot)", so his yes covers these four only:

| Run | What it was | / | /mnt/hot |
|---|---|---|---|
| `R2_restored_D_shore.rf_control` | test 1's unpinned control (12,845 references) | 1.5 GB | 24 GB |
| `R2_restored_D_shore.rf_control_pinned` | test 1 (pinned) | 1.5 GB | 22 GB |
| `R2_restored_D_shore.rf_control_e1pinned` | step-7-only arm of test 1 | 0.2 MB | 0.4 GB |
| `R2_restored_D_shore.rf_pinned_reuse` | reuse with the pinned set (test 4's reference) | 1.6 GB | 0.7 GB |

**Not covered: kept until Andrew answers a separate question.**

| Run | What it was | / | /mnt/hot |
|---|---|---|---|
| `R2_restored_D_shore.rf` | the 12-27 unpinned merged run (test 2/3) | 1.6 GB | 24 GB |
| `R2_restored_D_shore.headerC` (hot only) | label-rewrite trial of 12-27 | - | 5 MB |
| `R2_restored_D_shore.rfprep`, `R2_restored_D_shore.plan` | the 12-27 prep and plan, superseded by `.rf_prep`, `.rf_plan` | 0.2 GB | - |

Never deleted under this note: production (`salterns_all/*`), every `*.rf_merged`, `*.rf_plan`, `*.rf_prep`, the label journals, and the FF check run (`R2_restored_D_shore.rf_ffcheck`).
