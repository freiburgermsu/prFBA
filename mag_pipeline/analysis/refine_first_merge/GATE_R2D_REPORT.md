# Refine-first merge: gate sample R2_restored_D_shore

2026-12-27, MAG pipeline session.
Andrew approved adding the 265 refine-first genomes and the swap in R2_restored_D_shore on 2026-12-26 at 10:44 PM CST (via taxfold).
He asked that only what changes be computed again.
This report gives the gate sample's measured time and disk, checks its results, and projects the other samples.
No other sample has started.

## In short

- **The merge works on the gate sample.**
  The merged run keeps 32 production MAGs unchanged, trims 4, withdraws 2 and adds 5 (38 -> 41 MAGs).
  It links 1,263 of 1,276 step-7 genomes from production and rebuilds 13.
- **Today's code reproduces production exactly.**
  Given production's reference set (12,844 genomes), every table from step 6 to the clearinghouse is identical, including the step-8 read map (48.8 million lines), except one row of the clearinghouse read profile (see Corrections).
  Otherwise the only difference is in the step-7 genomes' header fields (taxonomy, scientific name, domain), which the converter has written differently since its 12-16 fix.
  Without that pin, the one reference genome fetched for an added MAG changes some step-8 hit of 2,071 of the 23,511 contigs with hits in both runs (1.9% of the step-8 contig map's lines; 12.4% when the lines are compared as written, see Corrections).
- **Reuse saves disk, not time.**
  Each sample still takes about 2.5 to 7 hours, because steps 8 to the clearinghouse are recomputed in full.
  For the 37 samples that change (SF2_C_D1 gains nothing), that is about 154 lane-hours: about 2.2 days at 3 lanes on FM.
  Step-7 reuse saves about 4 lane-hours in total, but 16 GB of disk per sample.
  Reuse together with production's reference set (the setup I suggest for the 37) was tested on the gate sample: 1,270 of 1,279 genomes linked, 0.6 GB of new disk.
- **Disk is the limit.**
  Even with reuse, the 37 samples need about 420 GB on /mnt/hot and /mnt/cold together, and 382 GB are free.
  Without reuse they need about 980 GB.
- **Five decisions for Andrew** (end of this report): the genome headers, where the disk comes from, the reference set, the shared reference cache, and the withdraw/trim rule.

## Corrections (2026-12-28, after the manuscript session's review of the raw runs)

- **"Every table" has one exception.** `compare_runs.py` did not compare the clearinghouse read profile. In `clearinghouse/reads/profile_joint.tsv` and `read_taxonomy.tsv`, production names GTDB's GCA_963783355.1 and the pinned control names MGnify's MGYG000495493 for the same profile row (ANI 96.55, sequence abundance 0.0339, taxonomic abundance 0.2978, containment 1008/18725), so the read summary counts 81 GTDB and 77 novel-database genomes instead of 82 and 76. This is most likely a tie between two equally scoring references in two sylph databases (inferred). Production, the unpinned control and both merged runs name the GTDB genome. `compare_runs.py` compares both files since 2026-12-28. Record: `gate_R2D/raw_run_residue.txt`.
- **"17 of 44,024 clearinghouse calls differ"** means 17 contigs (no-hit in both databases) leave the clearinghouse list; no call of the 44,007 shared contigs changes. The 44,024 are the contigs searched in the clearinghouse. They leave because they now hit the added reference: 16 are clustered at step 8 into the cluster on 1914406.3 (best identity 0.73 to 0.98; in production all 17 are step-8 no-hit) and 1 (NODE_74296) is routed at step 7 to frag.1914406.3 (E1 family, identity 0.8058; e1_no_hit in production). Twelve of the 16 also change only their step-7 reason, from e1_no_hit to e1_low_coverage or e1_low_identity. Record: `gate_R2D/raw_run_residue_more.txt`, part F2.
- **Greedy genomes of the unpinned control.** 13,099 of 13,985,618 fragments change greedy genome when clusters are matched by their top reference genomes as a set, over the 13,985,609 fragments both runs hold (the manuscript's rule); comparing top_gids as written and counting production's 9 extra fragments gives 13,656 (`raw_run_residue.txt`, part E). Both give 11,118 into the one cluster on 1914406.3. The extra reference also changes which cluster genome is pooled: greedy.0009 on 1914406.3 (CheckM2 89.22/4.91) instead of greedy.0059 on 2182432.10 (84.53/9.39). Record: `raw_run_residue_more.txt`, parts E2 and I.
- **The GTDB-only read profile** (`clearinghouse/reads/profile_gtdb_r232.tsv`, 96 rows) of the pinned arm equals production's, byte for byte once the run folder in its path column is swapped (part H).
- **Test 1's arms.** Step 6 was recomputed in the unpinned control and copied into the pinned arm. The pinned arm imported production's clearinghouse contig search after a check that the queries were identical; the search was rerun on poplar only in the unpinned control.
- **Production's step 7** was written from 2026-12-11 10:58 AM to 2026-12-16 4:55 AM CST, not all on 12-15.
- **Stronger reuse check.** Every genome the production lane linked equals the pinned full rebuild byte for byte, labels included (`gate_R2D/raw_run_residue.txt`, part B).
- **38 samples** gain genomes (the gate sample and 37 others); 37 is the number of lanes after the gate sample.
- **"12% of the step-8 contig map"** counts lines as written. The map names each query by its index in the contig pool (c0, c1, ...), and the control's pool lost 9 contigs and gained 7, which renumbers 27,770 contigs. Matched by contig name, 29,903 of production's 1,555,973 lines (1.9%) and 15,024 of the control's 1,541,094 differ; of the 23,544 contigs with hits in either run, 23,511 have hits in both, and 2,071 of those change some line (1,533 of them with a hit on 1914406.3), 7 contigs with hits left the control's pool and 26 gain hits (7 new to the pool, 25 with a hit on 1914406.3); 382 of the 2,071 differ only in MAPQ or tags. The read map's 1.08% is real: its read pool is identical. Record: `gate_R2D/raw_run_residue_more.txt`, part J (found by the second pre-deletion check, 12-28).

## What ran

| Run | What it is | Reference set | Code |
|---|---|---|---|
| production (`salterns_all/R2_restored_D_shore.combined_031`) | today's production, 38 MAGs | 12,844 genomes | step 7 of 12-15, greedy of 12-20 |
| control (`salterns_rf/R2_restored_D_shore.rf_control`) | production's MAGs, everything recomputed (option B) | 12,845 | snapshot rf_2026-12-27b |
| merged (`salterns_rf/R2_restored_D_shore.rf`) | the merge, step-7 genomes linked from production (option A) | 12,845 | rf_2026-12-27b |
| pinned arm (`salterns_rf/R2_restored_D_shore.rf_control_pinned`) | the control again, with production's reference set from step 7 on | 12,844 | rf_2026-12-27b |

The control, the pinned arm and the two other test runs of this sample (`rf_control_e1pinned`, `rf_pinned_reuse`) were deleted on 2026-12-28 between 11:43 and 11:45 AM CST, as Andrew approved at 1:09 AM. The merged run (`.rf`), the label-rewrite trial (`.headerC`) and the 12-27 prep and plan were deleted at 9:10 PM CST the same day, as Andrew approved at about 9:00 PM; their manifests are in `gate_R2D/hash_manifests/` (`rf_1227*` and others). Their hash manifests, their residue (`raw_run_residue*`) and the control's step-8 contig map and pool (`/mnt/hot/magp_rf/gate_R2D_kept/`) remain; see "Deleted 2026-12-28" in `VALIDATION_FOR_PAPER_AND_SLIDES.md`.

The control and the merged run searched one genome more than production: 1914406.3 (4.6 Mbp).
The refine step for one of the added MAGs fetched it into the shared reference cache at 12-26 11:30 PM CST.
The reference set (REFDB) is every genome in that cache, so it grows whenever a refine run fetches one.

## Verification

| Check | Result |
|---|---|
| Control vs production, step 6 (contig calls, gate, 14,095,767 read calls, today's read classifier) | identical |
| Control vs production, step 7 | E1: 6,326 of production's 1,583,367 lines and 6,292 of the control's differ, for 1,685 queries; for 1,300 of them a differing control line is on 1914406.3 (the rest most likely change because one more genome shifts the split index; inferred). Routing: 86 of 84,007 rows differ; 83 of these fragments have an E1 line on 1914406.3 in the control, and 34 of the control's rows name it as genome or in the reason; 41 change the fragment's genome (16 of them also its route), the other 45 only the reason text (`raw_run_residue_more.txt`, part G) |
| Pinned arm vs production, step 7 | E1 (1,583,367 lines), E2, pool and routing identical; all 1,281 genomes identical once the header fields are masked |
| Pinned arm vs production, steps 8 to clearinghouse | identical: step-8 contig map (1,555,973 lines) and read map (48,824,037), greedy (6,840 clusters, 38 MAG credit rows, 13,985,618 fragment rows), pool QC, clearinghouse calls (44,024); production's saved contig-search tables accepted for its queries |
| Control vs production, steps 8 to clearinghouse | 1.9% of the step-8 contig map's lines by contig name (12.4% as written: queries are named by pool index, see Corrections), 10 of 38 MAG credit rows and 17 of 44,024 clearinghouse calls differ; the control and the pinned arm run the same code, so the extra reference genome causes all of it |
| Merged vs control, step 7 | 1,274 shared genomes, all identical once the header fields are masked; the 11 it rebuilt are byte-identical to the control's (their provenance records differ only in key order) |
| Merged step 6, then step 7 with reuse AND production's reference set (`rf_pinned_reuse`; the setup of choice 3(i)) | works: 1,270 of 1,279 genomes linked, 9 rebuilt, 0.61 GB new on disk (16.9 GB apparent), 20 min, 38 GB peak. Against the unpinned merged run, 83 of 83,084 routing rows differ: 40 change the fragment's genome (16 of them also its route; 33 rows had 1914406.3), 43 only the reason text. The MAGs and the pool are the same |
| Header rewrite (option C) on production's genomes vs the control's rebuild | 1,278 of 1,278 byte-identical |
| Merged run's MAGs | contig sets disjoint; 923 contigs move from the unbinned pool into the added MAGs |

**The header fields.**
Production's step-7 genomes were built with the converter of before 12-16 (bvbrc_to_kbase_genome 066f41f1).
Today's (f6740bc0) takes the domain and ranks from the NCBI taxonomy.
In this sample it changes the domain of 409 of 1,281 step-7 genomes from Bacteria to Archaea, the scientific name of 1,176 (a family name becomes a species name), and the taxonomy string of all of them.
Feature content and probabilities are unchanged in every genome.
Production's greedy stage (12-20) already ran with today's converter, but it defers its genome objects to the export, so the step-7 genomes are the only written genome objects that carry the old headers.
No pipeline stage reads these fields; the genome objects carry them to KBase, where the domain can choose a genome's model template.
This is the repair left open after the 12-16 converter fix.

## Time

Gate sample, minutes per stage. FM's load was 2 to 14 (of 64 threads) from step 7 on, and about 40 to 50 during step 6.

| Stage | Production | Control (B) | Merged (A) | Peak RAM |
|---|---|---|---|---|
| recruit + recruit-qc (step 6, contigs) | 20.8 | 24.2 | 17.3 | 9.5 GB |
| reads on FM's GPU (map + import) | - | 4.7 | 4.6 | 7.3 GB |
| step 7 (fragments) | 34.3 | 27.9 | 21.4 | 37 GB |
| step 8 (cluster: contig and read maps) | 63 | 65.8 | 64.7 | 54 GB |
| greedy | - | 14.8 | 14.3 | 8.1 GB |
| cluster-pool | - | 20.1 | 19.2 | 8.9 GB |
| clearinghouse (local) | - | 8.7 | 8.8 | 11 GB |
| clearinghouse contig search on poplar | - | 4.1 | 8.8 | - |
| **total** | | **171** | **160** | |

- Step 6 is recomputed under every option because the MAG sets change; the difference between the control and the merged run there follows FM's load at the time, not the merge.
- In step 7 the E1 search takes 16 min in both runs; the merged run saves only the genome builds (3 min instead of 9.5).
- Production's records for step 8 and later are not compute times (step 8 was adopted from an earlier run; greedy and later are a 12-20 rerun over saved tables). Its step-8 time comes from its file times.
- Production's saved clearinghouse tables do not apply to new queries, so each sample needs the contig search on poplar again (4 to 9 min, 8 threads).

**The other samples.**
Each sample is scaled from its own production run (its step-7 and step-8 times and the size of its read map), not from 38 copies of this one, which is one of the smallest.

| Lane-hours, 37 samples | A (link) | B (rebuild) |
|---|---|---|
| step 6 (recruit, reads on GPU) | 22.3 | 22.3 |
| step 7 | 14.5 | 18.9 |
| step 8 | 67.0 | 67.0 |
| greedy, cluster-pool, clearinghouse | 46.0 | 46.0 |
| contig search on poplar | 4.0 | 4.0 |
| **total** | **154** | **158** |

- Per sample: 2.3 to 6.9 hours (median 4.2). The longest are SF2_A_H2O and R1_A_H2O.
- Wall time: about 2.2 days at 3 lanes on FM. Step 8 peaks at 54 GB, so 3 lanes fit beside FM's 20 GB floor. A fourth lane would need step 8 on TF (91 GB RAM), with the reference genomes (45 GB) copied there.
- The option C variants add about 4 minutes per sample to A.
- SF2_C_D1 gains no genome and holds none of the three MAGs under the CheckM1 floor, so it keeps its production outputs; under B or C only its headers would be redone.

## Disk

Gate sample, GB of new blocks on disk (du; a hard-linked file counts once, with production).

| Output | Control (B) | Merged (A) |
|---|---|---|
| run folder on / (step 6) | 1.5 | 1.6 |
| step 7 | 16.9 | 0.7 (16.8 apparent; the rest is linked) |
| step 8 | 3.5 | 3.5 |
| greedy, pool, clearinghouse | 2.6 | 2.6 |
| step-6 read work (`reads_route`: a copy of the recruit database + the read calls) | 1.3 | 1.4 |
| **total** | **25.9** | **9.8** |

The other 37 samples, projected the same way (new outputs go to the disk of the sample's production step 7, which hard links need: 17 samples on /mnt/hot, 20 on /mnt/cold):

| GB | free (12-27 11:15 AM CST) | A (link) | B (rebuild) |
|---|---|---|---|
| / | 306 | 80 | 80 |
| /mnt/hot | 153 | 186 | 430 |
| /mnt/cold | 229 | 232 | 554 |

- **A does not fit as it stands**, and B needs about 600 GB more than is free.
- The copy of the recruit database in `reads_route` (about 68 GB over the 37 samples, estimated from each sample's recruit database) is only needed until the reads are imported. The lane now deletes it after the import check: it is our own working copy, the database stays in the run folder, and later stages read only the imported calls.
  With that, A needs 155 GB on /mnt/hot, where 153 are free, and 195 of 229 GB on /mnt/cold. Removing my verification runs (49 GB on /mnt/hot) would leave 46 GB and 34 GB: still thin for disks other sessions also write to.
- Compressing outputs frees little here: step 8 and later are already gzip, parquet or npz. The large uncompressed files are the step-7 genome JSONs (573 GB in production; zstd -6 cuts them to 32%), but under A they are shared with the new runs.

## Decisions for Andrew

1. **Genome headers of step 7.**
   - (A) Link production's genomes: their headers stay as production's are today (pre-12-16 converter).
   - (B) Rebuild step 7: uniform new headers, +17 GB per sample. Does not fit on disk.
   - (C) Link the genomes and redo only the header fields; tested on the gate sample (equal to a rebuild, 4 min per sample). Three ways to store it:
     - write corrected copies: the same disk as B;
     - a table of corrected headers that the export applies: no disk, but every other reader of the files sees the old headers, so I advise against it;
     - rewrite the header fields in place in the shared files, keeping the old headers in a table: no extra disk, and production's own step-7 genomes (all 39 samples) get the corrected headers too. This changes production's files, reversibly. Not built or measured: a crash-safe write (temporary file, then rename) breaks the hard link, so every file would have to be linked again, and reuse has not been tested against rewritten files.
   - My suggestion: if changing production's header fields is acceptable, I build C in place and test it on the gate sample first; otherwise A now and the header repair as its own decision later.
2. **Disk.**
   Every option needs space freed on /mnt/hot and /mnt/cold first, about 50 GB or more beyond what the lane frees itself.
   Candidates, all for Andrew to choose:
   - each sample's superseded production outputs (step 6, step 8 and later: about 10 GB per sample; for the 37, 138 GB on /mnt/hot, 173 GB on /mnt/cold and 73 GB on /), deleted or moved off FM once its new run is verified;
   - my verification runs (control, pinned arm, the E1-only arm and the reuse-with-pin test: about 49 GB on /mnt/hot, 5 GB on /), once he has decided;
   - moving data to TF's main disk (414 GB free; not the 8 TB drive) or to poplar scratch.
3. **Reference set for the 37 samples.**
   - (i) Production's 12,844 genomes: the gate shows this reproduces production exactly, so every difference in the new runs comes from the merge itself. It leaves out the references fetched for the added genomes. In the gate sample that changes the genome of 40 unbinned fragments (of 83,084) against the unpinned merged run; the MAGs themselves are not affected. Tested together with reuse: it works (row above).
   - (ii) One fixed list for all samples: production's plus every reference the 37 preps fetch. This is production's own rule (every genome in the cache), so the added genomes' references are searched too. About 2% of the step-8 contig map's lines (12% as written) then change in every sample, as in the control.
   - Either way the list is fixed before the 37 runs start (all preps first), and the gate sample's merged run is redone with it (2.7 h).
   - I lean to (i): what the 265 genomes change can then be read directly, and it is the setting the gate verified. Growing the reference set can come later as its own step (for example with the novel-database rebuild).
4. **The shared reference cache.**
   The gate sample's prep (the refine step for the added genomes) fetched 1914406.3 into the shared cache `mag_pipeline/cache/ref_contigs` at 12-26 11:30 PM CST, as refine runs always do. My standing rules say this session never writes there, so I report it.
   Since then, every step-7 or step-8 run that does not pin the reference set, in any session, searches 12,845 genomes and no longer matches production. The 37 preps would add more.
   Should the preps write into the shared cache, write into a separate one, or is the pin (choice 3(i)) enough? And should 1914406.3 stay? I have removed nothing.
5. **Withdraw or trim** a failing production bin that shares contigs with added genomes.
   Proposed rule: withdraw it when the added genomes hold at least half of its bp, otherwise trim the shared contigs. In this sample: 2 withdrawn, 4 trimmed.

Also possible, not built: reusing step-8 hits of unchanged queries, which taxfold asked for.
Step 8 and later are 113 of the 154 lane-hours.
Reuse needs an edit to cluster.py (Andrew's approval) and works only with reference set (i), since a changed set shifts the split index.
The saving is not measured; perhaps 20 to 30 lane-hours.

## Addendum, 2026-12-28: the gate sample through the production lane

Andrew approved the setup on 12-28 at 1:15 AM CST (via taxfold): production's reference set (choice 3(i)), new fetches in a separate cache, production's step-7 labels corrected in place, and the withdraw/trim rule.
The gate sample then ran through the same lane (`mag_pipeline/tools/rf_lane.sh`) and code snapshot as the other 37 samples (`R2_restored_D_shore.rf_merged`, 2:05 to 4:49 AM CST, 164 min, 8.8 GB (8.2 GiB) new on disk).

| Check | Result |
|---|---|
| Lane vs the 12-27 pinned reuse run (`rf_pinned_reuse`), step 6 | identical: contig calls (84,085), gate, call evidence, 13,848,699 read calls |
| Lane vs `rf_pinned_reuse`, step 7 | identical: pool, E1 (1,572,329 lines), E2, routing; all 1,279 genomes equal once the header fields are masked. The header fields differ only because production's labels were corrected in between (409 Bacteria -> Archaea) |
| Spot check after step 7 | 20 of the 1,270 genomes linked from production rebuilt: 20 byte-identical |
| Lane vs the unpinned 12-27 merged run (`.rf`, 12,845 references) | step 6 identical; step 7 differs only through 1914406.3 (6,190 E1 lines, 83 routing rows); step 8 and later differ as the 12-27 control did (contig map 11.8% of lines as written, with queries named by pool index; not recounted by contig name, both runs are kept; member counts in most greedy clusters, 16 of 43,218 clearinghouse calls) |
| MAGs | 41 (38 - 2 withdrawn + 5 added; 4 trimmed) |

Records: `gate_R2D/lane_vs_pinned_reuse.{txt,json}`, `gate_R2D/lane_vs_rf1227.{txt,json}`; the lane's timing and disk tables are in the run's `logs/`.

## Notes

- Step-6 scores of the added genomes: CheckM1 equals taxfold's table; CheckM2 and GUNC differ by up to 1.5 points (a DIAMOND batch effect). checkm1-fixed was not needed (no MAG's contigs changed between the first and last iteration).
- Running from a code snapshot rewrote the shared lineage table cache/refdb/lineages.tsv once (12-27 1:03 AM CST, 12,845 rows), because its stamp records file paths. The content is deterministic; the pinned arm and the reuse-with-pin test, from the same snapshot, did not rewrite it.
- The merged runs hard-link production's step-7 genomes, so the two stay coupled: deleting or compressing one copy frees nothing while the other exists.
- A pinned step 7 (`--refdb-gids`) records itself as a pilot, and step 8 refuses a pilot unless `--allow-partial-step7` is given (recorded). Choice 3(i) would use this for every sample.
- The pinned arm took the same time as the control (step 7 27.5 min, step 8 64.8, greedy 14.6, cluster-pool 19.7, clearinghouse 8.7) and needed no poplar search.
- Records: `gate_R2D/` (comparisons, among them `pinned_vs_production.json` and `pinned_reuse_step7.json`; `gate_numbers.json`, `project_38.json`); scripts `compare_runs.py`, `gate_numbers.py`, `project_38.py`, `header_redo.py`; lane `mag_pipeline/tools/rf_lane.sh`. The `gate_R2D/` outputs are frozen records of test runs deleted on 2026-12-28: do not rerun these scripts into it (see "Frozen records" in `VALIDATION_FOR_PAPER_AND_SLIDES.md`).
