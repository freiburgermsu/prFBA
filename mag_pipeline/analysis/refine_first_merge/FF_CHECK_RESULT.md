# FF check of 2026-12-28: NOT VALIDATED

MAG pipeline session, 2026-12-28, 2:03 PM CST. All times US Central (CST).
The criteria were declared at about 10:20 AM, before any result (`gate_R2D/ff_check/VALIDATION_CRITERIA.md`; the live copy is in `runs/salterns_rf/ff_2026-12-28/`, with the `NOT_VALIDATED` file the lanes read).
This note gives the verdict, the evidence, the cause and what follows.

## Verdict

`NOT_VALIDATED` is written. Criterion 1 fails on two tables whose numbers come from CheckM2.
Every other table and every step-7 genome is equal.
The cause is CheckM2's design, not a fault of FF: its results depend on the order in which the file system lists its input files, and FF's disk lists them in a different order than FM's (details below).
Criterion 4 also fails as declared: FF lacked two inputs that FM has; neither changed a result in this sample.
Nothing of FF enters FM's runs.
The two FF lanes that had finished their FF part (R2_restored_H2O, R2_B_H2O) stop before their pull, and their rows go back to FM's queue.

## What ran

- Check run `R2_restored_D_shore.rf_ffcheck`, a fresh build of the gate sample from the same plan and prep as FM's `R2_restored_D_shore.rf_merged`.
- FF part, steps 6 to the local clearinghouse stage: 9:54 AM to 12:10 PM on FF, with strace on.
- Pull to FM: failed at 12:15 PM when FM's network dropped (12:11 to 12:15 PM; every ssh connection closed). Redone at 1:44 PM (unit `magp-rfFF-checkpull`, "pull ... done").
- Finish on FM (spot check on FM, poplar contig search, import): not run. poplar has been unreachable since the outage; its login needs Andrew.
- Comparison: `analysis/refine_first_merge/compare_runs.py R2_restored_D_shore.rf_merged R2_restored_D_shore.rf_ffcheck --big`, output `gate_R2D/ff_check/ff_vs_fm.{json,txt}` (run 1:46 to 1:59 PM).

## Criterion 1: every table equal. FAILS on two tables

| Table | Result |
|---|---|
| recruit/contig_assignments.pregate.tsv, membership_gated.tsv, call_evidence.tsv, read_assignments.parquet (13,848,699 rows) | equal |
| recruit/contig_assignments.tsv | **differs**: 835 of 84,085 rows, only in the reason text of three gate-reverted MAGs. The contamination change CheckM2 reports is +2.20 on FM and +1.74 on FF (maxbin2.Bin.024, 362 rows), +19.54 vs +19.33 (metabat2.bin.015, 373 rows) and +1.31 vs +1.05 (rf.cc1000_Q.cc.77, 100 rows). Columns 1 to 9, including status, are equal. |
| fragments/pool.tsv, e1/hits.paf.gz (1,572,329 lines), e2/hits.tsv.gz, routing.tsv | equal |
| step-7 genomes (1,279 keys) | equal: 1,161 linked by both runs; the other 118 have byte-equal genome, genome object and taxonomy files, and provenance equal as JSON (the bytes differ only in key order) |
| clusters/work/contigs.paf.gz (1,425,008), reads.paf.gz (48,476,603), targets.tsv (12,844) | equal |
| greedy: mag_credit, clusters, greedy_map, fragment_clusters (13,735,741), a1/b1 fragments | equal |
| pool/cluster_qc.tsv | **differs**: 5 of 6,798 clusters, only in CheckM2 completeness (for example 4.28 vs 4.34; 8.53 vs 8.60). All five fail QC on both machines. |
| pool/greedy_fold.tsv | equal |
| clearinghouse/reads/profile_joint.tsv, read_taxonomy.tsv | equal |
| clearinghouse/contig_calls.tsv | missing (the finish, which needs poplar, has not run) |

Criterion 2 (pinned line) holds: the lane's pinned line, 8 modules, equals FM's lane's.
Criterion 3 holds for the FF part (spot check 20/20); the finish's spot check on FM did not run.

### Cause: CheckM2 depends on the order of its input files

CheckM2 1.1.0 lists the protein files it wrote with `os.listdir` (unsorted; `checkm2/fileManager.py` line 182, `verify_prodigal_output`, called from `predictQuality.py` line 105; corrected 2026-12-28 9:10 PM CST: this note first cited line 97, a branch used only with `--resume`, which the pipeline does not pass).
It then runs DIAMOND 2.1.11 (`--max-target-seqs 1`, block size 2) on chunks of 250 genomes, taken in that order.
On ext4 the listing order follows a hash of the file names that is seeded per file system.
So FM's /mnt/hot and FF's disk make different chunks: none of the pool QC's 13 chunks holds the same genomes on both machines.
DIAMOND's hits depend on which genomes share a chunk: 7 of about 20,640 hit lines differ, although the protein files are identical (for example, FF finds a hit for greedy.0044 at e-value 1.9e-15 that FM does not).
CheckM2's completeness and contamination follow those hits.

Test (1:56 PM; scratch, not kept): the same 10 clusters run alone with the lane's command (8 threads, `--allmodels`).
On FM and on FF they give the same numbers, apart from one value 0.01 apart (4.28 vs 4.27, from TensorFlow's CPU kernels: FF's 7950X has AVX-512, FM's 3970X does not).
Both differ from each machine's own full-batch values for some clusters (greedy.0044: 12.38 alone on both, 12.09 in FM's batch of 3,154).

What follows:
- No run on FF can reproduce FM's CheckM2 numbers exactly. A decision near a threshold (the step-6 gate reverts at a contamination change above 1.0; the pool keeps by completeness and contamination) can flip. Here none did.
- The same would hold on FM between two of its file systems. It does not arise in this run: production's step 8 and pool are on /mnt/hot for every sample checked (R1_A_H2O, SF2_A_H2O, R1_B_D1, R2A_A_H2O, whose step 7 is on /mnt/cold, and R2_restored_D_shore), as are the lanes' (STEP8_OUT), and the step-6 gate runs in the run folders on / in both.
- FM is reproducible run to run on the same file system: production and the reruns on /mnt/hot gave equal pool tables (gate report).

## Criterion 4: no input that FM has and FF lacks. FAILS as declared

`ff_strace_gaps.sh` result: `gate_R2D/ff_check/strace_gaps_R2D_ffcheck.tsv.gz` (272,345 failed calls; 10,966 paths exist on FM and are missing on FF).

| Missing on FF | What reads it | Effect in this sample |
|---|---|---|
| 124 links in `mag_pipeline/cache/genomes` point into older code snapshots (prod_gate_2026-12-04 55, s78_dna_p02_2026-12-11 67, prod_v3_2026-12-06 1, s78_n1000_2026-12-10 1), whose `prFBA/bvbrc_cache` link was not copied to FF, so the links dangled there | step 7's reuse guard (`fragments._try_reuse`: "source cache file written since the build") | FF rebuilt 109 genomes that FM linked (1,161 linked vs 1,270) and pointed the links through `rf_2026-12-28` to the same shared file. The rebuilt genomes are equal (above). R2_restored_H2O rebuilt 11 and R2_B_H2O 1 for the same reason. The gap script missed this: it drops paths that exist on FF when it runs, and the lane had re-created the links by then. |
| 10,945 target paths in `pins_2026-12-28/production_cluster_targets.tsv` under the s78_dna_p02_2026-12-11 snapshot (948 cache, 9,997 panel) | step 8, `cluster.read_targets_list`: a listed path that is not a file falls back to its genome id, which `refdb.targets` resolves in the live tree | same files: on FM those snapshot folders are links into the live tree. targets.tsv and both step-8 maps are equal. |
| five production genome objects under `salterns_all/R2_restored_D_shore/iter0/synth/genome_objects/` | cluster-pool, `gene_seqs.resolve_rebuilt` (a realpath comparison; the files are not opened) | same result: realpath gives the literal path on both machines |
| `salterns/reassembly_2026` and its parent | `common.FORBIDDEN_WRITE_ROOTS` (realpath only) | declared exempt |
| `__pycache__` files, `/mnt/hot/magp_s78/lane.status` | Python, the memory reserve | declared exempt |
| `~/.gitconfig`, `~/.config/git/ignore` | git, from `code_provenance()` | none: provenance runs `git status` per code file, and the global ignore names only `.claude/settings.local.json` |

The 33 distinct relative paths that failed (git internals such as `.git/MERGE_HEAD`, Python start-up files, matplotlibrc, CUDA headers) exist on FM neither under the repository, the home folder nor mag_pipeline.

## What happened after the verdict

- `NOT_VALIDATED` was written at 2:03 PM. R2_B_H2O ended at 2:04 PM and R2_restored_H2O at 2:05 PM, both before their pull ("stays on FF only").
- The FF driver reset both units ("the row goes back to FM's queue"), wrote `STOP` and ended at 2:06 PM.
- FM's queue had not reached those two rows (it starts from the head of the list; the FF driver claims from the end), so it recorded no failure and wrote no PAUSE. It will start both as ordinary FM lanes; their FM run folders were not changed by the push.
- FF holds nothing of ours now: no unit, no index copy in RAM, the GPU idle. The CheckM2 test folder on FF was removed.
- FF's copies of the three runs (`~/fm_mirror` on FF, 374 GB) stay until this note is in git; they are not used.
- The check's run folder on FM (`R2_restored_D_shore.rf_ffcheck`, pulled) stays as a record; it is not a production run.
- The check's finish (spot check on FM, poplar contig search, import) is not run and is moot: it runs on FM and poplar, so it says nothing about FF.
- `STOP` and `NOT_VALIDATED` stay in `runs/salterns_rf/ff_2026-12-28/`. A later check of another split gets its own dated folder and criteria; these files are not removed.

## Next step for FF (the bar for this check stays as declared)

FF takes only the stages that do not run CheckM2: step 7 (fragments), step 8 (cluster) and greedy. All of these were byte-equal here, including the 48-million-line read map.
FM runs step 6 (its gate runs CheckM2), then the pool QC (CheckM2) and the clearinghouse after the pull, so every CheckM2 number comes from FM's file systems, as in production.
Before that: fix the mirror (the snapshot links behind `cache/genomes` on FF, and FF's `cache/genomes` reset to FM's), make `ff_strace_gaps.sh` report paths that the lane created later, and declare a new check for the split before it runs.
FF would then add one step-8 slot beside FM's three (step 8 peaks at 54 GB; FF has 93 GB).
This follows Andrew's request to give FF part of the load; nothing of FF enters FM's runs until that new check passes.
