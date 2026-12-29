# FF split check of 2026-12-28: NOT VALIDATED (two read-profile tables that FM made)

MAG pipeline session, verdict written 2026-12-28 at 7:49 PM CST.
Criteria: `gate_R2D/ff_split_check/VALIDATION_CRITERIA.md`, declared at 2:40 PM CST, before the check run was built.
The first check (`FF_CHECK_RESULT.md`, NOT VALIDATED at 2:03 PM) failed on CheckM2's numbers; this second check moved every CheckM2 stage to FM.

## Verdict

- **NOT VALIDATED.** Criterion 1 fails on two tables: `clearinghouse/reads/profile_joint.tsv` and `clearinghouse/reads/read_taxonomy.tsv` differ in 2 rows each.
- In this split, both runs made those two tables on FM: the pool and the clearinghouse stay on FM.
  The difference is a tie in sylph between two copies of one genome, and the copy it picks changes from one run to the next on FM.
- Everything FF made is equal, and criteria 2 to 5 pass.
  The CheckM2 table that failed the first check (`pool/cluster_qc.tsv`) is now equal.
- The criteria are not changed after the result, so nothing FF made enters FM's runs.
  The FF driver stopped, and R2_C_H2O went back to FM's queue (its steps 7 to greedy, built on FF, stay on FF as evidence).
- Whether to use FF for steps 7 to greedy anyway is Andrew's decision (last section).

## Results by criterion

| # | Criterion | Result |
|---|---|---|
| 1 | Every `compare_runs.py --big` table equal; step-7 genomes equal; fresh build equal to `.rf_merged`'s `final/` and `iter*` | **fails**: 21 of 23 tables equal, including `recruit/contig_assignments.tsv`, `pool/cluster_qc.tsv`, `clearinghouse/contig_calls.tsv` (43,218 rows) and `clusters/work/reads.paf.gz` (48,476,603 lines). `profile_joint.tsv` (158 rows) and `read_taxonomy.tsv` (256 rows) differ in 2 rows each. Genomes: 1,270 of 1,279 linked by both runs; the other 9 meet the first check's rule (byte-equal genome, genome object and taxonomy files; provenance equal as JSON, its bytes differ only in key order). `final/` and `iter*` (186 files): equal by md5 except the title and time lines of `final/REPORT.md` |
| 2 | Pinned line equal to FM's lane | passes: byte-identical (md5 9e7cf0ed) |
| 3 | Spot check 20 of 20 on FF and on FM; DONE | passes: FF 20 of 20; FM 20 of 20 (7:08 PM and again 7:31 PM); DONE at 7:36 PM |
| 4 | `ff_strace_gaps2.sh` reports no GAP | passes: 11 paths that FM had and FF looked for in vain, all in the exempt classes (6 `__pycache__`, 2 git config, 2 forbidden write roots, 1 `lane.status`). The other 357 paths the script drops are not on FM at all; none was dropped for a newer modification time |
| 5 | Parts on their machines, pull guards passed, no failure from the empty CheckM2 and GUNC environments | passes: fm6 on FM (done 3:08 PM), ffmid on FF (3:08 to 5:10 PM), the guards passed at both pulls (5:11 PM and 6:40 PM), finish8 on FM (6:40 PM; again 7:31 PM after poplar came back) |

## The difference

| Row | Numbers (abundance, ANI, coverage) | `.rf_merged` (FM) picked | `.rf_splitcheck` (FM) picked |
|---|---|---|---|
| 1 | Sequence_abundance 0.0847, Adjusted_ANI 96.08 | GCA_963772635.1 (GTDB r232, s__JAUXFS01 sp963772635) | MGYG000494838 (MGnify) |
| 2 | Sequence_abundance 0.0672, Adjusted_ANI 95.89 | GCA_963772765.1 (GTDB r232, s__Bathyarchaeum sp963772765) | MGYG000494839 (MGnify) |

- The two MGnify genomes are the GTDB genomes' twins: ANI 99.99 and 100, accession match "exact" in `reference_maps/clearinghouse_r232_twins.tsv.gz`.
- Columns 3 to 14 of `profile_joint.tsv` (every number) are equal in all 158 rows; only the genome name differs.
- In `read_taxonomy.tsv`, the GTDB pick carries its GTDB r232 lineage. The MGnify pick carries none (`novel_rep:lineage_unavailable`), although the twin table names its GTDB species.

The tie is FM's and falls by chance:

- **Same inputs.** Both runs had the same reads (sha256), sylph 1.0.0, the same two databases (path, size, sidecar sha256) and 8 threads.
  Their read sketches, both made on FM, differ in the reads' path stored inside and in 705 other bytes of 104 MB: sylph's sketch of the same reads is not byte-identical from run to run either.
- **Reruns on FM** (`sylph_tie_rerun_FM/`): each sketch was profiled twice more.
  - All four reruns picked the GTDB copies for these two rows.
  - One rerun of `.rf_merged`'s own sketch picked the MGnify copy (MGYG000495493) for a third twin pair, where `.rf_merged`'s table has the GTDB copy (CAWANF010000001.1). So the same sketch on the same machine gives different picks.
- **Earlier runs.** In the first FF check, whose clearinghouse ran on FF, these two tables came out equal: the tie happened to fall the same way.
  `compare_runs.py` notes the same kind of one-row difference between production and the pinned control of the gate.

## What it means beyond FF

- **On FM alone, a rerun of any lane can change these two tables.** It can flip which copy of a twin a share of the no-hit reads is credited to, and a flip to the MGnify copy drops the GTDB lineage in `read_taxonomy.tsv`.
- **Exposure in the 11 lanes finished at 7:48 PM:** 65 of 2,667 joint-profile rows (2.4%) are genomes with a twin in the other database.
  - Per sample they hold 0 to 0.37% of the no-hit read pairs (mean 0.15%; `Sequence_abundance` is a percent of all no-hit pairs: R2_restored_D_shore's 158 rows sum to 7.89, the detected share in sylph's log).
  - These are upper bounds: a row can flip only when its twin scores exactly the same.
  - 12 of these rows went to the MGnify copy, and all 12 have no lineage.
- **Scope of "exactly reproduces".** The qualification applies to `read_taxonomy.tsv` only. The contig calls break ties by a fixed rule (an exact tie goes to `gtdb_r232`, then the smallest reference id), and `contig_calls.tsv` was equal.
- **A possible fix, not made:** use the contigs' tie rule for reads too, or give an MGnify twin its GTDB twin's lineage in `read_taxonomy.tsv`. It would be a code change, so it waits until the lanes on pinned code have finished, and it is Andrew's call.

## Decision for Andrew

Should FF's steps 7 to greedy be accepted on this evidence, although criterion 1 fails as written, or should FF stay out of the refine-first lanes?

- **If accepted:** record it as Andrew's waiver in a new FF folder whose `VALIDATED` quotes him and cites this verdict (`NOT_VALIDATED` stays). R2_C_H2O is an ordinary row of FM's queue now (near its end): its steps 7 to greedy, done on FF at 4:17 PM, can be copied back only if FM has not started it. The FF driver can then claim rows again: one lane at a time, about 72 minutes for steps 7 to greedy once FF's heavy slot is free.
- **If not:** FM runs every remaining row (5 lanes at a time).
- **Either way**, three more comparisons arrive on their own as FM's lanes pass greedy: R2_C_H2O, R2_B_H2O and R2_restored_H2O, whose steps 7 to greedy were also built on FF (R2_C_H2O in this split, the other two in the first check). They are the "few finished units" that Andrew's rule for mixing machines asks for; this check had one.

## After the verdict: Andrew's waiver (about 8:55 PM CST)

- Andrew: "the FF plan seems reasonable, why was it not validated?  validate it, since the long-term intention is to use FF as much as FM so it's environments and files should be set-up now for the jobs in these projects that are coming its way"; then "1)  sure".
- Recorded at 9:01 PM CST as `runs/salterns_rf/ff_split_accepted_2026-12-28/VALIDATED` (a waiver that quotes him and cites this verdict; `NOT_VALIDATED` stays). It covers the split as checked, with the same frozen scripts, on the row type the check covered (raw reads from run.json, production's step 7 on /mnt/hot).
- 9:00 PM: R2_C_H2O's steps 7 to greedy, built on FF, were pulled (guards passed) and finished on FM under its lane unit. 9:00 PM: the FF driver restarted from the accepted folder (2 lanes) and claimed R2_restored_C_black and R2_C_D1.
- The two other row types (raw reads only in FM's READS_ON_FM copy; production's step 7 on /mnt/cold) cover 12 of the 15 rows not started at 9 PM. One traced row of each (SF2_A_D1, R2_C_D2) runs in `runs/salterns_rf/ff_widen_2026-12-28/` under criteria declared at 9:01 PM, before either started; the driver takes those types only if both pass.
- Correction to "three more comparisons" above: R2_C_H2O was pulled, so only R2_B_H2O and R2_restored_H2O remain, and their FF copies come from the first check, where step 6 (with CheckM2's gate) also ran on FF. Their `recruit/` is compared with FM's first; only an equal step 6 makes them a test of the split.

## Events

- 2:46 PM: the check run was built (a fresh `rf-merge build` of the gate sample). At 3:08 PM step 6 was done on FM and the run was pushed to FF.
- 3:08 PM: the FF part started. It waited for FF's single heavy slot (held by R2_C_H2O's FF part) until about 4:07 PM, and was done at 5:10 PM.
- 5:16 PM: the pull broke after 3.9 GB ("connection unexpectedly closed"; FF stayed up). This session's container also restarted, so the pull was redone at 6:40 PM. Its second pass found no difference left.
- 7:08 PM: the finish stopped at the poplar contig search. poplar had been unreachable since before 3:44 PM.
- 7:27 PM: poplar answered again. The finish was rerun at 7:31 PM and reached DONE at 7:36 PM.
- 7:49 PM: NOT_VALIDATED was written. R2_C_H2O's FF lane ended, and the driver returned the row to FM's queue.

## Records

In `gate_R2D/ff_split_check/`:

- `VALIDATION_CRITERIA.md` and `NOT_VALIDATED`;
- `split_vs_merged.txt` and `.json` (the final comparison), and `compare_prelim_before_poplar.txt` and `.json` (the same comparison before the poplar search, without `contig_calls.tsv`);
- `nine_keys_rule.json` and the script that made it, `check_nine_keys.py`;
- `final_iter_md5.diff`, `strace_gaps_R2D_splitcheck.tsv`, and `sylph_tie_rerun_FM/` (the four rerun profiles; their sylph logs, which git ignores, are in `runs/salterns_rf/ff_split_2026-12-28/sylph_tie_rerun_FM/`).

The run folder `runs/salterns_rf/R2_restored_D_shore.rf_splitcheck`, the FF trace (on FF, `~/fm_mirror/home/strace_R2_restored_D_shore.rf_splitcheck.txt`) and FF's copies of the check run and of R2_C_H2O are kept until Andrew's decision.
