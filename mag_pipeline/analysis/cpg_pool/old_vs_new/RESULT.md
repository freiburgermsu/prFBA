# Old (taxfold chain) vs new (pipeline greedy stage) on the salterns production samples: result

Written Sat 2026-12-19, 7:30 PM CST. The pipeline owner reviewed it (two corrections applied, 7:37 PM CST).

Pre-declaration: `PREDECLARE.md` beside this file, with Revisions 1 and 2 and the note of 2026-12-17. Andrew,
2026-12-16: "compare the results between the new and old pipelines to assess value of the new pipeline".

Data, all 39 samples in one run of `compare_old_new.py` (no `--samples`; finished 2026-12-19 1:04 PM CST):
`old_vs_new_all.tsv` and `old_vs_new_all.json`. Every value equals the per-sample rows committed from 4ac3ad9 through
230618d (`old_vs_new_a11_<S>.*`); the only differences are integers that print as floats in one file and as integers in the
other. New side: the owner's redo lanes (`magp-greedyL2-lanes`, snapshot `greedy_L2_2026-12-17`), done 2026-12-19 3:48 AM
CST with 39 of 39 landing-2 gates ok (`/mnt/hot/magp_greedyB/redo_L2/<S>.gate.json`). Old side: `_cpg_prod/<S>/build/`
and `_cpg_pool/<S>/shadow/`.

Totals say how many samples they cover: **27** (both pipelines ran), **12** (new pipeline only) or **39** (all).

## Verdict against the pre-declared rules

The verdict uses Revision 1's bar ("same build"). Revision 1 replaced the original "same output" bar on 2026-12-16,
before any amendment-11 build existed. Under the original wording, "identical clearinghouse queries" fails in 27 of 27
by design: A1 takes credited contigs out of the queries. The query change is reported under the clearinghouse below.

| Pre-declared rule (27 samples) | Result |
|---|---|
| Same build: step-8-hit agreement over fragments assigned on either side ≥ 0.99 (read pairs and contigs), alive-genome Jaccard ≥ 0.95 | **26 of 27**. R1_A_H2O: contigs 0.9890 (read pairs 0.9960, Jaccard 0.9954) |
| A sample below the bar is attributed to amendment 11 only if its new build stopped earlier | R1_A_H2O stopped at round 15; the old build ran to the 30-round limit. Attributed to **amendment 11**; unexplained: **none** |
| The new build stops at the replayed round (median 4, range 3–26) | **27 of 27**. New rounds: median 4, range 3–26 |
| Agreement ≥ 0.999 where the replay cut under 0.1% of moves | expected in **16**, met in **16 of 16** |
| Differences concentrate in R1_A_H2O, R2A_B_H2O, R2_A_D1, R2_B_H2O (old 30-round limit) and R2_A_H2O | **Agreement: yes.** The five lowest minimum agreements are exactly these five (0.9890–0.9962; the next is R2A_C_H2O, 0.9976). **Jaccard: partly.** The four lowest are R2_A_H2O 0.9883, R2_C_H2O 0.9917 (not named), R2_B_H2O 0.9925 and R1_A_H2O 0.9954. The replay cut more than 0.1% in R2_C_H2O, so 0.999 was not expected there |

Pooled over the 27 (sums of counts), agreement on step-8-hit fragments assigned on either side is 0.99904 for read
pairs and 0.99913 for contigs. Over all fragments it is 0.99981 and 0.99967. The lowest Jaccard is 0.9883 (R2_A_H2O).

The attribution rule could not return "unexplained" in this comparison: all 27 new builds stopped earlier than the old.
The control against a defect in the port is therefore the tol-None parity (below, 27 of 27 exact). That build differs
from the amendment-11 build only in `stop_tol`.

## Per chain sample

| Sample | Rounds old → new | Old stop | Same build | Attribution | Read pairs agree* | Contigs agree* | Genome Jaccard | 0.999 expected / met | Outcome changes (B1 / a11 / both / unexpl.) | A1 contigs | Build min old → new |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R1_A_D1 | 6 → 4 | fixed_point | yes | same | 1.0000 | 1.0000 | 1.0000 | yes / yes | 48 (48 / 0 / 0 / 0) | 1919 | 31 → 17 |
| R1_A_D2 | 6 → 3 | fixed_point | yes | same | 0.9998 | 0.9997 | 0.9999 | yes / yes | 50 (48 / 1 / 1 / 0) | 1590 | 16 → 8 |
| R1_A_H2O | 30 → 15 | limit | no | amendment_11 | 0.9960 | 0.9890 | 0.9954 | no / – | 7 (4 / 1 / 2 / 0) | 367 | 135 → 31 |
| R1_B_D1 | 11 → 4 | fixed_point | yes | same | 0.9999 | 0.9999 | 0.9999 | yes / yes | 50 (49 / 0 / 1 / 0) | 1333 | 95 → 13 |
| R1_B_D2 | 9 → 3 | fixed_point | yes | same | 0.9999 | 0.9996 | 0.9997 | yes / yes | 48 (47 / 0 / 1 / 0) | 1748 | 77 → 9 |
| R1_B_H2O | 18 → 16 | fixed_point | yes | same | 1.0000 | 1.0000 | 1.0000 | yes / yes | 16 (16 / 0 / 0 / 0) | 491 | 58 → 17 |
| R1_C_D1 | 10 → 4 | fixed_point | yes | same | 0.9991 | 0.9990 | 0.9991 | no / – | 36 (32 / 4 / 0 / 0) | 823 | 55 → 9 |
| R1_C_D2 | 6 → 4 | fixed_point | yes | same | 1.0000 | 1.0000 | 1.0000 | yes / yes | 27 (27 / 0 / 0 / 0) | 893 | 71 → 9 |
| R1_C_H2O | 28 → 6 | fixed_point | yes | same | 0.9982 | 0.9997 | 0.9993 | no / – | 20 (18 / 2 / 0 / 0) | 672 | 73 → 8 |
| R2A_A_D1 | 12 → 3 | fixed_point | yes | same | 0.9987 | 0.9993 | 0.9992 | no / – | 44 (40 / 3 / 1 / 0) | 1323 | 87 → 11 |
| R2A_A_D2 | 11 → 5 | fixed_point | yes | same | 0.9998 | 0.9996 | 0.9999 | yes / yes | 43 (40 / 1 / 2 / 0) | 725 | 98 → 14 |
| R2A_A_H2O | 19 → 17 | fixed_point | yes | same | 0.9999 | 0.9999 | 1.0000 | yes / yes | 36 (36 / 0 / 0 / 0) | 1033 | 69 → 23 |
| R2A_B_D1 | 14 → 10 | fixed_point | yes | same | 0.9999 | 0.9999 | 1.0000 | yes / yes | 24 (22 / 2 / 0 / 0) | 166 | 129 → 18 |
| R2A_B_D2 | 13 → 9 | fixed_point | yes | same | 0.9989 | 0.9995 | 0.9997 | no / – | 45 (43 / 2 / 0 / 0) | 649 | 146 → 17 |
| R2A_B_H2O | 30 → 26 | limit | yes | same | 0.9962 | 0.9983 | 0.9997 | no / – | 21 (19 / 1 / 1 / 0) | 525 | 505 → 27 |
| R2A_C_D1 | 10 → 4 | fixed_point | yes | same | 0.9994 | 0.9999 | 0.9999 | yes / yes | 27 (25 / 2 / 0 / 0) | 809 | 462 → 8 |
| R2A_C_D2 | 7 → 4 | fixed_point | yes | same | 1.0000 | 1.0000 | 0.9997 | yes / yes | 63 (63 / 0 / 0 / 0) | 3636 | 151 → 7 |
| R2A_C_H2O | 15 → 10 | fixed_point | yes | same | 0.9976 | 0.9992 | 0.9997 | no / – | 30 (24 / 4 / 2 / 0) | 563 | 194 → 19 |
| R2_A_D1 | 30 → 4 | limit | yes | same | 0.9953 | 0.9906 | 0.9986 | no / – | 58 (50 / 5 / 3 / 0) | 2931 | 230 → 9 |
| R2_A_D2 | 11 → 6 | fixed_point | yes | same | 0.9998 | 0.9999 | 0.9998 | yes / yes | 13 (11 / 1 / 1 / 0) | 502 | 77 → 12 |
| R2_A_H2O | 25 → 6 | fixed_point | yes | same | 0.9962 | 0.9977 | 0.9883 | no / – | 12 (1 / 11 / 0 / 0) | 522 | 92 → 6 |
| R2_B_D1 | 7 → 4 | fixed_point | yes | same | 1.0000 | 0.9999 | 1.0000 | yes / yes | 37 (35 / 2 / 0 / 0) | 614 | 66 → 9 |
| R2_B_D2 | 6 → 4 | fixed_point | yes | same | 1.0000 | 1.0000 | 1.0000 | yes / yes | 55 (55 / 0 / 0 / 0) | 2931 | 186 → 13 |
| R2_B_H2O | 30 → 6 | limit | yes | same | 0.9971 | 0.9985 | 0.9925 | no / – | 4 (0 / 4 / 0 / 0) | 487 | 102 → 7 |
| R2_C_D1 | 6 → 4 | fixed_point | yes | same | 1.0000 | 1.0000 | 1.0000 | yes / yes | 44 (44 / 0 / 0 / 0) | 968 | 50 → 9 |
| R2_C_D2 | 6 → 4 | fixed_point | yes | same | 1.0000 | 1.0000 | 1.0000 | yes / yes | 36 (36 / 0 / 0 / 0) | 1484 | 14 → 10 |
| R2_C_H2O | 15 → 4 | fixed_point | yes | same | 0.9988 | 0.9997 | 0.9917 | no / – | 3 (0 / 3 / 0 / 0) | 776 | 51 → 5 |

\*Over the fragments step 8 hit that are assigned on either side, which is the declared base. Build minutes are wall
time (see Cost). R2_A_D1 and R2_B_D2 both credit 2,931 contigs by coincidence: they have 4,717 and 4,689 MAG-placed
no-hit contigs, and credit goes to 70 and 86 MAGs.

## Genome sets: every new set contains the old one

In all 27 samples the Jaccard equals old alive ÷ new alive. Since the intersection can be no larger than the old set
and the union no smaller than the new set, this holds only when the old set lies inside the new. **No genome is in the
old set alone, in any sample.** The new builds add 97 genomes over the 27 samples (0–16 per sample, 174,040 →
174,137). These are genomes the old build removed in rounds that amendment 11 does not run. The gaps are widest in the
H2O samples with about 1,300 genomes, where a dozen added genomes weigh most:

- R2_A_H2O: +16 of 1,370;
- R2_C_H2O: +11 of 1,324;
- R2_B_H2O: +10 of 1,336;
- R1_A_H2O: +16 of 3,454.

Reference lists of the shared genomes are identical as sets in a median 0.9995 of genomes (minimum 0.983), and
in order in a median 0.9991 (minimum 0.974). The genomes holding more than 1,000 read pairs (the set chosen for objects)
have a Jaccard median of 1.000 and a minimum of 0.982 (R1_A_H2O: 169 old, 168 new).

## R1_A_H2O, the one sample below the same-build bar

- It misses on contigs only: agreement 0.9890, against 0.99. Read pairs are at 0.9960 and the Jaccard at 0.9954; both
  pass.
- The old build ran out at the 30-round limit without converging. The new build stopped on tolerance at round 15, which
  is the replayed round. The pre-declaration named it as a place where differences should concentrate.
- **Its Jaccard gap of 0.0046 is entirely genomes added by the new build: 3,438 of 3,454.** All 3,438 old genomes are
  kept, plus 16 new ones. Of the 16, 7 fail QC, 9 are not assessable and none is pooled.
- **The pool's outcome changes carry none of the gap.** Its 7 outcome changes are on genomes in both sets, all
  FAILED_QC → NOT_ASSESSABLE (B1 4, amendment 11 1, both 2). No genome is pooled on either side.
- Of the genomes holding more than 1,000 read pairs, the old build has 169 and the new 168 (Jaccard 0.982).
- It also holds most of the read-pair A1 credit: 160,610 of the 186,652 pairs credited over the 27 samples (86%).
  This is the concentration Andrew is reviewing with the A1 bar.

## Pool QC (M4, 27 samples)

| Outcome | Old | New |
|---|---|---|
| FAILED_QC | 61,558 | 60,727 |
| NOT_ASSESSABLE | 112,476 | 113,404 |
| POOLED_MQ | 6 | 6 |
| Total | 174,040 | 174,137 |

- **Pooled set: identical in 27 of 27, which rests on 6 genomes in total.** Six samples pool one genome each, the same
  genome on both sides: R1_A_D2, R2A_A_D1, R2A_C_D2, R2_A_D1, R2_A_D2, R2_C_H2O. The other 21 pool none on either side.
  No pooled label changed.
- **Outcome changes:** 897 of the 174,040 genomes in both sets.
  - Direction: FAILED_QC → NOT_ASSESSABLE 891, NOT_ASSESSABLE → FAILED_QC 6.
  - Attribution: B1 833 (the genome lost step-8 no-hit members), amendment 11 49, both 15, unexplained 0.
- **The 97 added genomes:** 54 FAILED_QC and 43 NOT_ASSESSABLE.
- **Median CheckM2 completeness of the scored genomes:** equal in 21 samples. In the other 6 it moves by at most 0.02
  points (range 4.92–6.38%).

## Clearinghouse (M5)

### Landing-2 totals

The owner's totals, recounted here from the 39 gate records `redo_L2/<S>.gate.json`. All 39 gates recorded one A1
bar, `{"contig_min_cols": 500, "contig_min_identity": null, "exclude_gate_reverted": false, "pair_bar": [0.8, 0.96]}`:

- contigs need at least 500 alignment columns to the placed MAG, with no identity floor, and gate-reverted contigs are
  not excluded;
- read pairs need at least 80% of the pair aligned at identity m/c ≥ 0.96.

Andrew is still reviewing this bar. Changing it re-runs only the format and the export; the build is not rebuilt.

| | 39 samples | 27 chain | 12 new only |
|---|---|---|---|
| A1 contigs credited / MAG-placed no-hit contigs | 45,704 / 73,268 (113.94 Mbp credited) | 30,480 / 49,591 | 15,224 / 23,677 |
| A1 read pairs credited / MAG-placed no-hit pairs | 191,658 / 5,283,787 (3.63%) | 186,652 / 4,543,048 (4.11%) | 5,006 / 740,739 |
| B1 (step-8 no-hit fragments with no greedy-genome membership) | 4,530 contigs (9.65 Mbp), 6,946 pairs | | |
| Contig queries exported / all no-hit contigs | 1,310,951 / 1,356,655 | | |
| Gate checks: queries gone = A1 contigs; exported pairs = no-hit minus credited | 39 / 39; 39 / 39 | | |

The 27-sample pair credit, 186,652 of 4,543,048 (4.11%), equals the figure given for the 0.96 bar in Revision 2 item 9.

Fold labels (39 samples, gate records, `evidence.fold_labels`):
- 2,925 fold candidates: 2,750 FAILED_QC and 175 NOT_ASSESSABLE. No QC-passed genome is a candidate.
- All 2,925 carry a fold label; 614 of them have no pooled target (`folds:no_pooled_target`).
- The folded genomes hold 26,245,013 read pairs and 150,850 contigs.

### Contig queries (27 samples)

- **The new queries are a subset of the old in all 27.** Old minus new is exactly the set of contigs A1 credits
  (`queries_gone_eq_a1` 27 of 27; queries gone but not credited: 0).
- **Count:** 963,991 old → 933,511 new. The difference, 30,480, is the 27-sample A1 contig credit.
- **The contig search was not re-run.** For the 27 chain samples, the new clearinghouse imported the old chain's skani
  tables whole (`export.json` `hits.source` "import-hits ..."). Those tables searched the full no-hit contig set, whose
  sha256 equals the new export's `contigs_sha256_all_nohit`. The 12 new-only samples kept their 2026-12-16 tables in
  place. The search output is therefore shared by construction, and this comparison does not test it independently.

### Reads (27 samples)

- **Read files:** sha256 differs in 27 of 27, by design. In every sample, old minus new exported read pairs equals that
  sample's A1 pair credit. The landing-2 gate checks the same equality on the new side alone. This script does not
  recompute read-pair A1.
- **GTDB-only profile, the like-for-like comparison:** both sides have `profile_gtdb_r232.tsv`. Genome counts are equal
  in 27 of 27, and the no-hit-pair shares differ by at most 0.003 percentage points (median 6.11% on both sides).
- **Joint profile (GTDB r232 + novel representatives, flagged per row), new side only:**
  - median 5.53% of no-hit pairs to GTDB and 2.54% to the novel representatives, 7.79% in total;
  - per sample, the joint profile explains a median 2.26 percentage points more of the no-hit pairs than GTDB alone
    (minimum 0.86).
  - It has no old counterpart.
- **12 new-only samples:** GTDB-only median 4.76%; joint median 4.24% GTDB and 3.01% novel.

## Cost (M6, 27 samples)

**Rounds, the load-free measure: 391 old → 189 new (−52%).**

Wall time is reported, not ranked. FM's load differed between the runs, and **numpy huge pages differed: on for all 27
old builds and off for all 27 new.** The chain's `run_chain.sh` did not set `NUMPY_MADVISE_HUGEPAGE=0`; every new build records
`numpy_hugepages` "off" in its `build.json`.

| | Old chain (huge pages on) | Tol None, the owner's parity builds (off) | New, amendment 11 (off) |
|---|---|---|---|
| Rounds | 391 (27 samples) | 385 (26 samples) | 189 (27) / 185 (the same 26) |
| Build wall time, summed | 55.3 h | 9.73 h | 5.72 h (27) / 5.56 h (the same 26) |
| Wall time per round | 509 s | 91 s | 109 s |
| Peak memory, maximum | 17.77 GiB | | 18.12 GiB |

- **Most of the 55.3 h → 5.7 h drop is the huge-page setting, not amendment 11.**
  - Old builds spent 163,920 system seconds against 34,592 user seconds.
  - Per round, the old builds took 509 s and the tol-None builds, with huge pages off, 91 s.
- **What amendment 11 saves:** the tol-None parity builds have huge pages off and the same build otherwise. Against them,
  amendment 11 cuts rounds from 385 to 185 and wall time from 9.73 h to 5.56 h (26 samples).
  - R2_C_D2 is left out: its tol-None build predates the huge-page fix and does not record the setting.
  - Wall time on the two sides is still confounded by load. For example, R1_A_D1 took longer with amendment 11, 1,010 s
    for 4 rounds against 605 s for 6.
- **Peak memory:** the new side reports `ru_maxrss` of the build process (`build.json`); the old side reports
  `/usr/bin/time -v`. User and system seconds are not recorded on the new side.

## The 12 samples without an old chain (descriptive)

| Sample | Rounds | Stop | Last-round moved share | Alive genomes | Build min | A1 contigs | Pooled |
|---|---|---|---|---|---|---|---|
| R2_restored_C_black | 4 | tolerance | 0.00011 | 7817 | 7 | 1052 | 1 |
| R2_restored_D_shore | 5 | tolerance | 0.00044 | 6840 | 9 | 2357 | 2 |
| R2_restored_H2O | 8 | tolerance | 0.00060 | 1599 | 5 | 1923 | 0 |
| SF2_A_D1 | 5 | tolerance | 0.00040 | 8260 | 14 | 240 | 0 |
| SF2_A_D2 | 3 | tolerance | 0.00060 | 8694 | 9 | 583 | 0 |
| SF2_A_H2O | 13 | tolerance | 0.00046 | 8698 | 36 | 820 | 0 |
| SF2_B_D1 | 3 | tolerance | 0.00049 | 8678 | 12 | 476 | 0 |
| SF2_B_D2 | 3 | tolerance | 0.00074 | 8590 | 9 | 431 | 0 |
| SF2_B_H2O | 15 | tolerance | 0.00085 | 6951 | 23 | 2373 | 0 |
| SF2_C_D1 | 9 | tolerance | 0.00082 | 8679 | 22 | 273 | 0 |
| SF2_C_D2 | 4 | tolerance | 0.00072 | 7815 | 8 | 476 | 0 |
| SF2_C_H2O | 30 | **limit** | **0.00379** | 7003 | 62 | 4220 | 0 |

12 samples: 102 rounds, 3.64 h of build wall time, peak memory 13.51 GiB. **SF2_C_H2O is the one amendment-11 build
that reached the 30-round limit without meeting the tolerance.** Its last round moved 0.38% of fragments, 3.8 times the
tolerance. It also credits the most A1 contigs of any of the 39 samples. It is an open item (below).

## What the new pipeline adds (listed, not scored)

- **A gate record per run** (`redo_L2/<S>.gate.json`, `landing2_gate.py`). It checks:
  - build and format versions;
  - the A1 bar actually used;
  - B1 and A1 counts against the format;
  - per-MAG credit sums;
  - that pool keys match the greedy key;
  - that the export's queries gone equal the A1 contigs;
  - that exported read pairs equal no-hit pairs minus those credited.
  The chain had no such record.
- **Content keys and versions per sub-stage** (targets, map, hits, build, format; `greedy.VERSIONS`). A key hashes the
  previous key, the version, the inputs and the parameters. Raising a version marks every earlier output stale: build
  version 2 is amendment 11.
- **Restartable sub-stages:** `--redo build` or `--redo format`. A change to the A1 bar re-runs the format and the
  export without a rebuild. The stage refuses `--redo format` behind a stale build.
- **Refusals in the redo lane** (`greedy_lane_redo.sh`):
  - a dry run (`--dry-run`) must show the planned redo before anything is written;
  - in build mode, a sample needs taxfold's parity row with `parity_exact` true and no failures;
  - a failed gate stops the lane;
  - the lane waits for memory before a build (exit 7 after 48 h without room);
  - pre-merge code is pinned by sha256 (`premerge_prfba_pins_2026-12-16/SHA256SUMS`).
- **Recorded parameters:** the A1 bar, `stop_tol`, the huge-page setting, wall time and peak memory are written into
  each run's records, so a result names the rule that produced it.
- **The joint read profile**, flagged per database (new; no old counterpart).

## Port parity at tol None (a separate control, not amendment 11)

Before the redo, the owner built every chain sample through the stage at tol None (build version 1).
`compare_old_new.py` compared each against the old chain (`parity/old_vs_new_parity_<S>.*`):

- **27 of 27 rows are `parity_exact`:**
  - all-fragment and step-8-hit agreement 1.0;
  - Jaccard 1.0;
  - identical ordered reference lists;
  - equal iterations, alive counts, stop reasons and fold outcomes.
- The two tol-None builds without a chain (R2_restored_H2O, SF2_A_H2O) are kept with checksums under
  `/mnt/hot/prfba_taxfold_runs/_ovn_tolnone/`.
- Build version 2 differs from version 1 only in `stop_tol 0.001` (commit 6e934d7). Every difference in the table above
  is therefore the stop rule's, plus landing 2's designed changes to the format, pool and clearinghouse.

## Caveats

- **Code provenance of the redo lanes:**
  - The lanes ran from snapshot `greedy_L2_2026-12-17` with pinned pre-merge copies of the four prFBA files that the vote
    port changes.
  - The live tree merged the port at 6:35 AM CST on 2026-12-18 (89face7, pushed in 8fef613 on hardware-aware-alignment-dispatch). Run records written after that read
    `git_head` 89face7, but the files executed are the pinned copies.
  - To tell which code a build ran, read the per-file sha256, not `git_head`.
- **Wall time:** confounded by load on FM and by the huge-page setting (above). It is descriptive only.
- **Memory cap of the full run:** the full comparison run grew from 13 GiB to 29 GiB over its first samples. Its unit's
  memory cap was raised to 32 GiB at runtime, and the run completed. Its output equals the per-sample rows.
- **Contig search:** shared by construction, so not tested independently (see Clearinghouse).
- **Pooled-set agreement:** it rests on 6 genomes in total.

## Compute

- The comparison ran on FM's CPU: pandas and pyarrow over parquet and TSV, one sample at a time under a `systemd-run`
  unit, up to 29 GiB. It is a join and count over a few files per sample, with no step that would gain from a GPU.
- The builds compared are the owner's (cpg_algos G1m, numpy, CPU) and the chain's (CPU). Nothing here ran on a GPU.

## Open items (decisions are Andrew's)

1. **The A1 bar:** read pairs 0.96 vs 0.97 vs 0.80, or tiers; a contig identity floor. 86% of the 27-sample pair
   credit is in R1_A_H2O. A change re-runs the format and the export only.
   *Decided 2026-12-20, 9:45 PM CST: see the note below.*
2. **SF2_C_H2O reached the 30-round limit under amendment 11** (last-round moved share 0.0038). Options: keep it as it
   is, or raise the limit for that sample.
   *Decided 2026-12-20, about 11:35 PM CST: keep the current round limit.* Andrew: "keep the current loop limit for MAG
   refinement and don't worry if one of the samples has a slight but meaningful deference after this change, as is the
   case with SF2_C_H2O." SF2_C_H2O's build stays as it is, and no sample's limit changes.
3. **Decks and `prFBA.tex`:** after Andrew has seen this result, move them to new-pipeline-only content, with
   regime labels.
   *In progress from 2026-12-20, about 11:35 PM CST: Andrew asked to make the paper current with what is implemented and
   push it.*

## Note added 2026-12-20, 9:45 PM CST: Andrew's A1 decisions

After reading this result, Andrew set A1's rules (two question cards in the taxfold session, about 9:35 PM CST). His reason:
"the point of the read/contig creditation is to have these reads be represented somehow in modeling ... mapping to the
closest QC-passing MAG seems like the best possible way to do that ... the goal is to utilize as much of the genomic
content as possible within reason".

1. Read pairs: credited at identity m/c ≥ 0.92 with no coverage floor, replacing cov ≥ 0.8 and id ≥ 0.96. This is the
   F1 argmax in `mag_pipeline/analysis/a1_pair_bar/`. On the 27 chain samples it credits 4,009,623 of 4,543,048 placed
   pairs, against 186,652. Contigs are unchanged. The held-out test's precision at this bar is 0.252 with balanced
   weights and 0.061 with natural counts. In R1_A_H2O, which holds 66% of this credit, it is 0.088. So most credited
   pairs come from organisms other than the MAG, which align to it at a median identity of about 0.94; the MAG stands
   in for them. (The question card put this as "about 3 in 4 from a relative", which is the balanced figure.)
2. A1 credits only QC-passing MAGs (`keep_final` 1). Fragments placed on a failed MAG stay clearinghouse queries. Under
   the bar used above, 340 of the 1,394 MAGs that receive credit failed QC; they hold 15,371 of the 45,704 credited
   contigs and 4,445 credited pairs. At 9:49 PM Andrew added: "save the mappings of reads/contigs to QC-failing MAGs
   and clustered genomes, but ultimately apply the modeling-used crediting to the QC-passing MAGs". At about 10:00 PM
   he chose, through a question card, that a fragment placed on a failed MAG moves to the best QC-passing MAG it
   aligns to over the same bar: the largest matched bases m, with ties going to build order and flagged. Otherwise it
   stays a clearinghouse query. Over the 39 samples, 896,842 placed pairs and 24,387 placed contigs sit on failed
   MAGs. In the pipeline owner's R1_A_D1 probe, 448 of 15,653 such fragments would move, about 3%. The mappings to
   failed MAGs and to clustered genomes (B1) are saved per fragment, as provenance only.

The landing-2 totals and the clearinghouse and read sections above were made under the earlier bar. The build
comparison (verdict, genome sets, pool outcomes, cost) does not depend on A1 and stands. The pipeline owner implements
both rules and re-runs the format and the export, with no rebuild. The new totals will be added here.

## Note added 2026-12-21, about 9:30 AM CST: A1 totals under the 12-20 rule (all 39 samples)

**The redo.** The pipeline owner ran the format-3 redo (L3) on all 39 runs. Every run returned rc=0 and passed its gate and `l3_compare`; the last finished at 2:29 AM CST on 12-21. Results are pushed as 883bfba (`mag_pipeline/analysis/greedy_stage/l3/l3_summary.json`, `l3_per_sample.tsv`, `l3_mag_credit.tsv`). The figures below were checked against `l3_summary.json`.

| A1 credit, 39 samples | Contigs | Read pairs |
|---|---|---|
| Credited, old rule (cov ≥ 0.8, id ≥ 0.96; any MAG) | 45,704 (113.9 Mbp) | 191,658 |
| Credited, 12-20 rule (id ≥ 0.92, any coverage; QC-passing MAGs) | 30,852 (67.7 Mbp) | 3,946,888 |
| Direct, on the placed MAG | 30,333 | 3,912,991 |
| Moved to a passing MAG | 519 | 33,897 |
| Placed on a QC-failing MAG | 24,387 | 896,842 |
| of which clearing the bar on that MAG | 15,371 | 645,098 |
| Recorded only (mapping saved, still a query) | 23,868 | 862,945 |

- **Contigs.** About a third of the old contig credit (15,371 of 45,704) was on MAGs that fail QC. That credit is now removed or moved. The contig bar (≥ 500 aligned columns) is unchanged.
- **MAGs.**
  - All 1,054 QC-passing MAGs now take credit; under the old rule 1,323 MAGs did.
  - 340 failing MAGs have placements but hold no credit.
  - Median credit per MAG (IQR): 618 read pairs (270–1,244), and 11 contigs (4–31) over the 961 MAGs with any.
- **Clearinghouse queries.** Changed by exactly the credit moved (contigs 1,310,951 → 1,325,803; read pairs 586,262,691 → 582,507,461). The joint sylph profile was remade in all 39 runs, with no re-search. The build, genome sets, pool QC and fold labels are unchanged in every sample.
- **Caveats:**
  - (a) **One MAG holds most of the pair credit.** R1_A_H2O `concoct.bin.027` alone holds 2,568,420 credited pairs, 65.1% of the total. The other 38 samples hold 1,361,319, a median of 29,480 per sample.
  - (b) **Moved contigs are credited at low identity.** The 519 moved contigs are credited at a median identity of 0.81 (5–95%: 0.76–0.93) on the receiving MAG, because the contig bar has columns only. A contig identity floor is a one-constant change in `a1_bar.py` plus a format-only redo of about 3.5 h, if Andrew wants one.
  - (c) **Moved read pairs are short partial alignments.** The 33,897 moved pairs have a median of 71 aligned columns of about 300 (median coverage 0.24), credited at a median identity of 0.993. The any-coverage bar allows this.
  - (d) **Ties.** 22,349 credited fragments had their placement decided by a build tie, and 513 moves were decided by a tie between passing MAGs (flagged). These follow from crediting many more pairs; placed tie flags are unchanged.
- **Compute.** FM CPU, 3 lanes × 8 threads, 10–17 min per run, peak 11.1 GB. These stages have no GPU path.
