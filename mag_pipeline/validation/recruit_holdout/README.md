# Step 6 validation: held-out contigs and leave-MAG-out (recruit.py)

Step 6 (`mag_pipeline/recruit.py`, DESIGN section 7) recruits unbinned contigs and read pairs to the
refined MAGs through a `mag_read_lca` database (CPU only). The DB holds the final MAGs (one leaf
each), the MAGs' own species-level references grouped onto their MAG's leaf, references shared by
two or more conspecific MAGs (cluster leaves, credited jointly, never added to a FASTA) and every
other panel reference as a decoy. This directory checks whether a contig that belongs to a MAG
comes back to it, and whether contigs of a MAG that is not in the DB are kept out of the others.

## Files

| file | what |
|---|---|
| `holdout.py` | held-out test (`run_holdout`) and leave-MAG-out control (`run_absent`) |
| `standin.py` | frozen copy of a finished refine run (`clone_run` + hard links + `refine.finalize`), compared with the source |
| `run_pilot.sh` | the pilot exactly as run (4 threads, foreground) |
| `run_holdout.sh` | systemd-run unit: held-out test (+ `ABSENT=all`) for every finished run (not launched) |
| `run_recruit.sh` | systemd-run unit: step 6 itself (stages contigs, reads, qc) for every finished run (not launched; resource guards checked before the launch and again inside the unit) |
| `work/` | pilot outputs (gitignored) |

## Method

* **Held-out arm.** For every final MAG with `keep_final = 1` (CheckM2 completeness >= 50,
  contamination < 10, GUNC pass) that is a target (not IDENTITY_CONFLICT), 10% of its contigs
  >= 1 kb (rounded half up, at least one) are held out, chosen by the lowest
  `zlib.crc32("<seed>:<original id>")`.
  They are removed from that MAG's FASTA in the DB (the reduced MAG is also the composition and
  coverage reference) and classified as unbinned contigs through the production path
  (`recruit_contigs(bins_dir=<reduced bins>, query=<held-out contigs>)`: same leaf plan,
  references and thresholds).
  * recall = held-out contigs RECRUITED back to their source MAG / held-out contigs (also by bp);
  * precision = RECRUITED to the source MAG / all RECRUITED held-out contigs;
  * reported overall, by length band, by the MAG's reference class (`grouped`: an own reference
    credits it; `own_decoy`: its own reference fails the grouping rule; `no_reference`: abstained
    in step 1), per MAG, with the statuses of the contigs not recruited.
* **Leave-MAG-out arm** (`--absent`). Per MAG, a DB without the MAG and its grouped references;
  all of its contigs >= 1 kb are queried. Every RECRUITED row is a false recruitment.
* **Evidence per (contig, genome)** (`recruit.aggregate_blocks`, unchanged by the arms): the PAF
  blocks that pass mag_read_lca's gate (>= 200 columns, 1 - de >= 0.80), best first by alignment
  score (the block that won the call first); each adds the part of its query span that no better
  block covers. Inserted query bases (columns - target span + ambiguous bases: query sequence
  aligned to no base of the genome) count as unaligned, so a non-homologous segment that asm20
  bridges inside one block gives the same `aln_frac` as the split alignment of its flanks.
  `identity` is 1 - de (gap-compressed, mag_read_lca's definition) weighted by the aligned bases.
  `recruit/call_evidence.tsv` lists the winner's evidence for every called contig: `span_frac`
  (insertions included), `ins_bp`, and `matches` / `identity_columns` by DESIGN 4.2's rule as
  `contig_audit.parse_paf` applies it (for comparison with step 3 only).

## Pilot (R2A_B_H2O, 2026-12-03, FM, 4 threads)

The refine loop on R2A_B_H2O finished at 2:15 PM CST (stop reason: converged, 5 iterations). The
stand-in (`work/standin`, built at 2:21 PM CST) reproduces its `final/` exactly: same selection,
statuses, 1,469 removed contigs and byte-identical FASTAs of all 28 MAGs (`work/standin/standin_check.json`).
Since the Batch B merge (2026-12-03, 10:26 PM CST) `refine.finalize` adds `audit_status` and the
flag `audit_status:<status>` to the `final/selection.json` entries of MINORITY_ANCHOR and
IDENTITY_CONFLICT MAGs, and `standin.compare()` reports `selection_equal` without those two
additions, `selection_equal_raw` as stored, and `selection_audit_status_only`. A stand-in rebuilt
now from R2A_B_H2O, whose `final/` predates the merge, gives `selection_equal` true,
`selection_equal_raw` false and the run's 2 flagged MAGs (concoct.bin.031_sub, metabat2.bin.023_sub)
(checked on copies at 10:48 PM CST; `work/standin/standin_check.json` above keeps the old keys).

**Leaf plan.** 17 own references grouped (17 MAGs credited through a reference), 0 clusters (no
reference was selected by two MAGs), 68 decoys (63 audit-panel competitors over iterations 0-4,
plus 5 own references refused: 2 at genus level, 1 at AF_query 46.7, MINORITY_ANCHOR, and
IDENTITY_CONFLICT), 6 MAGs without a reference. DB: 113 genomes, 0.21 Gbp.
`--exclusive-rule same_species` (also refuse an own reference that another MAG's hit list holds
at ANI >= 95 and AF >= 50) changes none of the 17. In the other direction, one decoy is the same
species (ANI >= 95, AF_query >= 50) as exactly one MAG: audit-panel competitor 670884.5 of
maxbin2.Bin.060 (ANI 96.5, AF 68.9). A rule that grouped such references too would make its 18
pool wins (39.6 kb, DECOY here) candidates for Bin.060; none of the 9 held-out DECOYs is on it.

**Contig recruitment** (`work/standin/recruit/`): 50,455 pool contigs (48,986 never binned +
1,469 removed by the loop; 130 Mbp); DB build + classify 69 s wall, 2.8 GB peak. The numbers below
are the reruns with the corrected evidence (4:20 PM and, final code, 4:38 PM CST; DB and calls
reused, 8-14 s wall; the two reruns agree row for row).

| status | contigs | Mbp |
|---|---:|---:|
| RECRUITED | 740 | 2.81 |
| AMBIGUOUS | 88 | 0.32 |
| LOW_IDENTITY | 5,265 | 23.01 |
| LOW_COVERAGE | 337 | 1.97 |
| DECOY | 4,910 | 15.84 |
| REMOVED_RETURN_BLOCKED | 4 | 0.01 |
| COMP_COV_OUTLIER | 540 | 1.70 |
| UNCLASSIFIED | 38,571 | 85.23 |

729 of the 740 recruited contigs (2.79 Mbp) won through a grouped reference, 11 (24 kb) through the
MAG's own contigs. They go to 18 MAGs; the largest gains are metabat2.bin.043 (+194 contigs,
+0.39 Mbp on 1.49 Mbp), maxbin2.Bin.055 (+157, +1.03 Mbp on 0.68 Mbp; CheckM2 32.8% complete) and
maxbin2.Bin.060 (+134, +0.28 Mbp). 15 of the 729 reference wins (39.5 kb: Bin.049 7, bin.017 4,
one each in Bin.015, Bin.025, Bin.027 and bin.016) also align over >= 50% of their length to the
MAG's own contigs (`mag_aln_frac` in membership.tsv), i.e. they are a second copy of a region the
MAG already has. That count is a lower bound: classify keeps secondary alignments only within half
the best score, and blocks below identity 0.80 are not counted. Of the 1,469 loop-removed contigs,
1,186 are DECOY, 22 are recruited to another MAG and 4 are blocked from returning.

The composition/coverage check rejected 540 contigs that passed every other test; without it
1,280 contigs would be recruited. 531 fail on coverage (521 with cov_z <= -3, lower depth than
the MAG) and 29 on TNF (all tnf_z >= 3; 20 fail both). 338 of the 540 are 1-2.5 kb, where TNF is
not scored and depth estimates are noisiest. Whether short unbinned contigs have systematically
low depth estimates (which would make the check reject true members) was not tested.

**What the evidence correction changed** (first pilot: blocks best first by matches, a block
overlapping kept ones by more than 10% dropped whole, inserted bases counted as aligned). 8 of the
50,455 pool statuses moved, and one recruit was lost: NODE_29634 (1,560 bp, Bin.055) had won on one
816 bp block at 0.974 over 0.52 of its length; a second block to the same reference (718 bp at
0.879, overlapping the first by 77 bp, 10.7%) now adds its other 641 bp, and the identity over the
0.93 aligned falls to 0.932 (LOW_IDENTITY). The same mechanism moved 3 COMP_COV_OUTLIER contigs to
LOW_IDENTITY; 2 LOW_COVERAGE contigs reach 0.54-0.58 with their second block and then fail the
coverage check (cov_z -15 and -19); 2 LOW_IDENTITY contigs are now LOW_COVERAGE (the call's
best-score block, 0.95-0.96, leads; aligned fraction 0.15). 7 recruits (162.5 kb) hold >= 100
inserted bp (18.9 kb in all; NODE_191 10.7 kb in one block); with insertions excluded they align
over 0.55-0.98 of their length, so none moved (lowest NODE_1002 0.552, NODE_3171 0.566). Scoring
identity as matches / columns (DESIGN 4.2) would drop 11 pool recruits (182 kb) and 3 of the 54
held-out recalls; matches / query span >= 0.95 would drop 6 (128 kb) and 2 of 54 (NODE_210 0.935,
NODE_55 0.9496: true members with 2.4 and 4.3 kb inserted, at 1 - de 0.99).

**Held-out arm** (`work/holdout/holdout.json`; reruns 4:22 and 4:39 PM CST, all 110 statuses
unchanged):
110 contigs (2.80 Mbp) from the 12 HQ/MQ MAGs (`keep_final = 1`, GUNC pass included).

| group | held out | recruited back | recall (contigs / bp) | precision |
|---|---:|---:|---|---|
| all | 110 | 54 | 0.49 / 0.45 | 54/54 = 1.00 |
| grouped reference (8 MAGs) | 81 | 54 | 0.67 / 0.73 | 1.00 |
| own reference is a decoy (1 MAG) | 18 | 0 | 0 | n/a |
| no reference (3 MAGs) | 11 | 0 | 0 | n/a |
| 1-2.5 kb | 4 | 1 | 0.25 | 1.00 |
| 2.5-5 kb | 30 | 18 | 0.60 | 1.00 |
| 5-10 kb | 20 | 7 | 0.35 | 1.00 |
| 10-50 kb | 42 | 22 | 0.52 | 1.00 |
| >= 50 kb | 14 | 6 | 0.43 | 1.00 |

Not recruited: LOW_IDENTITY 27, DECOY 9, UNCLASSIFIED 8, LOW_COVERAGE 8, AMBIGUOUS 4. No held-out
contig went to a wrong MAG. All 54 came back through the MAG's grouped reference (none through
the MAG's remaining contigs). Of the 9 DECOYs, 8 went to audit-panel competitors (bin.004 2,
bin.043 2, bin.028 1 contig of 216 kb, Bin.027, bin.016 and bin.045 1 each) and 1 (bin.043) to the
own reference of the IDENTITY_CONFLICT MAG concoct.bin.031_sub.

**Leave-MAG-out arm** (`work/holdout/absent.json`; reruns 4:23 and 4:40-4:44 PM CST, 3-4 min,
all 1,099 statuses unchanged): 1,099 contigs of the 12 MAGs, each MAG absent in turn: 0 RECRUITED
(LOW_IDENTITY 679, UNCLASSIFIED 313, DECOY 89, LOW_COVERAGE 17, AMBIGUOUS 1).

**Reads dry run** (first 100,000 unbinned pairs in file order;
`work/standin/recruit/read_assignments.head100000.parquet` and summary.json section
`reads_head100000`: a head subsample never takes the canonical `read_assignments.parquet` /
`reads` names that step 8 reads): the unbinned pool is 19,251,389 of 27,080,937 pairs
(13,801,977 unassembled + 5,449,412 assembled pairs whose every mapping row is on a contig
outside the final MAGs; 7,829,548 assembled pairs touch a final MAG; no assembled pair lacks
mapping rows). Of the 100k pairs:
RECRUITED 764, DECOY 684, AMBIGUOUS 26, LOW_IDENTITY 8,074 (best identity below 0.995),
UNCLASSIFIED 90,452; 26 s wall, 1.9 GB peak. Split: mask 6 s; extraction ~126k pairs/s (1 M
pairs in 7.9 s, 200 MB of gz FASTQ); minimap2 sr index 12.5 s, then 8.0 s per 100k pairs, bounded
by mag_read_lca's single-threaded decision loop (90% of these pairs have no alignment, so a pool
with more aligned pairs will be slower); parquet ~130k rows/s. The reruns at 4:22 and 4:39 PM
CST (new paths; mask recomputed and FASTQ re-extracted in 3-6 s, classify 13-21 s; 17-31 s wall at
FM load 55-100) gave the same 100,000 statuses, and a second run reused the result in 1 s through
its done file (DB key, read files, campaign files, binned set, preset, knobs, max_pairs; checked
before the mask and the extraction). The extracted FASTQs carry their own key (pool mask hash,
read-file stamps, max_pairs) and are re-extracted when it does not match; the parquet's schema
metadata records the subsample, pairs written, unbinned pairs, mask hash and DB key. A contig
run deletes every read output that was not made with its DB or lacks its done file (the first
pilot's 100k-pair head subsample, written to the canonical `read_assignments.parquet`, was
removed that way at 4:20 PM CST).

## Reading the numbers

* Recall is bounded by the references: a contig comes back only when the MAG's grouped reference
  (or another contig of the MAG) aligns over >= 50% of its length (inserted bases excluded) at
  >= 95% identity (1 - de), with no other leaf within 1 point. MAGs without a species-level
  reference recover nothing.
* The held-out contigs follow the MAGs' length distribution (only 4 of 110 are 1-2.5 kb), while
  78% of the unbinned pool is 1-2.5 kb; the per-band recall at 1-2.5 kb rests on 4 contigs.
* Precision and the leave-MAG-out arm test one sample with no shared references (no cluster
  leaves); the cluster path is covered by the unit tests only.
* All 54 held-out recruits and 729 of the 740 pool recruits won through a grouped reference. The
  held-out arm shows that a MAG's own contigs come back through its reference and go to no other
  MAG. Neither arm shows that an unbinned contig won through the reference belongs to the MAG's
  population rather than to another strain of the same species: held-out contigs are the MAG's by
  construction, and the leave-MAG-out arm removes the reference together with the MAG. The 15
  reference wins that duplicate a region of the MAG are the visible part of that risk.
* The composition/coverage check cannot be judged from the held-out arm either: held-out contigs
  were binned on composition and coverage, and none of them was flagged.
* Whether recruited contigs improve the MAGs is decided by `recruit-qc` (CheckM2 + GUNC, then the
  loop's `qc.gate` per MAG; failing MAGs revert in `recruit/bins_gated/`). It was not run here.
  maxbin2.Bin.055 is the first MAG to check: the loop cut it from 1.40 to 0.68 Mbp (CheckM2 58.5%
  complete / 12.8% contaminated at iteration 0, 32.8% / 0.65% final, GUNC fail both times), and
  recruitment adds 1.03 Mbp through its grouped reference.

## Commands

```
cd ~/Documents/prFBA
bash mag_pipeline/validation/recruit_holdout/run_pilot.sh             # the pilot (~8 min)
bash mag_pipeline/validation/recruit_holdout/run_holdout.sh           # unit, all finished runs
ABSENT=all bash mag_pipeline/validation/recruit_holdout/run_holdout.sh
bash mag_pipeline/validation/recruit_holdout/run_recruit.sh           # unit: contigs + reads
STAGES=qc UNIT=magp-recruit-qc bash mag_pipeline/validation/recruit_holdout/run_recruit.sh
```
