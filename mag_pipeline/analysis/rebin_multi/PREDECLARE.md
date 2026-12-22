# Re-binning on five samples (two seeds) and one re-assembly: declared before any bin is scored

Written 2026-12-21, about 12:40 AM CST. MEGAHIT and the read-pool extraction had started; no binner, DAS Tool, CheckM2,
GUNC or skani step of this test had run. Andrew asked on 2026-12-20 (about 11:20 PM CST): "proceed with these
recommended next steps ... also explore the following hypotheticals and report what the effect was for each instance
so that i can make an informed decision with numerical evidence". The steps are those of
`analysis/explore_ab/REPORT.md` section 5 (items 2 and 3). The hypotheticals are his four decisions:
- D-b1: re-bin all contigs or only non-MAG contigs?
- D-b2: add an arm with the contigs of MAGs that failed quality?
- D-b3: pick bins by CheckM2 + GUNC instead of DAS Tool's score?
- D-a: for the clearinghouse, may genomes outside BV-BRC be annotated, and may self-derived references be used?

Nothing here is adopted by this test. Adoption writes `mags_kept/` and `final/` and needs Andrew's explicit OK.

## 1. Samples and frozen inputs

| Sample | Seen before? | Inputs |
|---|---|---|
| R2_C_D2 | yes (pilot, REBIN) | FM rollout |
| R2A_B_H2O | yes (REBIN) | FM rollout |
| R2_restored_H2O | no | FM rollout |
| R1_A_D1 | no | assembly and depth on FM (`rollout_poplar/`); CONCOCT tables, raw bin sets and DAS Tool protein/SCG calls copied read-only from poplar `binning_test/R1_A_D1` |
| SF2_A_H2O | no | as R1_A_D1, from poplar `rollout/SF2_A_H2O` |

- **Which samples count for the bar:** only the three unseen samples. The two seen ones are reported beside them.
- **MAG membership:** frozen from each run's `final/membership.tsv` and `final/refine_summary.tsv` (`keep_final`), copied with sha256 into `multi/<S>/frozen/`. The L3 redo does not touch `final/`.
- **Credit labels** (which contigs are credited, and by which step) are read only after the sample's L3 "gate ok", from a snapshot.

## 2. Pools (contigs ≥ 1 kb of `asm/contigs.fa`)

| Pool | Contigs | Kept MAGs |
|---|---|---|
| **N** | in no final MAG | frozen: their contigs are not in the input |
| **Q** | N plus the contigs of final MAGs with `keep_final = 0` | frozen the same way |
| **A** | all | not frozen |

- N is the explore report's U. For R2_C_D2 the pilot's U binner outputs are reused if N's contig set equals U's exactly; otherwise they are rerun.
- Q dissolves the QC-failing MAGs into the pool, so their contigs can be re-binned. This is D-b2.

## 3. Binner runs

Rollout flags except the floor and the seed:
- MetaBAT2 `--maxEdges 500`;
- MaxBin2 `-markerset 40 -prob_threshold 0.8`;
- CONCOCT `-k 4 -c 400 -i 500 --total_percentage_pca 90` on 10 kb cut-ups;
- depth from the rollout's per-library d1000 tables;
- CONCOCT coverage from the production table, filtered to the pool.

| Set | Pools | Seeds |
|---|---|---|
| MetaBAT2 `--minContig 1500` | N, Q, A | 1 and 2 |
| CONCOCT `-l 1000` | N, Q, A | 1 and 2 |
| MaxBin2 `-min_contig_length 1000` | N, Q (A uses the production MaxBin2 set, already at 1 kb on all contigs) | none (no seed option) |

Production's own three sets (MetaBAT2 2.5 kb, MaxBin2 1 kb, CONCOCT 2.5 kb) are used as they are.

## 4. Cells

DAS Tool 1.1.7 runs with production flags (`--duplicate_penalty 0.6 --megabin_penalty 0.5`, diamond) and production protein/SCG calls via `--resume`.

| Cell | Input sets | Answers |
|---|---|---|
| B (baseline) | production's three sets | production as delivered (checked equal to production's DAS Tool output at 0.5) |
| N_s | N's MetaBAT2_s, MaxBin2, CONCOCT_s | non-MAG re-binning, kept MAGs frozen |
| Q_s | Q's MetaBAT2_s, MaxBin2, CONCOCT_s | D-b2 |
| A_s | production's three sets plus A's MetaBAT2_s and CONCOCT_s (five sets) | D-b1, "re-bin all" as extra DAS Tool inputs |

Each cell (B included) is selected four ways. Together they answer D-b3 and the 12-20 DAS/GUNC question:
- **D5:** DAS Tool `--score_threshold 0.5` (production).
- **D3:** DAS Tool `--score_threshold 0.3`. salterns-c7's lever; DAS Tool's pick order does not depend on the threshold, so this only adds bins.
- **GD (GUNC before DAS):** remove every input bin with CheckM2 completeness ≥ 50 that fails GUNC, then D5.
  - mag_pipeline never drops a DAS Tool bin for GUNC, and refinement turned 128 of 297 GUNC fails into passes (pipeline owner, 12-20).
  - So GD measures a hard pre-filter; it is not proposed as the rule.
- **CG (CheckM2 + GUNC pick):**
  - Candidates are every input bin ≥ 250 kb of the cell's sets.
  - Eligible: CheckM2 completeness ≥ 50, contamination < 10, and a GUNC pass.
  - Ranked by Q = completeness − 5 × contamination, ties by more bp, then by name.
  - Walking the ranking, a bin is accepted if at most 10% of its bp is already in accepted bins. Shared contigs stay with the earlier bin.
  - Accepted bins are re-scored with CheckM2 and GUNC after trimming, and classified by the re-scored values.
  - In cells N and Q, accepted bins hold no kept-MAG contigs by construction.
  - This is Binette's selection step without its set-operation bins (Binette is not installed).

## 5. Scoring

- **CheckM2 1.1.0:** rollout env and database; the pilot's cached-DIAMOND path at block 0.5. It runs on:
  - every bin selected in any cell;
  - every input bin ≥ 250 kb;
  - every CG bin after trimming.
- **GUNC 1.1.1** (progenomes 2.1, the same cache) runs on every bin with CheckM2 completeness ≥ 50.
- **Classes:**
  - MQ+: completeness ≥ 50 and contamination < 10;
  - HQ: completeness ≥ 90 and contamination < 5;
  - KEEP: MQ+ and a GUNC pass.
- **Validation per sample, before any cell is read:** cell B at 0.5 against production's DAS Tool contig2bin (identical), and our scores of B's bins against `refine_summary.tsv` iteration 0 (`checkm2_*_0`, `gunc_pass_0`, `keep_0`) and `keep/bins.tsv`. The tolerance is the pilot's: completeness within 1.0, contamination within 0.5, KEEP equal.
- **Same species:** skani ANI ≥ 95 with aligned fraction ≥ 50 on either side.

## 6. What is counted, per sample, seed and cell

**N and Q cells.** Each KEEP bin is one of:
- **dup**: the same species as a `keep_final = 1` MAG, so a piece of a kept MAG; not a gain;
- **rescue**: the same species as a `keep_final = 0` MAG and as no kept one;
- **new**: the same species as no final MAG.

Gains = rescue + new. Kept MAGs are unchanged by construction.

**A cells** are compared at the DAS stage with B at 0.5:
- **Each production KEEP bin of B** is one of:
  - unchanged: a cell bin with contig-set Jaccard ≥ 0.95, KEEP;
  - altered: a KEEP cell bin holds ≥ 50% of its bp;
  - merged: a cell bin holds ≥ 50% of it and ≥ 0.5 Mbp from outside it, or ≥ 50% of two production KEEP bins;
  - lost: no KEEP cell bin holds ≥ 50% of it.
- **Gains:**
  - new: KEEP cell bins with < 50% of their bp in any B bin, and the same species as no final MAG;
  - rescue: KEEP cell bins that are the same species as a `keep_final = 0` MAG, or hold ≥ 50% of a B bin that failed KEEP.

**B cells at 0.3, GD and CG** are counted like A against B at 0.5. This is the threshold, filter or selection change alone, on production's own sets.

**Also reported:**
- MQ+ bins that fail GUNC, listed apart as refinement candidates. They are not gains: refinement is out of scope this round.
- Median CheckM2 contamination of gain bins.
- Seed reproducibility: a gain in seed 1 that has a gain bin of the same species in seed 2, and the reverse.
- The bp of gain bins by credit category (residual, A1, S6, S7, S8 greedy, S8 unclustered, clearinghouse), from post-L3 labels. Reported as moved credit vs newly credited bp, never summed.

## 7. Bar (proposed; the adoption call is Andrew's)

On the three unseen samples, an arm (pool × selection) passes if:
- (a) mean gains ≥ 1.0 per sample in each seed;
- (b) ≥ 60% of gains reproduce in the other seed;
- (c) median contamination of gain bins ≤ 5.0;
- (d) no kept MAG is lost or merged. N and Q meet (d) by construction; A and the B variants are measured.

Per decision:
- **D-b1:** A is preferred over N only if it gains ≥ 1 more per sample on average in both seeds and meets (d).
- **D-b2:** Q is preferred over N only if its rescues add ≥ 0.5 per sample on average in both seeds, with (c).
- **D-b3:** CG is preferred over D5 in the same pool only if its gains are ≥ D5's in both seeds and its median contamination is no higher.
- **D3 and GD** are reported against D5 the same way.

Differences within the seed spread are reported as such, whatever the bar says.

## 8. Re-assembly (R2_C_D2)

**Pool.** The step-6 read pool: every pair of the own library that is unassembled or maps only outside final MAGs (`recruit/read_assignments.parquet`), 12,203,034 of 17,737,687 pairs (3.63 Gbp).
- It was extracted by read ordinal and snapshotted at 11:39 PM CST on 12-20 (sha256 in `reasm/R2_C_D2/inputs/`).
- Each pair's step-8 fate in that snapshot (format 2, before R2_C_D2's L3 redo):
  - 9,214,533 residual no-hit;
  - 58,390 no-hit below the A1 bar;
  - 361 A1-credited;
  - 106 no-hit from greedy;
  - 2,741,405 clustered;
  - 91,506 unclustered;
  - 3,339 uninformative;
  - 93,394 step-6 recruited.
- The fates are recomputed from the post-L3 snapshot before yield is reported.

**Assembly.** MEGAHIT 1.2.9, default k-list, contigs ≥ 1 kb, 8 threads.

**Novelty.** minimap2 2.28 (`-x asm10`) of MEGAHIT contigs to all SPAdes scaffolds of the sample. "New sequence" = MEGAHIT bp not covered by an alignment at ≥ 95% identity.

**Binning.**
- Depth: bowtie2 (rollout flags) of the 12 site libraries to MEGAHIT contigs ≥ 1 kb, then jgi depth and CONCOCT coverage.
- Binners: MetaBAT2 1.5 kb (seeds 1, 2) and 2.5 kb; MaxBin2 1 kb; CONCOCT 1 kb (seeds 1, 2).
- Selection: D5, D3 and CG over those sets; scoring as in section 5.

**Counted:**
- assembled Mbp and N50, and new-sequence Mbp;
- the share of pool pairs, by fate, that map back to MEGAHIT contigs, and to KEEP bins (bowtie2 of the pool itself);
- KEEP bins;
- new organisms: KEEP bins that are the same species as no final MAG of R2_C_D2 and as no gain bin of R2_C_D2's re-binning cells.

**Caveat.** One sample, no co-assembly. A null result does not test co-assembly, which is where the published gains come from.

## 9. Clearinghouse hypotheticals (D-a)

There are no builds for D-a. A 2 × 2 table (annotation outside BV-BRC allowed or not × self-derived references allowed or not) gives:
- contigs, bp and read pairs creditable;
- MAG classes B, B-self and C.

It uses the explore tables of 2026-12-17 (`ch_value/p2_*`, `p34_*`, `p1_*`), with that basis date stated (they predate the 12-20 A1 rule), and adds what the RASTtk venue pilot and Chris's 12-21 replies say about obtaining PGFams outside BV-BRC.

## 10. Compute and writes

- **All CPU on FM.** None of MEGAHIT, the binners, DAS Tool, CheckM2, GUNC (DIAMOND) or skani has a GPU path in our stack. bowtie2 stays on CPU for binning depth, because seedmap failed the concordance check for depth.
- **Limits:**
  - systemd user units `explab2-*`, nice 10, MemoryMax 24 GB (MEGAHIT 40 GB);
  - no job starts below 30 GB MemAvailable;
  - at most about 26 threads of ours at once.
- **Writes** go only under `/mnt/hot/prfba_taxfold_runs/explore_ab/{multi,reasm}/` and this folder. Nothing is written under `runs/`, `rollout/`, `mags_kept/`, `qc/` or any `final/`.

## 11. Amendment 1, 2026-12-21 about 9:55 AM CST (before any N, Q or A cell was scored)

At the time of writing, cells B at 0.5 and 0.3 had been run on all five samples. Gate 1 passes on all five: cell B at 0.5 equals production's DAS Tool contig2bin exactly. Gate 2 passes on R2_C_D2: max |Δ completeness| 0.70, max |Δ contamination| 0.31, KEEP equal (30 = 30). In a code test, R2_C_D2's B at 0.3 was also evaluated, with GUNC still incomplete: 0 gains. R2_C_D2 is a seen sample and does not count for the bar. No other cell had been evaluated.

1. **Rescue is the same rule in every pool.** In A cells and in the B variants (0.3, GD, CG), a KEEP bin of the same species as a `keep_final = 1` MAG is never a gain, as in N and Q.
   - Otherwise a cell bin holding a B bin that refinement already rescued would count as a "rescue" for A and CG only. Example: R2_C_D2 has 30 KEEP bins at iteration 0 against 33 kept MAGs.
   - The section 6 rule as first written is kept in `eval/bins.tsv` (`cls_declared`) and reported beside the amended count (`gains_declared`).
2. **Bar (d) tracks every kept MAG.** Fates are computed for each B bin that is KEEP at iteration 0, or whose MAG has `keep_final = 1`.
   - For a bin rescued by refinement (not KEEP in B), the cell bin that makes it unchanged or altered need not be KEEP either, because production's own bin was not.
3. **MetaBAT2's seed has no effect.** Checked on 7 pools of 5 samples: `--seed 1` and `--seed 2` give the identical contig partition, and only the bin labels differ.
   - MaxBin2 is one run shared by both seeds. So the two seeds of a cell differ only in CONCOCT, and criterion (b), reproducibility across seeds, is partly met by construction.
   - It is reported as CONCOCT's seed reproducibility, not as binning reproducibility in general.
4. **Running mechanics.** None of these changes a cell, a selection, a pool or a threshold.
   - An arm's bar is read only when all three unseen samples are scored in both seeds.
   - A DAS Tool run that keeps no bin is recorded as an empty selection, not dropped.
   - The evaluation stops if gate 2 fails.
   - R1_A_D1's binner jobs were split across two lanes for time (same commands).

## 12. Amendment 2, 2026-12-21 about 7:35 PM CST (after SF2_A_H2O's gate 2; before any SF2_A_H2O or R1_A_D1 cell was read)

**State at the time of writing.**
- Gate 2 passed on three samples, whose cells were then evaluated:

  | Sample | Max \|Δ completeness\| | Max \|Δ contamination\| | KEEP | Cells read |
  |---|---|---|---|---|
  | R2_C_D2 (seen) | 0.70 | 0.31 | 30 = 30 | – |
  | R2_restored_H2O (unseen) | 0.25 | 0.21 | 4 = 4 | 4:31 PM |
  | R2A_B_H2O (seen) | 0.50 | 0.37 | 11 = 11 | about 7:00 PM |

- **SF2_A_H2O (unseen) failed gate 2.**
  - Measures: 30 of 30 bins matched, max |Δ completeness| 0.68, max |Δ contamination| 0.51, KEEP equal (11 = 11).
  - The only bin outside the tolerance is `maxbin2.Bin.086_sub`: contamination 12.91 against production's 12.40, completeness 99.00 against 99.03, GUNC fail. It is outside MQ+ in both our scores and production's.
  - Its `eval/` holds only `das_validation.json` and the gate files: no SF2_A_H2O cell has been read.
- **R1_A_D1 (unseen) is still in CheckM2.** Its gate 2 is unknown.
- **The contamination difference grows with contamination.** Over the 107 B bins of the four gated samples:

  | Production contamination | Bins | Mean \|Δ\| | Max \|Δ\| |
  |---|---|---|---|
  | Below 2% | 42 | 0.007 | 0.07 |
  | 2–5% | 28 | 0.048 | 0.31 |
  | 5–10% | 12 | 0.043 | 0.18 |
  | 10% or more | 25 | 0.107 | 0.51 |

  On the 73 bins that are MQ+ on both sides, the largest differences are 0.31 in contamination and 0.70 in completeness.

**Rule.**
1. **What counts as marginal.** A gate-2 failure is marginal when all three hold:
   - every B bin is matched;
   - KEEP is equal for every bin;
   - every bin outside the tolerance is outside MQ+ in both our scores and production's.

   Such a failure leaves the gate's purpose intact: our scoring reproduces production's KEEP decisions.
2. **Marginal samples are read, and flagged.** A marginal sample is evaluated with `eval_multi.py --past-gate` and flagged in every summary table (`gate2_status`).
3. **The bar and the decisions are reported twice:**
   - **strict**, reading only samples that pass gate 2; an arm with fewer than three unseen samples is marked incomplete, as before;
   - **amended**, adding the marginal samples.

   Which reading counts is Andrew's call, and the report gives both.
4. **Any other failure still leaves the sample unread.** That means an unmatched bin, a KEEP mismatch, or an out-of-tolerance bin that is MQ+ on either side.
5. **No other change.** The tolerance is not changed, and no bin is re-scored.
