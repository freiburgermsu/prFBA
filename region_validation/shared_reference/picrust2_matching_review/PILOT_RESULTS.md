# Pilot results: PICRUSt2-type gene prediction inside prFBA

Run 2026-12-09, from 9:52 PM to 11:14 PM CST, under the rule in `PILOT_RULE.md`, which was written at 9:49 PM CST,
before any prediction was computed. Code: `pilot_local_hsp.py` and `hsp_wrap.R`. Outputs are in `pilot_out/`.

**Status.** This is a pilot, and it is post hoc to the review in `README.md`. It decides whether a full,
pre-registered run is worth doing. Do not cite its numbers as any method's accuracy. Nothing here is committed.

## Verdict: Go (both pre-registered criteria are met)

| Criterion in `PILOT_RULE.md` | Result | Met? |
|---|---|---|
| H or C beats `prfba_legacy_forced` by ≥ +0.02 population F1, CI above 0 | H **+0.028** [0.020, 0.037]; C **+0.032** [0.024, 0.038] | yes, both |
| H or C is within 0.01 of `picrust2` | H **−0.005** [−0.009, −0.0004]; C **−0.001** [−0.008, +0.004] | yes, both |

H is within 0.01 of PICRUSt2, but it is distinguishably below it: its CI excludes 0. C cannot be told apart from PICRUSt2.

**In one line.** Predicting each cell's EC set by consensus over prFBA's own top-100 neighbourhood closes almost all of the
0.033 gap to PICRUSt2 on these genomes. A tree-free identity-weighted vote (C) does it as well as phylogenetic
parsimony (H, Hp). A tree helps only below the 0.865 identity floor, and there only PICRUSt2's placement tree (Hp)
clearly beat the vote; the deployable local tree (H) did not.

## Setup in brief

- **Cells.** 400 source genomes (80 per fold, seed 1729), every scoreable amplicon region of each, giving 2,900 cells in 263
  bootstrap groups. Controlled shared-reference benchmark, leave-genus-out, density 1.0, EC space.
- **Neighbourhood, shared by H, Hp and C.**
  - The cell's own fold-restricted hit record, first 100 hits.
  - Stage 0 without the family floor (coverage ≥ 0.90, |SW − edlib| ≤ 0.02), ranked by identity, deduplicated by genome.
  - Kept only if the genome is a tip of the truth-domain reference.
  - Median 100 neighbours per query.
- **Arms.**
  - **H:** a local FastTree tree (neighbours plus query, taken from PICRUSt2's own hmmalign rows), then castor
    `hsp_max_parsimony` with PICRUSt2's settings.
  - **Hp:** the same castor call on PICRUSt2's `placed.tre`, pruned to the neighbours plus the query.
  - **C:** an identity-weighted vote, w = exp(−(id₁ − id)/0.02), present if q ≥ 0.5. This is Stage E's E3 rule
    without its clade prior.
  - **Old arms:** read unchanged from `cells.csv.gz`.
- **Positive control (gate): PASS.** On fold 0, Bacteria, my castor wrapper on PICRUSt2's whole placed tree reproduced
  PICRUSt2's `predictions.json` exactly: 0 disagreements in 1,323,504 calls, on non-tie calls as required.
  A first attempt on a pruned tree differed in 111 calls (`control_pruned_attempt1.json`), which is why Hp is labelled a
  diagnostic below.
- **Run health.**
  - 0 failed trees.
  - For both H and Hp: 0 castor errors and 0 exact 0.5 ties.
  - 2,882 cells had ≥ 3 neighbours; 9 queries used the 200-hit retry.
  - 6 cells had 1–2 neighbours (union copied) and 12 cells had none (empty prediction, F1 0). See *Fallback cells*.
- **Gate on the old arms.** Each old arm has exactly 2,900 rows. NaN F1 occurs only in abstained cells: 386 for
  `prfba_legacy` and `prfba_exact_tie`, 3 for the forced arms. Those are scored F1 0, as the benchmark scores them.
- **Gate on the scorer.** The new arms are scored by the pilot's own `prf`; the old arms' F1 comes from `cells.csv.gz`.
  Re-scoring `picrust2`, `prfba_legacy_forced` and `prfba_exact_tie_forced` from their `predictions.json` through the pilot's
  scorer reproduces the stored F1 in all 2,900 cells (max |diff| 5e-05, the 4-decimal rounding; `scorer_gate.log`).

## Results on all 2,900 cells

| Arm | Population F1 | Precision (answered) | Recall | ECs per answered cell |
|---|---|---|---|---|
| `picrust2` | **0.7661** | 0.804 | 0.760 | 412 |
| **Hp** placed tree, pruned (diagnostic) | **0.7660** | 0.794 | 0.771 | 423 |
| **C** identity-weighted vote | **0.7649** | 0.772 | 0.796 | 446 |
| **H** local tree + castor | **0.7611** | 0.795 | 0.762 | 415 |
| `prfba_legacy_forced` (old method, forced) | 0.7330 | 0.717 | 0.792 | 485 |
| `prfba_exact_tie_forced` (shipped selector, forced) | 0.7320 | 0.734 | 0.768 | 458 |
| `base_nn1` (copy the rank-1 genome) | 0.7316 | 0.740 | 0.760 | 448 |
| `prfba_legacy` (headline rule, abstains below 0.865) | 0.6618 | 0.749 | 0.701 | 507 |
| `prfba_exact_tie` (shipped, abstains) | 0.6602 | 0.765 | 0.682 | 481 |

**Paired contrasts** (population F1; 95% CI from a cluster bootstrap over `group_id`, 2,000 draws, seed 1729):

| Contrast | Δ F1 | 95% CI |
|---|---|---|
| H − `prfba_legacy_forced` | +0.0281 | [0.0203, 0.0368] |
| C − `prfba_legacy_forced` | +0.0319 | [0.0243, 0.0379] |
| Hp − `prfba_legacy_forced` | +0.0330 | [0.0254, 0.0407] |
| H − `base_nn1` | +0.0295 | [0.0215, 0.0399] |
| C − `base_nn1` | +0.0333 | [0.0266, 0.0403] |
| H − `prfba_legacy` | +0.0993 | [0.0820, 0.1228] |
| C − `prfba_legacy` | +0.1032 | [0.0875, 0.1232] |
| H − `picrust2` | −0.0050 | [−0.0090, −0.0004] |
| C − `picrust2` | −0.0012 | [−0.0078, 0.0038] |
| Hp − `picrust2` | −0.0002 | [−0.0033, 0.0026] |
| H − Hp (cost of a local tree from an amplicon) | −0.0049 | [−0.0073, −0.0019] |
| H − C (parsimony vs vote) | −0.0038 | [−0.0091, 0.0031] |
| `prfba_legacy_forced` − `picrust2` (the gap to close) | −0.0331 | [−0.0401, −0.0267] |

What the contrasts isolate:
- **The neighbourhood costs nothing.** Hp restricts PICRUSt2's own tree and parsimony to prFBA's top-100 neighbours and ties
  PICRUSt2 (−0.0002).
- **Building the tree from the amplicon costs about 0.005** (H − Hp).
- **Parsimony does not beat the vote on the whole population** (H − C, CI spans 0).
- **The old method's loss is the copy and union step.** It predicts ~70 more ECs per cell than PICRUSt2, at 0.09 lower
  precision. All three consensus arms cut that over-prediction and raise precision by 0.055–0.078. Only C keeps recall
  (0.796 vs 0.792); H and Hp give up 0.030 and 0.021 of it.

**Is the sample representative?** It is slightly harder than the full benchmark: PICRUSt2 scores 0.766 here vs 0.779 on all
63,871 cells, and `prfba_legacy_forced` 0.733 vs 0.747. The gap being closed is the same size: −0.033 here vs −0.031 overall.

**Consistent across folds.** In each of the five folds:
- H − forced ranges from +0.020 to +0.036;
- C − forced ranges from +0.027 to +0.036;
- C − PICRUSt2 ranges from −0.005 to +0.005.

Per cell, C beats forced prFBA in 78.5% of cells and H in 71.9% (`robustness.log`).

## Where the tree matters: by rank-1 identity

Contrasts with CIs are in `gate_and_strata_ci.log`. Cells are stratified by rank-1 identity (the forced arm's), which is not
the same as the headline rule's abstention set: 381 vs 386 cells.

| Stratum | n (groups) | `picrust2` | Hp | H | C | forced | nn1 |
|---|---|---|---|---|---|---|---|
| rank-1 < 0.865 (old rule abstains) | 381 (79) | 0.605 | 0.603 | 0.595 | 0.580 | 0.540 | 0.540 |
| rank-1 ≥ 0.865 (old rule answers) | 2,519 (246) | 0.791 | 0.791 | 0.786 | **0.793** | 0.762 | 0.761 |

- **At or above the floor, the vote is the best prFBA-side arm.**
  - C − PICRUSt2 = +0.0024 [−0.003, +0.007].
  - C − forced = +0.031 [0.022, 0.037].
  - The local tree is worse than the vote: H − C = −0.0067 [−0.011, −0.002].
  - Precision, recall and ECs per cell:

    | Arm | Precision | Recall | ECs |
    |---|---|---|---|
    | forced | 0.749 | 0.808 | 507 |
    | C | 0.807 | 0.805 | 463 |
    | H | 0.824 | 0.776 | 436 |
    | PICRUSt2 | 0.827 | 0.778 | 437 |

- **Below the floor, the tree helps.**
  - The vote trails PICRUSt2: C − PICRUSt2 = −0.025 [−0.047, −0.006].
  - Parsimony on PICRUSt2's placed tree recovers that gap: Hp − C = +0.023 [0.005, 0.045], and Hp − PICRUSt2 = −0.001.
  - The local tree sits in between and cannot be told apart from either: H − C = +0.015 [−0.008, +0.040], and
    H − PICRUSt2 = −0.010 [−0.022, +0.005].
  - All three consensus arms still beat a forced copy here: H − forced = +0.055 [0.030, 0.082], and
    C − forced = +0.040 [0.027, 0.053].
  - The vote over-predicts in this stratum: precision 0.543 at 321 ECs, against 0.650 at 241 for PICRUSt2.
- **By region:** all three consensus arms sit above forced in every region (their order among themselves varies). H − forced ranges from +0.021 to +0.041, and the three consensus arms lie
  within 0.009 of PICRUSt2 in every region (`summary.json`, strata).

## Fallback cells and the Archaea stratum

The 12 empty cells (3 + 8 + 1 below) all score F1 0 in the new arms:
- **3 cells of genome 265546.21.** Stage 0 rejects every hit; on V1-V2, for example, each hit covers 41% of the amplicon. The
  old forced arm abstains on all three cells too.
- **8 cells of the archaeal genome 260469.7.** No hit that passes stage 0 is an archaeal tip; on its V4 amplicon, all 200
  hits are *bacterial* reference genomes. Step 6 of the rule keeps only truth-domain (archaeal) tips, so nothing is left.
  - The old forced arm is not domain-filtered. It copied a bacterial genome and scored 0.63–0.83 on these cells.
  - PICRUSt2, routed to the archaeal tree, scored 0.41.
- **1 cell of the archaeal genome 35749.83.** Every hit that passes stage 0 is bacterial.

These are why H trails forced on Archaea (0.755 vs 0.763, 198 cells). On the 183 archaeal cells with ≥ 3 neighbours:

| Arm | F1 |
|---|---|
| C | 0.815 |
| Hp | 0.810 |
| PICRUSt2 | 0.808 |
| H | 0.801 |
| forced | 0.778 |

This is a post hoc subset, defined by the new arms' own fallback (`sensitivity_hsp_cells.log`). It explains the stratum; it is
not a result. **For a full run, the rule should not filter neighbours by the true domain.** That filter copies PICRUSt2's
routing, but a deployment does not know the domain. Take both domains' tips, or route by the hits.

## Caveats

1. **Status.** This is a pilot: 400 genomes and 263 bootstrap groups, and post hoc to the review that motivated it.
2. **Hp is not a stand-alone prFBA method.** It needs PICRUSt2's EPA-ng placement into the full reference. It also differs from a
   true restricted PICRUSt2 run: pruning merges edge segments, and castor's 1/L^0.5 edge weighting is not additive.
3. **Traits.** The new arms used the full EC-universe sets, not PICRUSt2's screened trait table, so they can predict ECs
   that PICRUSt2's screen removed. The scorer's truth is the universe, so this could favour the new arms slightly. It was not
   measured.
4. **C's settings were not tuned here.** K = 100, τ = 0.02 and threshold 0.5 come from Stage E. Stage E measured +0.032 *macro*
   F1 for the thresholded rule in its own evaluation, not on this benchmark. This pilot is the first time it is scored on the controlled benchmark
   against PICRUSt2. In shipped prFBA, E3 changes only p, never the gene set.
5. **Scope.** EC space only. No genomes or models were built, so the flux consequence of a changed reaction set is untested.
   Adding an EC also needs a donor sequence (`README.md` §4, item 1).

## What this means for prFBA

- It confirms `README.md` §4 item 1 and narrows item 2. Predicting the gene set by neighbourhood consensus, on every cell
  including n = 1, closes the gap to PICRUSt2. The vote needs no tree and no placement; on this pilot it ran in under a
  minute.
- A tree is worth its cost only below the 0.865 floor, which is where prFBA abstains today, and only a placement tree
  showed it: parsimony on PICRUSt2's placement tree beat the vote, while the deployable local amplicon tree could not be told
  apart from either. prFBA has no full-reference placement step, so this is not yet a deployable gain.
- **A candidate rule for a full pre-registered run:**
  - the vote (C) at rank-1 ≥ 0.865;
  - below it, an open question: abstention as now, the vote, local HSP, or a placement step prFBA does not yet have;
  - neighbours from both domains;
  - the old forced arm and PICRUSt2 as comparators, on all 63,871 cells;
  - reported also with these 400 pilot genomes excluded, because the rule was chosen on them.

## Cost and hardware

Everything ran on FM's CPUs: 8 workers under `nice`, with FM at load ~71 on 64 threads. No step used a GPU. FastTree and
castor (R) have no GPU path, and the vote is a few seconds of set arithmetic.

| Step | Wall time |
|---|---|
| FastTree, 2,869 local trees | 1,609 s |
| castor H | 786 s |
| castor Hp | 764 s |
| Parse per arm (`iterrows`) | ~11 min |
| Vote | < 1 min |
| Score | < 1 min |

A full run is about 22× the pilot: roughly 10 h of FastTree and about 5 h of castor per HSP arm at 8 workers. The probability
parse should be vectorised first. The vote arm alone would take minutes.

## Files (`pilot_out/`)

- `summary.json`: arms, contrasts and strata.
- `pilot_scored_cells.csv.gz`: per-cell F1, precision, recall and n for every arm.
- `pred_H.json`, `pred_Hp.json`, `pred_C.json`, `hsp_plan.json`: predictions and plan.
- `control.json` (PASS) and `control_pruned_attempt1.json`.
- `run.log`, `hsp_H_r.log`, `hsp_Hp_r.log`.
- Post hoc read-outs, added after the rule: `robustness.log`, `gate_and_strata_ci.log`, `sensitivity_hsp_cells.log`,
  `scorer_gate.log`.
- Per-query trees, trait tables and probabilities are in the session scratchpad: `pilot_work/hsp/`, not durable.
