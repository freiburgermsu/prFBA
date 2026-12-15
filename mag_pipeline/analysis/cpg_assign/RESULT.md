# Consistent assignment in sequence space: pilot result

R2A_B_H2O.v2, step-8 pilot sample, Wed 2026-12-09. The rule is RULE.md, declared about 10:57 AM CST, before any number
below was computed. Counts of read pairs are of step 8's 1-in-9.531 sample, unless they say "× 9.531". "Ω" is the
ceiling: the sum of each fragment's best matched bases on any REFDB genome or MAG, with no grouping.

## Run

- **Mapping.** Step 8's query files were mapped against the 28 MAGs' contigs and the 22 step-1 references.
  - Where: FM, unit `cpg-assign-map`, 10:58–10:59 AM CST, minimap2 on CPU with 4 threads at nice 19.
  - Why CPU: every other similarity here comes from minimap2, and seedmap's scores are on another scale.
- **Hit table.** Unit `cpg-assign-hits`: 40 s of one CPU thread.
- **Assignment.** Unit `cpg-assign-run2`: 70 s of one CPU thread, sparse arithmetic. None of this used a GPU, which
  would not pay for a job this small.
- **Code.** `mag_pipeline/cpg_assign.py`, with tests `tests/test_cpg_assign.py` (5 pass).
- **Outputs.** In `pilot_R2A_B_H2O_v2/`: `static_2x2.tsv`, `trajectory.tsv`, `genomes_final.tsv`, `fragments.parquet`,
  `final_assignment.parquet` and `summary.json`.
- **Variants, added after the first result (post hoc, not in the RULE):**
  - `pilot_R2A_B_H2O_v2_fixedpoint/`: run to an exact fixed point.
  - `pilot_R2A_B_H2O_v2_selectedrefs/`: MAG targets with all 22 step-1 selected references, as taxfold uses, instead of
    the 17 step-6 group references.
- **Corrections.**
  - The first run reported similarity / Ω above 100% for the gene-set rows (132.6% on step 8's no-hit pairs). The
    gene DNA is a different mapping, so a gene-set hit can exceed a fragment's REFDB/MAG best. Ω for every row is now
    the per-fragment maximum of Ω and that variant's best. The unit was rerun at 11:06 AM CST; the whole-reference rows
    did not change.
  - The per-fragment table and the runner-up similarity were added in reruns at 11:06 and 11:14 AM CST. The
    assignments are identical across these runs.
- **In scope.** 1,942,766 sampled read pairs, after dropping those production step 6 credits, and 38,521 contigs.
  273,932 of the pairs and 10,820 of the contigs have at least one alignment to a REFDB genome or a MAG.

## Checks

- **C0 passed.** Over the 22 step-1 references, 95,685 (fragment, reference) pairs appear in both mappings, and 99.06%
  of them have equal matched bases (median difference 0).
  - 7,128 pairs appear only in the new mapping, and 317 only in step 8's.
  - The new database is small, so `-N 50 -p 0.5` drops fewer rows there.
- **C1 passed.** Run on all members without the two new rules, the M-step reproduces 2,233 of the 2,234 built reference
  sets. The code computes what cluster_pgenome computed.

## Static comparison: options 1 and 2

Read pairs, by where taxfold and cluster_pgenome currently send them. Contigs are in `static_2x2.tsv` and show the same
pattern.

| variant | destination | n | hit | current target in the argmax | the only argmax | similarity / Ω | best target is a MAG |
|---|---|---:|---:|---:|---:|---:|---:|
| A0 gene set (cpg_hits) | own `_c` genome | 110,003 | 60.7% | 46.8%* | —* | 55.8% | — |
| A1 whole references (option 2) | own `_c` genome | 110,003 | 98.3% | 88.3% | 21.4% | 99.0% | — |
| B1 options 1 + 2 | own `_c` genome | 110,003 | 98.4% | 88.1% | 21.3% | 99.0% | 0.4% |
| B0 gene set + MAGs | folded, QC-passed MAG | 66,818 | 47.5% | 15.2% | 14.9% | 40.9% | 17.6% |
| B1 options 1 + 2 | folded, QC-passed MAG | 66,818 | 73.1% | 14.7% | 13.8% | 68.9% | 15.1% |
| B0 gene set + MAGs | folded, failed-QC MAG | 55,231 | 68.7% | 25.1% | 17.5% | 63.3% | 22.2% |
| B1 options 1 + 2 | folded, failed-QC MAG | 55,231 | 92.0% | 23.2% | 4.3% | 91.3% | 7.9% |
| B1 options 1 + 2 | pooled cluster genome | 1,158 | 100% | 97.8% | 97.6% | 100% | 2.1% |

\* For the gene set, cpg_hits kept only the best genome by alignment score. Here "in the argmax" means "own genome =
that best", and ties were never tested. cpg_hits's own unique-best figure (the top set at 0.9 holds only the own
genome) was 21.3%.

**Option 2 (whole references) is needed but not sufficient.**
- With whole references, the members' own genome explains 99.0% of their matched bases. The gene set explained 55.8%.
- It is in the argmax for 88.3% of members, but it is the only argmax for just 21.4%. 978 references sit in more than
  one `_c` genome (one in 26), and genomes that share a reference tie exactly.

**Option 1 (MAGs as competitors) shows that the taxonomic folds are not sequence-consistent.**
- Reads folded onto a QC-passed MAG find their best match in that MAG's sequence (its contigs or its step-6 group
  reference) for 14.7% of pairs. The fold MAG holds 14% of those pairs' best matched bases (test half).
- For reads folded onto a failed-QC MAG, the figures are 23.2% of pairs and 28% of matched bases.
- The rest match `_c` genomes better (next section).
- Three points of context:
  - The pool is what step 6 declined to credit to the MAGs, so low similarity to the fold MAG is partly expected by
    construction.
  - The MAG target here (contigs + 17 step-6 group references) is narrower than taxfold's 22 selected references.
    With all 22, the fold MAG is the best for 15.3% of QC-passed folds and 26.6% of failed-QC folds (14.4% and 22.9%
    with the group references), so this choice does not drive the result.
  - These are folded residue reads, not the MAGs' abundance. A MAG's own binned and credited reads are outside this
    pool.

## Iterative assignment (E/M)

Train is the even half and test the odd half. The M-step is cluster_pgenome's, plus two rules:
- MAG-owned references are excluded;
- each reference is held by one genome only.

| iteration | live `_c` genomes | moved (train pairs) | train pairs: similarity / Ω | test pairs | test contigs |
|---|---:|---:|---:|---:|---:|
| current assignment | 2,234 | — | 48.0% | 48.1% | 58.7% |
| static argmax (B1) | 2,234 | — | 86.3% | 86.3% | 93.7% |
| 1 | 1,798 | 92,659 | 83.8% | 83.7% | 90.5% |
| 2 | 1,770 | 17,168 | 85.7% | 85.7% | 93.2% |
| 3 | 1,764 | 4,084 | 86.9% | 86.7% | 94.2% |
| 4 | 1,760 | 1,544 | 86.8% | 86.6% | 94.2% |
| 5 (converged) | 1,756 | 844 (< 0.1%) | 86.9% | 86.7% | 94.1% |

**Convergence and consistency.**
- The declared stop fired at iteration 5, but its denominator was lax.
  - It compared moved fragments with all in-scope train fragments (990k), of which about 845k have no hit and can never
    move.
  - Against the 142,780 train fragments with hits, the 883 pairs that moved at iteration 5 are 0.6%, and genomes were
    still dissolving.
- Run on (post hoc, `_fixedpoint`), it reaches an exact fixed point at iteration 9: iteration 10 repeats it, and no
  cycle appears.
  - Test read pairs reach 87.1% of Ω and test contigs 94.6%, with 1,754 genomes.
  - Iteration 6 moved more pairs than iteration 5 (1,052 against 844) and gained 0.5 points. The tables below are from
    iteration 5, and the fixed point is 0.4–0.5 points higher.
- The objective is not strictly monotone: it dips by 0.06 points at iteration 4, because the S rule picks references
  by summed support, not by best-hit cover.
- At the end, every train fragment sits in an argmax target.
- 97.3% of assigned fragments have a single target, and no reference is held by two genomes (978 were shared before).
- That 97.3% counts exact ties only. Exclusivity turns many congener ties into wins by a few bases.
- By step 8's own ambiguity rule (a runner-up target at ≥ 0.9 × best), 19.5% of assignments are ambiguous:
  - 17.2% of `_c` members;
  - 20.0% of QC-passed folds and 12.5% of failed-QC folds;
  - 74.3% of the 8,601 pairs step 8 set aside as uninformative. Assigning those to a single genome is not justified,
    and they should stay unassigned or split.
- The fixed point gives the same figures (19.4%).

**The held-out half gains the same as the half that built the genomes.**
- Test read pairs: 48.1% of Ω under the current assignment, 86.3% under static argmax, 86.7% converged.
- Train read pairs: 48.0%, 86.3% and 86.9%.
- So the iteration does not overfit. Compared with static argmax, it reaches the same similarity with 21% fewer genomes,
  and every fragment is consistent.

Test read pairs, similarity / Ω, by current destination:

| current destination | pairs | current | static argmax | converged | same target at the end | unassigned at the end |
|---|---:|---:|---:|---:|---:|---:|
| own `_c` genome | 54,939 | 97.2% | 99.0% | 94.2% | 43.4% | 8.7% |
| folded, QC-passed MAG | 33,415 | 14.2% | 68.9% | 76.4% | 14.4% | 22.8% |
| folded, failed-QC MAG | 27,542 | 27.9% | 91.2% | 90.7% | 22.9% | 8.1% |
| abstained: below the floor | 13,430 | 0 | 36.7% | 42.1% | — | 61.0% |
| step-8 uninformative | 4,274 | 0 | 96.2% | 96.2% | — | 0.2% |
| step-8 no hit (hits a MAG contig only) | 2,037 of 837,686 | 0 | 99.9% | 99.9% | — | — |
| pooled cluster genome | 562 | 99.3% | 100% | 100% | 97.7% | 0 |

**Where the gain comes from.**
- Fragments that already had a target hold 94% of Ω. On them, similarity rises from 51.3% to 87.9%.
- Almost all of that rise is in the folded reads.
- The `_c` members lose 3 points (97.2% → 94.2%):
  - each reference now has one owner;
  - 478 genomes dissolved, and 5,710 of their former members' sampled pairs ended unassigned.

## Where the folded reads go (test read pairs)

| current destination | same MAG | `_c`, same GTDB genus as the MAG | `_c`, same family | `_c`, other family | another MAG or the pooled genome | unassigned |
|---|---:|---:|---:|---:|---:|---:|
| folded, QC-passed MAG (33,415) | 14.4% | 21.9% | 32.6% | 6.8% | 1.6% | 22.8% |
| folded, failed-QC MAG (27,542) | 22.9% | 43.9% | 23.4% | 0.8% | 0.8% | 8.1% |

Taxonomy and sequence agree at genus or family level. They disagree on the genome: a folded read usually belongs to a
congener of the MAG, which a `_c` genome represents better.
- Largest moves: Pelagibacter (10,196 test pairs, failed-QC fold), Actinomarina (3,504), SYDM01, SCGC-AAA076-P13,
  HIMB114 and IMCC9063.
- Folded pairs left unassigned (22.8% of the QC-passed folds) have their best hits only on references that no target
  holds.

## Mass by target class

All fragments in scope, both halves.

| | MAG, QC-passed | MAG, failed QC | pooled genome | `_c` genomes | unassigned |
|---|---:|---:|---:|---:|---:|
| read pairs, current | 65,930 | 55,231 | 2,046 | 110,003 | 1,709,556 |
| read pairs, converged | 12,051 | 16,796 | 1,185 | 198,114 | 1,714,620 |
| contigs, current | 3,633 | 1,642 | 536 | 2,952 | 29,758 |
| contigs, converged | 2,081 | 1,819 | 350 | 5,725 | 28,547 |

- × 9.531, the MAGs' folded read pairs go from 1.15 M to 0.27 M, and the `_c` genomes' from 1.05 M to 1.89 M. These are folded residue
  reads, not MAG abundance.
- 45,786 sampled pairs and 846 contigs are orphans: they have hits, but none to any target. k is fixed, so only a new
  clustering could give them a genome.

## The genomes

- 1,756 of the 2,234 survive. The 478 dissolved:
  - 288 lost every candidate reference to a better-supported genome, or to a MAG that owns it;
  - 130 fell below the 0.01 floor;
  - 60 had no train member. These are artefacts of the split: each started with 1–2 members.
  - The below-floor and lost-reference genomes are not small. Their median starting sizes are 46.5 and 28 members (all
    survivors: 24), and only 2 of the 130 below-floor genomes started with fewer than 10 members.
- Survivors hold 1.54 references on average (2.13 before).
- Reference sets moved a lot:
  - Jaccard with the initial set: 10th, 25th, 50th and 75th percentiles 0, 0.17, 0.5 and 1.0;
  - 809 sets are identical;
  - 417 genomes now hold none of their initial references.
- A genome key is not a stable identity under iteration. Naming should be assigned after convergence.

## What this means

1. **Option 2 (whole reference sequences) should replace the gene-set DNA as the target for read mapping.**
   - Members' own genomes then explain 99% of their matched bases, against 56% with the gene set.
   - The gene-set DNA stays useful as the genome object's content, but not as the target that defines membership.
2. **Shared references make hard best-hit assignment ambiguous.** Without a tie rule, two thirds of members (66.9%) tie
   exactly between their own genome and another. Holding each reference in one genome only (rule 3 of the M-step) is
   one remedy. It is a device, not a biological requirement, and amendment 1 tests the alternatives: shared references
   with a centrality tie-break, and a soft split by abundance.
3. **The taxonomic fold conflicts with the stated objective.**
   - Maximizing aggregate similarity sends 77–86% of folded read pairs away from their MAG, mostly to a congener `_c`
     genome of the same genus or family.
   - Taxfold, including the failed-QC fold Andrew approved on 12-08, credits the MAG's taxon. Sequence credits the
     closest genome.
   - Both are defensible, but they cannot both hold. This needs Andrew's decision (below).
4. **The iterative scheme gives a consistent assignment cheaply.**
   - An exact fixed point in 9 iterations, about two minutes on one CPU thread.
   - The held-out half gains as much as the half that built the genomes.
   - No reference is shared, and 97% of assignments are unique by exact ties, but 19.5% are ambiguous by step 8's 0.9 rule.
   - Its costs: `_c` members keep 94% of their similarity instead of 97%; 21% fewer genomes; and genome identities
     drift.
5. **Step 8 itself.**
   - Its k-means stops short of its own objective (cluster_pgenome RESULT.md, "How step 8 puts fragments into
     clusters").
   - A sequence-space E/M like this one could run after step 8, as a refinement, without changing step 8's clustering.
   - The 45,786 orphan pairs show what a fixed k leaves behind.

## Settled (Andrew, 12-09, afternoon)

1. **Folded reads go to the MAG's taxon.** The taxonomic fold stands, so folded and pooled reads stay on their targets.
   Amendment 1 pins them.
2. **Whole references are adopted** as the `_c` genomes' sequence. Andrew asked why a reference cannot sit in several
   pools; exclusivity is now under test (amendment 1, V2 and V3).
3. **Seeding new genomes from the orphans** is to be tried (amendment 1, V5). Greedy cover and the other assignment
   algorithms are to be compared (V3, V4).
4. **(About 7:30 PM CST) Rebuilt genomes fold into a MAG only at genus or species.** A family-only match stays a
   separate `_c` genome (amendment 2, F-genus).
5. **(About 7:30 PM CST) Greedy cover replaces step 8's k-means** "for now", and k-means is not to be used from now on.
   G1 is the build here.

## For Andrew to decide (as of the first run; items 1 and 3 are settled above)

1. **Folded reads: MAG taxon or closest genome?**
   - The MAG taxon means keeping taxfold: about 1.15 M pairs × 9.531 on the MAGs.
   - The closest genome means sequence-space assignment, about 0.27 M on the MAGs. The rest goes to congener `_c`
     genomes, almost all of the same genus or family.
   - A middle path: also keep on the MAG the reads whose best target is a `_c` genome of the MAG's own GTDB species.
     This adds only 0.9% of folded pairs, so it does not differ in practice from the closest-genome choice.
2. **Adopt "whole references + exclusive references + E/M to convergence"** as the `_c` build rule (cluster_pgenome
   amendment 5)? It would change the cluster_pgenome and cpg_hits pilots, which are uncommitted.
3. **Orphans.** Leave them unassigned, or seed new `_c` genomes from them? Seeding would be a sequence-space
   re-clustering with k free.

## Amendment 1: shared references, greedy cover, soft EM and orphan seeding (12-09 evening)

The rule is RULE.md "Amendment 1", declared about 5:50 PM CST. It was declared after the first results had been seen,
so it is not blind. The runs were 5:56–6:30 PM CST.

**Code and runs.**
- `mag_pipeline/cpg_algos.py`, with tests `tests/test_cpg_algos.py` (6 pass).
- `cpg_assign.py` was refactored, with its setup moved into `setup()`, and gained two options that are off by default.
  A rerun of the final code (unit `cpg-amend1-regress2`, 6:35 PM CST) reproduces the first run bit for bit: the
  assignment, the fragment table, the trajectory, the static 2×2, the genomes and C1 (2,233 of 2,234).
- The branch's full test run has 8 failures, all in files this work does not touch, and present at branch HEAD:
  - 7 tests in `test_cluster.py` look for `bin/skani`, which the worktree lacks;
  - 1 test in `test_core_io.py` is a stage-name mismatch (`clusters_v3`).
- **Units.**
  - `cpg-amend1-even` and `cpg-amend1-odd`: all variants, one build half each.
  - `cpg-amend1-v5-{even,odd}`: V1c and V5 again, after the fix below.
  - `cpg-amend1-v5a-{even,odd}`: post hoc.
- **Compute.** FM, one CPU thread each, 20–60 s to 6 min per variant, sparse arithmetic. No GPU: the hit table has
  1.45 M rows, and lazy greedy and the sort-based E-step are sequential. The greedy cover itself takes about 1 second.

**Checks.**
- C0 passed, as before.
- C1 is reproduced.
- **C2 passed.** Taxfold's `fold()`, called on the pilot's 3,306 `clusters.tsv` rows with the rebuilt targets,
  reproduces every fold_rank and fold_targets.

**Corrections and additions.**
- **V5 fix.** In V5's first run, all 246 seeds dissolved at iteration 1. The loop runs the M-step first, and a seed
  has no members before an E-step. One E-step (sticky from V1c's state) now runs before the loop, as V4 already did.
  The rule is unchanged.
- **Post hoc.** V5a is V1a plus orphan seeding. The rule seeds only V1c, and V1a beat V1c on every axis but the genome
  count, so V5a was added.

**Population.**
- Pinned (decision 1): 129,018 fragments, both halves, reads and contigs.
  - fold_pass 70,617, fold_fail 56,873, pooled 1,528.
  - They never move, and none of the metrics below counts them.
- **Free:** 155,734 fragments with hits.
  - The main numbers are built on the even half and tested on the odd half: 75,090 read pairs and 2,464 contigs with
    hits.
  - Numbers in parentheses are built on the odd half and tested on the even half.

### The variants side by side (test half, free fragments)

| variant | live `_c` genomes | references held (shared) | read pairs assigned | read pairs: similarity / Ω | ambiguous (runner-up ≥ 0.9 × best) | decided by a tie-break | contigs: similarity / Ω | test read pairs left orphan | even vs odd build: ARI / reference agreement | iterations, converged (even / odd) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| V0 current | 2,234 | 2,922 (978) | 73.2% | 83.3% (82.9%) | 77.2% | 72.2% | 64.1% | 20,151 | — | — |
| V1c hard, exclusive, from current | 1,752 (1,730) | 2,724 (0) | 83.9% | 92.3% (91.9%) | 22.0% | 6.5% | 94.4% | 12,102 | 0.966 / 0.862 | 2-cycle / 2-cycle |
| V1a hard, exclusive, from argmax | 1,779 (1,791) | 2,613 (0) | 85.2% | 93.3% (92.9%) | 22.8% | 6.6% | 95.6% | 11,150 | 0.986 / 0.907 | 2-cycle / 10 |
| V2c hard, shared, from current | 1,988 (1,966) | 2,769 (373) | 86.2% | 93.9% (93.7%) | 55.1% | 44.9% | 96.5% | 10,389 | 0.986 / 0.932 | 10 / 9 |
| V2a hard, shared, from argmax | 1,889 (1,866) | 2,682 (256) | 85.9% | 93.7% (93.5%) | 37.5% | 25.0% | 96.2% | 10,597 | 0.992 / 0.937 | 9 / 9 |
| V3 soft, shared (split by abundance) | 1,472 (1,479) | 2,408 (215) | 84.8% | 92.7% (92.3%) | 31.5% | 20.6% | 95.1% | 11,426 | 0.983 / 0.884 | 50 / 42 |
| V4 greedy cover from scratch + V1 | 1,877 (1,842) | 2,339 (0) | 84.5% | 93.1% (92.8%) | 23.2% | 6.9% | 96.2% | 11,634 | 0.982 / 0.868 | 6 / 2-cycle |
| V5 V1c + orphan seeds (decision 3) | 1,967 (1,928) | 2,978 (0) | 86.0% | 93.7% (93.5%) | 22.4% | 6.5% | 96.2% | 10,477 | 0.967 / 0.873 | 2-cycle / 2-cycle |
| V5a V1a + orphan seeds (post hoc) | 1,932 (1,944) | 2,787 (0) | 86.2% | 93.8% (93.7%) | 22.9% | 6.7% | 96.5% | 10,358 | 0.986 / 0.905 | 2-cycle / 4 |

How to read the columns:
- **"Decided by a tie-break."** The assigned read pair's best matched bases are shared exactly by two or more
  genomes, so a tie-break, stickiness, the abundances or a split chose its genome, not the sequence. For V3, 31.5% of
  read pairs are split over two or more genomes by abundance.
  - For the exclusive variants this column leaves out the M-step's ownership decision. Counted like for like, that
    decision covers 13% of V1a's `_c` read pairs; see "Checks after the first write-up".
- **"2-cycle."** The hard runs that did not reach a fixed point repeat a state of period 2: 17–73 build fragments
  (< 0.1% of the 78k with hits) swap back and forth while 30 iterations run out. The reported state is iteration 30.
- **The ARI is dominated by the large genomes,** so it is high for every variant. Reference agreement is the more
  sensitive measure, and sharing inflates it, because a genome with more references overlaps more often.

### Checks after the first write-up (6:35 PM CST, `amend1_checks.py`, `amend1_checks/`)

Two of the first readings were wrong or incomplete, so the sections below are corrected.

**Where the gain comes from (test read pairs, even build).** The current assignment holds 83.3% of Ω. Each
destination's contribution to the gain, in points of the free read pairs' total Ω, with its share of that Ω:

| step-8 destination | share of Ω | V1c | V1a | V2a | V3 | V4 | V5a |
|---|---:|---:|---:|---:|---:|---:|---:|
| `_c` members (already assigned) | 85.7% | −0.6 | +0.7 | +1.2 | +0.6 | 0.0 | +0.9 |
| uninformative (top set > 50 genomes) | 4.5% | +4.3 | +4.3 | +4.4 | +4.2 | +4.3 | +4.3 |
| below-floor abstentions | 7.7% | +3.3 | +2.9 | +2.8 | +2.6 | +3.5 | +3.2 |
| no step-8 hit, but a MAG contig hit | 1.9% | +1.9 | +1.9 | +1.9 | +1.9 | +1.9 | +1.9 |
| tier abstentions | 0.3% | +0.2 | +0.2 | +0.2 | +0.2 | +0.2 | +0.2 |
| total | | +9.0 | +10.0 | +10.4 | +9.4 | +9.9 | +10.5 |

- **Most of the gain is newly assigned fragments,** those step 8 left out.
- **On the members alone**, as a share of their own Ω, the current assignment holds 97.2%. The variants give:
  - V1c 96.5% and V4 97.1%, both below the current;
  - V5 97.6%, V3 97.8%, V1a 98.0% and V5a 98.2%;
  - V2a and V2c 98.6%.

  Shared references still lead, by 0.4–0.6 points.
- 2.8% (V2a) to 7.0% (V1c) of members end with no genome, because theirs dissolved.
- **The uninformative pairs** make up 4.3 points of every variant's gain. They are assigned at 96–97% similarity, but the
  first run found 74% of them ambiguous by the 0.9 rule. Assigning them to a single genome is not justified. If they
  stay unassigned or split, every variant loses the same 4.3 points, and the ranking does not change.
- **The first run's 48% → 87% is not comparable with this 83% → 93%.** The first run's denominator included the folded
  reads, which are now pinned and excluded.

**Exclusivity's own tie-break.** Exclusivity does not remove ties between genomes that share a reference. It moves the
decision into the M-step: the genome whose members a reference explains best (highest S) owns it.
- In V1a's final state, an M-step without exclusivity would give 139 references to two or more genomes.
- 13.3% of the test read pairs on `_c` genomes sit on one of these contested references (their realizing reference).
  So their genome was set by that ownership decision.
- That is the like-for-like figure against V2a's 25% decided per read by centrality, and V3's 32% split by abundance.
- The ownership decisions are clear-cut: in 134 of the 139, the runner-up's support is below 0.9 × the winner's
  (median 0.58).

**Also declared, not reported above.**
- **Censoring.** About 3.0% of assigned test read pairs in every variant (1.4% in V0), and 2.6% of contigs, have a hit
  list that may be cut at `-N 50`.
- **V3.** The MAP similarity equals the expected similarity to 0.01 points (92.75% against 92.74%). A split within the
  0.9 window barely changes similarity.

### What the comparison says

1. **The algorithm matters for about 1.5 points of similarity, and most of the 10-point gain is assigning what step 8
   left out.**
   - Every sequence-space algorithm takes free read pairs from 83% of Ω to 92–94%, and contigs from 64% to 94–97%.
   - About 9 of the 10 points are uninformative pairs, below-floor abstentions and MAG-contig-only pairs (checks
     above).
   - Among the algorithms, test similarity spans 92.3–93.9%, and members' similarity 96.5–98.6%.
   - The axes that separate the algorithms are identifiability and parsimony.
2. **Why a reference cannot sit in several pools (Andrew's question).**
   - It can. V2 and V3 allow it. Sharing buys 0.5–0.6 points of similarity over the matching exclusive run (V2a against
     V1a), but costs identifiability:
     - 34–38% of read pairs then have a runner-up genome within 0.9 × best, against 23% under exclusivity;
     - 21–25% are placed by a tie-break, against 6.6%.
   - From the current start (V2c), the shares are 55% and 45%.
   - When two genomes hold the same reference, the reads on it match both exactly. Each read's genome then comes from a
     tie rule (centrality in V2, abundance in V3), applied read by read.
   - Exclusivity also has a tie rule. It decides once per reference, by which genome's members the reference explains
     best. That affects 13% of `_c` read pairs, against 25% (V2a) or 32% (V3), and it is clear-cut for 134 of 139
     contested references.
   - Exclusivity is not a biological requirement. It is a choice: one owner per reference, decided by aggregate
     support instead of read by read. In exchange it is less reproducible: reference agreement 0.91 against 0.94 for
     V2a, and more start dependence.
3. **Greedy cover (V4).**
   - It is the standard greedy for Andrew's objective (lazy evaluation gives the same picks as plain greedy), with
     the usual (1 − 1/e) guarantee at fixed k. It runs in 1 second. Without any E/M, its first 1,752 references
     reach 92.2% of Ω on the test half, the same as V1c's 1,752 rebuilt step-8 genomes (92.3%).
   - Cover curve (test read pairs, share of Ω): 77% at k = 250, 83% at 500, 89% at 1,000, 91% at 1,500 and 92.6% at
     the end (1,932 picks).
   - After E/M it does not beat V1a: 93.1% with 1,877 genomes, against 93.3% with 1,779, with the same ambiguity.
   - So step 8's k-means start is not the limitation once E/M runs.
   - Greedy cover works well as a fast initializer, or as a replacement for k-means, but not as an improvement on it.
4. **Soft EM, PathoScope-style (V3).** It is the most parsimonious:
   - 1,472 genomes, because 358 are starved and 402 merged;
   - it loses 0.5–0.7 points against V1a;
   - it splits 32–40% of read pairs between genomes.
5. **Seeding the orphans (decision 3, V5 and V5a).**
   - Greedy cover on the orphans picks 246 seeds (V5) or 179 (V5a). 220 and 159 survive the E/M and the 0.01 floor.
     Surviving seeds are small: a median of 25 fragments (both halves) per seed in V5.
   - They give a genome to 15% of the test orphan read pairs (1,785 of 12,102) in V5, and 8% (933 of 11,150) in V5a.
   - Test similarity rises 1.3–1.6 points (V5 against V1c) and 0.5–0.8 points (V5a against V1a), with no change in
     ambiguity.
   - Most orphans stay orphans (10.4k test pairs): their reads are scattered thinly over many references, below step
     8's size rule.
   - In effect the size rule opens a seed at about 9 read pairs per build half (2,500 bp).
   - In V5, 32% of the seeds' gain comes from contigs, against 15% for V4's picks.
6. **Start dependence.**
   - Exclusivity makes the result depend on the path. V1 from the current and from the argmax start agrees at ARI
     0.97, with reference agreement 0.89.
   - V2 agrees at ARI 0.98 and 0.95.
   - Starting from the argmax is better on every axis but the genome count (V1a against V1c: +1.0 point, better
     reproducibility, +27 or +61 genomes).

**Dominated, by the rule's axes:**
- V0, by all of the others.
- V4, by V1a: fewer genomes, higher similarity, better reproducibility, the same ambiguity.
- V2c, by V5a on every axis but reference agreement, which sharing inflates: fewer genomes, the same similarity
  (±0.05), the same ARI, and less than half the ambiguity.
- V5, by V5a on similarity and reproducibility, with about the same genome count.
- V1c, by V1a on every axis but the genome count.

**The non-dominated variants:**

| variant | genomes | similarity | ambiguous | tie-decided | in short |
|---|---:|---:|---:|---:|---|
| V3 | 1,472 | 92.7% | 31.5% (split) | 20.6% | fewest genomes |
| V1a | 1,779 | 93.3% | 22.8% | 6.6% | exclusive, from the argmax |
| V2a | 1,889 | 93.7% | 37.5% | 25.0% | most reproducible |
| V5a | 1,932 | 93.8% | 22.9% | 6.7% | V1a plus seeds |

### Taxon-fold check (decision 1 applied to the rebuilt genomes)

Every final `_c` genome is passed through taxfold's `fold()` (C2 passed).

The counts are estimates. A genome's top reference (its highest S) and its tier (from its members' mean identity) only
approximate step 8's cluster top and tier.
- The proxy flags 37 of the initial genomes, carrying 1,735 free read pairs, which taxfold itself did not fold.
- V3's 27 is below that baseline.
- Genomes whose top reference has no GTDB lineage cannot be judged, such as 83 of V5's 220 surviving seeds.

| variant | genomes that would fold | of them seeds | rank (family / genus) | free read pairs on them (sampled) | test read pairs, similarity / Ω after folding (before) |
|---|---:|---:|---|---:|---|
| V1a | 58 | 0 | 46 / 12 | 2,934 | 91.6% (93.3%) |
| V2a | 53 | 0 | 43 / 10 | 2,710 | 92.2% (93.7%) |
| V3 | 27 | 0 | 23 / 4 | 2,211 | 91.6% (92.7%) |
| V4 | 75 | 75 | 65 / 10 | 3,425 | 91.2% (93.1%) |
| V5 | 58 | 6 | 50 / 8 | 3,120 | 92.0% (93.7%) |
| V5a | 63 | 5 | 51 / 12 | 3,037 | 92.1% (93.8%) |

- 2–4% of the rebuilt genomes would fold, carrying 2.2k–3.4k sampled free read pairs (about 21k–33k after × 9.531).
- Most folds are at family rank. Taxfold lets a species-tier genome fold onto a MAG of the same family when nothing
  finer matches.
- Folding them costs 1.1–1.9 points of test similarity, because the MAG matches those reads less well than the genome
  did.
- Under decision 1, these genomes would fold, with the proxy caveat above. It is a small, one-time pass after E/M.

### What this means

1. **Any consistent sequence-space E/M is a large improvement on the current assignment.** The choice among the
   algorithms tested is a trade of about 1.5 points of similarity against identifiability and the genome count.
2. **If each reference should have one owner, decided by aggregate support,** exclusive references are the rule:
   - V1a, or V5a with the seeds;
   - 13% of `_c` read pairs depend on a (mostly clear-cut) ownership decision, against 25–45% decided read by read
     with shared references;
   - members' similarity is 0.4–0.6 points lower, and reproducibility slightly lower.

   If reproducibility and members' similarity matter more, V2a (shared, from the argmax) is the alternative.
3. **Start from the static argmax, not from the current assignment.** It is better and more reproducible.
4. **Greedy cover is the fastest route to the same place.** A 1-second greedy on single references, then E/M, nearly
   matches the k-means start. It could replace step 8's k-means as the initializer, which sidesteps step 8's unconverged
   k-means objective. It does not improve on it.
5. **Seeding helps a little.** It adds 0.5–1.6 points and 150–220 small genomes, and leaves 85–92% of the orphans
   unassigned.

### For Andrew to decide

1. **Which variant becomes the `_c` build rule.** The candidates are:
   - V5a (exclusive, argmax start, orphan seeds), my reading of the table. It is post hoc, and it was chosen with the
     test half seen;
   - V1a (the same without the seeds: about 150 fewer genomes, 0.5–0.8 points less);
   - V2a (shared references: more reproducible, but a third of the reads tie-decided);
   - V3 (the fewest genomes).
2. **Apply decision 1 to the rebuilt genomes** with the post-E/M taxon fold (about 60 genomes and 3% of the free mass
   moved onto MAGs, an estimate)?
3. **The uninformative pairs (top set > 50 genomes):** leave them unassigned or split them, as the first run suggested,
   instead of a single genome? This takes 4.3 points from every variant equally.
4. **Replace step 8's k-means with greedy cover as the initializer?** It is optional: the result is about the same, and
   it is 1 second against step 8's clustering.

## Amendment 2: the seeds, genus-only folding, the uninformative pairs, greedy instead of k-means (12-09, 7:45–8:05 PM CST)

The rule is RULE.md "Amendment 2", declared about 7:45 PM CST.

**Code and runs.**
- Code: `cpg_algos.py` (`fold_genus`, `load_saved_state`, variant G2) and `amend2_explain.py`.
- Outputs: `amend2_explain/`, `amend1_V4_*` and `amend1_G2_*`.
- Units `cpg-amend2-g-{even,odd}`, 7:43–7:50 PM CST, one CPU thread each. The explanation script ran on one CPU thread.
- **Population.** Counts are sampled read pairs on the even build half unless stated.

### 1. What the seeds of V5 are, and why V5 differs from V1

**The orphans.** An orphan is a free read pair or contig that has alignments but no genome after V1 converges: none of
its hits lands on a reference that any genome or MAG holds. V5 starts from V1c, with 11,987 orphan pairs and 213
contigs on the build half.

- **Where they came from in step 8:**
  - 69% are below-floor abstentions: members of step-8 clusters that the 1% floor dissolved;
  - 30% are `_c` members whose genome no longer holds the reference they match;
  - 1% are tier abstentions.
- **Why no genome holds their best reference:**
  - 74%: no step-8 genome ever held it. It was a minor reference in its cluster, outside the 0.5 × top window or
    beyond the 5-reference limit.
  - 18%: their own genome dropped it during E/M.
  - 8%: the genome that held it dissolved.
- **They are short partial hits** (checked after the first write-up of this section).
  - Over the stretch they align, the median identity to their best reference is 100%. 79% are at species tier and 20%
    at genus tier.
  - But a median orphan pair aligns only 11.7% of its 300 bp, about 35 bases. 97.6% align less than half their length.
  - Read pairs already in step-8 genomes align a median of 35.5%.
  - 38% have a best reference with no GTDB lineage.
- **They are scattered.** Their best hits spread over about 5,000 references, most with only a few orphans each.

**The seeds.**
- Greedy cover on these orphans opens 246 references (each needs about 9 pairs per build half, the size rule).
- 220 survive the E/M and the floor. Each becomes a small genome:
  - a median of 25 fragments (interquartile range 16–38, both halves);
  - 1.2 references on average;
  - 101 at species tier and 118 at genus tier.
- **How they relate to the step-8 genomes:**
  - 54 are congeners (the same genus as a step-8 genome);
  - 61 share a family with one;
  - 19 are in a family no `_c` genome had;
  - 86 have no GTDB lineage.
- **Where their reference came from:**
  - 102 were never held by a step-8 genome;
  - 78 were dropped by a surviving genome;
  - 39 were held by a genome that dissolved.
- The largest by member mass are Pseudomonadaceae, Oleiphilaceae, Stappiaceae, Burkholderiaceae and Weeksellaceae.

**In short:** the seeds are references that a handful of reads (about 9 or more per build half) share a short exact
stretch with.
- Step 8 had lumped those reads into bigger clusters and left the reference out of their sets, or the floor had
  dissolved their cluster.
- Given how little of each read aligns, they are more likely organisms absent from REFDB, hitting short conserved
  stretches, than strains of the seed reference.
- **The seeds are not much weaker than the existing genomes.** Members of a typical `_c` genome align about 23% of
  their bases to it:
  - for today's step-8 genomes, the median is 23.2%, and 852 of 2,234 are below 20%;
  - for V5's seeds, the median is 20.8%, and 97 of 220 are below 20%;
  - in G1, 551 of 1,877 genomes are below 20%, holding 13% of the member mass.
- A minimum aligned fraction for a member (or a winner) would be a new rule. It is not applied here.

**What stays orphan.**
- On the build half, 82% of the orphan pairs stay orphans (2,123 of 11,987 were given a seed). On the test half it is
  85%. Their best references are 4,783 references:
  - 2,319 with a single orphan;
  - 2,124 with 2–4;
  - 327 with 5–9;
  - 13 with 10 or more. 11 of these 13 were picked as seeds; 10 of those then dissolved (7 lost their reference to
    another genome under exclusivity, 2 fell below the floor).
- V5a (from V1a) is similar: 11,163 orphan pairs, 80% of them below-floor abstentions, and 159 surviving seeds.

**Under the greedy start (decision 4), the V1-or-V5 question mostly disappears.**
- Greedy from scratch considers every reference, so it opens these genomes in its first pass.
- A reseed after it (G2) finds only 37 seeds (even) and 29 (odd), worth +0.02 and +0.12 points of test similarity.

| | live genomes | test read pairs, similarity / Ω | ambiguous | tie-decided | test orphan pairs | contigs, similarity / Ω |
|---|---:|---:|---:|---:|---:|---:|
| G1 = greedy + E/M (V4) | 1,877 (1,842) | 93.1% (92.8%) | 23.2% | 6.9% | 11,634 | 96.2% |
| G2 = G1 + orphan reseed | 1,886 (1,857) | 93.2% (93.0%) | 23.2% | 6.9% | 11,580 | 96.3% |

### 2. Folding at genus or finer (F-genus)

Each rebuilt genome is matched on its top reference's GTDB lineage against the MAGs' step-1 references (amendment 2).
- A match at species or genus folds it into that MAG.
- A match only at family keeps it as a separate `_c` genome.

Even build:

| variant | genomes folding (all at genus) | family-only, kept separate | no GTDB lineage on the top reference | free pairs moved to MAGs | test read pairs, similarity / Ω after folding (before) |
|---|---:|---:|---:|---:|---|
| V0 current | 16 | 21 | 829 | 277 | 83.1% (83.3%) |
| V1a | 12 | 46 | 631 | 910 | 92.6% (93.3%) |
| V2a | 10 | 43 | 677 | 785 | 93.2% (93.7%) |
| V3 | 4 | 23 | 516 | 459 | 92.5% (92.7%) |
| V5a | 12 | 51 | 683 | 908 | 93.1% (93.8%) |
| **G1 (greedy)** | 10 (odd half: 4) | 65 (63) | 660 (645) | 1,041 (339) | 92.4% (93.1%); odd half 92.6% (92.8%) |
| G2 | 10 (4) | 65 (64) | 664 (651) | 1,042 (339) | 92.5% (93.2%) |

- **Under the genus rule, few genomes fold.** It is 4–16 per variant, carrying at most 1,041 sampled free pairs (under
  1% of the about 150k free read pairs with hits), against 27–75 genomes under taxfold's own rule. Most taxfold-rule folds were at family rank, and those now stay separate.
- **Caveat 1: about a third of the genomes cannot be judged.** Their top reference has no GTDB lineage (516–829
  genomes). This comes from the reference set, not a key mismatch: `lineages.tsv` has 7,008 rows, and only 6,978 of
  the 12,336 REFDB genomes hit here (57%) have a lineage.
- **The MAG side does not limit the folds.** The MAGs' genus comes from their step-1 references, cut to the MAG's
  step-1 tier, as in taxfold. All 23 MAG targets (10 pool, 13 non-pool; 20 species-tier, 3 genus-tier) still carry a
  genus after the cut. The few folds reflect the genomes' own lineages and tiers.
- **Caveat 3: the top/tier proxy** folds 16 of the initial genomes that taxfold did not fold.
- **The pinned reads were folded by taxfold's rule, which allows family rank.** Of the 122,049 folded sampled pairs
  (both halves):

  | fold rank | pool MAGs | non-pool MAGs |
  |---|---:|---:|
  | species | 8,755 | 28,082 |
  | genus | 19,045 | 13,513 |
  | family | 39,018 | 13,636 |

  - The 52,654 family-rank pairs are 43% of the folded pairs, about 0.5 M after × 9.531.
  - Under the rule Andrew gave for rebuilt genomes, these would stay separate. They have not been changed (question
    below).

### 3. What "pairs" and "uninformative pairs" are

**A read pair.**
- The sequencer reads both ends of each DNA fragment, giving two reads of about 150 bp each (mates 1 and 2,
  paired-end Illumina).
- Step 8 treats the pair as one fragment, and sums its matched bases over both mates.
- **Sampling.** In this sample, steps 1–6 leave 19,062,088 pairs unassigned: not binned into a MAG and not credited by
  step 6. Step 8 works on a random 2,000,000 of them, 1 in 9.531, which is why counts are multiplied by 9.531.
- **Contigs** are assembled sequences that no MAG binned. They are not sampled.

**An uninformative pair** (step 8, `cluster.py` `decide_tophits`). Step 8 describes each fragment by its top-hit set:
the genomes whose alignment score is at least 0.9 × its best. A pair is uninformative when that set cannot be pinned
down to 50 genomes or fewer.
- **More than 50 genomes:** 76 pairs.
- **The cap rule:** 8,551 pairs, 99%.
  - minimap2 reports at most 50 secondary alignments per read (`-N 50`).
  - When a mate hit that cap, and a genome minimap2 dropped could have scored inside the top set, the set is
    truncated and the pair is set aside.
- In this sample that is 8,627 pairs (0.43% of the 2 M) and 26 contigs. Step 8 records them but does not cluster them.

**What they look like.** 8,601 are free and in scope with hits; this is on the same truncated hit lists.
- The median best identity is 98%.
- The median number of near-best genomes (≥ 0.9 × best matched bases) is 7 (interquartile range 2–17). They span more
  than 3 families for 40% of pairs, and a single family for 39%.
- 21% sit at the `-N 50` cap in this table too.
- The best hits are mostly Rhodobacteraceae and Burkholderiaceae (about 1,080), then Amoebophilaceae and
  Enterobacteriaceae.
- They are likely reads from sequence that many reference genomes share: conserved genes, or dense clades of
  near-identical genomes in REFDB. This is an inference; the genes were not checked.

**Why they should not get a single genome.**
- Their hit lists are truncated, so the best genome may be one minimap2 never reported.
- Even on the truncated lists, 74% have a runner-up at ≥ 0.9 × best (first run).
- Every variant gives them one genome at 96–97% similarity, which is 4.3 points of every variant's gain. That credit is
  not supported.

### 4. Greedy replaces k-means

- This is Andrew's decision (about 7:30 PM CST): greedy cover replaces step 8's k-means "for now", and k-means is not to
  be used from now on.
- In this analysis, the `_c` build is now G1: greedy cover from scratch, then hard, exclusive E/M.
- The genus-only fold runs after it. G2's reseed is optional and worth about 0.1 point.
- Step 8's clustering code (`cluster.py`) belongs to the pipeline's owner session, so the decision and the evidence
  were relayed there.

### Still open for Andrew

1. Should the genus rule also apply to taxfold's own family-rank folds (52,654 sampled pairs, 43% of the pinned folded
   pairs)? Then they would join the free pool and get `_c` genomes like the rest.
2. The uninformative pairs: leave them unassigned, or split them over their near-best genomes?
3. Exclusive or shared references under the greedy start. G1 is exclusive, and a shared greedy variant has not been
   run.

Items 1 and 3 were settled by Andrew at about 8:30–8:40 PM CST (amendment 4): genus-only folding everywhere, and shared
references (G1s).

## Amendment 3: taxfold's family-rank folds unpinned (what-if, 12-09, 8:20–8:24 PM CST)

The rule is RULE.md "Amendment 3", declared about 8:20 PM CST. The units were `cpg-amend3-{even,odd}`, on one CPU
thread, with outputs in `amend1_V4_{even,odd}_unpinfam/`.

**The unpinned fragments.** Taxfold folded 590 step-8 clusters at family rank: 551 onto pool MAGs and 39 onto non-pool
MAGs.
- 393 of them (48% of their sampled pairs) fold onto one MAG: maxbin2.Bin.036, HIMB11, Rhodobacteraceae.
- Freed here: 54,271 fragments (52,654 sampled pairs and 1,617 contigs). Species- and genus-rank folds stay pinned.

| | live `_c` genomes after E/M | after F-genus | family-only matches, kept separate |
|---|---:|---:|---:|
| G1 | 1,877 (odd half: 1,842) | 1,867 (1,838) | 65 (63) |
| G1, family-rank folds unpinned | 2,070 (2,053) | 2,057 (2,046) | 282 (286) |
| increase | +193 (+211) | **+190 (+208)** | +217 (+223) |

- **About 200 more genomes in this sample, +11%,** not 590. The greedy collapses many family-fold clusters onto shared
  references.
- **Where the freed fragments go:**
  - 98% to `_c` genomes: 797 genomes take some, and 274 hold mostly freed fragments;
  - 1.3% back to a MAG on sequence;
  - 0.5% unassigned.
- **Most of the new genomes match a MAG's family but not its genus,** so F-genus keeps them separate (+217
  family-only genomes).

**Across the 39 samples.** Step 8 samples up to 2 M unassigned pairs in every sample, and this sample's pool (19.1 M)
is near the 18.3 M mean. About 200 per sample × 39 ≈ 8,000 more per-sample genomes, against about 73,000 per-sample `_c` genomes under G1
already (≈ 1,870 × 39).
- **That sum is not a count of distinct genomes.** The same organisms recur across samples. The family folds also
  concentrate on a few MAG families (here, 393 of 590 clusters and 48% of the pairs onto one HIMB11 MAG), so the distinct additions are likely far
  fewer.
- **It rests on one sample.** Step 8 and taxfold have run only on this pilot. The family-fold share depends on which
  MAGs each sample has.

## Amendment 4: genus-only folding everywhere, shared references under greedy, the `-N` cap (12-09, 8:40–9:15 PM CST)

The rule is RULE.md "Amendment 4". Andrew's decisions, about 8:30–8:40 PM CST:
- shared references for all applications, greedy included;
- fold at genus level only, in all places.

All compute ran on CPU on FM:
- cpg_algos: one thread per half;
- taxfold and cluster_pgenome: one thread each;
- minimap2: 8 threads, under nice.

### 1. Genus-only folding (taxfold, code)

- **The code change.**
  - `taxfold.fold` now folds only at species or genus rank (`FOLD_RANKS`).
  - A cluster whose only match is at family rank stays unfolded, with reason `above_genus`. The match it would have had
    is recorded in `above_genus_match`.
  - `cluster_pgenome` treats `above_genus` clusters as unfolded, so they get `_c` genomes.
  - `--fold-ranks species,genus,family` reproduces the old outputs.
  - The F-genus step in `cpg_algos` was already genus-only.
- **Tests:** the new test passes, and so do the 35 existing tests of these modules.
- **The pilot was rerun into `taxfold/pilot_R2A_B_H2O_v2_genusfold` and `cluster_pgenome/pilot_R2A_B_H2O_v2_genusfold`
  (no genome-object build).** Against the previous output:
  - 2,716 clusters are unchanged.
  - 586 clusters (51,046 sampled pairs) that had folded at family rank are now `above_genus`: 547 had folded onto
    pool MAGs and 39 onto non-pool MAGs.
  - 4 clusters (1,608 sampled pairs) that had folded at family rank onto a pool MAG now fold at species (1) or genus (3)
    onto a non-pool MAG. Pool targets were tried first at every rank before. Now genus and finer come first, whatever
    the target. RULE expected only the first change, so this is reported, not hidden.
- **Folded sampled pairs:**
  - species 36,837 → 37,613;
  - genus 32,558 → 33,390;
  - family 52,654 → 0.

  That is 2.35% → 0.98% of the sample.
- **`_c` clusters:** 2,603 → 3,189 unfolded clusters, and 2,234 → 2,649 `_c` genomes before the greedy rebuild.
- **Checks.**
  - C2 re-applies `taxfold.fold` to the taxfold output and passes on the genus-only inputs (0 of 3,306 mismatches).
  - `cpg_algos`' fold check, which runs taxfold's rule on the rebuilt `_c` genomes, now agrees with F-genus in all four
    runs (11, 5, 10 and 6 genomes fold).
  - The G1 path is unchanged by the G1s code: V4 rerun on the amendment 3 inputs gives identical assignments and
    genomes. Only C2 and the fold check differ there, as expected, since they now apply the genus-only rule to
    family-fold inputs.

### 2. Greedy with shared references (G1s), on the genus-only inputs

| | live `_c` genomes | after F-genus | test rp similarity / Ω | ambiguous (runner-up ≥ 0.9 × best) |
|---|---:|---:|---:|---:|
| G1 (exclusive), even | 2,071 | 2,060 | 95.29% | 23.8% |
| G1s (shared), even | 2,132 | 2,122 | 95.57% | 29.1% |
| G1 (exclusive), odd | 2,050 | 2,045 | 95.20% | 23.3% |
| G1s (shared), odd | 2,093 | 2,087 | 95.42% | 28.8% |

- **G1 on the genus-only inputs agrees with the amendment 3 what-if:** 2,060 / 2,045 against 2,057 / 2,046. The small
  difference is the 4 clusters that now fold onto non-pool MAGs.
- **Shared references add 43–62 genomes and 0.2–0.3 points of test similarity.**
- **The added genomes are mostly tie-break duplicates.**
  - Near-duplicates: 109 (even) and 108 (odd) live genomes have a reference set that is a subset of another genome's.
    228 / 222 overlap another genome by at least half the smaller set. Under G1 there are none (exclusive references).
  - About 100 of them are single-reference genomes whose one reference is also a non-central member of a larger
    genome.
  - They hold 9–10% of the assigned mass; their median mass is 44–58 against 37 for all genomes.
  - Why they can exist at all: a genome's similarity is the maximum over its references. A larger genome that contains
    the same reference always scores at least as high. So a subset genome can hold a fragment only on an exact tie,
    kept by V2's centrality tie-break or by the E-step's sticky ties.
  - These ties probably account for much of the 5-point rise in ambiguity. That was inferred, not counted.
- **Counting only genomes that are not a subset of another,** G1s has 2,023 (even) / 1,985 (odd), against G1's
  2,071 / 2,050.
- **G1s is the build from now on** (Andrew's decision).
- **The open choice is subset genomes:** keep them, or merge each into its superset, as identical sets already are.
  A merge rule has not been run, so its count is not known. The non-subset counts above are only a guide.
- **The amendment 3 question under the adopted build.** G1s on the old family-fold inputs gives 1,907 (even) / 1,881
  (odd) genomes after F-genus, with 102–105 subset genomes. Genus-only folding raises that to 2,122 / 2,087.
  - **That is +215 / +206 per sample.** Under exclusive G1 it was +193 / +207.
  - × 39 ≈ 8,000–8,400 summed per-sample genomes, with amendment 3's caveats: it is not distinct genomes, and it rests
    on one sample.

### 3. The `-N 50` cap, re-mapped at `-N 1000`

**What the cap is.**
- `-N 50` limits minimap2 to 50 secondary alignments per read, so about 50 genomes per mate. It is not a minimum match
  length.
- Step 8's read alignments go down to 25 matched bases: the median PAF row has 70, the 1st percentile 26.
- Lowering `-N` would set aside more pairs; raising it is what can recover them.

**The run.**
- 18,643 sampled pairs (37,286 mates) that reached the cap in step 8 were re-mapped with step 8's read flags and
  `-N 1000`, against the same 12,424 REFDB genomes.
- 11 index parts, 24.9 min, 37.9 GB peak, 8 threads, 1 h 9 min of CPU, 9:10 PM CST.
- 11.2 M PAF rows, about 300 per mate.
- Outputs: `amend4_remap/` (`score.json`, `diag.json`).
- It was scored with step 8's `tophits_from_pafs`: ratio 0.9, at most 50 genomes, the cap rule at 1000.

**The declared comparability check failed.**
- 3,250 of 18,643 pairs (17%) have a different best pair score, far over the 1% bound. By the rule, the counts below
  are provisional.
- The diagnosis (`amend4_remap_diag.py`, `diag.json`) shows the differences are the cap's own effect, not a mapping
  mismatch.
  - **The control.** 4,060 mates of these pairs did not reach the `-N 50` cap. At `-N 1000`, all 4,060 keep their best
    AS, and 4,056 keep the same genome set; 4 gain a genome.
  - All the changes are in the 22,830 mates that reached the cap:
    - the best AS rises for 1,510 and falls for 29;
    - the genome set grows for 22,272.
  - **Per pair:** 3,220 of the 3,250 rise and 30 fall.
    - For 947 pairs, the new best genome was missing from the `-N 50` list altogether.
    - For 919, the best genome gained a mate.
    - For 1,354, the best genome has the same mates but a higher score.
  - minimap2 picks which chains to align by chain score, before base-level alignment. A larger `-N` aligns more
    chains, and some score higher once aligned. `cluster.py`'s cap-rule note already says this.
  - So `-N 1000` gives better alignments, not just a longer copy of the same list.
- The check was specified too strictly for what it tested. It is reported as failed, with this diagnosis.

**Results (provisional, as above).**
- **The 8,551 pairs step 8 set aside under the cap rule:**
  - 6,508 (76%) become informative, with a top set of at most 50 genomes: median 9, interquartile range 3–22, 90th
    percentile 34. They split two ways:
    - 4,623 have complete lists: no mate reaches the new cap.
    - 1,885 still have a mate at the new cap. The cap rule's proxy keeps them, and at `-N 50` that same proxy missed
      changes in 25% of the pairs it kept.
  - 1,040 have more than 50 genomes in their top set (median 82), so they stay uninformative by the 50-genome rule.
  - 1,003 are still truncated at `-N 1000`.
- **The 10,016 capped pairs step 8 kept:**
  - 7,523 have the same top set;
  - 2,299 gain a genome, and 603 of those also lose one;
  - 123 only lose one;
  - 71 become uninformative.

  So 25% of the kept pairs had a top set that the cap changed. The 2026-12-03 probe estimated 6% (10 of 168).
- **Scale:** 6,508 pairs are 0.33% of the 2 M sample, about 62,000 pairs in this sample's pool (× 9.531). The 4,623
  with complete lists are about 44,000.
- **`mid_occ` (1,000)** can still drop seeds in dense clades. So this is a better list, not a complete one.

**Cost.**
- Re-mapping only the capped pairs costs one more pass over the 11-part index: about 25 min and 38 GB on FM per sample.
  The index build dominates; the 18,643 pairs themselves take little time.
- Step 8's mapping is owner code (`cluster.py`). A second pass at `-N 1000` for capped queries would be a step-8
  change, for the owner session and Andrew.
- cpg_assign could also swap these re-mapped rows into its hit matrix for the capped pairs. That has not been done.

### Still open for Andrew (after amendment 4)

1. Subset genomes under G1s (about 108 per half): keep them, or merge each into the genome whose reference set contains
   it, as identical sets already merge.
2. The `-N 1000` second pass for capped pairs: in step 8 (owner code), in cpg_assign's hit matrix, or both.
3. The pairs that stay uninformative after the re-map (2,043 of 8,551 here): leave them unassigned, or split them.

## Amendment 5: the pilot's whole step-8 pool at `-N 1000` (12-09, 9:55–11:05 PM CST)

The rule is RULE.md "Amendment 5". Andrew, about 9:40 PM CST: "raising N to 1000 is worthwhile so do it for the full
data/samples".
- Done here: the pilot's whole step-8 pool, 2,000,000 sampled read pairs and 38,521 contigs.
- Not done: the other 38 samples. Step 8 has not run on them, nor on the pilot's full uncredited pool. That launch is
  reserved to Andrew and goes through the step-8 session. The `-N 1000` setting was relayed there.
- Compute: CPU on FM. minimap2 used 8 threads, except the MAG targets (4); the rest used 1 thread. No GPU path gives
  minimap2's AS scale.

### Mapping cost, against step 8's `-N 50` runs (same targets, same index parts)

| pass | wall | CPU | peak memory | PAF rows | PAF size |
|---|---:|---:|---:|---:|---:|
| reads, `-N 50` (step 8, 12-04) | 20.5 min | 3,309 s | 44.4 GB | 2.35 M | 75 MB |
| reads, `-N 1000` | 26.8 min | 4,241 s | 46.9 GB | 12.3 M | 242 MB |
| contigs, `-N 50` (step 8) | 19.5 min | 2,925 s | 29.2 GB | — | 2.8 MB |
| contigs, `-N 1000` | 20.8 min | 3,041 s | 33.7 GB | 0.11 M | 4.3 MB |

- **Reads:** +28% CPU, +2.5 GB peak, 3.2 times the PAF.
- **Contigs:** +4% CPU.
- The wall times are not like for like: FM's load average was about 70 tonight.
- **The cost is a single pass.** A second pass over only the capped queries would rebuild the whole index again.
- The index build is the same either way; only the capped reads, about 1% of mates, cost more.
- **Rough linear estimate for a full uncredited pool (18.3 M pairs, 9.2 times the pilot sample):** about +2.4 CPU-hours
  and about 2.2 GB of read PAF per sample. This is an extrapolation, not measured.
- **The MAG-target mapping at `-N 1000`:** 17 s, 0.8 GB.

### Checks

- **K1, controls: passed.**
  - 496,164 of 496,180 read mates (99.997%) that were under the cap at `-N 50` keep the same best AS and genome set.
  - So do 9,233 of 9,236 contigs (99.97%).
- **K2, reproducibility: passed.** All 22,830 capped read mates match `amend4_remap` exactly.
- **C0, cpg_assign's calibration, failed narrowly:** 98.93% of 97,999 (fragment, reference) pairs agree exactly
  between the two sources, against a 99% bound. At `-N 50` it was 99.06%.
  - The disagreements have the same form at both settings: 969 of 1,053 are pairs where the small MAG-target database
    scores higher, by a median of 136 bases, about one mate.
  - That fits `-p 0.5` acting relative to each database's own best chain, which RULE already describes. So the gap is
    the known one, slightly wider.
  - By RULE amendment 1, the cpg_assign results below are provisional.

### Step 8's top hits over the whole pool

| | `-N 50` | `-N 1000` |
|---|---:|---:|
| read pairs, informative | 318,289 | 324,730 |
| read pairs, uninformative | 8,627 | 2,186 |
| of which: still truncated at the cap | 8,551 | 1,016 |
| read pairs at the cap | 18,643 | 5,550 |
| mean top-hit set, informative pairs | 1.46 | 1.73 |
| contigs, informative / uninformative | 9,552 / 26 | 9,568 / 10 |
| contigs at the cap | 403 | 3 |

- 6,512 pairs move from uninformative to informative, and 71 move the other way.
- The best genome is unchanged for 317,130 of the 318,218 pairs that are informative under both settings (99.7%).

### G1 / G1s / G1m on the genus-only inputs with the `-N 1000` hits

| variant | half | live | after F-genus | test rp / Ω | test contig / Ω | ambiguous | subset genomes |
|---|---|---:|---:|---:|---:|---:|---:|
| G1 (exclusive) | even | 2,007 | 1,997 | 95.03% | 96.40% | 24.1% | 0 |
| G1s (shared) | even | 2,121 | 2,110 | 95.63% | 97.51% | 29.7% | 113 |
| G1m (shared, subsets merged) | even | 1,966 | 1,962 | 95.36% | 97.28% | 23.4% | 0 |
| G1 (exclusive) | odd | 1,974 | 1,969 | 94.99% | 96.83% | 23.7% | 0 |
| G1s (shared) | odd | 2,071 | 2,065 | 95.43% | 97.61% | 29.7% | 120 |
| G1m (shared, subsets merged) | odd | 1,895 | 1,894 | 95.03% | 97.42% | 22.9% | 0 |

- **Ω is the per-fragment best similarity,** and it rises at `-N 1000` for the formerly capped fragments. So shares are
  compared within this table, not with the `-N 50` tables.
- **Genome counts fall slightly with the fuller lists:**
  - G1s: 2,122 / 2,087 → 2,110 / 2,065 after F-genus;
  - G1: 2,060 / 2,045 → 1,997 / 1,969.
- Censored fragments (≥ the cap in step 8's hits) drop from 5,289 to 17.

### Decision 1, elaborated: subset genomes under shared references

**The situation.** Under shared references, two genomes may hold the same reference. A genome's similarity to a read
is the best match over its references.
- So take genome A, holding only reference r, and genome B, holding r plus others. Every read scores at least as high on
  B as on A.
- A keeps a read only when A and B tie exactly on r. The tie then goes to A because r is A's central reference, and
  only a minor member of B.
- A is a sliver of B that exists only through the tie-break.

**Measured in G1s at `-N 1000` (even / odd):**
- **113 / 120 subset genomes** (106 / 111 with a single reference), inside 89 / 96 larger genomes.
- **What they hold:** 19,457 / 18,769 fragments, 9.3% / 9.0% of the `_c` genomes' assigned mass. A subset genome holds
  a median assigned mass of 56 / 47, against 37 / 38 for all live genomes (96% of it read pairs). So these are not
  tiny.
- **Every one of those fragments is an exact tie with the larger genome:** 19,457 of 19,457 and 18,769 of 18,769.
- **The subset's reference is never the larger genome's central reference** (113 of 113, 120 of 120).
- **Taxonomy, for the pairs where both references have a GTDB lineage:**

  | | even | odd |
  |---|---:|---:|
  | same species | 1 | 0 |
  | same genus | 11 | 12 |
  | same family | 11 | 9 |
  | different families | 14 | 25 |
  | no lineage | 76 | 74 |

  Where both have a lineage, about a third of the subset/larger-genome pairs (14 of 37, 25 of 46) cross families. The
  larger genome's reference set then spans families.
- **Member identity on the subset's reference:** median 96%, interquartile range 92–99%.

**What merging does (G1m: a subset genome merges into its smallest containing genome after each M-step).**
- Genomes after F-genus: 2,110 → 1,962 (even), 2,065 → 1,894 (odd).
  - That is −148 / −171, more than the 113 / 120 subsets, because merges continue through the iterations: 152 / 176 in
    all.
- Test read-pair similarity: −0.27 / −0.40 points. G1m is still above G1.
- Ambiguity: 29.7% → 23.4% / 22.9%, about G1's level.
- Genomes overlapping another by at least half: 260 / 267 → 52 / 29.
- **Why similarity falls despite exact ties (inferred, not measured):** after a merge, the M-step re-chooses the larger
  genome's references (at most 5, within 0.5 × its top). The merged reference can drop out, and its reads then score
  lower.

### Decision 3, elaborated: the pairs that stay uninformative at `-N 1000`

**The situation.**
- 2,185 sampled read pairs and 10 contigs (in scope, free, with hits) still cannot be pinned to 50 genomes or fewer:
  - 1,180 have more than 50 REFDB genomes within 0.9 × their best;
  - 1,015 are still truncated at 1,000 alignments.
- That is 0.11% of the 2 M sample, about 21,000 pairs in this sample's pool (× 9.531).
- They are 0.6% of the test read pairs' Ω. At `-N 50` the share was 3.0%.

**What they look like** (matched bases, as cpg_assign scores them):
- **Near-best REFDB genomes (≥ 0.9 × best):** median 24, interquartile range 4–69, 90th percentile 170. These counts use
  matched bases, so they can be under step 8's 50-genome count, which uses alignment score.
- **The near-best genomes span:**
  - a median of 8 genera (interquartile range 2–29) and 6 families (1–20);
  - at most 24% fall in a single genus, and at most 26% in a single family.
  - Those two shares include pairs none of whose near-best genomes has a GTDB lineage. That is at least 10%, since
    the 10th percentile of genera is 0.
- **Best identity:** median 98.5%, so these are not low-quality reads.
- **Best-hit families:**
  - 1,216 of the best hits have no GTDB lineage;
  - then Rhodobacteraceae 70, Enterobacteriaceae 56, Burkholderiaceae 46, Oleiphilaceae 31, Mycobacteriaceae 28,
    Balneatricaceae 28.
- They are probably sequence shared across many genomes (conserved genes, mobile elements). This is an inference; the
  genes were not checked.

**What G1s does with them now.**
- It assigns all of them, 98–99% to `_c` genomes and the rest to MAGs. The chosen genome scores the pair's full Ω in the
  median case.
- But a median of 22–24 G1s genomes lie within 0.9 × the best (interquartile range 7–46), and only 7% have a single one.
- Exact ties: median 2, 90th percentile 10–13.
- So which genome a pair lands on is close to arbitrary.

**The options, quantified (both halves alike):**
- **Leave them unassigned:**
  - the pilot loses 0.6% of test read-pair Ω;
  - about 21,000 pairs in this sample's pool stay without a genome;
  - no genome count changes.
- **Split each pair equally over the G1s genomes within 0.9 × its best:**
  - 1,915–1,955 genomes would each receive a little, a median of 0.2 pairs (90th percentile 1.7–1.9);
  - only 4–6 genomes would get more than half their mass this way;
  - it adds no genomes and changes no genome's identity. It spreads 0.6% of the mass thinly.
- **A third option, not run:** credit them to the lowest taxon their near-best genomes share, not to a genome. At most
  26% would get a family; the rest would get an order or higher, or no taxon at all where the lineage is missing.

### Still open for Andrew (after amendment 5)

1. ~~Subset genomes: keep them (G1s), or merge them (G1m).~~ **Settled about 11:45 PM CST: merge (amendment 6).**
   - The `_c` build is G1m: 1,962 (even) / 1,894 (odd) genomes after F-genus at `-N 1000`, with test read-pair
     similarity 95.36% / 95.03% and 23.4% / 22.9% ambiguous.
   - No rebuilt genome shares a reference with a MAG or the pooled genome, so the rule only acts between rebuilt
     genomes.
2. ~~Uninformative pairs: leave them unassigned (0.6% of test Ω), split them over their near-best genomes, or credit
   them to a taxon.~~ **Settled shortly before midnight CST: leave them unassigned (amendment 7, below).**
3. ~~Step 8 on all 39 samples with `-N 1000`.~~ **Go given about 12:00 AM CST on 2026-12-10.** The launch goes
   through the step-8 session.

## Amendment 7: uninformative fragments left unassigned (Thu 2026-12-10, about 12:05 AM CST)

Decision 3 (Andrew): free fragments that step 8 still calls uninformative at `-N 1000` are ignored. They are not used
to build genomes, and no genome is credited with them. G1m was re-run on both halves with them left out. Rule and
regression check: RULE amendment 7.

| G1m, `-N 1000`, genus-only (even / odd) | genomes after F-genus | test read pairs: share of Ω | the same, counting the ignored as lost | test contigs: share of Ω | ambiguous test read pairs |
|---|---:|---:|---:|---:|---:|
| uninformative assigned (amendment 5) | 1,962 / 1,894 | 95.36% / 95.03% | — | 97.28% / 97.42% | 23.4% / 22.9% |
| **uninformative left unassigned (the build)** | **1,961 / 1,902** | 95.37% / 94.97% | 94.82% / 94.35% | 97.28% / 97.09% | 22.5% / 21.9% |

- **Left unassigned:** 2,195 free fragments with hits, 2,185 read pairs and 10 contigs (the same set as decision 3's).
  They are 0.57% (even) / 0.65% (odd) of the test read pairs' Ω, and under 0.05% of the test contigs'.
- **Genome count barely moves:** −1 (even) / +8 (odd). Subset merges: 147 / 161, against 152 / 176 before.
- **The read-pair share over informative fragments is unchanged** (±0.06 pt). The odd half's contig share fell by
  0.33 pt, from 97.42% to 97.09%; the even half's did not move. Ambiguity drops by about 1 point; 93% of the
  ignored pairs had more than one genome within 0.9 × their best (decision 3).
- C2 passes (0 of 3,306) on both halves.

## Amendment 8: the build without k-means, option (b) (Thu 2026-12-10, runs 1:03–1:22 AM CST, compared 7:55 AM CST)

Step 8 now stops at top hits, so no k-means clusters exist to fold or pool fragments first. Option (b) unpins
everything amendment 1 pinned (76,466 fragments), drops the pooled genome, and lets F-genus be the only fold. Rule:
RULE amendment 8 (declared about 1:02 AM CST, before any output). Script: `amend8_compare.py`; numbers in
`amend8_compare/compare.json`. (a) is amendment 7's run.

Test shares of Ω are over every in-scope fragment with hits, with ignored fragments counted as lost; in (a) a pinned
fragment scores its pinned target. "Before F-genus" is measure 2 as declared. "After F-genus" was added post hoc, after
the first output (about 7:57 AM CST), and is now computed in the script.

| G1m, `-N 1000`, uninformative unassigned (even / odd) | genomes before F-genus | after F-genus | `_c` genomes folded | test read pairs, before F-genus (declared) | after F-genus (post hoc) | test contigs, before | after (post hoc) | ambiguous test read pairs (free) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (a) folds and pool pinned from k-means clusters | 1,964 / 1,903 | 1,961 / 1,902 | 3 / 1 | 73.28% / 73.05% | 73.14% / 72.98% | 80.21% / 79.71% | 80.15% / 79.62% | 22.5% / 21.9% |
| **(b) no k-means** | 1,999 / 1,956 | **1,960 / 1,917** | 39 / 39 | 96.62% / 96.45% | **73.39% / 73.27%** | 98.76% / 98.81% | **81.80% / 81.35%** | 21.4% / 21.5% |

- **The same in the end.** After F-genus, (b) has nearly the same genome count as (a) (−1 / +15). Its share of Ω over
  every in-scope fragment is equal or slightly higher (read pairs +0.3 pt, contigs +1.7 pt).
  - Ignored fragments count as lost in both. In (a), a pinned fragment scores its pinned target.
- **Why the shares are about 73%, not 95%.** The fold, which Andrew kept on 12-09, sends fragments to a MAG of their
  genus, and they align much worse to it than to their own `_c` genome.
  - In (a) the pinned fragments score 35% of their Ω on their fold targets. That is 36% of test read-pair Ω and 55–57%
    of contig Ω.
  - Before F-genus, (b) scores 96.6% / 96.5% (read pairs) and 98.8% / 98.8% (contigs) over all in scope.
  - In (b) the loss moves to F-genus. Its 39 folding genomes carry 47,584 read pairs and 2,124 contigs (both halves, even run).
- **Fragments free in (a) are handled the same in (b):** test read-pair share 95.37% → 95.35% (even), 94.97% → 95.09%
  (odd).
- **Where the formerly pinned fragments go in (b), before F-genus** (both halves alike):
  - 67.5% to `_c` genomes, 18.2% to failed-QC MAGs, 14.2% to pool MAGs; 0.2% unassigned (even half), 0% (odd);
  - of the 44,719 folded onto failed-QC MAGs in (a): 30% stay with a failed-QC MAG and 69% go to `_c`;
  - of the 30,219 folded onto pool MAGs: 35% stay with a pool MAG and 63% go to `_c`;
  - the pooled genome's 1,528 go 94% to `_c`. The pooled genome's single reference is now a candidate.
- No pinned fragment is uninformative at `-N 1000`, so the ignored set is the same 2,195.
- **Cost:** 16–18 min per half, against 2–4 min for (a). 282,557 free fragments with hits, against 206,091.
- **(b) has no pool route.**
  - The pooled genome was a k-means cluster's consensus that passed QC. Without clusters nothing is QC'd into the pool:
    its 1,528 fragments go to `_c` genomes.
  - step 9's consensus, cluster-pool and the clearinghouse do not run either. The clearinghouse reads
    `clusters/fragment_clusters.parquet`, which only consensus writes.
  - Whether `_c` genomes should go through QC and into the pool is Andrew's call.
- **Status:** (b) is forced by step 8 stopping at top hits, which was Andrew's choice at about 12:15 AM CST. He has not
  adopted (b) in words.

### The production path (`cpg_prod.py`, `cpg_algos run --prod`), checked on the pilot (Thu 2026-12-10, 9:24–9:28 AM CST)

Production step 8 stops at top hits, so the build cannot read clusters, taxfold or cluster_pgenome outputs.
`cpg_prod.setup_prod` builds the same context from the run alone:
- the pool (`pool.npz`), step 8's top-hit status (`tophits.npz`) and `hits.npz`. `cpg_prod hits` parses `hits.npz`
  from step 8's PAFs and from a map of the queries to the MAG targets (`cpg_prod targets` / `map-mags`, `-N 1000`);
- the MAGs (`final/selection.json`) as fixed targets, with their recruit groups' references excluded from candidacy.

`--half all` builds on every fragment; `--subsample` keeps a nested hash share; `--min-n` / `--min-bp` set greedy
eligibility. The default is 20 / 5,000 bp for `--half all` (Andrew's decision, below) and the halved 10 / 2,500 bp for a pilot
build half.

**Regression on the pilot inputs**, the same `-N 1000` hits and status, against amendment 8's (b) runs:
- **Context:** fragments, scope, bp, Ω, the build/test/free/ignored/censored masks, exclusions and `Hm` / `Hc` / `Hf`
  are all equal. The only difference is the pilot's extra, empty pooled-genome row.
- **Build:** identical on both halves.
  - The same live genomes and references; only the MAG class label is `mag`, since no pool QC ran.
  - The same assignment, row for row: 271,019 and 270,459 rows, largest weight difference 0.
  - `fold_genus.tsv` is identical, and so is every metric.
  - C2 shows 19 mismatches in both. C2 replays taxfold's fold of the k-means clusters, and dropping the pooled genome
    as a fold target changes 19 of them, so C2 does not apply under (b).
- **Cost:** 2–3 min per half, 1.9 GB peak. Amendment 8's 16–18 min at 1 AM was FM's load, not the code.
- **Production fold targets.** Without a taxfold run, every MAG with step-1 references is a fold target, in one tier,
  and a fold to several MAGs splits by credited pairs.
  - On the even half, the same 39 genomes fold. 36 go to the same targets; 3 now split over two MAGs instead of the
    one pool MAG.
  - Test read-pair share after F-genus: 73.57%, against 73.66%.

## Amendment 9: what replaces k-means in the fold (Thu 2026-12-10, runs 12:03–12:18 PM CST)

Rule: RULE amendment 9 (declared about 10:02 AM CST, before any output). Script: `amend9_folds.py` (`run` per half,
`compare` for reproducibility); numbers in `amend9_folds/arm_<arm>_<half>.json`, units in `units_<arm>_<half>.tsv`,
reproducibility in `reproducibility.json`. A 5% subsample smoke test of the even half (12:00–12:03 PM CST) checked
that the code ran end to end; nothing was changed after it.

All arms: pilot R2A_B_H2O.v2, G1m at `-N 1000` through `--prod`, uninformative fragments unassigned, the 22
production fold targets (every MAG with step-1 references, one tier, splits by credited pairs), fold cut to species
and genus.

**FG reproduces amendment 8's (b):** 1,999 → 1,960 genomes (even) and 1,956 → 1,917 (odd), 39 folding genomes in
each.

| arm (even / odd) | genomes after the fold | test read pairs folded (Ω share) | test contigs folded (Ω share) | test read-pair share of Ω after the fold | test contigs | runtime (s) |
|---|---:|---:|---:|---:|---:|---:|
| FG genome units, after the build | 1,960 / 1,917 | 24,085 / 24,206 (25.1% / 25.0%) | 1,078 / 1,047 (28.9% / 28.5%) | 73.30% / 73.18% | 81.85% / 81.48% | 92 / 149 |
| FF fragment units, before | 1,986 / 1,947 | 35,091 / 35,257 (35.1% / 35.0%) | 1,007 / 1,011 (26.4% / 25.6%) | 72.08% / 71.95% | 89.29% / 89.17% | 85 / 205 |
| FR best-genome units, before | 1,968 / 1,903 | 35,121 / 35,297 (35.1% / 35.0%) | 2,161 / 2,131 (55.9% / 54.2%) | 70.97% / 70.55% | 77.98% / 78.20% | 81 / 295 |
| FL Louvain communities, before | 847 / 1,432 | 91,616 / 67,433 (73.6% / 60.1%) | 3,445 / 3,018 (72.7% / 66.5%) | 32.01% / 44.08% | 53.34% / 56.38% | 146 / 184 |

Test fragments exclude the labelled pairs; Ω shares are over every in-scope test fragment with hits, ignored ones
counted as lost. The odd half's longer runtimes are FM's load (load about 90 on 64 threads) and more E/M iterations
(16–27 against 8–9); peak 2.5 GB per half for all four arms.

### 1. Labelled pairs (57,104 step-6-credited pairs with step-8 hits, MAG contig alignments removed)

| arm | own MAG (even / odd) | of which through the fold | another MAG | `_c` genome | Bin.015 own (29,819) | Bin.025 own (17,602) | Bin.049 own (6,102) |
|---|---:|---:|---:|---:|---:|---:|---:|
| FG | 99.19% / 99.08% | 0.61% / 0.51% | 0.42% / 0.41% | 0.38% / 0.49% | 99.98% | 99.79% | 95.61% |
| FF | 98.50% / 98.46% | 98.39% / 98.39% | 1.05% / 1.05% | 0.44% / 0.48% | 99.98% | 98.48% | 93.72% |
| FR | 81.48% / 81.47% | 81.39% / 81.39% | 18.04% / 18.04% | 0.47% / 0.48% | 99.98% | 64.00% | 35.46% |
| FL | 78.66% / 79.32% | 77.38% / 76.23% | 20.99% / 20.34% | 0.34% / 0.33% | 99.98% | 64.00% | 35.47% |

Per-MAG columns are the even half; the odd half agrees to 0.1 point.

- **Deviation: under FG the labelled pairs mostly do not reach their MAG through the fold.**
  - The rule said that, with their MAG alignments removed, the pairs reach a MAG only through a fold. That is not so:
    a MAG target also holds its recruit group's step-1 reference (17 MAGs have one), and step 8 hits it.
  - So under FG, the build's E-step sends them home directly (99.2%), and only 0.6% go home through F-genus.
  - Under the fold-first arms, the fold claims them before the build can. Measure 1 therefore tests the fold itself
    for FF, FR and FL, but not for FG.
- **FR and FL pool two MAGs of one genus.**
  - Bin.025 and Bin.049 are both *Pelagibacter*. Units that match only at genus rank fold to both, split by credited
    pairs (29,497 : 16,587 = 64.0 : 36.0), which gives the 64.00% and 35.46%.
  - The cause was checked post hoc (about 12:30 PM CST):
    - 17,598 of Bin.025's 17,602 labelled pairs, and 5,807 of Bin.049's 6,102, sit in FR units of genus tier.
    - The largest is the unit of Bin.025's own step-1 reference 2026775.30. Its mean identity over build-half members
      is 0.947, so it matches only at genus rank.
    - The build half holds only uncredited fragments: step 6's credited pairs, at ≥ 0.96, are out of scope, as they
      are out of step 8's pool in production. So a MAG's own-reference unit averages over its lower-identity reads.
- **FF matches each fragment at its own identity.** 96% of Bin.025's labelled pairs are species tier on their own
  reference, so they match at species rank and reach their own MAG alone.
- **Measure 1 is close to structural for FF.**
  - 98.8% of the labelled pairs have their own MAG's step-1 reference as step-8 best genome (56,431 of 57,103
    informative; checked post hoc).
  - So FF's 98.4% largely confirms that a MAG's reference shares that MAG's lineage.
  - FG sends more labelled pairs home in total (99.2%), through the build.

### 2. Unit purity (folded test fragments at step-8 best identity ≥ 0.95, best genome with a GTDB genus)

| arm | weight (even / odd) | best genus not a fold-target genus |
|---|---:|---:|
| FG | 15,184 / 14,998 | 0.39% / 0.51% |
| FF | 20,483 / 20,326 | 0 (by construction) |
| FR | 20,483 / 20,326 | 0 (by construction) |
| FL | 48,274 / 36,510 | 68.5% / 62.9% |

- **Deviation: FR is also 0 by construction.** The rule named only FF. A best-genome unit's top genome is each member's
  best genome, so the genus that matched is the member's own.
- **FL's communities span genera.** They are mostly singletons (1,103 / 1,137 of 1,213 / 1,255), plus a few very
  large ones: up to 2,113 and 3,104 genomes. 8 and 5 communities fold.

### 3. Half reproducibility (best genomes of folded test fragments: same majority fold-target set in both halves)

| arm | best genomes folded (even / odd) | in both | same set | folded in one half only |
|---|---:|---:|---:|---:|
| FG | 196 / 224 | 96 | 94 (97.9%) | 228 |
| FF | 59 / 59 | 59 | 58 (98.3%) | 0 |
| FR | 59 / 59 | 59 | 59 (100%) | 0 |
| FL | 4,969 / 1,818 | 1,288 | 578 (44.9%) | 4,211 |

FG's per-best-genome sets are less stable because a best genome's fragments fold only when their greedy genome folds,
and the greedy genomes differ between halves.

### 4. Agreement with the k-means fold (not truth)

The k-means fold covers 37,413 / 37,525 test fragments. The share the arm sends to one of their k-means fold targets:
- FG 51.9% / 51.5%;
- FF 77.9% / 77.8%;
- FR 77.6% / 77.3%;
- FL 58.7% / 54.8%.

FF and FR fold about as much as k-means did (36,098 and 37,282 test fragments, against 37,413). FG folds a third less
(25,163).

### Summary for Andrew (no threshold picks an arm)

- **FL is out as declared** (Louvain at resolution 1.0, not tuned).
  - Its communities mix genera: 63–69% wrong genus.
  - It is unstable between halves (45%).
  - It folds 60–74% of test read-pair Ω and sends 20–21% of labelled pairs to another MAG.
- **FR pools MAGs that share a genus.** A MAG's own-reference unit averages over uncredited, lower-identity reads, so
  it drops to genus tier. Bin.025 and Bin.049 then lose 36% and 62% of their labelled pairs to each other. FR is the
  closest to k-means in volume (37,282 test fragments folded, against 37,413).
- **The pilot does not separate FG from FF on measures 1–3.**
  - Measure 1: FG 99.2% home in total, FF 98.5%. FF's score is near-structural, since 98.8% of the pairs' best genome
    is their MAG's own reference.
  - Measure 2: FF is 0 by construction.
  - Measure 3: FF's pins depend only on each fragment's own best hit, never on the half, so 0 one-half-only is
    near-structural. FG's 228 is an unweighted count of best genomes: one fragment on a folding genome counts.
- **What differs is descriptive.**
  - FF folds 35% of test read-pair Ω before the build; FG folds 25% after it.
  - FF ends with a 1.2-point lower read-pair share (72.1% against 73.3%) and a 7.4-point higher contig share (89.3%
    against 81.9%).
  - FF folds 36,098 test fragments, against FG's 25,163 and k-means' 37,413.
- **A test that would separate them:** the read pairs on which FF and FG disagree.
  - FF folds about 11,000 more test read pairs per half than FG (35,091 against 24,085, even).
  - Where FG puts them is not saved, so scoring them needs a rerun of about 15 min that saves the per-fragment
    assignments. It would be post hoc. Not run.
- Adopting any arm, (b) included, remains Andrew's call.

## The production path at scale: SF2_A_H2O, the largest pool (Thu 2026-12-10, 9:54 AM–12:40 PM CST)

The owner's sizing run left step 8's top hits for SF2_A_H2O: 28,067,444 read pairs and 52,947 contigs. Run:
- `cpg_prod targets` / `map-mags` / `hits` into `/mnt/hot/prfba_taxfold_runs/_cpg_prod/SF2_A_H2O` (`hits.npz` 790 MB);
- then `cpg_algos run --prod --half all` with G1m, uninformative unassigned, at nested subsamples.

`--half all` builds and scores on the same fragments, so every share below is **in-sample**.

| depth | greedy eligibility (min pairs / bp) | picks | live genomes | read-pair share of Ω (in-sample) | ambiguous | F-genus folds | read-pair share after F-genus | contigs after | wall | peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.25% | 10 / 2,500 | 3,153 | 3,057 | 98.54% | 17.7% | 75 | 77.69% | 81.53% | 20.6 min | 10.3 GB |
| 25% | 10 / 2,500 | 6,875 | 6,623 | 99.66% | 19.0% | 77 | 78.79% | 82.73% | 23.8 min | 11.3 GB |
| 100% | 10 / 2,500 | 10,528 | 10,015 | 99.92% | 19.4% | 77 | 78.98% | 83.46% | 44.7 min | 13.2 GB |
| 100% | 20 / 5,000 | 9,070 | 8,759 | 99.85% | 19.2% | 77 | 78.92% | 83.45% | 40.6 min | 13.3 GB |

- **Genome count grows with depth and has not levelled off:** ×2.2 from 6.25% to 25%, and ×1.5 from 25% to 100%.
- **Doubling the eligibility thresholds** removes 1,256 genomes (−12.5%) for −0.07 point of read-pair share.
- **The F-genus fold is stable** (77 genomes at 25% and above). It moves about 21 points of read-pair share to MAGs.
- **Uninformative fragments left unassigned:** 15,704 read pairs and 11 contigs, 0.20% of read-pair Ω.
- **Cost:**
  - well within FM: 13.3 GB peak, single-threaded, under 45 min (FM at load about 90 on 64 threads);
  - CPU only, because minimap2 has no GPU path and the E/M is small sparse work.
- **C0 fails at production:** 97.28% of 255,080 shared (fragment, step-1 reference) pairs agree, against the 99%
  bound; the pilot is 98.93%.
  - Of the unequal pairs, 6,838 of 6,929 at SF2 (969 of 1,053 at the pilot) score higher on the MAG-target map. The
    median gap is 137 bp, about one read mate.
  - That fits one mate's alignment to the reference being dropped from the 10^4-genome step-8 map, at `-N 1000 -p 0.5`,
    but kept in the small MAG-target map. Not proven.
  - Effect: on those pairs, a MAG target's similarity is up to a mate higher than step 8's on the same reference.
- **Decided: 20 / 5,000 at production** (Andrew, about 6:55 PM CST: "keeping the higher minimum genome size
  definitely makes sense then").
  - The halving was a correction for building on half a sample. A whole-sample build uses step 8's own rule.
  - At 10 / 2,500 bp, 1,372 genomes exist only under the halved rule. They hold a median of 18 read pairs each, 1.5% of
    assigned read pairs. Without them, assigned read pairs fall only 0.3%, because most of those reads go to other
    genomes.
  - 968 genomes hold fewer than 20 assigned fragments, against 47.
  - `cpg_algos.eligibility()` now defaults to 20 / 5,000 bp for `--half all`; explicit `--min-n` / `--min-bp` still
    override it. Pilot halves are unchanged. Test: `test_eligibility_full_sample_keeps_step8_rule`.

## Amendment 10: FF against FG on held-out MAG-contig evidence (Thu 2026-12-10, runs 8:22–8:27 PM CST)

Pilot R2A_B_H2O.v2, both halves, as declared (RULE.md amendment 10). Outputs: `amend10_ffvsfg/` (`ffvsfg_<half>.json`,
the per-fragment MAG weights, `mref_<half>.json`). CPU only, 2.5–5 min per half.

- **C0** on these inputs: 98.93% (as in the production-path check). The arms build 1,960 / 1,917 (FG) and 1,986 / 1,947
  (FF) genomes after the fold (even / odd); both converge.
- **The evidence is thin.** Of about 971,000 test read pairs per half, 6,730 / 6,899 have any held-out alignment to a
  MAG's own contigs and 2,901 / 2,936 are supported for some MAG. Credited pairs (≥ 0.96 on MAG contigs) are out of
  scope by design, so the evidence left is the low-identity remainder.

**Test read pairs** (even / odd; mass in read pairs):

| measure | FF | FG |
|---|---:|---:|
| 1. disputed MAG mass (the arm's MAG mass the other arm does not give) | 2,156 / 2,109 | 2,145 / 2,128 |
| 1. supported share of it | 0.68% / 0.63% | 1.72% / 1.79% |
| 1. any held-out alignment to X's contigs | 1.9% / 2.2% | 3.9% / 4.2% |
| 1. identity on X's contigs where aligned, median | 0.986 / 0.984 | 0.940 / 0.958 |
| 1. matched bases on X's contigs where aligned, median | 68 / 61 | 94 / 74 |
| 2. precision: supported share of all MAG mass | 1.21% / 1.14% | 1.28% / 1.21% |
| 3. recall: supported pairs' mass to a MAG they are supported for | 14.7% / 13.7% | 15.5% / 14.6% |
| 3. ... to another MAG | 4.6% / 5.0% | 3.6% / 4.2% |
| 3. ... to `_c` genomes / unassigned | 8.9% / 71.8% (even) | 8.9% / 72.0% (even) |

- **Baselines:** the agreed MAG mass (33,105 / 33,261) is 1.25% / 1.17% supported; pairs both arms keep off every MAG
  are 0.25% supported. Both arms' MAG assignments are about five times enriched for support, at a low absolute level.
- **The disputed mass is about 6% of each arm's MAG mass,** mostly the two Pelagibacter MAGs (Bin.025, Bin.049).
- **Supported disputed mass per half:** about 37 read pairs for FG's extra against about 15 for FF's.

**Post-hoc check of the support bar** (`amend10_mref.py`, added after the results; not part of the declared rule).
Support needs held-out matched bases on X ≥ the pair's best reference matched bases (m_ref), so a lower bar for one arm
could favour it.
- The disputed sets face the same bar: m_ref quartiles 135 / 245 / 281 (FF-only) against 134 / 246 / 281 (FG-only),
  even half; odd alike (median 245 against 218).
- Where a held-out alignment exists, FG-only pairs face the higher bar (median m_ref 119 against 78, even; 92 against
  79, odd).
- Relaxing the bar keeps the ratio. At 0.9 × m_ref: FG-only 2.47% / 2.62% supported, FF-only 1.01% / 0.97%. At 0.8: 2.68%
  / 2.97% against 1.21% / 1.22%.
- FF-only pairs that do align to X's contigs align at higher identity over fewer bases; FG-only pairs align over more
  bases at lower identity.

**Test contigs (descriptive only):**
- FG sends far more disputed contig mass to MAGs: 854 / 816 contigs against 95 / 90.
- Supported share of the disputed mass: FG-only 16.1% / 15.7%, FF-only 5.1% / 8.3%; agreed baseline 17.8% / 20.1%.
- Precision: FG 17.1% / 18.4%, FF 16.9% / 19.3%.
- Recall of supported contigs to a supported MAG: FG 28.6% / 28.6%, FF 18.1% / 19.6%. To another MAG: FG 8.7% / 10.9%,
  FF 6.9% / 7.4%. FF sends 28% of them to `_c` genomes, against 16% for FG.
- Identity on X's contigs where aligned (median): FG-only 0.80 / 0.80, FF-only 0.91 / 0.90, agreed 0.85 / 0.85. At about
  0.80, "supported" means the closest sequence the sample assembled, not the same organism.

**Summary for Andrew (no threshold picks an arm):**
- On read pairs, support favours FG in both halves and under relaxed bars (FG-only mass 2.5–2.8× as often supported).
- The read-pair evidence has little power. Support covers about 1% of either arm's MAG mass, and the difference between
  the arms is about 20 supported read pairs per half out of about 35,000 MAG-assigned.
- Contigs (declared descriptive only) are mixed.
  - Favouring FG: recall and disputed support. FG recovers about 10 points more of the supported contigs, and its extra
    contig mass is supported at near the agreed baseline rate, against a third to a half of it for FF's.
  - A tie: precision (17.1% / 18.4% against 16.9% / 19.3%).
  - Favouring FF: identity, and FG sends more supported contigs to a wrong MAG. FG's extra contigs align to the MAG at a
    median 0.80, so their support is weak evidence of the same organism.
- On read pairs too, identity favours FF: where FF-only pairs align to the MAG's contigs, they do so at higher identity
  (median 0.985 against 0.94–0.96), over fewer bases.

## Note: some MAG targets lack the MAG's own step-1 reference (Thu 2026-12-10, about 9:15 PM CST; post hoc)

Found while answering Andrew's question about how a pair can match a reference perfectly yet score below Ω after the fold.
- **The mismatch.** A MAG's step-8 target holds its own contigs plus its step-6 group references (`recruit/plan.json`
  groups). Its probabilistic genome is built from its step-1 selected references.
  - A step-1 reference fails the group rule when two MAGs of the sample share it, or when it is below 95% ANI (genus
    tier). It is then left out of the target.
  - Only group references are excluded from `_c` candidacy, so such a reference can become a `_c` genome of its own.
- **Pilot R2A_B_H2O.v2:** 5 of 22 step-1 references are outside their MAG's target (concoct.bin.031_sub, Bin.030,
  Bin.036, Bin.058, metabat2.bin.023_sub).
- **SF2_A_H2O, production build at 20 / 5,000:** 5 of 27 step-1 references are outside their MAG's target. Three live
  `_c` genomes are each exactly such a reference, and each folds back into the MAGs that selected it:

| `_c` genome | the step-1 reference of | why it is outside the target | free read pairs | contigs | fold targets |
|---|---|---|---:|---:|---|
| seed.91750.1600 | metabat2.bin.025, metabat2.bin.049_sub | shared by two MAGs | 10,342 | 25 | the same two MAGs |
| seed.157276.100 | concoct.bin.030 | genus tier | 4,675 | 47 | bin.030, metabat2.bin.038_sub |
| seed.1883427.1417 | concoct.bin.066_sub, maxbin2.Bin.087 | shared by two MAGs | 1,372 | 23.5 | the same two MAGs |

- **Effect.**
  - Those pairs match a reference the MAG's probabilistic genome is built from, but they score against a target that
    lacks it, so they count as Ω lost in the fold.
  - They are 16,388 of 658,197 folded read pairs (2.5%). The other 97.5% of the fold's mass sits on references of other
    species of the MAG's genus.
- **Fix options (Andrew's call):**
  - make each MAG target hold all its step-1 selected references (`cpg_assign --mag-refs selected` exists on the pilot
    path; `cpg_prod` uses groups only);
  - or exclude every step-1 selected reference from `_c` candidacy, not only group references.

## Note: step 8 moves to -p 0.2, so the SF2 production numbers above are stale (Fri 2026-12-11, about 9:05 AM CST; contigs added about 10:40 AM CST)

Andrew adopted `-p 0.2` for step 8's read map (2026-12-10, about 11:10 PM CST; main 62e6975, `cluster.STEP8_READ_P`).
At `-p 0.5`, minimap2's chain-score cutoff dropped secondaries that score close to the best hit. The owner's `lost_mates` analysis found this changed the top-hit set of 0.66% of informative read pairs at SF2_A_H2O.
The owner's contig test (`lost_mates` Result 3, main 0e4c186) found `-p 0.5` changes 3.17% of informative step-8 contig decisions against `-p 0.01`, and `-p 0.2` changes 0.67%.
Andrew chose `-p 0.2` for contigs too (2026-12-11, about 10:20 AM CST; main 2b0ac52, `cluster.STEP8_P` now covers both maps).
- `cpg_prod.CONTIG_EXTRA` and `READ_EXTRA` now pass `-p 0.2`. They are the same tuples as `cluster.CONTIG_MM_EXTRA` and `READ_MM_EXTRA`.
- `map-mags` reuses an existing PAF only if its minimap2 log shows the current flags. Otherwise it stops and asks for the file to be moved aside.
  Both of SF2's MAG maps (`-p 0.5`) are now refused.
- The SF2 production section above (`hits.npz`, the 6.25–100% table, C0) was built from step 8's `-p 0.5` PAFs and `-p 0.5` MAG maps.
  The owner session is rerunning SF2's step 8 at `-p 0.2`. They are keeping the old outputs in `clusters/work_p05_2026-12-10`.
  Step 7 (E1 now `-p 0.2`) reruns first, so `pool.npz` is regenerated too. After their rerun, `map-mags` (both maps), `hits` and the 20/5000 G1m build are to be repeated. C0 is to be checked again.
- Amendments 1–10 also mapped at `-p 0.5` (RULE: `-N 50 -p 0.5`, and the `-N 1000` remaps), so every study number above is at the old setting.
  They are not rerun. The lost_mates figures (0.66% of informative read pairs, 3.17% of informative contigs) suggest the scale, but they were measured at SF2 with `-N 1000`, not on the study inputs. Whether to rerun any of them is Andrew's call.

## Decision: FG adopted (Fri 2026-12-11, about 11:37 AM CST)

Andrew adopted FG, the genus fold of whole built genomes after the build, over FF; RULE.md, "Decision: FG is the fold".
- The production path already builds this way, so no output above changes.
- The FG/FF numbers above were measured at `-p 0.5` on the pilot.
