# Consensus gene content: full EC benchmark, two refinements, kernel extensions, flux harnesses (rule)

Written 2026-12-11, ~12:40 PM CST.
- **Before:** any consensus prediction on a cell outside the pilot, any consensus model, and any variant score.
- **Already seen:** the inputs extracted by `consensus/prep_data.py` and the three blocking checks (gates 1–3 below).
- **Pilot:** 400 genomes, 2,900 cells (`PILOT_RESULTS.md`, `METHOD_PROPOSAL.md`).

## Requests and decisions (Andrew, 2026-12-11)

- **~12:10 PM:** "test the 2 refinements. explore if the aspects the kernel missed can be captured."
- **~12:20 PM:** "keeping q>0.5 makes sense. abstain below the floor. keep gene families as the unit of consensus. run
  both the EC benchmark and the flux harnesses".

So:
- membership is q ≥ 0.5;
- the method abstains where the shipped selector abstains;
- the vote's unit is the PGFam;
- the full benchmark is run.

## Gates already passed (`consensus/work/`)

1. **Truth map.** For all 8,872 panel genomes, norm_ec(∪ `pgfam_ec`[p]) over the genome's cached PGFams, restricted to the EC
   universe, equals `_cache_panel_ec.json`. This holds with either `function_maps.json`: 8,872 of 8,872 equal
   (`gate_truth_map.json`). A PGFam vote is therefore scored in exactly the truth's space.
2. **Functions without a PGFam** (the flux harness's 200 truth genomes). The share of a genome's template-role function strings
   that occur only on features with no PGFam: median 2.8%, mean 7.0%, maximum 47.6% (`check23.json`). A pure PGFam vote would
   miss these by construction; rule F2 below handles them.
3. **`pgfam_rxn` against MSBuilder.** ∪ `pgfam_rxn` over a truth genome's PGFams recovers a median 96.5% (minimum 43%) of the
   stored truth draft's gene-associated reactions, at precision 0.862 (`check23.json`). It is the benchmark's own reaction
   projection (`rxn_role`). In the GEM harness it is used only as relatives' reaction prevalence, never as a model.

## The method (frozen; not tuned here)

### Neighbours

- **Builder.** `pfunc_estimator.neighbours_from_hits(record, reps=None, dedup="species", reps_first=False)`, the production
  builder:
  - stage 0 on the first 100 hits (coverage ≥ 0.90, |SW − edlib| ≤ 0.02);
  - identity order;
  - one genome per species;
  - K = 100;
  - w = exp(−(id₁ − id)/0.02).
- **No truth-domain filter.**
- **Missing PGFam sets.** A neighbour with no PGFam set, or an empty one, is excluded; its weight is reported.

### Vote and output

- **Vote.** q_p = Σ w_j 1[p ∈ PGF(j)] / Σ w_j. The predicted family set is {p : q_p ≥ 0.5}.
- **EC output.** norm_ec(∪ `pgfam_ec`[p]) ∩ universe, the truth's own projection.
- **Reaction output.** ∪ `pgfam_rxn`[p].

### Abstention

- The vote abstains exactly where the shipped selector abstains: `prfba_exact_tie`'s `abstained` in `cells.csv.gz`. Coverage
  is therefore identical, and the contrast is pure inference.
- If it answers but has no usable neighbour, it predicts nothing (F1 0, counted).

### Parameters

K = 100 and τ = 0.02 are frozen. The pilot's descriptive K and τ sweep is not adopted.

## Part 1. Full EC benchmark (controlled shared reference, leave-genus-out, density 1.0, EC space, 63,871 cells)

### Arms

| Arm | Definition | Role |
|---|---|---|
| **CV** | PGFam vote, `exact_tie` abstention | primary |
| CV_forced | PGFam vote on every cell | secondary |
| CV_ec | EC-unit vote, same neighbours, same abstention | secondary: pilot replication without the domain filter |
| old arms | `prfba_exact_tie`, `prfba_legacy`, `prfba_exact_tie_forced`, `prfba_legacy_forced`, `base_nn1`, `picrust2` from `cells.csv.gz` | comparators |

### Primary endpoints

The SESOI is 0.02 population F1 (SPEC).

| | Contrast | Population |
|---|---|---|
| **P1** | CV − `prfba_exact_tie` | population EC F1, abstentions scored 0; same coverage by construction |
| **P2** | CV − `picrust2` | EC F1 on the cells CV answers |

- **Expected by construction:** CV's population F1 sits below PICRUSt2's, because CV abstains on about 13% of cells.
- **Intervals:** cluster bootstrap over `group_id`, 2,000 draws, seed 1729.
- **Two populations:** report both for all cells and for the cells **outside the pilot's 263 groups** (the rule's choices were
  informed by them).

### Secondary readouts

- **Gene capture:**
  - PGFam F1 against the truth genome's PGFam set, for CV;
  - the PGFam union of the `exact_tie` reps;
  - the `legacy_forced` reps, where their reps are recorded.
- **Calibration:** Brier and log loss of q_p, against the reps' k/n, over candidate (cell, PGFam) pairs on answered cells.
- **Strata:** by region, by rank-1 identity tier, and by fold.

### Control (must pass before any Part 1 number is read)

- The new code with the pilot's settings must reproduce `pilot_out/pred_C.json` exactly on all 2,887 pilot queries. The pilot's
  settings are:
  - EC unit;
  - genome dedup;
  - the truth-domain tip filter;
  - the < 3-neighbour union copy;
  - the 200-hit retry.

## Part 2. Refinement 1: complexes → reaction-level consensus (set level, EC benchmark)

**Redefined (stated plainly).** MSBuilder grants a reaction from any triggering subunit (`allow_incomplete_complexes=True`), so a
consensus genome never "gets three of four subunits" in a way that blocks a reaction. The live question is whether the consensus
genome's *reactions* are the ones most relatives have.

### Arms

- **R_fam:** ∪ `pgfam_rxn` over CV's families.
- **R_rxn:** {r : q_r ≥ 0.5}, with q_r = Σ w_j 1[r ∈ rxn_role(j)] / Σ w_j, over the same neighbours.

### Readouts

- Reaction F1 against the truth genome's `rxn_role` (CV's answered cells).
- Additions (R_rxn − R_fam) and removals (R_fam − R_rxn) per cell, each with its truth rate.

### Gate for building R1 models

R1 models are built in the flux harness only if R_rxn − R_fam reaction F1 has a 95% CI excluding 0 and |Δ| ≥ 0.005.

## Part 3. Kernel gaps (exploratory; one primary variant per aspect)

### Design

- **Selection:** on the pilot's 263 groups.
- **Confirmation:** on every cell outside them (answered cells).
- **"Captured":** the primary variant's Δ population F1 over CV (answered cells) is > 0 with a 95% CI excluding 0. For
  calibration, Brier decreases with a CI excluding 0.
- Everything else is descriptive.

### (a) Absolute distance: calibration

- **Model:** logit P(present) = a + b·logit(q) + c·(1 − id₁) + d·logit(q)·(1 − id₁), with q clipped to [0.005, 0.995].
- **Fitting:** cross-fitted by fold (fit on the other four folds' answered cells, applied to the held-out fold).
- **Readouts:** Brier and log loss at PGFam level, calibrated vs raw q, overall and by rank-1 identity tier.
- **Scope:** it changes probabilities only. Membership stays raw q ≥ 0.5. No pilot selection is involved.

### (b) Sequencing density: genus-normalised weights

- **Genus:** each neighbour's genus comes from the NCBI taxonomy, via its genome id's taxon prefix and `nodes.dmp`.
- **Weights:**
  - x̄_G = Σ_{j∈G} w_j x_j / Σ_{j∈G} w_j;
  - W_G = max_{j∈G} w_j · (Σ_{j∈G} w_j / max_{j∈G} w_j)^β;
  - q = Σ_G W_G x̄_G / Σ_G W_G.
  - β = 1 is CV.
- **Selection:** β ∈ {0, 0.25, 0.5}, chosen on the pilot groups by population F1. A neighbour with no genus is its own group.

### (c) Tree shape: tree-free redundancy weights (primary)

- **Similarity:** s_jk is the full-length 16S identity between neighbours j and k, over the columns where both are ungapped
  in the fold's PICRUSt2 reference hmmalign. Pairs across domains, or missing a row, get s = 0.
- **Weights:** w'_j = w_j / Σ_k exp(−(1 − s_jk)/τ_r), with k ranging over the neighbours and including j.
- **Selection:** τ_r ∈ {0.005, 0.01, 0.02}, chosen on the pilot groups.

### (c′) Tree shape: patristic kernel (descriptive only)

- **Neighbourhood:** the pilot's local FastTree trees, copied out of the scratchpad first, on the pilot's own neighbourhood: EC
  unit, truth-domain filter.
- **Weights:** w = exp(−(d_j − d_min)/τ_d), with d_j the patristic distance from the query on the local tree.
- **Selection and comparison:** τ_d is chosen by leave-one-fold-out over the pilot's five folds, and compared with pilot C on
  the same cells.
- **Gate:** confirm trees are built only if the cross-validated gain's CI excludes 0.

## Part 4. Flux harnesses

### 4a. GEM flux harness

- **Reuse.** `gem_flux_validation`, its 200 organisms, its code and its truth rows, all read-only.
- **Outputs:** `consensus/flux_gem/`. Nothing is written into `gem_flux_validation/`.

**Consensus genome** (FL and V4; the harness's own self-excluded records, `exclude_self_record` at 0.987):

- **F1 (PGFam-carrying features).** The PGFam vote above.
  - Each consensus PGFam contributes the function string(s) of its donor feature: the highest-weight neighbour carrying the
    PGFam whose PATRIC features are available (cache, or the builders' fetch-and-cache when BV-BRC answers).
  - If no carrier's features are available, the PGFam's most common function string over all cached genomes is used. Its use
    is counted.
- **F2 (functions on features with no PGFam).** Carried over from the arm's shipped reps unchanged, at their k/n. The vote
  cannot see them (gate 2).
- **Function weight:** the max q over the function's PGFams.
- **Abstention:** none occurs in this sample; it is conditioned on both 16S arms answering.

**Content × pricing.** The prFBA readout uses the harness's tuned objective on glucose. Old-set models are the harness's stored
models, loaded read-only; consensus models are built here.

| | two-tier (gene-backed p = 1) | graded p |
|---|---|---|
| old set (shipped reps) | stored model, p = 1 | stored model, p = the vote's q (old functions with no PGFam keep k/n) |
| consensus set | consensus model, p = 1 | consensus model, p = q |

**Refinement 2 (gapfill scores)** is run on FL only. The consensus model's gapfill on glucose gets reaction scores from relatives'
reaction prevalence q_r (via `pgfam_rxn`, over the same neighbours):
- **primary:** raw q_r;
- **secondary:** min(1, 2·q_r).

Controls for refinement 2:
- empty scores must reproduce the base consensus gapfill solution;
- the effective penalty of one scored and one unscored reaction is read back;
- the number of solutions that change is reported;
- each arm changes one thing and is paired against the base consensus model.

**Refinement 1 models** are built only if the Part 2 gate passes.

**Readouts** are the harness's own definitions, against the same truth model:
- Biolog Jaccard (323 scored media);
- internal and exchange flux Ruzicka on glucose;
- core and genome-scale ATP Jaccard;
- FVA-required Jaccard;
- final reaction Jaccard;
- gapfill burden;
- **new:** the share of gapfilled reactions that are gene-associated in the truth draft.

**Primary comparison:**
- cons_fl vs `s16_fl_excl` and cons_v4 vs `s16_v4_excl`;
- Biolog Jaccard and internal Ruzicka;
- paired Wilcoxon over organisms scoreable in both, BH over these four tests;
- medians with bootstrap CIs.

**Controls:**
- my runner must reproduce one stored truth row and one stored 16S-arm row: reaction sets, gapfill solution, Biolog vector and
  glucose growth;
- the source genome and its taxon id never appear among neighbours (asserted);
- the neighbour weight from the source's NCBI species and the weight with no PGFam set are reported.

### 4b. Stage O harness (360 amplicons)

- **Arms:** a consensus-set model and a rebuilt baseline union model, through the same pins; readouts are Stage O's TAF.
- **Order:** run after 4a. If it slips past this session, that is reported, not dropped silently.

## Compute

- **EC benchmark and set-level parts:** set arithmetic on FM's CPU.
- **Redundancy similarity:** one small matrix product per fold. It runs on CPU because each takes seconds, and FM's GPU is held
  by two wetland workers (10.5 of 16 GB).
- **Flux harnesses:** Gurobi on CPU, which has no GPU path (gem_flux_validation DESIGN, Compute). They run on FM under
  `systemd-run`: TF is saturated (load 33 on 24 threads), and the pins and genome cache are local to FM.

## Implementation clarifications (written 2026-12-11, ~12:55 PM CST, before any consensus prediction outside the pilot)

1. **Fallback when stage 0 is empty.** The builder is called with `reps` = the cell's `exact_tie` reps and
   `reps_first=False`. This leaves the neighbour list unchanged (pure identity order); the reps enter only when nothing in the
   first 100 hits survives stage 0, each at w = 1 (production PE:702-704). Such cells are counted.
2. **CV_forced.** The production stage 0 applies the 0.865 family floor, so on cells where `exact_tie` abstains it usually
   returns nothing. CV_forced therefore equals CV on answered cells. On abstained cells it uses the same builder with the floor
   removed (the pilot's stage 0: coverage and SW/edlib agreement only), species dedup, K = 100, τ = 0.02; if that is still
   empty, the `legacy_forced` reps at w = 1. Both routes are counted.
3. **Genus for (b).** Taken from the hit record's `lineage.Genus`. The hit lineage is itself resolved from the prFBA-root NCBI
   taxdump through taxopy (`edlib_biopython_hits.lineage_for`), so it is the `nodes.dmp` route of the rule. A neighbour without
   a hit lineage (a fallback rep) is its own group.
4. **Redundancy similarity (c).** s_jk = matches / columns where both are ungapped, from one-hot rows of the fold's
   `ref_seqs_hmmalign.fasta` (A, C, G, T; anything else counts as ungapped but matches nothing). The fold's all-pairs products
   run on FM's GPU (torch, float32; the counts are integers below 2^24, so exact) instead of CPU, because FM's CPUs are at load
   ~89 on 64 threads and the GPU has 6 of 16 GB free.
5. **Brier and log loss.** Candidate pairs are the PGFams with q > 0 or k/n > 0 (k/n over the `exact_tie` reps). Families
   present in the truth with q = k/n = 0 add 1 to both Brier sums; they are counted separately so both versions can be read.
   Log loss clips at [0.005, 0.995].
6. **Calibration (a).** A uniform sample of up to 100 candidate pairs per answered cell (seed 1729), each weighted
   n_candidates / n_sampled. The same sample gives raw and calibrated Brier.
7. **Selection metric for (b) and (c).** Mean EC F1 over CV-answered cells in the pilot's 263 groups. A tie goes to the first
   value in the rule's list.
8. **Pilot control.** The control rebuilds the pilot's neighbour lists from the hit files in the new code (pilot stage 0,
   genome dedup, truth-domain tips, 200-hit retry), checks them against `prepare.json`, then votes with the new vote code and
   compares with `pred_C.json`.

## Clarifications for Part 4a (written 2026-12-11, ~1:35 PM CST, after the Part 1–3 scoring and before any consensus model)

9. **Refinement 1 models (the Part 2 gate passed; `consensus/work/ec/ec_summary.json`).** The R1 model is the consensus FL
   draft plus every template reaction r with q_r ≥ 0.5 over the same neighbours (q_r from each neighbour's ∪ `pgfam_rxn`)
   that the draft does not already carry with a gene. This is the GEM form of R_rxn − R_fam.
   - Each added reaction is the template's own reaction (its own direction), attached to one pseudo-gene `r1_<rxn>`, added to
     the draft before ATP correction, so correction and gapfilling see it.
   - prFBA prices the pseudo-gene at q_r (graded) or 1 (two-tier).
   - Reactions not in the organism's template are skipped and counted.
   - FL only, as for refinement 2. Paired against the base consensus FL model.
10. **Empty-scores control.** Run on 20 organisms (every 10th in sorted genome-id order), not all 200: each costs a full
    gapfill and readouts.
11. **No usable neighbour.** For 3351349.3 FL, the only neighbour (the shipped rep, 2900548.1412) has no PGFam IDs in BV-BRC,
    so the vote has nothing to count. Under F2 its consensus FL genome is the shipped genome. This is reported, not
    special-cased.
12. **Amendment to clarification 9** (2026-12-11, ~1:58 PM CST, before any R1 model was scored; prompted by review). The
    R1 additions are exactly R_rxn − R_fam: reactions with q_r ≥ 0.5 that ∪ `pgfam_rxn` over the consensus families does not
    reach (`work/flux_gem/r1_add.json`), minus those the draft already carries with a gene.
    - Adding every q_r ≥ 0.5 reaction the MSBuilder draft lacks would also add the `pgfam_rxn` reactions MSBuilder never
      builds (gate 3: precision 0.862). That would test the projection, not the refinement.
    - The penalty read-back compares the same candidate's penalty under scores with its penalty in the base (empty-scores)
      gapfill. The expected ratio is (2 − score)/2, because MSGapfill's `gapfilling_penalties` is a shallow copy of the base
      penalties and cannot serve as its own reference.

## Clarification 13: Part 4b, the Stage O harness (written 2026-12-11, ~2:40 PM CST, before any 4b model is built)

- **Population.** The 360 amplicons of `data/weighted_objective/population.json`. All 360 are cells the vote answers.
- **Consensus model.** Stage O's own harness (`scripts/objective_tuning.py`, unmodified, through its `main`) on a copy of the
  population in which each job's `member_ec` is replaced by one member, `{"vote": E}`, where E is the vote's EC set for that cell
  (CV, recomputed by `ec_run`'s code and checked against `tp_CV`/`np_CV` in `ec_scored_cells.csv.gz`; any mismatch stops the
  run). Every other job field (hits, E3 weights, truth ECs, template, stratum, group) is unchanged. With one member, k/n = 1, so
  the harness's `kn` source equals `two_tier` on these models.
- **Pins.** As Stage O: ModelSEEDpy c2e31a0 on PYTHONPATH with `--expect-modelseedpy c2e31a0`, the harness's default templates
  (21a8084), reversals applied.
- **Arms (5).** `two_tier/lin/G0/X100` (sets D), `kn/lin/G0/X100` (shipped objective), `est/lin/G0/X100` (E3's p),
  `est/lin/G0/X1` (the tuned objective), `oracle/lin/G0/X100` (headroom).
- **Baseline union models.** Stage O's stored rows (`data/objective_tuning/per_amplicon.jsonl`, same pins and harness).
  Rebuild control: the unmodified population through the same harness for 8 amplicons (the first 2 keys of each stratum,
  sorted), the same 5 arms; each must match its stored row on n_new_rxn, n_gene_backed and D, and on the two_tier and kn face
  midpoints within 1e-6. Mismatches are reported, not hidden.
- **Readouts per amplicon.** TAF on the optimal face (truth-absent gene-backed flux / the model's own D; mid primary, min and
  max reported); static precision of the gene-backed reactions; n_gene_backed; n_gapfilled; D.
- **Contrasts** (cons − union, paired by amplicon):
  - **Q1, content at matched pricing:** TAF mid at `two_tier/lin/G0/X100`.
  - **Q2, as each would run under the tuned objective:** TAF mid at `est/lin/G0/X1`.
  - Secondary: TAF mid at `kn/lin/G0/X100` (each model at the shipped objective), static precision, n_gapfilled, the oracle
    headroom.
- **Pooling.** B (all answered amplicons at their population weights) is primary here, because the vote changes content at
  every selection size; A (n ≥ 2) is reported. Weights are Stage O's. Both halves are used: nothing is selected.
- **Uncertainty.** Cluster bootstrap over group_id, 2,000 draws, seed 1729, strata resampled within; SESOI 0.01 TAF
  (Stage O's).
- **Reading.** TAF is a share within each model, so a model with fewer truth-absent reactions lowers it through content alone;
  Q1 measures exactly that, and Q2 whether pricing still matters on top.
- **Compute.** Gurobi on CPU (no GPU path). FM under `systemd-run`, nice 19, 4 workers: FM is at load ~85 on 64 threads with the
  GEM run's 12 workers, TF at ~33 on 24, and poplar is under the weekend exception.

## Clarification 14: confirming the tree kernel outside the pilot (written 2026-12-11, ~5:25 PM CST, after Andrew's go-ahead at ~5:22 PM, before any tree outside the pilot is built)

Andrew (~5:22 PM CST): "yes create and investigate the tree-kernels and process their results". The (c′) gate passed
(`work/patristic_summary.json`), so confirm trees are built. Nothing below changes the vote, which stays frozen; whether to adopt
the tree kernel is Andrew's call after the results.

- **Cells.** The 32,092 cells of the 2,113 holdout groups the pilot did not touch (the "outside the pilot's groups" population of
  Parts 1–3); 30,415 queries (fold, md5, truth domain).
- **Trees.** One local FastTree tree per query, exactly as the pilot built them (`pilot_local_hsp.build_local_tree`: the same
  FastTree binary from `~/opt/picrust2/bin`, `-nt -gtr -gamma`, columns kept where any row is ungapped): the query's row of the
  fold's `study_seqs_hmmalign.fasta` and the rows of its pilot-style neighbours in the fold's `ref_seqs_hmmalign.fasta` for its
  truth domain. Pilot-style neighbours are `ec_run.pilot_neighbours` (the first 100 hits passing coverage ≥ 0.90 and
  |SW − edlib| ≤ 0.02, no family floor, one hit per genome, truth-domain tips; the first 200 hits when fewer than 3 survive),
  which reproduced all 2,887 pilot neighbour lists. A query with fewer than 3 neighbours or no study row builds no tree.
  Patristic distance d_j is the path length from the query tip to neighbour j's tip.
- **Primary (confirms the pilot's descriptive result).** On those neighbourhoods, EC unit, as `patristic.py`:
  - arm T, the patristic kernel at τ_d = 0.08, the pilot's leave-one-fold-out pick in all five folds;
  - arm I, the identity kernel at τ = 0.015, the pilot's pick for it in all five folds;
  - a query with fewer than 3 neighbours copies the neighbours' union in both arms; a query without a tree, or with a neighbour
    missing from its tree, takes arm I's prediction in arm T, so the contrast is 0 there. (The pilot let T fall back to pilot C,
    τ = 0.02; falling back to I isolates the kernel. The share of such cells is reported.)
  - Endpoint: mean EC F1 of T − I over all 32,092 cells (a cell with no prediction scores 0 in both, as in the pilot). Cluster
    bootstrap over group_id, 2,000 draws, seed 1729. **Confirmed** if the 95% CI excludes 0 with T ahead.
  - Also reported: T − C (C = identity at τ = 0.02, the pilot's first contrast); both kernels' full grids (descriptive, nothing
    selected); the contrast by rank-1 identity tier and by region.
- **Secondary (what adoption would mean, paired against CV; the Part 3 design).** In CV's own neighbourhood (the production
  builder, family floor, one per species, the `keep` filter of `ec_run`) and PGFam unit, on CV-answered cells, CV's identity
  weights are replaced by w_j = exp(−(d_j − d_min)/τ_d) with d_j from the query's local tree; EC through the same family map.
  A cell whose tree is missing, or lacks any of its CV neighbours, keeps CV's prediction (share reported).
  - τ_d is chosen on the pilot's cells, using the pilot's trees (`pilot_out/local_trees`), from the pilot's grid
    {0.0025, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16} by mean EC F1 over the CV-answered pilot cells; a tie goes to the first value.
  - Confirmation on the 28,405 CV-answered cells outside the pilot's groups: Δ EC F1 over CV with a cluster-bootstrap CI;
    **captured** if > 0 with a 95% CI excluding 0 (the Part 3 criterion).
- **Controls** (each must pass, or the run stops and the failure is reported):
  1. CV recomputed by this code equals `tp_CV`/`np_CV` of `ec_scored_cells.csv.gz` on every answered outside cell.
  2. Pilot-style neighbourhoods rebuilt for the pilot's keys equal `pilot_out/prepare.json`.
  3. 40 pilot trees (seed 1729 sample) rebuilt by this code give the same query-to-tip distances as the stored pilot trees
     (within 1e-6).
  4. The distance code equals `Bio.Phylo`'s `tree.distance` on 40 pilot trees (within 1e-9).
- **Compute.** FastTree has no GPU path. Neighbourhoods and alignments are built on FM's CPU from the local hit records (about 1.5
  GB of JSON per fold). The trees run on FM under `systemd-run`, nice 10, 10 workers (about 38 CPU-hours at the pilot's 4.5 s per
  tree), because TF is saturated (load 41 on 24 threads), poplar is at load 451 on 336 threads under the weekend exception, and
  the inputs are local.

### Clarification 14a (written 2026-12-11, ~5:35 PM CST, after a smoke test on pilot trees and before any tree outside the pilot is built)

- **Folds.** Fold 0 is a single holdout group (grp00000, the family graph's giant component; `SPEC.md`), which the pilot touched,
  so "outside the pilot's groups" is in folds 1–4 only, as it already was in Parts 1–3. The confirmation says nothing about
  fold 0.
- **A width-matched control for the secondary.** The secondary's τ_d is tuned on the pilot's cells while CV's τ = 0.02 is
  fixed, so S − CV mixes the kernel with its width. Arm SI is the identity kernel in CV's neighbourhood (PGFam unit) at a τ
  chosen from the identity grid {0.005, …, 0.08} on the same pilot cells by the same criterion (CV's weights raised to the power
  0.02/τ, which is exp(−(id₁ − id_j)/τ)). S − SI is reported beside S − CV, with a CI; "captured" stays S − CV, as written.
- **Compute as launched.** 12 tree workers (FM's GEM and Stage O runs end within the hour). The smoke test measured about 10 s per
  tree per worker under FM's present load (load ~98 on 64 threads), so about 30,400 trees take roughly 7–9 hours.
- **Smoke test** (scratch, fold 0, before this addendum): controls 2–4 on 40 pilot neighbourhoods and 4 rebuilt pilot trees, all
  equal (distances identical to 0 and 3e-16).

## Correction and a post-hoc note (written 2026-12-12, ~6:12 PM CST, after every result above was scored)

- **Correction to the header times.** The header times of the rule (~12:40 PM), clarifications 1–8 (~12:55 PM), 9–11
  (~1:35 PM), 12 (~1:58 PM) and 13 (~2:40 PM) were estimates. The session's tool-call times show the appends ran at 12:32,
  12:42, 1:22, 1:55 and 2:25 PM CST on 2026-12-11, each before the runs it governs (`CONSENSUS_RESULTS.md`, header). The
  headers of clarifications 14 (5:25 PM) and 14a (5:35 PM) match their append times. The headers are left as written.
- **Post hoc, not in this rule.** After the clarification-14 results were read, further paired comparisons were computed
  (`consensus/work/trees/posthoc_paired.json`): T against PICRUSt2 and against CV_forced, below the family floor and over all
  cells; T against PICRUSt2 in the 0.865–0.945 and ≥ 0.945 tiers; I (τ = 0.015) against CV_forced below the floor and over
  all cells, and against PICRUSt2 over all cells; and, on the CV-answered cells, T against CV and against PICRUSt2, I at
  τ = 0.015 and at 0.02 against CV, CV_ec against CV, and I at τ = 0.02 against CV_ec. These comparisons are descriptive.
  (This list was completed at ~6:44 PM CST the same day, after a verification pass found the first version incomplete.) No exploratory forced vote with patristic
  weights was run; whether to test one is listed for Andrew.
