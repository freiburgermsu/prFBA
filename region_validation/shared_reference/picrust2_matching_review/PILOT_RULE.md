# Pilot: PICRUSt2-type gene prediction inside prFBA (rule)

Written 2026-12-09 at 9:49 PM CST (file mtime), before any pilot prediction was computed (the prepare stage started at 9:52 PM CST).

**Request.** Andrew, 2026-12-09, evening (shortly before 9:49 PM CST): "yes, run a pilot test that applies the PICRUSt-type
gene prediction step and compare those results with the old results via the old method on the same
genomes".

**Status.** This is a pilot. It decides whether a full, pre-registered run on all 63,871 cells is
worth doing. It is not a confirmatory test, and it is post hoc to the review in `README.md`. Its
numbers must not be cited as the method's accuracy.

## Population

- **Benchmark.** Controlled shared-reference benchmark, leave-genus-out, density 1.0, EC space.
- **Truth.** The scorer's: `_cache_panel_ec.json` on `panel_ec_universe.json`, through `norm_ec`.
  It is gated in `neighbour_check.py`, where all 63,871 cells match.
- **Sample.**
  - Draw 80 source genomes per fold from the genomes with at least one scoreable cell, using
    `numpy.random.default_rng(1729)` over the fold's sorted genome ids.
  - Take all of each genome's scoreable cells: every amplicon region.
  - A cell is scoreable if its `picrust2` row in `cells.csv.gz` is not `unscoreable_*`.
- **Query.** Each cell's query is its amplicon md5, in its fold.

## Neighbourhood (shared by the new arms)

1. Start from the cell's fold record, `prfba/f{fold}_d100/hits/asv_top20_alignment_hits.json`.
   It was searched against that fold's reference only.
2. Take its first 100 hits (align-score order).
3. Apply select_references stage 0 with the family floor removed, as in the forced-answer arm:
   coverage ≥ 0.90 and |SW − edlib| ≤ 0.02.
4. Rank by identity, then align score.
5. Deduplicate by genome.
6. Keep genomes that are tips of the cell's truth-domain fold reference. PICRUSt2's primary arm
   is also routed by truth domain (SPEC D9).
7. If fewer than 3 genomes remain, repeat with all 200 hits.
8. If 1 or 2 genomes remain, copy their union. If none remain, predict nothing, scored as F1 0.

The counts of each fallback are reported.

## Arms

| Arm | Gene prediction |
|---|---|
| **H: local HSP (primary)** | (1) A local MSA of the neighbours' rows from PICRUSt2's own `hmmalign` output (`intermediate/ref_seqs_hmmalign.fasta`) plus the query's row (`study_seqs_hmmalign.fasta`), with all-gap columns dropped. (2) `FastTree -nt -gtr -gamma`, the frozen `fasttree_args`. (3) castor `hsp_max_parsimony` on every EC that varies among the neighbours, exactly as PICRUSt2's `castor_hsp.R`: `transition_costs="proportional"`, `edge_exponent=0.5`, `weight_by_scenarios=TRUE`, zero-length edges set to 1e-5. (4) Predict present if P(present) > 0.5; break exact 0.5 ties with a seeded coin (seed 1729), as PICRUSt2's `max.col` does. (5) An EC that every neighbour carries is predicted present; one that none carries is predicted absent. Traits are the full EC universe sets: PICRUSt2's crash-column screen is not applied. |
| **Hp: pruned placement tree (diagnostic)** | Same neighbours and HSP, but the tree is PICRUSt2's own EPA-ng `placed.tre` for that fold and domain, pruned to the neighbours plus the query (`castor::get_subtree_with_tips`, path lengths kept). H vs Hp isolates the cost of building a local tree from an amplicon. Hp vs PICRUSt2 isolates the cost of restricting the neighbourhood to prFBA's top 100. |
| **C: identity-weighted vote (tree-free)** | q = Σ w_j x_jf / Σ w_j over the same neighbours, w_j = exp(−(id_1 − id_j)/0.02), predicted present if q ≥ 0.5. This is Stage E's E1 at E3's K = 100 and τ = 0.02, with no clade prior (the prior added +0.0007 macro F1 in Stage E). |
| Old (from `cells.csv.gz`, unchanged) | `prfba_legacy` (the headline rule), `prfba_legacy_forced`, `prfba_exact_tie` (shipped), `prfba_exact_tie_forced`, `base_nn1`, `picrust2` |

H, Hp and C answer every cell: none of them abstains.

## Positive control (gate, must pass before the arms are read)

- **Run.** On fold 0, Bacteria, run my castor wrapper on PICRUSt2's full `placed.tre`. Keep every
  reference tip and the fold's pilot queries, and use the fold's own screened trait table
  `traits_EC.txt.gz`.
- **Compare.** Check the predictions against PICRUSt2's `predictions.json` for those queries.
- **Pass.** Every (query, EC) call whose P(present) is not exactly 0.5 must agree. Tie-breaks may
  differ, because the RNG stream differs from `hsp.py`'s chunking.

## Read-out

- **Metrics.** Population EC F1, precision, recall and ECs predicted per cell, for every arm on the
  same cells.
- **Contrasts.** Paired contrasts of H, Hp and C against `picrust2`, `prfba_legacy_forced`,
  `prfba_legacy` and `base_nn1`.
- **Intervals.** Cluster bootstrap over `group_id`, 2,000 draws, seed 1729.
- **Strata.** Rank-1 identity below 0.865 (prFBA abstains) and at or above it.

**Go / no-go for a full pre-registered run.**
- **Go** if H (or C) beats `prfba_legacy_forced` by at least +0.02 population F1 with the 95% CI
  above 0.
- **Go** if H (or C) is within 0.01 of `picrust2`.
- **Otherwise**, report and stop.

## Not in scope

- Building genomes or models.
- Flux or phenotype readouts.
- Changing any shipped code.
- Committing.
