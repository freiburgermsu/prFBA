# Species-count domain filter on the genus-held-out 16S benchmark: pre-declared test

Written 2026-12-24 at about 10:15 PM CST, before any F1 of this test was computed.
Request: Andrew, 2026-12-24 about 9:10 PM CST: "the filter should be scored on the benchmark, and if it
outperforms, then it should be deployed as a standard part of the package."
"Deployed as a standard part of the package" means making `--domain-filter species` the default of the
PrGR builders and `select_references.py` (it is opt-in at a4fc044).
This file fixes what "outperforms" means. It is not edited after scoring starts. Anything added later goes
under "Amendments" with its time.

## What is compared

- **Benchmark:** the genus-held-out 5-fold 16S benchmark (`~/Documents/prFBA/region_validation/shared_reference`).
  It has 63,871 scoreable cells: test genome × 16S region, density 1.0, the cells PICRUSt2 can score.
  It has 57,304 query sequences and 2,376 holdout groups. The panel has one genome per species, 7,759
  Bacteria and 1,113 Archaea.
- **Filter:** `select_references.DomainFilter` at a4fc044 (fv-domain, pushed). Domains and species come from
  the cached panel domain map (`validate/out/domain_map.json`, 8,872 taxids, built from the NCBI taxdump).
- **Conditions:** without the filter, and with it. Both are recomputed fresh with the same code.
- **Depth:**
  - Primary: each hit record is cut to its first 100 hits by rank before the filter, the selection and the
    vote. This matches the depth-100 standard the package and both deployments use.
  - Sensitivity: the stored 200 hits.
  - Control: at depth 100, the unfiltered selection and neighbour lists are compared with the stored
    benchmark's for every query. Mismatches are reported.
- **Selection:** the shipped exact-tie union with the benchmark's frozen knobs and the fold's PGFam cache for
  the P3 tie-break.
  - On this panel the P3 tie-break never fires (0 species-dedup collisions in every fold), so the PGFam key
    and the role key select the same genomes. One selection serves both configurations.
  - The driver counts the collisions with the filter and reports them.
- **Gene content:** one fv_bench pass per condition (`~/prfba_funcvote/fv_bench/ec.py`), with the filtered
  representatives and neighbour lists injected.
  - **Configuration A**, the package default: the `pgfam` arm, the shipped PGFam consensus vote with donor
    strings and F2.
  - **Configuration B**, the deployed function-string configuration: the `role` arm.
  - Secondary arm: `cvmap`, the paper's CV vote through the family→EC map.
  - E3 pricing changes probabilities, not membership, so this test does not score it.

## Measures

- **Primary measure:** `ecf`, the per-cell EC F1 (2tp / (npred + ntruth)) against the benchmark's PGFam-based
  EC truth. It is the same truth for both arms and exists for every cell.
  Secondary measures: `ec` (the organism's own strings), `rx` (template reactions) and `fn` (named functions).
- **Primary regime:** population F1 over all 63,871 cells, each condition with its own abstention, and an
  abstained cell scoring 0. This is the consensus benchmark's population regime.
  Secondary regimes:
  - the matched answered subset (the cells both conditions answer; SPEC D7), with its denominator;
  - the subset of cells whose selection, neighbours or abstention changed.
- **Statistic:** the paired per-cell difference, with filter minus without, averaged over cells. The 95% CI
  is a cluster bootstrap over `group_id` (2,000 draws, seed 1729, percentile interval), as in `ec_score.Boot`.
- **Populations:**
  - primary: all cells;
  - also reported: the cells outside the 263 pilot groups;
  - required by SPEC: Bacteria cells and Archaea cells separately (truth domain of the cell's genome).
- **Domain correctness**, per answered cell and per query:
  - cells answered with a selected genome of a domain other than the cell's truth domain;
  - the vote weight on neighbours of the wrong domain;
  - queries whose rank-1 hit is of the wrong domain and is removed by the filter (corrections);
  - queries whose rank-1 hit is of the right domain and is removed (harms).
  - The 20 queries with cells of both truth domains are reported apart.

## Decision rule: the filter "outperforms" if R1, R2 and R3 all hold at depth 100

- **R1, a gain in gene content.** For configuration A (`pgfam` arm) AND configuration B (`role` arm), the
  population ΔF1 (`ecf`, all cells) is > 0 with its 95% CI excluding 0. This is the consensus benchmark's
  "captured" rule.
- **R2, no domain harmed.**
  - For both arms, and separately in the Bacteria cells and in the Archaea cells, the population ΔF1 has a
    95% CI lower bound of at least −0.005.
  - 0.005 is the smallest difference the consensus benchmark's Part-2 gate counts as practical.
- **R3, fewer wrong-domain answers.**
  - With the filter there are fewer answered cells with a selected genome of the wrong domain than without.
  - There are more corrections than harms at the rank-1 hit.

Outcomes:
- **All three hold:** the filter becomes the default, in a second commit on fv-domain with its tests and
  README.
- **R1 fails only because a CI includes 0, while R2 and R3 hold:** "no measurable gain in gene content". The
  default is NOT changed, and the result goes to Andrew.
- **R2 or R3 fails:** the default is NOT changed, and the harm goes to Andrew.
- **The depth-200 sensitivity gives another verdict:** both verdicts go to Andrew. The decision follows
  depth 100.

## Not tested here

- The role selection key: the panel has one genome per species.
- E3 or E3[role] pricing.
- Flux.

The deployments' own before/after comparison covers the selection-key effect. The 0.02 SESOI of the
consensus benchmark cannot act as a superiority bar here, because the filter changes only about 7% of the
cells, and unchanged cells add exactly 0.

## Compute

- Everything runs on FM's CPU: selection and set arithmetic have no GPU path, and the alignment is not rerun.
- Stage 1 (filter, selection, neighbours) runs in the worktree, one process per fold, about 10 GB.
- Stage 2 (fv_bench) runs in its own process, about 10 GB at 8 workers.
- Nothing is written into the repositories or into fv_bench's own outputs: `FVBENCH_OUT` points under
  `validate/bench2/`.

## Amendments

### Amendment 1, 2026-12-24 about 10:25 PM CST, before any scoring

This amendment follows a review. No F1 of this test has been computed.

- **R3 holds per truth domain.**
  - The cell count of wrong-domain answers must fall, and corrections must outnumber harms, in the
    Bacteria cells AND in the Archaea cells separately.
  - The earlier filter version's counts were 12 archaeal queries corrected against 11 harmed. A pooled count
    would hide that behind about 300 bacterial corrections.
  - If Archaea is not clearly positive (more corrections than harms, and fewer wrong-domain answers), the
    default is NOT changed and the result goes to Andrew.
- **R2 in Archaea.**
  - Only about 53 of the 4,150 archaeal cells change, so R2's bound is weak there.
  - Also reported: the mean ΔF1 on the changed archaeal cells, and a list of every archaeal cell whose F1
    falls, with its query, region, fold, rank-1 identity and the domain the filter chose.
- **Seen before this file was written:**
  - the earlier filter version's change counts on this benchmark (57,304 queries: 21,172 lose hits, 258
    change representatives, 4,142 change neighbour lists, 37 newly abstain);
  - its domain decisions crossed with the truth domain;
  - the stored without-filter F1 by stratum (e.g. a mean CV F1 of 0.453 on the 301 bacterial cells whose
    rank-1 hit is archaeal);
  - a fold-1 sample of the final code's selection.
  - No with-filter F1 was seen.
- **Edge cases:**
  - Newly answered cells (expected 0, because the filter can only lower best identity) are added to both the
    population and the matched subset, and counted.
  - The 10 fold-4 queries whose only representative is 1503470.4, whose function record is empty, are left
    as fv_bench handles them (the role arm answers from neighbours) and counted.
  - The 20 queries with cells of both truth domains stay in the population, each cell under its own truth,
    and are listed apart in the domain tables.
- **Added to "Not tested here":**
  - The panel has one genome per species, so a species count equals a genome count here.
  - Every panel taxid is in the domain map, so this benchmark exercises no unknown taxid and no merged
    taxid.
- **Where the flip goes, if earned:** a commit on fv-domain only. Landing it in the live tree is a separate
  step for Andrew.

### Amendment 2, 2026-12-25 about 9:20 AM CST, before any full-run scoring

The full stage-1 files exist (9:16–9:20 AM CST); stage 2 is running; no full-run F1 has been computed.

- **Both conditions come from stage 1.** 'without' uses stage 1's unfiltered selection and neighbour lists
  at the test depth, 'with' the filtered ones, so the pair differs only by the filter. The stored benchmark
  values stay as the reproduction control above.
- **Controls gate (added by the code review; it is stricter than "Mismatches are reported").** The default
  changes only if R1–R3 say "outperforms" AND the controls are clean:
  - pair integrity: the stage-1 files read by the scorer are the ones both stage-2 runs read (hashes),
    unchanged cells are identical with zero Δ, both runs answer and count the same cells and build the same
    folds, and both use the same genome union and record store;
  - reproduction, at depth 100: the unfiltered recompute equals the stored benchmark's selection, and
    'without' equals fv_bench's stored cells.
  - If R1–R3 pass and only the reproduction part fails, that is not a failed test: the result goes to Andrew.
- **When a flip may be committed.** Not while the EmilyKin upload of the a4fc044 build is pending: a new
  HEAD on fv-domain would break the uploader's commit match for that build. A passing result is reported
  to Andrew and the flip waits for the upload decision.
- **Seen before this amendment (smoke subsets only, not the population):**
  - fold 1, a stride sample of 301 queries: outcome "harm" by the smoke rule (R1 not met, R3 not met), at
    depths 100 and 200; 2 of its 3 rank-1 corrections, including the only archaeal one, are on queries that
    abstain in both conditions;
  - fold 4, 143 queries chosen because the earlier filter version changed them: pgfam arm Δ +0.023
    (−0.017 to +0.060), role arm +0.013 (−0.026 to +0.050); wrong-domain cells, Bacteria 83 → 0 and
    Archaea 4 → 0.
  - These subsets are not representative (one is chosen for change) and decide nothing.
- **The merged-taxid fault does not reach this test.** Every panel taxid is in the domain map (none merged),
  and the prFBA session found 0 truth amplicons from merged-taxid genomes in region_validation_d100.
