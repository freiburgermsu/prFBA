# Consistent assignment of pool fragments to genomes in sequence space: rule (declared before computing)

R2A_B_H2O.v2, step-8 pilot sample. Declared Wed 2026-12-09, about 10:57 AM CST (the mapping unit started at 10:58), before any number below was computed.

## Why

Andrew, 12-09:
- About 10:10 AM CST: step 8 "should assign reads to clusters such that all the aggregate similarity of all of the
  reads in assigned clusters is maximized".
- Mid-morning: "explore options 1-2 above, and ways for making the cluster read assignment/probabilistic genome mapping
  more consistent".

The two options come from `analysis/cpg_hits/RESULT.md`, "What this means":
1. Add the MAGs (their contigs and step-1 references) as competitors.
2. Give each `_c` genome its references' whole sequences instead of one gene per function.

Today, assignment happens in two spaces that disagree:
- step 8 clusters fragments by top-hit profiles;
- the `_c` genomes and best hits live in sequence space (matched bases).

As cpg_hits measured, only 50.9% of `_c` member pairs have their own genome in the top set, and 21.3% have it as the
unique best.

This rule tests an assignment that works in sequence space throughout:
- assign each fragment to the genome it matches best;
- rebuild each `_c` genome from its members with cluster_pgenome's own M-step;
- repeat.

## Data

**Fragments.**
- In scope: step 8's sampled pool of 2,000,000 read pairs and 38,521 contigs.
- Read pairs that production step 6 credits are dropped (the table at
  `runs/salterns_all/R2A_B_H2O.combined_031/recruit/read_assignments.parquet`, RECRUITED or CLUSTER_CREDIT, as in
  cpg_hits).
- A fragment enters the computation only if it has at least one alignment to a target-eligible sequence.
- Read pairs and contigs are always reported separately.

**Similarity.** sim(f, g) is the number of matched bases of fragment f on sequence set g.
- Computed per mate with `cluster.genome_hits` (step 8's `aggregate_blocks`), then summed over mates with
  `cluster.merge_mates`.
- It is the same alignment arithmetic step 8 and cluster_pgenome use.

**Hits.** Two sources.
1. Step 8's own PAFs (`clusters/work/reads.paf.gz`, `contigs.paf.gz`): whole REFDB genomes, 12,424.
2. A new mapping of step 8's own query files (`queries_reads.fa.gz`, `queries_contigs.fa`) against:
   - the 28 final MAGs' contigs (`final/bins/*.fa`, 52 Mb; headers are already `MAG|contig`);
   - the 22 step-1 selected references (`recruit/db/inputs/refs/<gid>.fna`).

   It uses step 8's exact flags:
   - reads: `-x sr -c -N 50 -p 0.5 --secondary=yes --frag=no`;
   - contigs: `-x map-ont -c -N 50 -p 0.5`.

   It runs minimap2 2.28 on FM, under `nice 19`, with 4 threads, as a systemd-run unit.

   It runs on CPU, not on a GPU (Andrew's GPU-first rule, 12-09):
   - every other similarity here comes from minimap2, and gpusw.seedmap's scores are not on minimap2's scale;
   - the job is about 2–4 CPU-minutes.

**Calibration check C0.** It is computed before anything else is interpreted.
- Population: the (fragment, gid) pairs of the 22 step-1 references that appear in both sources.
- Test: matched bases must agree exactly in at least 99% of them.
- Rows present in only one source are counted and reported. `-N 50 -p 0.5` censors relative to each database's best
  chain, so a missing row means "not reported", not zero.
- If C0 fails, everything below is reported as provisional.

## Targets

- **MAG targets: the 28 final MAGs.**
  - A MAG target is its contigs plus the step-6 group references that step 6 credits to it (`recruit/plan.json`
    "groups": 17 references for 17 MAGs).
  - sim(f, MAG) is the maximum of sim over its contigs and over each of its group references.
  - The 5 selected references that step 6 treats as decoys are not MAG-owned.
  - MAG targets are fixed. Each is labelled pool (12, from `pool/manifest.json`) or failed-QC (16).
- **The pooled cluster genome:** `R2A_B_H2O__cluster.0027`, with built reference 1899355.102. It is fixed.
- **`_c` genomes:** the 2,234 genomes of `analysis/cluster_pgenome/pilot_R2A_B_H2O_v2_nonpoolfold_dna`.
  - Option 2 (whole references): sim(f, `_c`) is the maximum over its selected references of sim(f, reference), on
    the whole genome as step 8 mapped it.
  - Gene-set (cpg_hits): the per-fragment best hit on gene DNA from `analysis/cpg_hits/pilot_R2A_B_H2O_v2/`. Only the
    best `_c` genome and its matched bases are compared.
  - The all-CDS form of option 2 is not built. It lies between these two, so whole references bound it from above
    and the gene set from below.
- **Ceiling Ω:** each fragment's maximum matched bases over every REFDB genome and every MAG, with no grouping. Every
  scheme's total similarity is reported as a share of Ω.

## Static comparison (the 2×2)

| | without MAG competitors | with MAG + pooled targets |
|---|---|---|
| gene-set `_c` | A0 (= cpg_hits, retabulated) | B0 |
| whole-reference `_c` (option 2) | A1 | B1 (options 1 + 2) |

**The current assignment** is taken from taxfold and cluster_pgenome:
- cgenome members → their own `_c` genome;
- fold_pass and fold_fail → their fold targets, split uniformly;
- pooled → cluster.0027;
- abstained, uninformative and no-hit fragments are unassigned.

**Per variant, by destination:**
- hit rate;
- consistent: the current target is in the argmax set (exact maximum of matched bases);
- unique: the current target is the only argmax;
- the class of the winning target: MAG pool, MAG failed-QC, `_c`, pooled, or none;
- total similarity under argmax, as a share of Ω.

In the A variants only `_c` genomes are targets. Folded fragments then report only where their best `_c` genome sits.

## Iterative assignment (E/M)

**Split.**
- Train: read pairs with an even ordinal and contigs with an even index.
- Test: the odd ones.
- The M-step sees train members only. The E-step assigns both halves.

**Iteration 0** is the current assignment above.

**M-step:** rebuild the `_c` genomes from their train members, with weights.
1. Score. For each genome j and each reference r hit by its members (any REFDB genome):
   S_j(r) = Σ_f w_f · sim(f, r) / Σ_f w_f · bp_f.
   This is cluster_pgenome's length-weighted score.
2. Exclusion (new). A reference owned by a MAG target or by the pooled genome is not a candidate.
3. Exclusivity (new). Each candidate reference goes only to the genome with the highest S_j(r); a tie goes to the
   lowest genome key. This removes the exact ties that 978 shared references create; one reference appears in 26
   genomes.
4. Select. Among the references it owns, a genome keeps those with S ≥ 0.5 × its top S, at most 5, as in
   cluster_pgenome.
5. Dissolve. A genome is dissolved when its top S is below 0.01 or it owns no reference. This is the accepted floor.
6. MAG and pooled targets are never rebuilt.

**E-step:** each fragment goes to argmax over targets of sim(f, target).
- Ties are sticky: if the current target is among the tied, the fragment stays. Otherwise its weight is split
  uniformly over the tied targets.
- sim = 0 for every target means unassigned.

**Stop.** After an E-step, stop when the train mass that changed target is below 0.1% of train mass, or after 30
iterations.

**Fixed k.** No new genomes are created. Unassigned fragments with hits only to references outside every target are
reported as orphan mass: the part a new clustering would have to seed.

**Reported, reads and contigs separately:**
- **Trajectory:** moves, and the objective on train and on test, at each iteration; whether it is monotone.
- **The genomes at the end:** survived, dissolved, and merged by exclusivity; the Jaccard similarity of their
  reference sets with the initial sets.
- **Mass and agreement:** mass by target class, at the start and at the end; agreement, meaning the final target
  equals the initial one, by destination.
- **Held-out objective (the main comparison):** total similarity on the test half as a share of Ω, for three states:
  1. the current assignment;
  2. static B1 (argmax with the initial targets);
  3. the converged state.

**The verdict is descriptive.** There is no pass/fail gate apart from C0. A converged state is consistent by
construction: every train fragment sits in an argmax target. The question is how much similarity and agreement that
consistency costs or buys, measured on fragments that did not build the genomes.

## Compute

- The two minimap2 runs (CPU, see "Hits" above).
- Python PAF parsing, on one thread.
- Sparse E/M arithmetic, on one CPU thread: seconds per iteration, less than the cost of moving it to a GPU.

## Not touched

cluster.py, fragsearch.py, pipeline.py, recruit, read_flow*, taxfold.py, cluster_pgenome.py, cpg_hits.py, the shared
caches, and the run directories. All outputs go to `analysis/cpg_assign/` and `runs/_cpg_assign/`. `runs/_cpg_assign/`
is a symlink to `/mnt/hot`, because FM's `/` is 96% full.

## Amendment 1: Andrew's decisions, shared references, greedy cover, soft EM and orphan seeding

Declared Wed 2026-12-09, about 5:50 PM CST, before any number in this section was computed. It was written **after**
the first results (RESULT.md) had been seen, including the test half, so it is not blind. The verdict stays
descriptive.

### Andrew's decisions (12-09, afternoon)

1. "go to the MAG's taxon": the taxonomic fold stands. Folded reads (fold_pass, fold_fail) and the pooled genome's
   reads stay on their targets.
2. "whole reference genomes should definitely be used, but why can these reference genomes not be used in multiple
   matched pools?": whole references are adopted. Exclusivity is a device under test, not a conclusion.
3. "attempt to seed new probabilistic genomes from the unmatched pairs".
4. Later: "explore a greedy-coverage algorithm and the other algorithms for better assignment of reads/contigs to
   probabilistic genome clusters".

### Common to every variant

- **Pinning (decision 1).** In-scope fragments with destination fold_pass, fold_fail or pooled keep their iteration-0
  targets. They never move and never enter a `_c` M-step. They are reported separately, as a constant.
- **Free fragments.** All other in-scope fragments. Every metric below is over free fragments, with read pairs and
  contigs apart.
- **Unchanged.**
  - MAG and pooled targets are fixed and compete for free fragments.
  - Whole-reference similarity.
  - MAG- and pooled-owned references are never `_c` candidates.
  - The M-step score S, the 0.5 × top window, at most 5 references, and the 0.01 floor.
- **Build halves.** Each variant is built twice:
  - on the even half, tested on the odd half (the main numbers, as in the first run);
  - on the odd half, tested on the even half (the reproducibility check).
- **Stop for hard variants.** An exact fixed point (no train mass moves), or 30 iterations; a repeated state is
  reported as a cycle.

### Variants

- **V0, current.** The iteration-0 assignment.
- **V1, hard and exclusive.** The first run's E/M, now with pinning. It runs from two starts:
  - the current assignment (sticky ties);
  - an empty one (the first E-step is the static argmax).
- **V2, hard and shared.**
  - A reference may be held by several `_c` genomes.
  - Each reference r a genome j holds gets a centrality c_j(r) = S_j(r) / S_j(top), from the M-step that selected it.
    For the initial genomes, it comes from their initial members.
  - E-step order: matched bases first. Among exact ties, the higher centrality of the realizing reference wins, before
    stickiness. Remaining exact ties are sticky, then split uniformly.
  - After each M-step, genomes with identical reference sets merge into the lowest genome key.
  - Same two starts as V1.
  - In plain terms, this is exclusivity at assignment time with sharing in genome content. A read on a shared reference
    goes to the genome where that reference is most central.
- **V3, soft and shared (PathoScope/GRAMMy-style, with no temperature knob).**
  - Each free fragment's window is its targets with sim ≥ 0.9 × its best (step 8's ambiguity rule). Its weight is split
    over the window in proportion to the abundances π.
  - The abundances start uniform over live targets. After each E-step, π_j = (train responsibility of j) / (train free
    fragments with hits).
  - The `_c` genomes are rebuilt from train responsibilities with V2's M-step: shared, merge identical, floor.
  - A genome whose train responsibility falls below 0.5 fragment dissolves ("starved").
  - Stop when the moved train mass is below 1e-4 of free train fragments with hits, or after 50 iterations.
  - Reported both as expected similarity and as MAP (highest-weight target) similarity.
- **V4, greedy cover from scratch, then V1's E/M.** This replaces step 8's k-means start.
  - It is the greedy algorithm for Andrew's stated objective (maximize Σ_f max over the chosen genomes of sim(f, ·)), a
    monotone submodular facility-location function. Lazy greedy is exact.
  - Fragments: free train fragments with hits. Cover starts at each fragment's sim to the fixed MAG and pooled targets.
  - Candidates: single references that are not MAG- or pooled-owned.
  - Gain(r) = Σ_f max(0, m(f, r) − cover_f), in matched bases, read pairs and contigs together (the same units as S).
    The share of each pick's gain that comes from contigs is reported.
  - **Size rule.** A candidate's new winners are the fragments with cover_f < 0.9 × m(f, r).
    - It opens only if it has at least 10 new winners or 2,500 bp of them: step 8's eligibility, MIN_MEMBERS 20 or
      MIN_BP 5,000, halved for the build half.
    - Its winners only shrink as cover grows, so a candidate that fails is dropped for good.
    - Picking stops when no candidate is left.
  - Each pick becomes a one-reference seed genome. V1's hard, exclusive E/M then runs to a fixed point from an empty
    start. The M-step grows each seed to at most 5 references, and the 0.01 floor applies.
  - Also reported: the cover curve (gain per pick), and the test-half facility objective at k = 250, 500, 1,000, 1,500,
    V1's final genome count, 2,234 and the end. This compares greedy and E/M at matched k.
- **V5, decision 3: V1 plus orphan seeding.**
  - After V1 (current start) converges, the orphans are free train fragments with hits that have no assigned target.
  - Greedy cover runs on them alone: cover starts at 0, with the same gain and size rule.
  - The seeds join as new genomes, and V1's E/M runs again to a fixed point. Every free fragment can move.
  - Reported:
    - the seeds that survive the floor;
    - orphans given a genome, on the test half;
    - the test similarity gained.

### Metrics, per variant, on the test half and free fragments

- **Coverage.** Assigned share, and similarity / Ω. Adding references or genomes can only raise similarity, so
  similarity alone does not rank the variants.
- **Identifiability.**
  - Ambiguous: the runner-up target is at ≥ 0.9 × best.
  - Tie-decided: the target was set by a tie-break, stickiness, π or a split, not by a unique maximum of matched bases.
- **Parsimony.** Live `_c` genomes, new genomes, references held, and the cover curve.
- **Reproducibility.** The even-built and odd-built models assign every free fragment, and the two assignments are
  compared:
  - the adjusted Rand index of their major targets;
  - the reference-overlap agreement: the mass on pairs of assigned targets that share a reference (or are the same
    MAG or pooled target).
- **Start dependence (V1, V2).** The adjusted Rand index and agreement between the current and the empty start.
- **Orphans.** Free fragments with hits that end unassigned (read pairs also × 9.531).
- **Censoring.** 5,289 of the 336,567 fragments with step-8 hits (1.6%) have at least 50 distinct genomes. Their
  hit lists may be cut at `-N 50`, so gains in redundant clades (such as Pelagibacter) can be censored. They are
  reported as a share of each variant's assigned mass.
- **Taxon-fold check, after E/M (decision 1 applied to the new genomes).**
  - Every final `_c` genome is passed through taxfold's own `fold()` as if it were a step-8 cluster:
    - `top` = its highest-S reference;
    - `tier` = `cluster.tier_of` of its members' mean identity on that reference;
    - the targets, non-pool MAGs, tiers and own pairs are rebuilt from the taxfold pilot's `targets.tsv` and
      selection;
    - nonpool_fold is on, as in that pilot.
  - Reported:
    - the genomes that would fold, and the free mass they carry;
    - the test similarity before and after sending that mass to the fold targets.
  - The check runs once, after convergence. It does not feed back into E/M.
  - **C2.** The same `fold()` call on the taxfold pilot's own `clusters.tsv` rows must reproduce every fold_rank and
    fold_targets. Otherwise the check is not reported.

### Hygiene

- The default `run` path is kept bit-identical: after the refactor, a rerun reproduces `pilot_R2A_B_H2O_v2`'s
  assignment, its trajectory and C1 (2,233 of 2,234).
- Outputs go to `analysis/cpg_assign/amend1_<variant>_<half>/`, plus one `amend1_compare.tsv`.
- **Compute.** One CPU thread, sparse arithmetic, minutes. No GPU:
  - the hit table has 1.45 M rows;
  - lazy greedy and the sort-based E-step are sequential;
  - moving them to a card would cost more than it saves. On 12-09 at 5:43 PM CST, FM's load was 68 on 64 threads, so one
    more thread for a few minutes is about 1.5%.
- **No pass/fail gate apart from C0, C1 and C2.** The result is a table of the variants on these axes, with the
  dominated variants named. Adopting one is Andrew's decision.

## Amendment 2: fold at genus or finer; greedy cover replaces k-means

Declared Wed 2026-12-09, about 7:45 PM CST, before any number in this section was computed (amendment 1's results
had been seen).

### Andrew's decisions (12-09, about 7:30 PM CST)

1. "if the rebuilt genomes match to the genus-level then yes fold them into MAGs of that same genus. if the aligned
   taxon is at a higher taxonomical level like order, then maybe keep it separate as a new probabilistic genome."
2. "greedy should replace k-mers for now regardless if the selection from 1 supplants it; k-mers should not be used
   from now on". This is read as step 8's k-means clustering: greedy cover replaces it as the way `_c` genomes start.

### Fold rule for rebuilt genomes (F-genus)

- **Matching.** As taxfold's `fold()`, with the same pieces:
  - each genome's top reference and its tier (amendment 1's proxy);
  - MAG lineages from their step-1 references, cut to the MAG's step-1 tier (`cap_lineage`);
  - pool targets first, then non-pool MAGs.
- **One change: allowed ranks.** Only species and genus count: the tier's allowed ranks intersected with
  {species, genus}.
- **Separate.** A genome that matches a MAG only at family rank stays a separate `_c` genome. These are reported as
  "family-only, kept separate".
- **Mass.** A folding genome's free mass goes to its fold targets, split as taxfold splits (own pairs).
- **Where it applies.**
  - Every saved amendment-1 state, and the greedy runs below.
  - It runs once, after E/M.
  - The pinned reads (taxfold's own folds, some at family rank) are not changed. Only their counts by fold rank are
    reported.

### Greedy start (decision 2)

- **G1 = V4,** unchanged: greedy cover from scratch, then hard, exclusive E/M.
- **G2 = G1 plus one orphan reseed.**
  - G2 is V5's procedure applied to G1's converged state: greedy on the remaining orphans, the same size rule, one
    E-step, then E/M to a fixed point.
  - It answers "greedy, with or without seeding" while Andrew weighs V1 against V5.
- Both are built on each half and reported with amendment 1's metrics, the taxfold-rule check and F-genus.

### Descriptive only (no rule)

- **The orphans and seeds of V5 and V5a:**
  - the orphans' step-8 destinations;
  - why their references were held by no genome: never held, held by a genome that dissolved, or lost to
    exclusivity;
  - the seeds' taxonomy, size and identity tier;
  - whether each seed is a congener of a live genome;
  - why the remaining orphans stay orphans.
- **The uninformative read pairs:**
  - step 8's definition;
  - their number;
  - how many genomes, genera and families lie within 0.9 × their best;
  - their identity.

Compute: one CPU thread on FM. No GPU, for amendment 1's reasons.

## Amendment 3: what-if, taxfold's family-rank folds unpinned

Declared Wed 2026-12-09, about 8:20 PM CST, before computing.

Andrew asked whether applying the genus-level folding threshold to all samples would add on the order of 10⁴ clustered
genomes.

**The measurement, in this sample.**
- G1 (greedy + exclusive E/M + F-genus) is rerun on both halves with one change. Fragments that taxfold folded at
  family rank (590 clusters, 52,654 sampled pairs) are free instead of pinned.
- Species- and genus-rank folds and the pooled genome stay pinned.

**Reported against G1:**
- live `_c` genomes after E/M and after F-genus;
- where the unpinned fragments end up: a MAG by sequence, an existing genome, a new genome, or unassigned;
- the genomes that hold mostly unpinned fragments.

**Extrapolating to the 39 samples.** Step 8 samples 2 M pairs per sample, and this sample's pool (19.1 M pairs) is close
to the mean (714.9 M / 39 = 18.3 M). So the per-sample increase times 39 is reported as a rough sum of per-sample
genomes, with two caveats:
- the same organism recurs across samples, so this sum is not a count of distinct genomes;
- one sample is not a sample of samples.

## Amendment 4: genus-only folding everywhere, shared references under greedy, the -N cap re-mapped

Declared Wed 2026-12-09, about 8:40 PM CST, before computing.

**Andrew's decisions (about 8:30–8:40 PM CST):**
- "shared references should be fine for all applications, including greedy".
- "given the relatively modest increase in the number of probabilistic genomes, only fold at the genus-level in all
  places".

**1. Genus-only folding in taxfold.**
- `taxfold.fold` folds a cluster only at species or genus rank (`FOLD_RANKS`), for pool and non-pool MAG targets alike.
  A cluster whose only match is at family rank stays unfolded, with the new reason `above_genus`, and becomes a `_c`
  cluster. `cluster_pgenome` treats `above_genus` as unfolded.
- `--fold-ranks species,genus,family` reproduces the earlier outputs.
- The pilot is rerun into new directories (`*_genusfold`); the earlier directories are kept.
- Expected: 590 family-rank clusters (52,654 sampled pairs) become unfolded; species- and genus-rank folds are unchanged.
  Any other change is a defect and is reported.

**2. G1s: greedy cover with shared references.**
- The V4/G1 path with one change: the E/M uses shared references (V2's hard rule: a reference may sit in several
  genomes, the centrality tie-break decides ties, and identical reference sets merge). It is not soft (V3).
- Run on both halves, on the genus-only inputs, beside G1 on the same inputs.
- Reported against G1:
  - live `_c` genomes after E/M and after F-genus; test read-pair similarity / Ω;
  - the ambiguous share (runner-up at ≥ 0.9 × best);
  - near-duplicate genomes: live genomes whose reference set is a subset of another's, or overlaps it by ≥ 50% of the
    smaller set. Genome counts are compared only with this alongside.

**3. The `-N 50` cap, re-mapped.**
- Population: the 18,643 sampled read pairs whose mates reached step 8's `-N 50` cap (8,551 set aside by the cap rule,
  10,016 kept).
- They are re-mapped against the same 12,424 REFDB genomes (`clusters/work/targets.tsv`, every path present) with step
  8's read flags and one change: `-N 1000` instead of `-N 50`. minimap2 2.28, CPU, FM, `nice`, 8 threads, a
  `systemd-run --user` unit, output under `analysis/cpg_assign/amend4_remap/`.
- Scored with step 8's own `cluster.tophits_from_pafs` (ratio 0.9, at most 50 genomes, cap rule on, cap 1000).
- Comparability check, first: each pair's best genome score must equal the step-8 run's. Pairs where it differs are
  counted, and if they exceed 1% the rest is provisional.
- Reported:
  - of the 8,551: how many become informative (≤ 50 genomes), how many have more than 50, and how many still reach the
    new cap;
  - of the 10,016 kept: how many gain a genome in their top-hit set;
  - minimap2's `mid_occ` (1,000) can still drop seeds in dense clades, so this is a better list, not a complete one.
- Why not a GPU: gpusw.seedmap scores are not on minimap2's AS scale, which the 0.9 × best rule uses, and FM's card
  already has 10.8 GB in use.

## Amendment 5: the pilot's full step-8 pool mapped at `-N 1000`

Declared Wed 2026-12-09, about 9:55 PM CST, before computing.

**Andrew (about 9:40 PM CST):** "yes, it looks like raising N to 1000 is worthwhile so do it for the full data/samplse".

**Scope.**
- Here: the pilot's whole step-8 pool, not only the capped pairs. That is 2,000,000 sampled read pairs (4,000,000 mates)
  and 38,521 contigs.
- Step 8 has not run on the other 38 samples or on the pilot's full uncredited pool. Launching it is reserved to
  Andrew, and its mapping code (`cluster.py`) belongs to the step-8 session. The setting is relayed there as a
  decision; nothing is launched for those samples here.

**Mapping.**
- One full pass per query kind against the 12,424 step-8 targets (`clusters/work/targets.tsv`), with step 8's flags
  and `-N 1000` instead of `-N 50`:
  - reads: `-x sr -c -N 1000 -p 0.5 --secondary=yes --frag=no`;
  - contigs: `-x map-ont -c -N 1000 -p 0.5`.
- Each pass uses a split index (`-I 4G`), minimap2 2.28, 8 threads, nice, and a `systemd-run --user` unit on FM. The
  passes run one after the other, with `free -g` checked first.
- The MAG-target mapping (28 MAGs + 22 selected references) is redone at `-N 1000` for reads. 709 read queries reached
  50 secondaries there. No contig query did, so contigs are not redone.
- Outputs go under `/mnt/hot/prfba_taxfold_runs/_cpg_assign_n1000/` (PAFs, `hits.npz`). Nothing is written under
  `runs/R2A_B_H2O.v2`.

**Checks, declared now.**
- K1, controls: queries with fewer than 50 secondary rows at `-N 50` must keep the same best AS and the same genome set
  at `-N 1000`. Bound: ≥ 99.5% of such queries, reported separately for reads and contigs.
- K2, reproducibility: capped read mates must have the same best AS and genome set as in `amend4_remap`. Bound:
  ≥ 99.5%.
- If K1 or K2 fails, everything below is provisional.

**Reported.**
- Whole-pool top-hit status counts (`cluster.tophits_from_pafs`, cap 1000) beside step 8's `tophits.json`.
- Wall time, CPU time and peak memory per pass against step 8's logs, as the per-sample cost for production.
- G1s on the genus-only inputs with the `-N 1000` hits, against 2,122 / 2,087. `cpg_algos.CENSOR_N` follows the cap
  (1000). Also where the formerly uninformative pairs go.

Compute: CPU only. minimap2 has no GPU path in our stack, and gpusw.seedmap's scores are not on minimap2's AS scale.

**Addendum (about 10:00 PM CST).** Andrew asked to "elaborate and quantify the situations in decisions 1) and 3)".
Added:
- variant **G1m**: G1s plus subset merging. After each M-step, a live genome whose reference set is a proper subset of
  another's merges into the smallest such genome (`cpg_algos.merge_subsets`).
- a descriptive script, `amend5_decisions.py`, run on the `-N 1000` states.

G1m's prototype on the `-N 50` genus-only inputs (even half) ran 9:57–10:00 PM CST, before this note was written. It
was a code check; its numbers appear only as the `-N 50` row in RESULT.

## Amendment 6: subset genomes merge (decision record)

Recorded Wed 2026-12-09, about 11:47 PM CST.

- **Andrew (about 11:45 PM CST):** "decision 1) yes, if one reference set is a subset of another reference set, merge
  them".
- **The `_c` build is G1m** (`cpg_algos.BUILD`):
  1. greedy cover from scratch;
  2. hard E/M with shared references. Identical reference sets merge, and after each M-step a genome whose set is a
     proper subset of another live genome's merges into the smallest such genome;
  3. then F-genus.
- **Scope of the rule.** It applies between rebuilt (`_c` and seed) genomes.
  - MAG targets and the pooled genome are fixed.
  - In both `-N 1000` G1m states, no rebuilt genome shares any reference with a MAG or the pooled genome, so none is a
    subset of one. The rule therefore has no case there at present.
- No new computation: G1m on the `-N 1000` hits is amendment 5's run.

## Amendment 7: uninformative fragments stay unassigned (decision record)

Recorded Thu 2026-12-10, about 12:05 AM CST.

- **Andrew (2026-12-09, shortly before midnight CST), decision 3:** "if the residual reads still don't have a good
  taxonomic or reference match after all of the previous processing steps and aforementioned adjustments, and these
  residual reads constitute such a minor fraction of the total reads, i think it's fine ignoring them."
- **Rule.** A free fragment, meaning one in scope and not pinned by a fold or the pool, that step 8 calls
  uninformative is left unassigned. It is not used to build `_c` genomes, and no genome is credited with it.
  - Step 8 calls a fragment uninformative when more than 50 genomes are within 0.9 × its best, or when its alignment
    set is truncated at the cap.
  - Code: `cpg_algos` `--uninformative ignore`, the new default.
  - The status comes from `--tophits` (the `-N 1000` re-run here) or else from the run's own step 8.
  - Runs before this amendment assigned them; to reproduce one, use `--uninformative assign`.
- **Folded and pooled fragments stay pinned** (amendment 1) even when step 8 calls them uninformative.
- **Run.** G1m on the genus-only inputs with the `-N 1000` hits, both halves (`amend1_G1m_<half>_genus_n1000_ignore`),
  12:00–12:04 AM CST.
- **Regression check.** `--uninformative assign` on the even half reproduces the amendment 5 G1m run: `genomes.tsv` is
  byte-identical, and only the two new metric keys differ.
- **Reporting.** Build and test shares stay over free fragments, which now exclude the ignored ones.
  `metrics.json` `ignored_uninformative` gives the ignored fragments' share of Ω among free plus ignored, so the loss
  can be stated both ways.
- Compute: CPU only. This is a sparse E/M of about 2 to 4 minutes per half; it has no GPU path worth building at that
  size.

## Amendment 8: the build without k-means, option (b) (declared before any output)

Declared Thu 2026-12-10, about 1:02 AM CST.

- **Why.** At about 12:15 AM CST Andrew chose, in the step-8 session, an edit to cluster.py: step 8 maps at
  `-N 1000` and stops at top hits, "so k-means never runs" (ORCHESTRATOR_TODO, 12:55 AM entry; commit 6281608).
  - Production therefore has no k-means/V3 clusters, so taxfold has nothing to fold and the pool has no cluster
    genome.
  - Every pin in amendments 1–7 came from those clusters: about 76,000 fragments folded onto MAGs, and the pooled
    genome R2A_B_H2O__cluster.0027.
  - Option (b) is the only build production can run. This pilot measures what it changes; no threshold decides
    anything.
- **Variant** (`cpg_algos run --no-kmeans`, with G1m, `--uninformative ignore`, `-N 1000` hits and top hits, genus-only
  inputs, both halves, tag `_genus_n1000_nokm`):
  - no fragment is pinned; the fragments amendment 1 pinned become free;
  - the pooled genome is dropped as a target and as a fold target, and its references become `_c` candidates;
  - MAGs (pool and failed-QC) stay fixed targets, and only their references stay out of candidacy;
  - then F-genus, which folds `_c` genomes onto MAGs at genus or finer. It is now the only fold.
- **Reported against amendment 7's run** (`_genus_n1000_ignore`), both halves:
  1. genomes after F-genus;
  2. the test read-pair and contig share of Ω over every in-scope fragment with hits, with ignored fragments counted
     as lost. In (a) a pinned fragment scores its pinned target, weighted over its targets;
  3. the same share split into the fragments free in (a) and those pinned in (a);
  4. where the formerly pinned fragments go in (b): the class of their target (MAG or `_c`), and the share that are
     unassigned or ignored;
  5. the ambiguous share of test read pairs.
- Compute: CPU only, a sparse E/M of minutes per half; no GPU path is worth building at that size.

## Amendment 9: what replaces k-means in the fold (declared before any output)

Declared Thu 2026-12-10, about 10:02 AM CST.

- **Andrew (about 9:58 AM CST):** "yes, explore other algorithms that can replace k-means in the folding portion of
  the code too with a pilot run."
- **Why.** Taxfold folded step-8 k-means clusters, and k-means no longer runs. Amendment 8's (b) folds whole greedy
  genomes after the build instead. These arms vary the unit that folds.
- **When the arms were chosen.** After amendment 8's numbers were seen. 36 of its 39 folding genomes hold a single
  reference, so a best-reference fold after the build would repeat (b); only its pin-before-build version is new.
- **Common to every arm.** Pilot R2A_B_H2O.v2, both halves:
  - G1m at `-N 1000`, uninformative fragments left unassigned, built through the production path (`--prod`);
  - production fold targets: every MAG with step-1 references, in one tier, a fold to several MAGs split by credited
    pairs;
  - each arm folds once, with its own unit, through taxfold's own matching: the top genome's GTDB lineage against the
    MAGs' lineages capped by their step-1 tier, at the ranks the unit's tier allows, cut to species and genus;
  - a unit whose top genome has no GTDB lineage never folds;
  - a folded unit's fragments go to the fold targets, and the rest are built and assigned as in (b).
- **Arms:**
  - **FG, genome units, fold after the build.** Amendment 8's (b): F-genus on the G1m genomes. The tier comes from
    the members' mean identity on the genome's top reference.
  - **FF, fragment units, fold before the build.** Each free fragment that step 8 calls informative folds by itself.
    Top = step 8's best genome; tier = `cluster.tier_of` of step 8's best identity. Folded fragments are pinned;
    greedy and E/M run on the rest.
  - **FR, best-genome units, fold before the build.** Free informative fragments are grouped by step 8's best genome.
    Top = that genome; tier = `tier_of` of the mean best identity of the unit's build-half members. A folding unit's
    fragments in both halves are pinned.
  - **FL, reference communities, fold before the build.**
    - The graph: genomes as nodes, edge weight = the number of build-half free informative fragments whose step-8
      top-hit set holds both.
    - Communities: `networkx.community.louvain_communities(weight="weight", resolution=1.0, seed=0)`.
    - A fragment belongs to its best genome's community. Top = the community's genome that is best for the most
      build-half fragments; tier = `tier_of` of the mean identity on top of build-half members that hit it.
    - A folding community's fragments in both halves are pinned.
- **Measures, per arm and half:**
  1. **Labelled pairs: does the fold send a MAG's own reads to that MAG?**
     - The set: the pairs of the pilot's 2 M draw that step 6 credits (`RECRUITED` in
       R2A_B_H2O.combined_031's `read_assignments`) and that have step-8 hits: 57,104 pairs.
     - They join as test-only fragments (never built on), with their MAG-target alignments removed, so they reach a
       MAG only through a fold.
     - Reported: their share on their own MAG, on another MAG, on `_c` genomes, and unassigned.
     - This tests only the high-identity end (credited at ≥ 0.96). It is concentrated in three MAGs (Bin.015 52%,
       Bin.025 31%, Bin.049 11%).
  2. **Unit purity (FG, FR, FL).** Among folded test fragments at species-tier identity (step 8's best identity
     ≥ 0.95) whose best genome has a GTDB lineage, the share whose best genome's genus is not a genus of the fold
     targets. FF is 0 by construction.
  3. **Half reproducibility.** For each best genome of folded test fragments in either half: is the majority fold
     target set the same in the even and odd runs?
  4. **Descriptive only:**
     - fragments folded (count and Ω share);
     - the test share of Ω over every in-scope fragment after the fold, which rewards not folding;
     - genomes after the fold;
     - agreement with the k-means fold, which is not truth;
     - runtime.
  - Labelled pairs are left out of measures 2–4.
- **No threshold picks an arm.** The result goes to Andrew.
- Compute: CPU only. Sparse E/M of minutes per arm; Louvain on a graph of about 10^4 nodes.

## Amendment 10: the test that separates FF from FG (declared before any output)

Declared Thu 2026-12-10, about 8:20 PM CST.

- **Andrew (about 8:10 PM CST):** "yes, explore the test that would distinguish FF and FG."
- **Why.** Amendment 9's measures 1–3 do not separate the two arms (RESULT, amendment 9). This test asks whose MAG
  assignments the sample's own assembled genomes support.
- **Evidence held out.** In each run, every test-half fragment loses its alignments to the MAGs' own contigs (the
  MAG columns of `Hm` / `Hc`), as the labelled pairs did in amendment 9.
  - Neither arm sees that evidence for the test half. Each MAG target keeps its step-1 group reference.
  - The build half is unchanged, so FG builds the same kind of genomes as in production.
  - The held-out alignments are the evidence.
- **Runs.** Pilot R2A_B_H2O.v2, both halves, as amendment 9:
  - G1m at `-N 1000` through `--prod`;
  - uninformative fragments unassigned;
  - production fold targets;
  - 10 / 2,500 bp eligibility for the halves;
  - credited pairs out of scope;
  - no labelled pairs.
  - Arms FG and FF only, the same code as amendment 9. The per-fragment assignments are saved.
- **Support.** A test read pair is supported for MAG X when its held-out matched bases on X's contigs are > 0 and at
  least its best matched bases on any reference genome. X's own assembled genome then explains the pair at least as
  well as anything in REFDB.
- **Measures (test read pairs, per half):**
  1. **The separating measure, on the disputed mass.**
     - FF-only MAG mass: Σ over pairs and MAGs of max(w_FF(pair, X) − w_FG(pair, X), 0). FG-only mass the same way
       round.
     - For each: its size, the share supported for its MAG X, the share with any held-out alignment to X's contigs,
       and the median identity on X's contigs where there is one.
  2. **Precision.** Of each arm's MAG mass on test read pairs, the share supported for that MAG.
  3. **Recall.** Of the test read pairs supported for some MAG, the share of their mass each arm sends to a MAG they are
     supported for, to another MAG, to `_c` genomes, or leaves unassigned.
  4. **Baselines.** The support share of the agreed MAG mass (both arms send the pair to X: Σ min(w_FF, w_FG)). The
     share of pairs both arms keep off every MAG that are supported for some MAG.
  - Test contigs: the same measures, descriptive only.
- **Limits, stated now.**
  - MAGs are incomplete, so a pair from a MAG's organism can lack contig evidence. That lowers support for both arms
    alike.
  - Credited pairs (≥ 0.96 on MAG contigs) are out of scope, so supported pairs are the lower-identity remainder.
  - Support is evidence, not truth.
- **No threshold picks an arm.** The result goes to Andrew. A 5% subsample smoke test may run first, to check the code.
- Compute: CPU only. Two arms per half, minutes each.

## Decision: FG is the fold (Fri 2026-12-11, about 11:37 AM CST)

- **Andrew:** "it sounds like FG is slightly more performant and also simpler, is this correct? if so, then yes implement
  this to the approach."
- **Basis (RESULT, amendments 9 and 10):**
  - Measures 1–3 of amendment 9 did not separate FG from FF.
  - Amendment 10, read pairs: FG's disputed mass is supported 2.5–2.8× as often as FF's in both halves, under relaxed
    bars too. Power is low: about 37 against 15 supported pairs per half.
  - Amendment 10, contigs, mixed: FG wins on recall (about +10 points of supported contigs) and on disputed support.
    Precision ties. FF wins on identity, and FG sends more supported contigs to a wrong MAG.
  - Simpler: FG makes one fold decision per built genome, after the build. FF folds each fragment, pins it before the
    build, and adds a code path.
- **What changes:** nothing in the code. The production build (`cpg_algos run --prod`, G1m, then F-genus) already is FG,
  and FF exists only in `amend9_folds.py`. The decision is recorded in the `cpg_algos` module docstring.

## Amendment 11: stop tolerance for hard E/M (decision record)

Recorded Wed 2026-12-16, about 11:00 AM CST. A decision record, not a declaration: the tolerance was chosen after
reading the 23 converged production trajectories (as amendments 6 and 7 were).

- **Andrew (2026-12-16, 10:28 AM CST):** "for the question regarding amendment 11 above, yes build and implement it as i
  outlined and you described". Then (10:32 AM CST) the greedy stage reruns all 39 samples with it (switch-over B).
- **Rule** (`cpg_algos.hard_stop`, `hard_em`; CLI `--stop-tol`, default None):
  - moved share of a round = the free build fragments' moved assignment weight / the free build fragments with hits
    (omega > 0). The denominator is fixed for the run and equals `build_read_pair_n_with_hits +
    build_contig_n_with_hits` in `metrics.json`.
  - With a tolerance, hard E/M stops at the first round whose moved share is below it ("tolerance"), or that repeats
    an earlier state, assignment and reference sets ("cycle"). An exact fixed point ("fixed_point") stops with or
    without a tolerance, and 30 rounds (HARD_MAX) stays the backstop ("limit").
  - The stopping round is kept as it is: its genomes (the M-step of that round, from the previous round's members) and
    its E-step assignment. Only at a fixed point are the two mutually consistent; after a tolerance or cycle stop the
    written reference sets lag the assignment by half a round, as they already did at the limit. On R2_C_D2 that left
    5 genomes' reference lists different from the round-6 fixed point: 2 in membership and 3 in order only (one of
    those with a different top reference); centralities differ in 24 genomes.
  - Production tolerance: 0.001.
  - With tol None the loop and its outputs are unchanged (metrics.json apart from its `seconds` timing): hard_stop
    reduces to the old fixed-point test and nothing is added (the validated default; the owner's stage parity on
    R2_C_D2 holds there). With a tolerance, `metrics.json` gains `stop_reason`, `stop_tol` and
    `moved_share_last`. `converged` keeps its meaning, an exact fixed point, so a tolerance stop writes
    `converged: false`; readers report `stop_reason` (`analysis/cpg_pool/production_summary.py` does, with
    "fixed_point"/"limit" for builds without a tolerance).
- **Evidence** (`amend11_stoptol.py`, replaying the rule on the 27 production trajectories built without it; output
  `amend11_stoptol.tsv`/`.json`):
  - all 27 would stop by tolerance, at round 4 (median; range 3-26), against a median of 11 rounds run. The 4 builds
    that reached the 30-round limit without a fixed point (R1_A_H2O, R2A_B_H2O, R2_A_D1, R2_B_H2O) are among them.
  - The moves of the rounds cut, summed (an upper bound on the assignment weight that ends on a different genome,
    since a fragment can move back), are under 0.1% of fragments with hits in 16 of 27 builds; median 0.027%. The tail:
    R2_A_D1 2.59%, R2_A_H2O 1.12%, R1_A_H2O 0.87%, R2_B_H2O 0.77%, R2A_B_H2O 0.60%. Live genomes at the stop exceed
    those of the last round by 2-16 in these builds.
  - The rounds cut barely change the read-pair share. Production builds use `--half all`, so the "test" share is the
    in-sample build share, not a held-out half. Between the stop and the last round it changes by at most 9.6e-5,
    falling in 16 builds, rising in 7 (at most +3.8e-5) and unchanged in 4.
  - The replay reproduces a live run: R2_C_D2 rebuilt with `--stop-tol 0.001` stops at round 4 with moved share
    5.17e-5 (shares 0.049, 0.011, 0.0035, 0.00005), as replayed; live 6,934, fold 81, test rp 0.9974 (in-sample).
    It was run twice (2026-12-15 4:03 PM and 2026-12-16 10:31 AM CST); the outputs are byte-identical.
- **Tests:** `test_hard_stop_tolerance_amendment11` and `test_hard_stop_tolerance_before_cycle` (the decision table and
  its order), and five `test_hard_em_*` tests that drive the loop with stubs: the tolerance stop keeps the stopping
  round, the cycle stop, tol None unchanged (fixed point and limit), the denominator (moves outside free build
  fragments and fragments without hits excluded) and the limit under a tolerance. Each of six deliberate breaks of the
  rule (numerator, denominator, check order, keys written at tol None, round kept, cycle check) fails at least one.
- **Where it runs:** the pipeline's greedy stage (owner's port: the stage's build parameters, argv, a build version
  bump and its golden files). The taxfold production chain is retired by switch-over B and never ran with a
  tolerance; only the two R2_C_D2 verification builds above did.
- Compute: CPU only (single-thread sparse work; no GPU path).
