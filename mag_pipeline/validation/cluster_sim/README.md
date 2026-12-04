# cluster_sim: validation of steps 8-9 (top-hit clustering and cluster consensus genomes)

DESIGN.md section 9 (validation bullet). Times are US Central. Owner: W6b.

The pass/fail criterion in section 2 was written on 2026-12-03 at 14:07 CST, before any
simulation was run. It was amended at 17:33 CST (A1-A6 in sections 1 and 2) after the pilot
(section 5) and the reviewers' 16 findings on W6b had been seen, and before any full-run
simulation. The amendments keep every threshold of the 14:07 text except C1's minimum number
of pairs (10 -> 20, section 2); their grounds are design grounds, stated with each, and where a
pilot outcome is known to be affected this is said. The 14:07 criterion is still
computed and reported beside the amended one. The pilot checks correctness only; it is never
used to calibrate anything and never writes `CALIBRATION.json`. The full design is fixed by a
pre-registration record (A6) whose writing is the sign-off; it was written on 2026-12-04 at
7:01 AM CST (`PREREGISTRATION.json`), after the tune decision (6:59 AM CST).

A second amendment, A7 (section 2), was written on 2026-12-03 at 7:54 PM CST, before any full-run
simulation and before the sign-off. It makes C4 a reported diagnostic instead of a gate. It
has the step-8 clustering rule chosen on three tune designs by the rule in `TUNING.md`. It also
updates A5 now that the length study is done. That rule's C1 gate was changed at 10:44-10:47 PM
CST by Amendment 1 of TUNING.md (its section 8): it is paired with `genome` over the sources
both rules answer. Amendment 1 is a dated deviation from TUNING.md's freeze, prompted by the
harness pilot of the tuning study and made before tune1, tune2 or tune3 was prepared; A7 (ii)
states it. The decision (`TUNE_DECISION.json`, 2026-12-04, 6:59 AM CST) chose `nbhd-pre-85`, the
rule the gate as first written would also choose.

## 1. What is simulated

* **Sources.** Held-out genomes of the 9,997-genome panel (`prFBA/mag_validation/contigs`,
  headers `<gid>|<accession>`) that have a scorable V4 `exclude_0.987` cell in
  `region_validation_d100/data/gene_capture_cells.csv` (outcome ok / abstained / pred_empty)
  and a PGFam set in `mag_validation/pgfam_panel.json` (the length study's eligibility rule).
  They span at least 5 phyla, belong to distinct NCBI species, and none lies in another source's
  exclusion set. Full run: phylum-stratified sample (the length study's
  `study.stratified_sample`, its own seed key) without conditioning on neighbours.
* **Exclusion (physical).** For every source, the length study's genome-level self-exclusion
  table (`study.exclusion_table`): the source, every panel genome at whole-genome ANI >= 95 in the
  source's `hits_n500` c100 rows (any AF), every panel genome of the same NCBI species and of the
  same taxon id. The target set is the candidate targets minus the union of all sources'
  exclusion sets, so no source and no same-species relative is ever indexed (no self-hit shadow,
  no post-hoc filtering, production minimap2 flags).
* **Targets.** Full run: the whole panel minus the exclusion union (the REFDB stand-in; sludge
  and pipeline-cache genomes are left out because their PGFam sets are not in the panel index,
  so a consensus on them could not be scored). Pilot: a subset <= 0.4 Gbp (section 5).
* **Abundance.** Relative abundance a_s ~ LogNormal(0, 1.5) per source (seeded); read pairs per
  source proportional to a_s x genome bp; sub-floor fragments proportional to the same weights.
* **Read pairs.** 2 x 150 bp, insert ~ Normal(300, 30) (clipped to >= 160), uniform position
  over contigs >= the insert (probability proportional to the contig's start positions), random
  strand, mate 2 the reverse complement of the fragment's end, independent 0.5% substitution
  errors per base. Written as two gzipped FASTQs; pairs are shuffled across sources so ordinals
  carry no source information.
* **Sub-floor fragments.** Single windows of L bp, L log-uniform in [300, 2000], cut with
  `fragsearch.sample_windows` (CRC32-seeded, one call per window), random strand, no errors.
  (Production steps 6 and 7 list only contigs >= 1 kb, so 63% of these lengths stand for DNA
  that reaches step 8 in production only as reads; section 7.)
* **The run.** `prepare` writes a self-contained fake run directory (`<work>/run/`): run.json
  (sample `sim`, assembly = the fragments, reads1/reads2 = the simulated FASTQs),
  `recruit/contig_assignments.tsv`, `recruit/read_assignments.parquet` and
  `fragments/routing.tsv`, where a deterministic ~1% of fragments and pairs are marked credited
  (RECRUITED / CLUSTER_CREDIT) or routed to their own genome, to check the pool exclusion end to
  end. As in fragments.py, routing.tsv lists only the fragments step 6 did not credit, with
  route `own_genome` or `pool` (corrected 2026-12-03 14:47 CST; the first pilot wrote
  `below_floor` routes and listed credited fragments too, which changed no pool membership:
  section 4). `cluster` runs `mag_pipeline.cluster` on it exactly as production does (same pool code,
  mapping flags, top-hit rule, vectors, k selection, consensus); only the targets and lineages
  are passed explicitly instead of coming from refdb.

**Amendments to section 1 (2026-12-03 17:33 CST, before any full-run simulation).**

* **A1 Exclusion.** The exclusion is the rows of `study.exclusion_table` that carry a literal
  reason (self, ani95, species, taxid), with only those reasons kept, plus `ani95_rev`: a panel
  genome whose own c100 row against the source has ANI >= 95 (any AF). Grounds:
  `exclusion_table` reads only rows where the source is the skani query, and skani's ANI is not
  symmetric (2292324.3 is at 95.07% as query against source 2996959.3 and at 94.96% the other
  way, AF 66.9/76.0), so a genome at ANI >= 95 could stay in the targets; on this panel no two
  genomes share a species or taxid, so ani95 is the only rule that removes relatives. Since the
  pilot was prepared, `exclusion_table` also emits `genus` and `v4` rows for the length study's
  variants; cluster_sim does not apply them (they would remove every same-genus target).
  The length study's own pre-declared exclusion is unchanged.
* **A2 Strata.** The full run has three source strata, chosen in this order, each pick refused
  when it conflicts with an earlier one (same species, ANI >= 95 either way) or when its
  exclusion would remove a protected relative:
  * *base* (60): the phylum-stratified sample above, unchanged;
  * *confusable* (8 groups): genera in CRC order of the seed key; per genus, 2-3 eligible
    sources of distinct species, at ANI < 95 to each other in both directions, every pair
    sharing at least one relative (80 <= ANI < 95, AF_query >= 15) that no exclusion removes;
  * *related* (40): a phylum-stratified sample (`study.stratified_sample`, key
    `clustersim-v1|related`) of eligible genomes with at least 2 such relatives.
  The relatives of base, confusable and related sources are protected. After the targets are
  fixed, a source is *related* when at least one of its relatives (80 <= ANI < 95,
  AF_query >= 15) is a target; a group is *valid* when every pair still shares one. Both are
  written to `sources.tsv` and `config.json` at prepare and are never derived from outputs.
  Grounds: in the 14:07 design only 13 of 54 V4-ok sources had a target relative, 21 of 60 had
  no c100 row against any target, and no two sources shared a relative, so C1 was decided by
  sources whose reads can reach a consensus only through stray or conserved fragments, and
  nothing tested related organisms present together (the case top-hit clustering exists for).
  A pilot variant (`--n-groups 1`) exercises the confusable path; the pilot design itself is
  unchanged.
* **A5 Sub-floor fragments.** The simulated fragments (300-2,000 bp; step 7 mimicked by a
  random 1% routed to their own genome) are not the production step-8 contig population (contigs
  >= 1 kb that step 7 failed to resolve). They stay in the pool, are clustered with the reads,
  and are reported separately; no gating statistic counts them (section 2, A5). Taking their
  lengths from the floors and routing them through `fragments.select_e1/select_e2` waits for
  the full length study. *Updated by A7 (iii) (section 2): the study is done, the fragments keep
  this treatment, and the simulated read pool is the production read pool.*

## 2. Pre-declared scoring and criterion (fixed 2026-12-03 14:07 CST, amended 17:33 CST and 7:54 PM CST, A7, and 10:47 PM CST, TUNING.md Amendment 1)

The text from here to the amendments is the 14:07 criterion, unchanged. It is still computed
and reported (`verdict_v1_as_declared` in score.json, with min_pairs 10 passed explicitly); the
amendments below define what gates a run prepared under them (`criterion.version` 2 after
A1-A6, and 3 after A7).

Evaluated fragments: the pool fragments (credited / routed ones are excluded by the pipeline and
not scored). A fragment is *clustered* when its status in `fragment_clusters.parquet` is
`clustered`. A cluster *has a consensus genome* when its status in `clusters.tsv` is `built`,
`not_built` (build switched off) or `build_failed` (eligible, tier not `below`): the selection
is what is scored, not the built JSON.

**Representative cluster of a source s**: the cluster that holds the plurality of s's clustered
fragments (ties: more bp, then the lower cluster id). s *answers* when that cluster has a
consensus genome and its gene-capture cell is `ok`.

**Cell**: `length_study.scorer.score_selection` (region_validation's `score_genecap.score_one`)
on the representative cluster's consensus references (`top_gids`, tier, n) against s's PGFam set,
PGFams from the panel index: the union of the selected references' PGFams scored against the
source's, exactly as the length study scores a window and as V4 was scored.

**PASS** when all three hold on the full run:

* **C1 gene capture (primary).** Paired conditional F1, consensus minus V4 `exclude_0.987`
  (d100 union), over the sources where both arms answered (V4 outcome `ok`):
  `scorer.paired_stats` (B = 2000, seed 1729) gives n >= 10 and `holds`, i.e. the 95% percentile
  bootstrap CI of the mean paired difference lies above -0.02 (the DESIGN 8.1 margin and rule).
* **C2 purity.** Fragment-weighted purity of the clusters that have a consensus genome
  (sum over those clusters of their largest single-source fragment count / their fragments)
  >= 0.80.
* **C3 ARI.** Adjusted Rand index between cluster labels and source genomes over the clustered
  fragments >= 0.50.

Reported beside the verdict, never gating: the clustered fraction (overall, by kind, per
source) next to the ARI; no_hit / uninformative / capped counts; completeness (fragment-weighted
share of each source's clustered fragments in its largest cluster, and its macro mean), sklearn
homogeneity / completeness / V-measure; the answer rate of both arms; the population view (a
source that does not answer scores 0, V4 abstained / pred_empty score 0, as in the length study);
the median paired difference; cluster-level cells (every cluster with a consensus genome scored
against its majority source); and the fragment-weighted F1 (each clustered fragment scored with
its cluster's consensus against its own source).

A full run that passes writes `validation/cluster_sim/CALIBRATION.json` (`passed: true`, the
criterion, the run's provenance); `cluster.py` then labels real-data cluster genomes with it
instead of `uncalibrated`. A failing run writes nothing there.

**Amendments to section 2 (2026-12-03 17:33 CST, before any full-run simulation).** The
thresholds (-0.02 margin, 0.80, 0.50) are those of the 14:07 text; C1's minimum number of
pairs changes from 10 to 20.

* **A5 Gating kinds.** Every gating statistic below counts read pairs only (`gate_kinds`).
  Contigs are clustered with the reads as in production, and their ARI, purity and
  completeness are reported per kind and over all kinds.
* **A3 Who answers.** The representative cluster of s is the plurality cluster of s's
  clustered read pairs (ties: more bp, then the lower id). s *answers* when that cluster has a
  consensus genome, its cell is `ok`, and s holds a strict majority (> 0.5) of the cluster's
  clustered read pairs; otherwise s's outcome is `not_majority` and it scores 0 in the
  population view. Grounds: a cluster's consensus describes its dominant organism, and at most
  one source can hold more than half of a cluster, so "s is represented by this genome" has
  one answer per cluster; a minority source's cell measures the stray fragments it left in
  another organism's cluster. Known effect on the pilot: 28227.8 (8% of its cluster, F1 0.111)
  answers under the 14:07 rule and not under A3. The threshold is the definition of a
  majority, not a value fitted to that case.
* **C1 (amended) gene capture.** Over the related stratum (A2): paired conditional F1,
  consensus minus V4 `exclude_0.987` (d100 union), over the related sources that answer (A3)
  and whose V4 outcome is `ok`, via `scorer.paired_stats` with B 2000, seed 1729, margin 0.02
  and min_pairs 20 passed explicitly. C1 holds when n >= 20 and the 95% percentile bootstrap
  CI of the mean difference lies above -0.02. min_pairs 20 is the length study's pre-declared
  `MIN_PAIRS` (scorer.py: the percentile bootstrap undercovers for small n). The 14:07 text
  said n >= 10. `MIN_PAIRS` was added to `paired_stats` as a default after the pilot was scored
  (the 14:25 and 14:49 score.json have no `estimable` field), which silently made score.py's
  default call require 20; the amendment adopts 20 and passes it explicitly, so this is a change
  from the 14:07 text, made before any full-run data exist. The stratum's answer rate (cluster
  and V4), its `not_majority` count and its population view are reported beside C1; the
  sources that are not related are reported, never gating. The full design (A2) is sized so
  that the related V4-ok sources exceed 20 with margin (section 6).
* **C2 (amended) purity** and **C3 (amended) ARI**: as at 14:07, over read pairs (A5).
* **C4 confusable separation (new; reported, not gating since A7 (i)).** For each valid group
  (A2), a member's lead share is the
  fraction of its clustered read pairs that sit in clusters whose plurality source it is. A
  group is evaluable when at least 2 members have clustered read pairs, and separated when every
  such member's lead share exceeds 0.5. C4 holds when at least 5 groups are evaluable and at
  least 80% of them are separated. Grounds: within a group, ARI fails from over-splitting alone
  (two sources in three pure clusters each give ARI 0.33) and purity is nearly free under
  unequal abundance (a fully merged 4:1 pair gives purity 0.80), so neither separates "split
  but pure" from "merged"; the lead share does (1.0 vs 0.0 for the minor source; unit test).
  Within-group purity and ARI are reported per group.
* **PASS** (amended) when C1, C2 and C3 hold on the full run (A7, criterion version 3). C4 is
  computed with the thresholds above and reported, not gating (A7 (i)). The 17:33 rule (C1, C2,
  C3 and C4) is computed and reported beside it (score.json `verdicts.v2`).
* **A4 Tiers are not certified.** Every target at ANI >= 95 to a source, or of its species, is
  excluded, so a `species` tier is wrong by construction; `genus` / `family` tiers are reported
  against the majority source's true lineage (`tier_calibration`: all consensus references, and
  the first, in the source's genus / family). No gating statistic uses tiers, CALIBRATION.json
  records `tier: not_certified`, and `cluster.calibration_label` appends "(tier not certified)".
  Deriving tiers from genome-level ANI of the consensus references would be a DESIGN 9 change.
* **A6 Pre-registration, verdict log, calibration.** `sim preregister` writes
  `PREREGISTRATION.json` (sha256 of README sections 1 and 2; the criterion and its sha256; FULL,
  the strata parameters, seed key, sigma and simulator constants; path, size and sha256 of the
  V4 cells, truth lineages, PGFam panel and contig counts; listing digests of hits_n500 (files
  hashed) and of the contigs directory (names and sizes); sha256 of sim.py, simulate.py,
  score.py, prereg.py and the length study's scorer.py and study.py; and
  `cluster.rule_binding()`: the rule constants and the sha256 of cluster.py and fragsearch.py).
  Writing it is the sign-off. A non-pilot `prepare` refuses without it or on any difference;
  `--supersede` replaces it and appends the old record to `PREREGISTRATION_HISTORY.jsonl`.
  `score` appends every non-pilot verdict, pass or fail, to `VERDICTS.jsonl` with whether it
  matches the record, and writes `CALIBRATION.json` only for a pass whose config.json was
  prepared against the current record and whose code and rule binding (summary.json `rule`,
  what actually clustered) still match it. CALIBRATION.json carries the rule constants and the
  cluster.py and fragsearch.py sha256 that `cluster.calibration_label` checks. The V4 cells
  and the PGFam panel are read from config.json's stamped paths with their sha256 checked, and
  a source whose panel PGFam set size differs from its V4 truth_size stops scoring unless
  `--allow-truth-mismatch` (recorded), as in the length study.

**Amendment A7 (2026-12-03 7:54 PM CST, before any full-run simulation and before the sign-off).**
The thresholds of C1, C2 and C3 do not change. `sim.CRITERION` becomes version 3. The record
of A6 also hashes this text (README section 2) and binds the tune decision of (ii). Wording
revised at 8:07 PM CST (three sentences of (i) and (iii), and the version note at the top of
this section) and at 8:17 PM CST (this note). Both revisions came after the harness pilot of
the tuning study (7:57-8:03 PM CST, section 5) and before any tune design was prepared for a
run. No term changed: not the check, the thresholds, the rule of (ii) or the binding. Revised
again at 10:47 PM CST, and this revision changes a term: (ii)'s eligibility sentence states
Amendment 1 of TUNING.md (its section 8), which pairs the C1 gate of (ii)'s rule with genome's.
It was made after the harness pilot and before any tune design was prepared. On 2026-12-04 at
12:58 AM CST this note gained the two sentences before this one, and the section heading named
Amendment 1 (section 8 of this README); no term changed then.

* **A7 (i) C4 becomes a reported diagnostic, not a gate.**
  * *Check.* For each confusable member of the full plan, the nearest target is the target with
    the highest ANI in the member's `hits_n500` c100 rows (any AF; ties go to the higher
    AF_query, then the lower gid). The same is computed over the rows with AF_query >= 15.
    Source: `prepare --plan-only` into `work/full_plan_a7` (7:52 PM CST), files
    `groups_nearest.tsv` and plan.json (`groups_nearest`). The plan is recomputed from the code
    and is the 17:45 plan of section 6: the same 120 sources, 9,633 targets and 364
    exclusions.
  * *Result.*
    * g1 Floridanema (2 members), g2 Mesoplasma (3), g3 Vulcanisaeta (2), g5 Fibrobacter (3)
      and g8 Eggerthella (2): all members of each group have the same nearest target
      (1199.13, 324078.3, 1293044.3, 1896206.3 and 242230.15). Their ANI to it is 85.1-94.4%
      and their AF_query 26-75%. This holds at any AF and at AF_query >= 15.
    * g6 Parvimonas (3): the nearest targets differ only through rows with AF_query <= 2.8%.
      At AF_query >= 15, all three share 3387694.3 (Parvimonas oralis).
    * g7 Nitrosopumilus (2): the nearest targets differ. They are 1502295.7 (AF_query 18.4%)
      and 1410606.48 (AF_query 0.44%). At AF_query >= 15 they still differ: 1502295.7 and
      1502291.6, both of which are shared relatives of the pair.
    * g4 Caldicellulosiruptor (3): three distinct nearest targets, AF_query 47-59%.
  * *Grounds.* So in 6 of the 8 groups at AF_query >= 15 (5 of 8 at any AF), the members' best
    reference among the targets is one genome. Step 8 clusters fragments by the references
    they hit. The read pairs of such members therefore carry nearly the same top-hit sets, and
    whether they separate depends on which relatives the design leaves among the targets, not
    on the clustering. C4 needs 7 of 8 groups separated, so it would mostly measure the design.
  * *Comparison with the orchestrator's check*, made before this amendment. That check found
    g1, g2, g3 and g8 sharing a nearest target, g5 sharing it in 2 of 3 members, g6 and g7
    with distinct nearest targets only at AF <= 3%, and g4 distinct. The recomputation above
    agrees for g1, g2, g3, g4, g6 and g8. It differs for g5, where all 3 members share
    1896206.3. It also differs for g7: the distinct nearest target of 1582439.9 has
    AF_query 18.4%, and the two members stay distinct at AF_query >= 15.
  * *Disclosure.* The check was prompted by pilot2, where the three Mesoplasma species of g2
    merged into one cluster (section 5).
  * *What is computed.* C4 is still computed with the 17:33 thresholds and reported in
    score.json and REPORT.md. The version 2 verdict (C1-C4) and the 14:07 verdict are
    reported beside the version 3 verdict (score.json `verdicts`).
* **A7 (ii) The step-8 clustering rule is chosen before the full run, on tune designs.**
  * *Candidates.* The 7 rules of `cluster.RULES` (W6c-A1; DESIGN.md section 9).
  * *Designs.* Three tune designs (`prepare --tune 1|2|3`, seed keys `clustersim-v1|tune|I`).
    They use the strata machinery of A2 with 20 base sources, 3 groups and 12 related sources.
    Their sources are disjoint from the full plan's sources, exclusion union and protected
    relatives (the full plan is recomputed from the code), and from each other. Each has its
    sources' relatives plus a phylum-stratified sample as targets, up to 6.0 Gbp, and 300,000
    pairs and 3,000 fragments. Nothing of the full plan's data, and neither `work/pilot` nor
    `work/pilot2`, is used to choose.
  * *Rule.* `TUNING.md` was written at 7:33 PM CST, before any tune design existed, and
    `tune.py` implements it. A rule is eligible when C2 >= 0.80 in every design and its C1,
    paired with `genome`'s over the sources both rules answer, is no more than 0.02 below
    genome's (Amendment 1, TUNING.md section 8: a dated deviation made after the harness
    pilot and before any tune design was prepared; the pooled comparison first written is
    reported beside the decision, never deciding). The eligible rule with the highest
    mean C3 is chosen. Rules within 0.01 of it are tied, and the first of them in the fixed
    order (`genome` first) wins. With no eligible rule, `genome` stays.
  * *Binding.* `sim tune-select` writes `TUNE_DECISION.json`. cluster.py's owner sets
    `cluster.DEFAULT_RULE` to the chosen rule, and the line below gets its name. The full run
    then uses that rule. `sim preregister` binds `cluster.rule_binding()` and the decision
    (the sha256 of TUNE_DECISION.json, TUNING.md and tune.py). It refuses while the line
    below holds the placeholder, and unless the decision is bindable (not a pilot), was made
    under the current TUNING.md and tune.py, and chose `cluster.DEFAULT_RULE`.

  Chosen rule (A7 (ii)): `nbhd-pre-85`

* **A7 (iii) A5 updated.**
  * The full length study is done (DESIGN.md 8.3, 5:50 PM CST). The deciding L\* is 150 bp
    for E1, censored at the ladder floor: the floor is at most 150 bp and length never binds
    for E1. It is 2,000 bp for E2.
  * Step 7 does not route reads (DESIGN.md 8.3 decision, 2026-12-03 CST, open for the
    user). Every read pair that step 6 did not credit therefore enters the step-8 pool. The
    simulated read pool (every simulated pair except the ~1% marked credited) is built by the
    same rule, so the gating kind (read pairs, A5) is the production read pool.
  * The simulated fragments keep A5's treatment. They stay in the pool, are clustered with
    the reads and are reported per kind, and no gating statistic counts them. Production's
    step-8 contigs are the contigs >= 1 kb that do not resolve in step 7, a population this
    simulation does not model.

## 3. Running

From `~/Documents/prFBA` with `PY=~/Documents/py_venv/bin/python` and
`SIM="$PY -m mag_pipeline.validation.cluster_sim.sim"`:

    $SIM prepare --work W [--pilot [--n-groups 1]] [--plan-only]
    $SIM preregister                  # sign-off (A6, A7); run 2026-12-04 7:01 AM CST
    $SIM cluster --work W --threads 4 --split-index 4G [--build] [--redo STAGE] [--rule RULE]
    $SIM score   --work W [--allow-truth-mismatch]
    # poplar variant: mapping on poplar, the rest on FM
    $SIM cluster --work W --stop-after pool ; $SIM poplar-jobs --work W ; bash W/poplar/<job>.sh
    (fetch) ; $SIM cluster --work W --from-poplar ; $SIM score --work W
    # pilot-only checks
    $SIM check-split --work W ; $SIM emulate-poplar --work W
    # tuning study (A7 (ii), TUNING.md); run_tune_fm.sh runs the first three for I = 1, 2, 3
    $SIM prepare --work work/tuneI --tune I [--plan-only]   # harness pilot: --tune I --pilot
    $SIM cluster --work work/tuneI --stop-after ani --threads 8 --split-index 4G
    $SIM tune    --work work/tuneI [--seeds 1729,...] [--rules ...] [--threads 8] [--redo]
    $SIM tune-select --works work/tune1 work/tune2 work/tune3 --out TUNE_DECISION.json

`cluster` calls `mag_pipeline.cluster.run` (the production code). Everything is written under W,
and `--build` fetches genomes into `W/cache/genomes`. `--rule` defaults to
`cluster.DEFAULT_RULE`, and with `--stop-after ani` to `nbhd-pre-85`: the ani stage runs only
for the nbhd rules, and one skani table serves them all. To recluster a run under another rule,
add `--redo cluster`; without it the run is refused before the ani stage, so before skani runs
(`--stop-after ani` skips that check: it stops before the cluster stage). A stored ani stage
whose settings changed (skani's version, the top-hit genomes or their files) is refused first,
with `--redo ani` as the hint. `--redo ani` (or an earlier stage) runs skani again; the table
cache in `clusters/work/ani/` is not read then. A non-pilot `prepare` refuses unless
`PREREGISTRATION.json` exists and matches (A6), and so do the full-run launchers
`run_full_poplar.sh` (recommended) and `run_full_fm.sh` (section 6). Every `prepare` (plan-only
too) records the sha256 of README sections 1 and 2 in config.json or plan.json
(`readme_sections_sha256`), and `tune-select` records it in the decision.

`tune` runs on tune designs only. It needs the pool, map, tophits and ani stages, and it never
remaps. It loads the top hits and the ANI edges once and runs every rule x seed (refset once)
with cluster.py's `cluster_tophits` and `consensus_with_status`, as `cluster --no-build` would.
Each run writes clusters.tsv, fragment_clusters.parquet and a summary.json to
`W/tune/<rule>/<seed>/`, and is scored there by score.py (score.json, REPORT.md), never
recorded. `W/tune/results.json` (plus results.tsv and cells.tsv) holds every run's metrics,
source cells and timings, with the sha256 of TUNING.md, tune.py and config.json. A run whose
fingerprint is unchanged is reused. A run's summary.json carries its own seed (`settings.seed`
and `rule.constants.seed`; production uses 1729). A refusal inside a run (score.py raises
SystemExit) is recorded as a failed run; a truth-size mismatch, which would fail every run, is
refused once before the grid. `tune-select` applies TUNING.md section 4 (tune.py). On
pilot results it writes only inside the pilot's work directory, and the decision is marked
`pilot: true` and is never bindable. In the harness pilot (`work/tune_pilot`, 2026-12-03
7:57-8:03 PM CST), each production rerun (`cluster --rule R --redo cluster`) reproduced the
harness's seed-1729 run of R. clusters.tsv was byte-identical and fragment_clusters.parquet
equal for genome, nbhd-pre-85, nbhd-post-85, cohit and refset, and score.json was identical
for genome.

Code freeze of the tuning study (enforced since the W6c-A review, 2026-12-03 about 10:15 PM
CST, before any real tune design was prepared; TUNING.md section 4 lists fewer input refusals
than tune.py makes, and its section 8 (Amendment 1) records them; section 2 of this README lists
fewer refusals of `sim preregister`):
* `prepare --tune` stamps tune.py's sha256 into config.json beside TUNING.md's. `sim tune` and
  `tune-select` refuse a design prepared under another tune.py or TUNING.md, or before tune.py
  was stamped (`work/tune_pilot`, prepared at 7:57 PM CST, is such a design): it is void.
* `sim tune` records the code it runs in results.json `code`: cluster.py (as is, and up to its
  `DEFAULT_RULE` line), sim.py, score.py and the length study's scorer.py. `tune-select`
  refuses unless the three designs record the same code and it is the current code (cluster.py
  compared up to its `DEFAULT_RULE` line); the decision records it.
* `sim preregister` refuses unless the current code is the decision's, cluster.py compared up
  to its `DEFAULT_RULE` line. So between `prepare --tune` and the sign-off only that line may
  change (TUNING.md section 6); any other edit of cluster.py, sim.py, score.py, scorer.py,
  tune.py or TUNING.md means tuning again (`sim tune` recomputes every run; a tune.py or
  TUNING.md edit means preparing the designs again).

Tests: `$PY -m pytest -q mag_pipeline/tests/test_cluster.py` (82 tests, about 30 s with
OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=4; three of them read work/pilot and
work/pilot2 read-only and skip without them) and
`$PY -m pytest -q mag_pipeline/tests/test_cluster_tune.py` (34 tests, about 25 s; the scorer
tests copy work/pilot2 and skip without it; `CLUSTER_TUNE_REAL=1` adds the real-panel
disjointness check, about 1.5 min and 2.8 GB; without it 33 pass and 1 is skipped).

## 4. Fidelity checks (2026-12-03, US Central)

* **sr secondaries.** minimap2 2.28's `-x sr` sets `--secondary=no`. A probe with 4 genomes at
  1-5% divergence gave one PAF row per mate without `--secondary=yes`, and 3-4 rows with it.
  Adjacent `/1` `/2` names are paired by the default `--frag=yes`. Reads are therefore mapped
  with `--secondary=yes --frag=no` and their mates are joined by name in `cluster.py`
  (`refdb.POPLAR_EXTRA['sr']` holds the same flags).
* **The -N 50 cap (cap rule `bound-2026-12-03`).** With `-N 50` a mate reports at most 51
  genomes, so a pair from a strain-dense or conserved region can show a top-hit set well under
  50 genomes while the full set exceeds 50. Real-minimap2 probes (unit tests, rng 7): 120
  strains at 2% (probe A) and a 7-copy element over 120 genomes (probe B) give 40 of 40 capped
  pairs each; without a rule all 40 are clustered on sets of median 21 and 12 genomes, while
  -N 1000 gives > 50. A fragment with a capped query is now uninformative when an upper bound
  on any other genome's score (the lowest kept AS where the genome is missing from a capped
  query, its reported score elsewhere) reaches 0.9 x best: 40 of 40 in A and B. A rule on
  distinct genomes alone misses probe B (0 of 60). It is a detector, not a guarantee: in a
  graded probe (120 strains at 0.5-12%, probe C) 70 capped pairs are kept, and 7 of them (10 of
  168 at two other seeds) lose about one genome of about 17 against -N 1000; all uncapped pairs
  match -N 1000. On the pilot it turned 2 of the 23 capped pairs (48662, 49361) uninformative;
  both have complete sets at -N 1000 (false positives of the bound).
* **Identity definition (fragsearch, 16:16 CST).** `fragsearch.aggregate_blocks` now defines
  identity as matches / aligned columns (gaps excluded) instead of PAF col10 / col11. Rerunning
  the pilot with the cap rule switched off (16:56) changed best_identity in 3,550 fragments,
  best_gid in 30 (ties), the order of 109 top-hit lists and the consensus order of 2 clusters.
  With the old identity emulated (16:53), clusters.tsv was byte-identical to the 14:49 pilot,
  the parquet table-equal and every top-hit array equal, so cluster.py's own changes alter
  nothing until the cap rule. Calibration is bound to fragsearch.py's sha256 (A6).
* **Cap rule on the pilot (17:00).** Removing the 2 pairs (of 24,706 informative fragments)
  changed the k-means subsample: k 27 -> 28, full silhouette 0.794 -> 0.905, ARI 0.508 -> 0.633;
  9,600 fragments changed cluster (ARI 0.839 between the two partitions). The silhouette curve
  is noisy (k 26: 0.443, k 27: 0.887, k 28: 0.923), so k is sensitive to small changes.
* **Split vs one index (pilot reads, `check-split`).** Of 34,389 read queries, 34,330 have
  identical PAF rows. 59 differ: the split run (`-I 200M`, 2 parts) wrote 92,712 rows and the
  one-index run 92,671. The cause is unconfirmed. fragsearch's docstring says that with
  `--split-prefix`, which both runs pass, results do not depend on `-I`; this is raised for the
  fragsearch owner. Top-hit sets are equal for 49,532 of 49,542 pairs, and statuses for all
  (14:22, before the cap rule).
* **Import route (poplar variant, `emulate-poplar`; 14:50, rerun 17:01-17:06).** The
  `refdb.poplar_script` job bodies for the pilot queries were run locally: the same awk target
  stream, flags, `-I 200M` partition and cg/cs/MD stripping, and the job's `targets.json`.
  `cluster --from-poplar --redo map --build` reproduced the local pilot's `clusters.tsv` and
  `fragment_clusters.parquet` exactly. On import (`cluster.paf_import_record`,
  `bind_import_targets`) the CMD line's preset, flags, `-N` and `--split-prefix` are checked,
  as are minimap2's version; that the last run in `minimap2.log` mapped exactly the pool's
  query count (logged once per index part plus once in the merge: 297,252 = 99,084 x 3 for the
  reads, 5,811 = 1,937 x 3 for the contigs, 2 parts); that the PAF is bound to this run's
  targets (the job's `targets.json`: same targets digest and gid order; else a `targets.tsv`
  listing beside the PAF; else refused); that the job mapped the same query (`done.json`
  query_sha256 against the local pool query); query order and lengths; and that every hit
  genome is in `targets.txt`. Unit-tested refusals: wrong preset, a missing flag, another `-N`,
  no `--split-prefix`, a mapped-count mismatch, no log, no target record, a listing or
  `targets.json` of other targets, another job query, a hit genome outside the target list, a
  contig length mismatch, mates not adding up to the pair, and resuming without the imports.
  Not unit-tested: a minimap2 version mismatch, and `--from-poplar`'s local sha256 and
  `done.json` refusals.
* **Production CLI and refdb (14:52).** `python -m mag_pipeline cluster --targets-list
  <109 gids>` on a copy of the pilot run resolved the gids through `refdb.targets` and the
  labels through `refdb.lineage`: all 55 consensus genomes have `panel_truth` lineages, and none
  is `missing`. Its outputs equal the sim path's (statuses aside; that run did not build).
* **Real reads (15:00).** On the stand-in's real FASTQs, whose mates share the name
  `SRR5210211.87 87 length=151`, `extract_pairs` passed the mate-name check and wrote the 50
  lowest pooled pairs (mates 86-150 bp, trimmed). For 200 ordinals whose step-6 PAF query
  lengths are not 150/151, the mates extracted at the same ordinal have the same lengths
  (200 of 200); an off-by-one control agrees for 1 of 199. So `read_ordinal` is the raw 0-based
  pair ordinal of reads1/reads2, as recruit.py's extraction writes it (`@<i>`).
* **Genome ids.** For all 11,982 `refdb.manifest()` rows (panel, sludge and cache) the file stem
  equals the gid. `map_fragments` renames records with the stem, and the poplar job's awk
  renames with the manifest gid, so the hard target check (stem set) holds for sludge
  headers such as `>NZ_AFHU01000094`.
* **Real step-6 tables (14:52).** `build_pool` ran on copies of the recruit_holdout stand-in run
  (R2A_B_H2O, read-only source) with `--without-step7`, without reads. It resolved the 49,714
  non-credited contigs (128.1 Mbp) of 50,455 rows from the real assembly by original id, with
  matching lengths, in 3 s at 0.15 GB peak. All rows are at least 1 kb and named
  `R2A_B_H2O__unbinned|...`. The pyarrow read filter read the real read table: 100,000 rows,
  764 RECRUITED, 99,236 pooled. No real `fragments/routing.tsv` exists yet, so the step-7 join
  (original id, routes `own_genome` / `pool`, step-7-only rows) is checked only against
  fragments.py's code and the unit tests; a step 7 that did not route its whole pool (pilot
  summary, sampled pool, missing routing rows) is refused unless `--allow-partial-step7`.
* **Regression.** After the pool rewrite and the routing-mirror fix (14:45-14:49) the pilot
  reproduced `clusters.tsv` byte for byte. After A1 and A2 (17:34), the unchanged pilot design
  was prepared again (`work/pilot_regress`): `targets.txt`, the truth tables, both FASTQs, the
  fragments and `routing.tsv` are byte-identical to `work/pilot`; `sources.tsv` differs only in
  the role label; the excluded (source, genome) pairs are identical (6 rows gain the
  `ani95_rev` reason). Clustered again (17:39), it equals `work/pilot`'s `clusters.tsv`
  (build status aside) and `fragment_clusters.parquet`.
* **Silhouette.** The exact cosine silhouette computed from cluster sums equals sklearn's
  (unit test).
* **Scorer reuse.** Cells use the length study's `scorer.score_selection`
  (`score_genecap.score_one`, PGFam panel index) and `paired_stats` with B, seed, margin and
  min_pairs passed from the criterion, and the V4 `exclude_0.987` cells, both read from
  config.json's stamped paths with their sha256 checked.
* **Exclusion.** It is physical (A1), with targets = candidates minus the union (asserted
  disjoint; the fast per-candidate exclusion used while choosing sources is asserted equal to
  the written table for every source). An import is refused if any hit genome lies outside the
  target list.

## 5. Pilot (2026-12-03; first run 14:46-14:49, current code 17:00, re-scored 17:45)

Setup: 8 sources over 8 phyla (one isolated by design, 28227.8 with no 80-95% neighbour),
50,000 pairs and 2,000 fragments. Targets: 109 genomes, 0.388 Gbp; 14 excluded. Run with
4 threads and `-I 200M` parts.

Time and memory (peak RSS is GNU time's per-process maximum; minimap2 and Python run
concurrently, so the machine-level peak of `cluster` is about 3-3.5 GB):
* `prepare` 59-70 s, 2.86 GB.
* `cluster` 182-227 s on a loaded FM, 2.55 GB: minimap2 2.0-2.5 GB per 0.2-Gbp part.
* `score` 8 s, 0.24 GB.
* Building the cluster genomes: about 25 s, after fetching them from BV-BRC into
  `W/cache/genomes` (PATRIC annotation; provenance carries the `cluster` block and
  `uncalibrated`); builds go one key at a time with `progress.json` (resumable).

Current code (cap rule on, today's identity), `work/pilot`:

| measure | value |
|---|---|
| pool / clustered | 51,479 / 24,704 (contigs 1,479 of 1,937 = 0.764; pairs 23,225 of 49,542 = 0.469) |
| no_hit / uninformative / capped | 26,773 (458 contigs, 26,315 pairs) / 2 pairs (cap rule) / 23 pairs, 21 kept |
| k0 / k / silhouette (subsample, full) | 28 / 28 / 0.923, 0.905 |
| clusters | 26, all built (23 genus, 3 species tier) |
| ARI, read pairs (C3) / all kinds | 0.634 / 0.633 |
| purity of clusters with a consensus, read pairs (C2) / all kinds | 0.996 / 0.995 |
| completeness, read pairs (fragment-weighted / macro) | 0.618 / 0.622 |
| C1 as declared at 14:07 (all sources, n = 8) | cluster 0.713 vs V4 0.658, mean diff +0.055, 95% CI [-0.150, +0.236]: not `holds` |
| amended C1 (related stratum: 7 sources, from `work/pilot_regress`, same clustering) | n 7, 0.798 vs 0.657, +0.140 [+0.017, +0.272]: not estimable (n < 20) |
| cluster-level cells | 26 ok, mean F1 0.788 |
| tiers (A4) | species 3, all wrong by construction; genus 23, of which 16 have every reference in the source's genus |
| diagnostic: identical consensus sets merged | 1 group (clusters 5 and 23): ARI 0.634, completeness 0.619 |

| gid | phylum | pool | clustered | rep cluster | tier | share | purity | F1 (14:07 rule) | V4 F1 | amended rule |
|---|---|---|---|---|---|---|---|---|---|---|
| 1076443.3 | Actinomycetota | 339 | 231 | 19 | genus | 0.788 | 0.978 | 0.746 | 0.810 | ok |
| 1232575.7 | Pseudomonadota | 3500 | 2644 | 3 | species | 0.766 | 1.000 | 0.822 | 0.405 | ok |
| 1608213.4 | Cyanobacteriota | 577 | 372 | 21 | genus | 0.452 | 1.000 | 0.734 | 0.366 | ok |
| 2735747.3 | Campylobacterota | 1006 | 909 | 10 | species | 0.403 | 1.000 | 0.837 | 0.636 | ok |
| 28227.8 | Mycoplasmatota | 2403 | 20 | 17 | genus | 0.950 | 0.095 | 0.131 | 0.665 | not_majority |
| 3061276.3 | Bacteroidota | 15058 | 9146 | 0 | genus | 0.821 | 1.000 | 0.834 | 0.856 | ok |
| 647910.7 | Bacillota | 11669 | 4242 | 4 | genus | 0.301 | 0.999 | 0.767 | 0.731 | ok |
| 671145.9 | Methanobacteriota | 16927 | 7140 | 1 | genus | 0.516 | 1.000 | 0.832 | 0.797 | ok |

**Confusable variant (`prepare --pilot --n-groups 1`, `work/pilot2`, 17:40-17:44).** The 8
pilot sources plus one group: Mesoplasma entomophilum 2149.3, M. florum 2151.16 and
M. tabanidae 219745.3, sharing the relatives 324078.3 and 81459.3 among 111 targets
(0.390 Gbp, 17 excluded). k0 31, k 58 (grid 16-62; the silhouette rose almost monotonically
to 0.910), read-pair ARI 0.321, purity 0.909. The three Mesoplasma read sets merged into one
cluster (47%, 35% and 18% of it; lead shares 1.0, 0 and 0): the group is not separated
(within-group purity 0.487, ARI -0.029). Under the 14:07 rule the two minority members answer
with F1 0.892 and 0.799 from the merged genus-level consensus and count as successes; under A3
none of the three answers, and C4 reports the merge. 2735747.3's read pairs spread over 18
species-tier clusters (share 0.144), so 22 of 58 consensus clusters are species tier, all wrong
by construction. Related stratum: 10 sources, 7 pairs, +0.140 [+0.017, +0.272] (n < 20); these
equal `work/pilot_regress`'s numbers because the 7 base sources' representative consensus sets
are the same sets in both runs (two in another order).

**What pilot2 already says about the full run.** Its group is the full plan's g2 (the same
three Mesoplasma species), and it merged. With all 8 groups evaluable, C4 needs 7 of 8
separated, and pilot2's read-pair ARI (0.321) is below C3's 0.50. On pilot evidence the amended
criterion may therefore fail through over-splitting (k near 2 k0) and merged relatives.
Both were changed before the sign-off: A7 (i) made C4 a reported diagnostic, and A7 (ii) had the
k rule re-chosen on tune designs (`nbhd-pre-85`, TUNE_DECISION.json, 2026-12-04 6:59 AM CST);
neither the thresholds nor the groups were changed after this pilot.

**Harness pilot of the tuning study (`prepare --tune 1 --pilot`, `work/tune_pilot`, 2026-12-03
7:57-8:03 PM CST; correctness only, never an input of the rule choice; its result prompted
Amendment 1, TUNING.md section 8).**
* *Design.* 11 sources over 6 phyla (seed key `clustersim-v1|tune|1|pilot`). The related
  stratum has 8 sources, 6 of them V4 ok, and there is 1 valid group. There are 122 targets
  (0.400 Gbp: 28 relatives and 94 sampled; 19 excluded), 50,000 pairs and 500 fragments.
* *Pool and top hits.* The pool holds 488 contigs and 49,491 read pairs; 4,579 pairs (9.3%)
  are clustered. The dominant source, 29360.16 (78% of the pairs), is a base source with no
  relative among the targets.
* *Time and memory.* `cluster --stop-after ani` took 34 s at 2.4 GB (minimap2 2.3 GB per
  0.2-Gbp part; skani triangle 81 genomes, 0.6 s, 0.14 GB). `tune --seeds 1729,1730` made 13
  runs in 75 s at 0.28 GB: 0.9-9.5 s per run.
* *Reproduction.* The seed-1729 runs of genome, nbhd-pre-85, nbhd-post-85, cohit and refset
  reproduce production `cluster --rule R --redo cluster` (section 3: clusters.tsv
  byte-identical, fragment_clusters.parquet equal; score.json compared for genome only).
  nbhd-pre-90 and nbhd-pre-80 were not compared, and the seed-1730 runs cannot be: production
  has no seed option.
* *Pilot decision.* `tune-select` wrote `tune/decision_PILOT.json` (`pilot: true`, not
  bindable). It chose refset: with 4-5 answering related sources, every nbhd and cohit rule had
  a pooled C1 more than 0.02 below genome's. Pooled C1 is a mean over the sources that answer
  under each rule, and nbhd-pre-80 and nbhd-pre-90 answered for one source more than genome.
  This prompted Amendment 1 (TUNING.md section 8, applied from 10:44 PM CST, before tune1, tune2
  or tune3 was prepared): the gate now pairs each rule with genome over the sources both
  answer. On this pilot the eligible rules (genome, refset) and the choice (refset) are the
  same under both gates; nbhd-pre-90 and nbhd-pre-80 move from -0.0454 (pooled) to -0.0226
  (paired), and nbhd-pre-85, nbhd-post-85 (-0.0226) and cohit (-0.0361) are unchanged.
  nbhd-pre-80 had the pilot's highest mean C3 (0.948) and would have been chosen had it passed
  the -0.02 line. The paired values were known before the amendment was decided (TUNING.md
  section 8).

The pilot is a correctness check; the criterion applies only to the full run. Behaviours to
watch in the full run:
* **Fragmentation and k.** k0 counts best-hit genomes, and a source's reads split their best
  hit among its relatives, so k0 exceeds the number of organisms, and silhouette can pick k
  near 2 k0 (pilot2: 58), which splits sources further (completeness 0.51-0.62). This is rule
  `genome`; the full run uses `nbhd-pre-85`, whose k0 counts reference neighbourhoods (genomes
  joined at skani ANI >= 85% with max AF >= 15%) holding the best hit of >= 10 informative
  fragments, so best hits split among relatives joined in one neighbourhood count once.
* **Stray answers.** A source with no relative leaves a few fragments in another organism's
  cluster (28227.8: 20 of 2,403, 9.5% of the cluster). A3 no longer counts these as answers.
* **Merged relatives.** Related species can share one cluster; C4 measures it.

## 6. Full run (signed off 2026-12-04 7:01 AM CST; run on FM 7:20-8:02 AM CST: PASS)

Plan (`prepare --plan-only`, 17:45 CST; 63 s, 2.74 GB; `work/full_plan_a2`):
* Sources: 120 over 26 phyla: base 60 (identical to the 14:53 plan), confusable 20 in 8 valid
  groups (Floridanema, Mesoplasma, Vulcanisaeta, Caldicellulosiruptor, Fibrobacter, Parvimonas,
  Nitrosopumilus, Eggerthella), related 40.
* Related stratum: 76 sources (16 base, 20 confusable, 40 related), 61 with a V4 `ok` cell,
  820,671 pairs. The 44 sources without a relative (all base) carry 52% of the pairs.
* Targets: 9,633 genomes, 32.00 Gbp (364 excluded; reasons 120 self, 251 ani95, 252
  ani95_rev), so 8 index parts of at most 4 Gbp per preset.
* Reads: 2,000,000 pairs (largest source 481,298, smallest 199) and 20,000 fragments.

The confusable groups' nearest targets (A7 (i)) are in `work/full_plan_a7/groups_nearest.tsv`
(the same plan, recomputed 7:52 PM CST). The full run clusters with the rule chosen under A7 (ii)
(`cluster.DEFAULT_RULE`, switched to `nbhd-pre-85` on 2026-12-04 at 7:00 AM CST; the launchers
pass no `--rule`).

`sim preregister` wrote `PREREGISTRATION.json` (the sign-off of A1-A7 and of this design) on
2026-12-04 at 7:01 AM CST; the full run started after it (7:20 AM CST) and passed (8:02 AM
CST); `prepare` checks the design, inputs, code and README sections 1-2against it. All time, RAM and disk figures below are extrapolations from the pilot and from
`refdb.MAP_RESOURCES`, not measurements at full scale.

* **`run_full_poplar.sh` (recommended).**
  * Stage `a` is an FM unit: prepare plus `cluster --stop-after pool`, about 5-10 min and up to
    8 GB (`MemoryMax=24G`).
  * Stage `b` writes and starts two `refdb.poplar_script` jobs (reads sr, contigs map-ont;
    32 threads each, `-I 4G`, nice, tmux).
    * The first launcher rsyncs about 32 GB of panel FASTAs to `/scratch1/afreiburger/magp_refdb`
      once.
    * Each job does 8 index builds plus mapping, about 1-2 h, at about 30-35 GB.
    * Scratch also holds about 5-25 GB of split temp and 1-6 GB of PAFs.
  * `status` reports the two jobs.
  * Stage `c` fetches the PAFs with their `targets.json` and `done.json`, then runs an FM unit
    (`cluster --from-poplar`, then `score`): about 20-60 min, up to 8 GB (`MemoryMax=24G`).
* **`run_full_fm.sh`.** One systemd unit (nice, `LimitNOFILE=1048576`, `MemoryMax=48G`) that
  runs prepare, cluster (`-I 4G`, 8 threads) and score.
  * Mapping makes 16 index builds and takes about 1.5-3 h on a loaded FM.
  * Peak is about 30-35 GB per 4-Gbp part (0.4 + 7.2 GB per Gbp, `refdb.MAP_RESOURCES`).
  * Split temp needs about 5-25 GB under W.
  * It refuses unless 88 GB are available (MemoryMax plus the 40 GB FM keeps free), checked at
    launch and again before mapping. FM showed 72-117 GB available on 2026-12-03 afternoon, so
    it may refuse; that is why poplar is recommended. The full run of 2026-12-04 used this
    launcher (7:20 AM CST; 121 GB available before mapping contigs at 7:23 AM CST).

Both variants write `W/score.json` and `W/REPORT.md` (W = `work/full`) and append the verdict
to `VERDICTS.jsonl`. Only a passing full run that matches the record writes
`CALIBRATION.json`.

**Result (2026-12-04).** `run_full_fm.sh` ran 7:20-8:02 AM CST (contigs mapped 7:23-7:35, reads
7:35-7:51; 2,342 s of pipeline time in all) and passed criterion version 3: C1 +0.175 (95% CI
0.127 to 0.227, n 47), C2 purity 0.873, C3 ARI 0.723; C4, reported, 0 of 8 groups separated.
Version 2 (C4 gating) and the criterion as first declared (C1 over all sources: −0.018, n 102)
do not pass; both are reported (`score.json` `verdicts`). It wrote `CALIBRATION.json` at
8:02:04 AM CST. For readers of production output: 2,203 clusters (1,913 genome-eligible, 290
too small) from 120 sources; the 1,913 are led by 95 sources (median 6, up to 374); tier labels
species 850 (wrong by construction), genus right for 454 of 1,063. `work/full/REPORT.md` has the
per-source table.

## 7. Caveats for reading the full run

* **k selection.** Silhouette over [k0/2, 2 k0] is noisy and can prefer large k (section 5);
  over-splitting lowers ARI and completeness without merging organisms. C3 can therefore fail
  on fragmentation alone; C4 and the per-source shares tell the two apart.
* **The -N 50 residual.** The cap rule flags truncated top-hit sets that the bound detects; a
  kept capped pair can still miss about one genome of a strain-dense set (7 of 70 and 10 of 168
  in probes). The full run reports `capped`, `cap_uninformative` and `capped_kept` per kind.
* **Tiers.** Not certified (A4); the full run's `tier_calibration` shows how far the labels
  are off (pilot: all 3 species tiers wrong by construction, genus 16 of 23 right).
* **Isolated sources.** They are reported (population view, `not_related`), never gating.
* **Fragment lengths (A5).** Simulated fragments run from 300 to 2,000 bp and stay in the pool;
  no gating statistic counts them.
* **Read/contig overlap.** Production read pairs that assembled into unbinned contigs are in
  the step-6 read table, so they enter the pool beside their contig. This includes contigs
  that step 7 gave their own genome. The simulation draws reads and fragments independently,
  so this overlap is not simulated.
* **Input drift.** The record binds the length study's scorer.py and study.py and the inputs;
  a change to any of them after the sign-off makes `prepare` refuse until the design is
  re-registered (`--supersede`, history kept).

## 8. Revision record of sections 1 and 2

The pre-registration hashes the text of sections 1 and 2 (`prereg.readme_sections`). Their
sha256 at each recorded point, US Central time:

| when (2026-12-03 unless dated) | section 1 | section 2 | note |
|---|---|---|---|
| 10:22 PM CST | `1bc723fbbe229f58` | `c24b43133164b206` | after the 8:17 PM revision of A7 (section 2); unchanged by the W6c-A review edits (sections 3, 5 and 8 only) |
| 10:47 PM CST | `1bc723fbbe229f58` | `502fd6f5424c3462` | Amendment 1 (TUNING.md section 8): A7 (ii)'s eligibility sentence names the paired C1 gate; section 1 unchanged |
| 2026-12-04 12:58 AM CST | `1bc723fbbe229f58` | `22be7da3f9dd8556` | review edits of Amendment 1 (TUNING.md section 8, last bullet): section 2's heading and the A7 note name the 10:47 PM CST revision; no term changed; section 1 unchanged |
| 2026-12-04 7:00 AM CST | `1bc723fbbe229f58` | `01a2093ec88349d5` | A7 (ii)'s 'Chosen rule' line names `nbhd-pre-85` (TUNE_DECISION.json, 6:59 AM CST); nothing else changed (with the placeholder restored, section 2 hashes to `22be7da3f9dd8556`); PREREGISTRATION.json (7:01 AM CST) and work/full/config.json (7:21 AM CST) record these hashes |

No copy or hash of section 2 at 7:54 PM CST (A7 as first written) exists, so the A7 note's
statement that the 8:07 and 8:17 PM revisions changed no term cannot be checked against it.
From now on every `prepare` (config.json or plan.json) and every tune decision records both
hashes (`readme_sections_sha256`); a dated row is added here when either changes.
