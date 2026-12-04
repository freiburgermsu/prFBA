# Tuning study: the step-8 clustering rule (cluster_sim, steps 8-9)

**Written 2026-12-03 at 7:33 PM CST** (W6c-A2), before any tuning design was prepared and before
any tuning result existed. Revised once at 7:51 PM CST, still before any `sim prepare --tune`
had run: section 1 now names the function the harness calls (`cluster_tophits`, which
`cluster_with_rule` wraps). Nothing here may change once the first `sim prepare --tune` has run, with one dated
deviation: Amendment 1 (section 8), which makes the C1 gate of section 4 paired. The reviews of
Amendment 1 led to one dated set of edits, made in two steps (section 8, last bullet); they
correct and complete the text and change no term of the rule.
`tune.py` implements section 4 with the constants listed there. `sim prepare --tune` refuses to
run without this file and stamps its sha256 into config.json; `sim tune` stamps the sha256 of
this file and of tune.py into results.json; `sim tune-select` refuses results stamped with other
hashes and records both hashes and every results.json's sha256 in its decision. Clauses marked
**[completion]** were added by W6c-A2 to the orchestrator's specification so that tune.py has
exactly one reading; they are listed again in section 7.

Why a rule is chosen at all: DESIGN.md section 9, note "Why the k rule is being re-chosen"
(2026-12-03 CST). The candidates' definitions and constants are W6c-A1's (cluster.py, RULES);
this study only chooses among them and never changes them.

## 1. Candidates

The 7 rules of `cluster.RULES`, in this order (the order breaks ties, section 4):

    genome, nbhd-pre-90, nbhd-pre-85, nbhd-pre-80, nbhd-post-85, cohit, refset

* Every k-means rule (all but `refset`) runs once per seed: **seeds 1729, 1730, 1731, 1732,
  1733**, `cluster.cluster_with_rule(th, rule, seed=seed, ani_edges=E)`. The harness calls
  `cluster.cluster_tophits`, which that function wraps, so that it keeps the per-fragment
  silhouettes that clusters.tsv reports. The labels are the same.
* `refset` is deterministic: **one run per design, with seed 1729** (which it ignores), written
  under `W/tune/refset/1729/`. **[completion]** Its mean over seeds is that run's value.
* Step 9 is the same for every run: `cluster.consensus_with_status` (status as with
  `--no-build`: a `not_built` cluster has a consensus genome, as in score.py).
* Each run starts from the same top-hit arrays and ANI edges of its design (no remapping).

## 2. Designs: tune1, tune2, tune3 (`sim prepare --work W --tune I`, I = 1, 2, 3)

* Seed key `clustersim-v1|tune|I`. The strata machinery of the full design (`Selector`,
  `choose_full_sources`, `choose_groups`, `choose_related`; sim.STRATA unchanged), scaled to:
  * base 20;
  * confusable 3 groups;
  * related 12.
* **Ineligible as tuning sources**:
  * every source of the full plan;
  * every genome in the full plan's exclusion union;
  * every relative the full plan protects (`Selector.protected` after its last pick);
  * every source of the tune designs before I, so the designs are disjoint.
  * The full plan is recomputed deterministically from sim.py's constants (`SEED_KEY`, `FULL`,
    `STRATA`, default inputs). No stored plan is read. `--seed-key` and size overrides are
    refused with `--tune`.
* **Targets**:
  * Start from the candidate targets (panel genomes with a `contig_counts` size) minus this
    design's exclusion union.
  * Keep every relative of this design's sources (80 <= ANI < 95, AF_query >= 15; the
    sources' `hits_n500` c100 rows).
  * Add a phylum-stratified sample of the other remaining candidates, up to
    TUNE_TARGET_GBP = 6.0 Gbp in total.
  * **[completion]** The sample is `study.stratified_sample(others, phylum, n,
    'clustersim-v1|tune|I|targets')` with the largest n whose total (relatives plus sample)
    is <= 6.0 Gbp. If the relatives alone exceed 6.0 Gbp, all of them are kept, there is no
    sample, and config.json says so.
* **Reads**: 300,000 read pairs and 3,000 fragments, with the same simulator and the same
  abundance model (LogNormal(0, 1.5), seeded by the design's key).
* **Mapping and ANI**:
  * `sim cluster --work W --stop-after ani --rule nbhd-pre-85` runs the production code
    (`cluster.run`) through pool, map, tophits and ani. The ani stage is the same for every
    nbhd rule.
  * Then `sim tune --work W` runs the grid.
* **Records**: config.json records:
  * `design_kind: tune` and I;
  * the counts of genomes made ineligible by the full plan and by earlier tune designs;
  * this file's sha256;
  * each confusable group's nearest-target table, also written to groups_nearest.tsv.
* **Guards**:
  * Tune designs need no PREREGISTRATION.json.
  * They can never write CALIBRATION.json or VERDICTS.jsonl (enforced in score.py).
* **Pilot variant**, `--tune I --pilot` **[completion]**:
  * Correctness of the harness only; never an input of section 4.
  * Seed key `clustersim-v1|tune|I|pilot`.
  * Base 6, groups 1, related 3, sources <= 6 Mbp each.
  * Targets <= 0.4 Gbp: the groups' shared relatives first, then the sources' relatives
    round-robin by ANI rank, then the stratified sample.
  * 50,000 pairs and 500 fragments.
  * Its results are labelled pilot; `tune-select` on them writes only inside the pilot's
    work directory, with `pilot: true`, and such a decision can never be bound.

## 3. Metrics per (design, rule, seed)

* Computed with score.py's code on the run's `clusters.tsv` and `fragment_clusters.parquet`,
  over read pairs (the gating kind of the amended criterion).
* **C1 cells** (related stratum; the related flag is fixed at prepare). For each related source
  whose V4 `exclude_0.987` outcome is `ok` with an F1:
  * whether it answers (A3: its representative cluster has a consensus genome, the cell is
    `ok`, and it holds > 0.5 of that cluster's clustered read pairs);
  * its cluster F1, its V4 F1 and the difference (cluster minus V4).
* **C2**: fragment-weighted purity of the clusters with a consensus genome.
* **C3**: adjusted Rand index over clustered read pairs.
* **C4** lead shares, per valid group: reported only.
* Also reported, never selecting:
  * completeness (fragment-weighted and macro);
  * n_clusters, k0, k, silhouette (subsample and full), n_neighbourhoods;
  * clustered fraction, cluster status counts;
  * per-design C1 paired stats and answer rates;
  * timings.

## 4. Selection rule (exact; `tune.py`, constants frozen)

Constants:

    RULE_ORDER = (genome, nbhd-pre-90, nbhd-pre-85, nbhd-pre-80, nbhd-post-85, cohit, refset)
    SEEDS = (1729, 1730, 1731, 1732, 1733); REFSET_SEEDS = (1729,); DESIGNS = (1, 2, 3)
    C2_MIN = 0.80; C1_DROP = 0.02; TIE = 0.01; EPS = 1e-9
    REFERENCE = genome; DETERMINISTIC = (refset,)   (listed since the review edits, section 8)
    C1_GATE = paired   (Amendment 1, section 8)

**Inputs** [completion]:
* The three designs' `W/tune/results.json`.
* `tune-select` refuses unless all of these hold:
  * the designs are exactly 1, 2 and 3, each once, none a pilot;
  * every run of the grid is present with status `ok` (k-means rules x SEEDS, refset x
    REFSET_SEEDS);
  * every results.json carries the current sha256 of TUNING.md and tune.py.
* A run that failed must be rerun; it is never dropped.

**Steps**:

1. **Per rule r and design d**:
   * C2(r, d) = the mean over r's seeds of the run's C2;
   * C3(r, d) = the mean over r's seeds of the run's C3.
   * **[completion]** A run whose C2 or C3 is undefined (no clustered read pair in a cluster
     with a consensus genome, or no clustered read pair at all) makes that mean undefined.
2. **Pooled C1(r)**:
   * The cells are the (d, s) such that:
     * s is in design d's related stratum;
     * s's V4 outcome is `ok` with an F1;
     * s answers under r at one or more of r's seeds in d.
   * cell(d, s) = the mean, over the seeds at which s answers, of (cluster F1 minus V4 F1).
   * Pooled C1(r) = the unweighted mean of all cells of the three designs.
   * **[completion]** It is undefined when r has no cell.
2a. **Paired C1(r)** (Amendment 1, section 8):
   * The common cells of r are the cells (d, s) that both r and genome have.
   * Paired C1(r) = the unweighted mean over the common cells of cell_r(d, s) minus
     cell_genome(d, s). It is undefined when there is no common cell; genome's own is 0.
3. **Eligible(r)** when both hold:
   * C2(r, d) is defined and >= C2_MIN - EPS for every d;
   * paired C1(r) >= -C1_DROP - EPS, defined (Amendment 1, section 8). As first written
     this read 'pooled C1(r) >= pooled C1(genome) - C1_DROP - EPS, both defined'; that
     reading is still computed and reported beside the decision, never deciding.
   * **[completion]** When genome has no cell (pooled C1(genome) undefined), no rule is
     eligible.
4. **Choice**:
   * score(r) = the mean over d of C3(r, d).
   * **[completion]** An eligible rule whose score is undefined is not considered.
   * best = the highest score among eligible rules.
   * Rules with score >= best - TIE - EPS are tied, and the first of them in RULE_ORDER wins.
   * **[completion]** "Within 0.01" includes exactly 0.01, up to EPS.
5. **No eligible rule**: `genome` stays, and the decision says so.

**Decision JSON**:
* the choice and how it was reached;
* every rule's numbers beside it:
  * per-design C2 and C3, and the per-seed values;
  * pooled C1 with its number of cells, and the answer rate of the related V4-ok sources;
  * paired C1 with its number of common cells (Amendment 1);
  * eligibility with reasons, and score;
  * C4 and completeness, as diagnostics;
* what the section-4 gate as first written would choose (`unpaired_gate`), reported only
  (Amendment 1);
* the sha256 of TUNING.md, tune.py and every results.json;
* each design's config sha256.

## 5. Never used

* `work/pilot`, `work/pilot2`, `work/full_plan*` and any full-run data (full-plan sources,
  their exclusion union and protected relatives are only ineligible).
* The harness pilot (`work/tune_pilot`).

None of these chooses or tunes anything.

## 6. After the decision

* cluster.py's owner switches `DEFAULT_RULE` to the chosen rule (one line).
* The README's A7(ii) placeholder gets the rule's name.
* Then `sim preregister` (the sign-off), which binds `rule_binding(DEFAULT_RULE)` and this
  file's sha256. The full run uses the chosen rule.

## 7. Completions (W6c-A2), not in the orchestrator's specification

* refset's single run is seed 1729 in `W/tune/refset/1729/`.
* The target sample uses the largest n that fits 6.0 Gbp; relatives above the budget are all
  kept.
* The pilot variant is as defined in section 2.
* Inputs must be complete and hash-matched; failed runs are rerun, never dropped.
* An undefined C2 or C3 propagates to the mean.
* An undefined pooled C1 made a rule ineligible; an undefined genome reference makes every
  rule ineligible, so genome stays. Since Amendment 1 (section 8) the gate uses paired C1,
  and an undefined paired C1 (no common cell) makes a rule ineligible.
* EPS = 1e-9 on every comparison, so values exactly on a boundary pass. The comparisons are
  made in double precision (tune.py), so a value exactly at a boundary minus EPS may fall either
  way (added in the review edits, section 8).
* Pooled C1 weighs every cell equally, whatever its design.

There is no minimum number of cells for pooled C1, and no penalty for sources that do not
answer, as specified. Both counts are reported beside the choice. The same holds for paired
C1 (section 8).

## 8. Amendment 1: the C1 gate is paired (2026-12-03; decided about 8:30 PM CST, applied from 10:44 PM CST)

**A deviation from this file's freeze.** The header froze this file once the first `sim prepare
--tune` had run. That was at 7:54 PM CST: three `--plan-only` runs (7:54-7:56 PM CST, into
scratch work directories, with the live code) computed the plans of tune1, tune2 and tune3 and
so fixed their sources and targets. The harness pilot (`work/tune_pilot`) was prepared at
7:57:58 PM CST. Its 13 runs were run and scored from 7:58:42 to 7:59:57 PM CST (the first
results.json). At 8:01:19 PM CST results.json was rewritten, reusing them, and the pilot
decision was written (`tune/decision_PILOT.json`). This amendment was decided after that, by
the orchestrator, and applied before tune1, tune2 or tune3 was prepared: no reads, clustering
or tuning result of tune1-3 existed. The harness pilot's result prompted it, so it is also an
exception to section 2's pilot clause ("never an input of section 4") and to section 5 ("None
of these chooses or tunes anything"): the pilot chose nothing, but its result led to this
change of section 4. Its numbers are reported below in full for that reason.

* **Old rule (section 4, steps 2-3 as written at 7:33 PM CST).** A rule was eligible when its
  pooled C1 was at least genome's pooled C1 - 0.02, each pooled C1 being the mean over that
  rule's own answering cells.
* **Why it changed.** The two means are taken over different sets of sources. A rule that
  answers for a source genome leaves unanswered adds a cell that genome does not have, so its
  mean moves with how hard the added sources are, not with how good the genomes are that both
  rules make. A non-inferiority comparison has to be paired over the same sources. The harness
  pilot showed the property: nbhd-pre-90 and nbhd-pre-80 answered one source more than genome
  (2911618.4, +0.182), which lowered their pooled means.
* **New rule (section 4, step 2a and step 3).** The common cells of r are the cells (d, s) that
  both r and genome have. Paired C1(r) = the unweighted mean over the common cells of
  cell_r(d, s) - cell_genome(d, s); it is undefined when there is no common cell (genome's own
  paired C1 is 0 when it has a cell). r is eligible on C1 when paired C1(r) >= -C1_DROP - EPS.
  When genome has no cell, no rule is eligible and genome stays (as before).
* **Effect on the harness pilot** (2 seeds, 1729-1730; genome answered 4 sources; recomputed by
  the amended tune.py from `work/tune_pilot/tune/results.json`; never an input of tune-select):
  * nbhd-pre-90 and nbhd-pre-80: pooled +0.2733 on 5 cells against genome's +0.3187 on 4, a gap
    of -0.0454; paired -0.0226 on the 4 common cells (2138083.3: +0.258 vs +0.333; 2559572.3:
    +0.102 vs +0.117). The amendment moved them to 0.0026 below the -0.02 line.
  * nbhd-pre-85 and nbhd-post-85: the same 4 cells as genome, so pooled and paired agree, -0.0226.
  * cohit: -0.0361 under both. refset: 0 under both.
  * Eligible under both readings: genome and refset; refset is chosen under both.
  * Mean C3 (the score): nbhd-pre-80 0.9478, nbhd-post-85 0.8624, nbhd-pre-85 0.8615, cohit
    0.7896, nbhd-pre-90 0.7767, refset 0.4553, genome 0.3097. Had nbhd-pre-80 passed the -0.02
    line, it would have been chosen (no other rule within 0.01 of it).
* **What was known when it was decided** (added in the review edits). The paired values on the
  harness pilot were known before the decision. W6c-A2's report (returned 8:22 PM CST), which
  first raised the gate, noted that nbhd-pre-80 paired over the 4 common sources would still
  fail (0.296 < 0.2987). The orchestrator recomputed every rule's pooled and paired C1 from
  `work/tune_pilot/tune/results.json` at 8:24 PM CST (its session log). Its amendment plan,
  written at 8:26 PM CST, records the decision with that recomputation as its basis; the plan
  labels the recomputation 8:27 PM CST and the decision about 8:30 PM CST, the time this
  section's heading gives. Its notes (runs/ORCHESTRATOR_TODO.md, the entry headed 8:35 PM CST)
  record the result: the same eligible rules under both gates, so the change was
  outcome-neutral on the pilot. The case made for the amendment is the structural argument
  above and that no reads, clustering or tuning result of tune1-3 existed. But the pilot's
  result prompted it, and its numbers were seen in full before it was decided.
* **Unchanged.** The candidates, designs, seeds, metrics, C2_MIN, C1_DROP, TIE, EPS, the score
  (mean C3), the tie rule and the fallback. Pooled C1, its cells and the answer rates are still
  computed and reported beside the choice. tune.py gained one constant, C1_GATE = "paired",
  which every decision records in `constants`; section 4 lists it since the review edits.
* **What the paired gate does not see** (rewritten in the review edits; the synthetic cases have
  3 designs x 4 related sources, built as in tests/test_cluster_tune.py and run through the
  amended tune.py):
  * No gate counts answers, beyond paired C1's need for one common cell (without one it is
    undefined and the rule is not eligible). A source that only one of the two rules answers is
    not a common cell, so it does not enter paired C1.
  * C3 is the score, not a gate, and it can rank a rule with more answers lower. On the harness
    pilot nbhd-pre-90 answered 5 related sources (mean C3 0.777) and nbhd-pre-85 answered 4
    (0.861). C3 is an ARI over clustered read pairs, so large sources dominate it: in the
    pilot's genome run at seed 1729 one source held 65.8% of the 4,579 clustered read pairs.
    Moving a smaller answering source wholly into the largest other cluster (a lost answer)
    changed that run's ARI by -0.055, -0.027 and -0.015 for sources holding 5.0%, 2.4% and 1.3%
    of the pairs.
  * C2 is a gate, and it sees an answer lost by a merge. A source answers (section 3) when its
    representative cluster has a consensus genome, its cell is `ok` and it holds > 0.5 of that
    cluster's clustered read pairs. When the cluster has a consensus genome and the source holds
    no more than half of it, the cluster, which C2 counts, is impure: the three merges above
    lowered that run's C2 from 0.966 by 0.050, 0.009 and 0.011 (score.purity_of on the run's
    files). The pilot's 13 runs had C2 0.962-0.977, far above the 0.80 gate. An answer lost in
    the other ways makes no cluster of C2 impure: C2 does not count a cluster without a
    consensus genome (`too_small` or `abstained`), and a cell that is not `ok` is not part of C2.
  * The answer rates are reported only. They count a source as answered when it answers at one
    or more seeds. A source answered at fewer seeds is still a full common cell, valued on its
    answering seeds only; each cell's `n_seeds_answered` is in the decision. Synthetic case: a
    rule that answers every source at 1 of 5 seeds, and is worse than genome at that seed (+0.15
    vs +0.20), has paired C1 +0.15 (genome's cell is its 5-seed mean, 0.0) and answer rate 1.0;
    it is eligible and chosen.
  * The paired gate does not constrain a rule's mean over its own answering sources (pooled C1,
    reported). That mean is the statistic the full run's C1 tests against V4 (README section 2,
    C1 (amended)), whose only floor on the number of answering sources is n >= 20 and which has
    no reference rule. So the amendment newly admits a rule whose pooled C1 is far below
    genome's. Synthetic case: equal to genome on genome's sources, plus 2 extra answers per
    design at -0.6, gives paired 0.0 and pooled -0.30 (genome 0.0); it is eligible and chosen,
    and the gate as first written refused it.
  * The gate as first written shared the lost-answer blind spot and rewarded dropping hard
    sources. Synthetic cases, with genome at +0.10 on 2 easy and -0.20 on 2 hard sources per
    design (pooled -0.05): a rule equal to genome on the easy sources that drops the hard ones
    has pooled +0.10 and answer rate 0.5, and both gates admit and choose it (paired 0.0); so
    does a rule that answers 1 of genome's 12 sources (answer rate 0.083). A rule 0.05 worse
    than genome on the easy sources that drops the hard ones has pooled +0.05: the gate as first
    written admitted and chose it, and the paired gate refuses it (paired -0.05).
* **What governs.** The paired gate's choice is the decision (`chosen`) and sets `DEFAULT_RULE`;
  `sim preregister` binds `chosen` only (prereg.tuning_problems). The decision JSON also records
  what the section-4 gate as first written would choose (`unpaired_gate`: its eligible rules and
  choice), reported only, so the amendment's effect on the choice can be read off the decision
  itself. select() does not flag a difference between the two choices; when they differ, the
  orchestrator's report lists both (a manual step). On this amendment the user's only options
  are then to accept the paired choice or to reject Amendment 1. Rejecting it is a new dated
  amendment, made after seeing tune1-3's results with the unpaired choice in view. It changes
  this file and tune.py, so tune-select refuses every design prepared under the current files,
  and all three designs must be prepared and tuned again under the restored files. The unpaired
  choice can never be bound from designs prepared under the current files.
* **Why an amendment here and not for the read arm's verdict row** (kept as declared on
  2026-12-03 at 8:15 PM CST). The read arm's row is its confirmatory criterion. This rule only
  selects which candidate the pre-registered full run tests, and that run's criterion is
  unchanged.
* **Review A2's objection and the read arm's ground** (added in the review edits). Review A2 of
  the W6c work (8:22-8:50 PM CST) reviewed W6c-A2's report, whose open issue 1 asked for a
  decision on this gate. Its minor 3 objected: "Changing the gate now would tune the selection
  rule on the pilot's outcome." It recommended keeping this file as it was, or else a dated
  deviation saying that the harness pilot's outcome prompted it, with tune1-3 prepared under the
  new sha256. The review finished after the decision (about 8:30 PM CST) and before the
  amendment was applied (10:44 PM CST). The orchestrator applied it after reconciling the
  objection with an advisor (runs/ORCHESTRATOR_TODO.md, 10:20 PM CST entry). So the review's
  first recommendation was not followed and its fallback was: this section, and tune1-3 still
  to be prepared under the amended files. The read arm kept its declared verdict row (DESIGN.md
  section 8.3) because its pilot had shown both rows, so changing the row "was not allowed to
  depend on" the pilot. That ground applies here as well: the harness pilot had been seen, and
  the change moved its highest-C3 rule, nbhd-pre-80, from 0.0254 to 0.0026 below the -0.02 line.
  This amendment is therefore an exception to the standard the read arm kept at 8:15 PM CST.
  What was recorded for it is the bullet above (the rule selects the candidate; the full run's
  criterion is unchanged), that it was outcome-neutral on the pilot, and that the unpaired
  choice is reported beside the decision. None of these shows that the change is independent of
  the pilot's outcome.
* **Nothing else.** No minimum number of common cells and no answer-rate term were added.
* **Recorded here, not part of the amendment.** Since the W6c-A review (about 10:15 PM CST),
  `tune.check_inputs` makes two refusals that section 4's input list does not name: a design
  prepared under another tune.py (`prepare --tune` stamps tune.py beside this file), and results
  tuned with code that differs between the designs or from the current files (cluster.py up to
  its DEFAULT_RULE line, sim.py, score.py and the length study's scorer.py; tune.py's module
  docstring). They refuse inputs; they do not change which rule is chosen from accepted inputs.
* **Review edits (2026-12-04, 12:57-1:51 AM CST).** Two reviews of Amendment 1 led to these edits
  of this file: an integrity review (finished 11:17 PM CST on 2026-12-03; 8 minor and 3 nit
  findings) and an implementation review (early on 2026-12-04; 3 nits; it found that the code
  does what the text says). They were made in two steps. The first (12:57 AM CST) gave this
  file the sha256 beginning 59ae3477543f8bc4; two plan-only prepares of tune1 into scratch
  directories (1:00 and 1:17 AM CST) stamped it, and no design was prepared under it. A check
  of the first step (about 1:30 AM CST) found two of its statements wrong and some loose
  wording, and the second step (1:51 AM CST) corrected them. Both steps were made before tune1,
  tune2 or tune3 was prepared: at 1:51 AM CST there was no work/tune1-3, no tuning unit and no
  tuning code snapshot. They change no term of the rule: no threshold, constant value,
  candidate, design, seed, metric, the score, the tie rule, the fallback or the paired gate.
  * Header: names these edits beside Amendment 1.
  * Section 4: the constants list adds C1_GATE = paired, the constant Amendment 1 put in
    tune.py. The second step adds REFERENCE = genome and DETERMINISTIC = (refset,), which
    tune.py's frozen block has held since before the freeze (its 7:51 PM CST version).
  * Section 7: the comparisons are made in double precision, so a value exactly at a boundary
    minus EPS may fall either way. On inputs that tune-select accepts, the implementation
    review's only differences between the text read in exact arithmetic and tune.py were such
    cases, all within 1e-16 of a boundary minus EPS; values exactly on a boundary pass in both
    readings.
  * This section, first step. The timeline is corrected: the earlier text put the pilot's
    scoring at 8:01:19 PM CST and said that no tuning design existed, while the 7:54-7:56 PM CST
    plan-only runs had fixed tune1-3's sources and targets. The exception now covers section
    2's pilot clause. The pilot's mean C3 is added, and "What was known when it was decided"
    replaces the sentence that the case rested "not on these numbers", since the paired values
    were known before the decision. "What the paired gate does not see" is rewritten: it said
    that a gained or lost answer enters C3 and the answer rates, which gate nothing. Review A2's
    objection and the read arm's ground are recorded. "What governs" states the user's two
    options; it had said that a difference between the choices would be listed among the
    decisions left to the user. "Unchanged" names C1_GATE.
  * This section, second step. The first step said that at tuning nothing gates a gained or
    lost answer and that a gross merge registers only in the score. "What the paired gate does
    not see" now says that paired C1 needs one common cell and that C2 sees an answer lost by a
    merge, with the pilot's numbers. The first step also dated the recomputation on the pilot
    8:27 PM CST and said that the decision followed at about 8:30 PM CST, both labels from the
    orchestrator's plan; its session log shows the recomputation at 8:24 PM CST, and the plan,
    which records the decision, was written at 8:26 PM CST. The "Effect" bullet now says the
    pilot is never an input of tune-select. This bullet now says "before tune1, tune2 or tune3
    was prepared" (it said "before any tuning design was prepared", but the harness pilot is
    one) and names the README header; the header says "reviews" and "made in two steps".
  * In the same pass tune.py's module docstring was revised (first step; no code changed), and
    the README header and sections 2, 3, 5 and 8 were brought in line (first step).
