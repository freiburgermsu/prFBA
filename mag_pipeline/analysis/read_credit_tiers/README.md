# Two-tier read credit to a MAG's probabilistic genome: calibration design

Written 2026-12-08, ~10:40 AM CST, before any calibration run.
Status: **proposal; the two objectives need Andrew's confirmation** (section 3). Nothing here has run.

## 1. The decision being implemented

Andrew, 2026-12-08 ~10:20 AM CST, answering `analysis/probabilistic_genome_hits/README.md`:
"there should be separate accounting for reads that match precisely but also reads that match at a lower threshold
for the sake of abundance accounting. what those 2 thresholds should be calibrated by maximizing the MAG quality and by
maximizing capture of reads, respectively."

That is option (B) of the memo, with two tiers instead of one fixed floor:

| tier | pairs credited to MAG m | calibrated by |
|---|---|---|
| **P, precise** | best hit in m's group (m's contigs or m's own grouped reference), identity ≥ t_P, no tie outside the group | maximizing MAG quality |
| **L, lower** | the same, with t_L ≤ identity < t_P | maximizing read capture |

* Today's RECRUITED is the P tier at t_P = 0.995 (`t_species`, the species-leaf call). The calibration may move it.
* P and L are counted in separate columns. Both leave step 8's pool, so step 8's "all uncredited reads" (Andrew,
  12-06) means pairs in neither tier.
* MAGs without a grouped reference (step 1 abstained, or the reference failed the grouping rule) get L credit only from
  their own contigs. Their counts are reported separately.

## 2. How the tiers are computed in production (no reclassification)

* **Source.** The stored GPU calls: `reads_all.reads.tsv.gz` (`best_identity`, `best_genome`, `n_tied`,
  `tied_genomes`) joined to `recruit/read_assignments.parquet` and `recruit/db/genomes.tsv` (genome → kind, group).
* **Code.** Nothing changes in mag_read_lca.py, cluster.py or fragsearch.py, so CALIBRATION.json and
  PREREGISTRATION.json stay bound. The tiers go in a new table per run, `recruit/read_credit_tiers.parquet`
  (`read_ordinal mag tier identity`). Step 8's pool drops P and L pairs.
* **E0, a check before anything is credited.** At t_P = 0.995 the emulation from stored calls must reproduce
  RECRUITED pair for pair on every run, or every difference must be explained (for example `exp_identity` /
  Phred-gate effects). The tiers are not used until E0 passes.
* **E0 result (2026-12-08, 10:43–10:48 AM CST): PASSED on all 39 runs** (`e0_emulation.py`, `e0_emulation.tsv`).
  * All 3,988,896 RECRUITED pairs are reproduced, with the same MAG. There are 0 extra and 0 missing.
  * Rule: best_identity ≥ 0.995; best genome and every tied genome on one leaf; that leaf a plan.json target's.
  * 11 pairs with a truncated tie list (`,...`) are skipped as not unique, and none of them is RECRUITED.
  * So the P and L tiers can be computed from the stored calls at any t ≥ 0.80.
* **Floor.** The classifier keeps blocks only at identity ≥ 0.80, so t_L cannot go below 0.80 without
  reclassifying.

## 3. The two objectives, formalized (needs confirmation)

The two quantities below come from two arms (section 4):

* **completeness c(t):** the share of a MAG organism's own read pairs that land in its group at identity ≥ t;
* **contamination f(t):** the share of an absent organism's read pairs that land in some other MAG's group at
  identity ≥ t (false credit).

**P tier: "maximizing the MAG quality".**
* t_P = argmax over the grid of **Q(t) = c(t) − 5 · f(t)**.
* This is the standard MAG quality score (completeness − 5 × contamination; Parks et al. 2017, used with MIMAG), with
  read credit in place of marker genes.
* On the CAN_2 Illumina numbers (§4 of kaiju_read_recruitment/UNASSEMBLED_READS.md, another habitat), Q is −60.3 with
  no tiers, −12.7 at 0.95, 24.0 at 0.985 and 33.3 at 0.995, so this rule would keep 0.995 there. That recall column is
  circular, and salterns may differ.

**L tier: "maximizing capture of reads".**
* Unconstrained, capture always picks the floor (0.80), so the objective needs a stopping rule.
* Proposed: t_L = argmax over t < t_P of the **net capture N(t) = [c(t) − c(t_P)] − [f(t) − f(t_P)]**.
* That lowers the threshold until the next step down adds more false credit than own reads, per read of each kind.
  Equivalently, it stops where the marginal precision falls below one half.

**Alternatives, if Andrew prefers:**
* P: F1, or the highest t with f(t) ≤ 5% (today's rule).
* L: the lowest t with f(t) ≤ a declared cap, such as 10% or 20%.

## 4. Truth: two arms on the salterns runs themselves

Both arms rebuild a run's step-6 DB with something removed. They then classify with the production GPU route
(`reads_job_remote.py --backend gpu`, the same `--preset sr --cov-min 0.8 --min-block 50`) on a copy of the DB, never
the run's own `recruit/db`. Labels are species-level: a MAG plus its grouped reference (ANI ≥ 95, AF_query ≥ 50) is one
species.

**Held-out arm, for c(t)**
* This extends `validation/recruit_holdout` from contigs to reads.
* For every `keep_final` MAG with a grouped reference, hold out 10% of its contigs ≥ 1 kb (the existing CRC32
  selection). The reduced MAG stays in the DB.
* Own pairs are the pairs that the campaign's read-to-assembly mapping (`assembly.mappings.parquet`, the one behind
  the unbinned mask, `recruit.unbinned_pair_mask`) places on a held-out contig. They are now unbinned DNA of a MAG that is in the DB, which is what L is meant to capture.
* c(t) is the share of own pairs whose call lands in the MAG's group at identity ≥ t.
* **Caveat.** The labels come from the assembly mapping, not from the classifier under test. But held-out contigs are
  the parts of the genome that the binner did place, which may not be typical of the unbinned remainder.

**Leave-MAG-out arm, for f(t)**
* Per test set, the DB is built without the set's MAGs and their grouped references.
* The set's own pairs are classified: all pairs mapped to the set's contigs.
* f(t) is the share that lands in any remaining MAG's group at identity ≥ t.
* Sets follow CAN_2's design: two disjoint sets per sample. Each holds about half of the sample's MAGs that have a
  grouped reference.
* Mutual relatives at ANI ≥ 90 are split across the two sets, so that each set's relatives stay in its DB and are the
  test.

**Samples and grid**
* Samples: 6 of the 39, two from each site group (R1, R2/R2A, SF2), chosen by MAG count before any result is seen.
* Grid: t ∈ {0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.985, 0.99, 0.995, 0.998}.
* Q and N are computed on pairs pooled over MAGs. The per-MAG mean is reported beside them. A bootstrap over MAGs
  (1,000 resamples) gives the argmax's spread.
* The chosen t_P and t_L are the pooled argmaxes. If the bootstrap puts less than half its mass on the argmax's
  grid point or its neighbours, that is reported as an unstable calibration, not hidden.

**Not used as truth**
* Production RECRUITED calls: they are the classifier itself.
* The CAN_2 table: it is another habitat. It is quoted only for scale.

## 5. Cost and placement

* Per sample: two DB rebuilds and two classifications on subsets of reads, a fraction of one production read call.
* The work runs on FM: DB builds are CPU, a few GB each. Classification uses FM's GPU, which has been free since the
  12-08 batch ended. poplar is not used: the Bakta exception says no other CPU jobs there.

## 6. Couplings

* **taxfold** (Kaiju session; its RULE.md one-of rule). The L tier is the (B) credit: 93.7% of taxfold's species fold
  is LOW_IDENTITY to the same MAG. So the species fold must not also credit those pairs, and taxfold folds only pairs
  in neither tier.
* **Step 8** on the salterns runs stays held until the tiers are calibrated and E0 passes.

## 7. Frozen before any arm output (2026-12-08, ~11:35 AM CST)

Andrew confirmed the objectives of section 3 at about 11:15 AM CST: "yes, I agree with your approaches for using the
standard MAG quality score as the basis for determining the precise threshold and the more correct than not threshold
for the lower bound, given that the reads go to the best fitting MAG among all of the hits". The details below fix
what section 4 left open. No arm has been run.

**Samples**
* Per site group, the two runs with the most MAGs that are both `holdout.eligible_mags` (keep_final = 1, not
  IDENTITY_CONFLICT) and grouped targets (plan.json `ref_class` = grouped). Ties go to the sample name in sort order.
* Selected: R1_A_D2 (25), R1_B_D1 (25), R2_B_D2 (25), R2_A_D1 (21), SF2_C_H2O (15), SF2_A_H2O (14).
* Raw reads:
  * R1 and SF2: /mnt/hot/salterns_reads_poplar/<S>/map_{1,2}.fq.gz;
  * R2: run.json reads1/reads2.
* Campaign mapping files: present for all six.

**Test MAGs (both arms):** M = eligible ∩ grouped, as above.

**Truth labels**, from `<campaign>/<S>.assembly.mappings.parquet`:
* **Best candidate per mate:** the highest score, then the most columns. The tie set is every row equal on both.
* **Mate label:** the MAG of its best candidate's contig (final bins, `F["bins"]`).
  * The label requires identity = matches / columns ≥ 0.95 and columns ≥ 100.
  * The mate is ambiguous if the tie set spans more than one MAG or touches a contig outside every MAG.
* **Pair label = MAG m** when at least one mate has rows, and every mate with rows passes the gate and carries label m.
* **Held-out own pairs of m:** pairs labelled m with at least one mate's best candidate on a held-out contig of m.
  * Held-out contigs: `holdout.select_holdout`, frac 0.10, seed 0, min_len 1,000.
  * Only these contigs leave m's FASTA in the arm's DB.
* **Leave-out pairs of x:** pairs labelled x.
* **Cap:** at most 100,000 pairs per MAG per arm. The kept pairs have the lowest splitmix64(read ordinal), so the cap is
  deterministic.

**Leave-out sets**
* skani triangle on the sample's M (default min-af 15). Relatives are pairs at ANI ≥ 90.
* MAGs are taken in order of crc32("read_credit_tiers:<mag>").
* Each MAG goes to the set holding fewer of its relatives; a tie goes to the smaller set, and a further tie to A.
* Per sample, there is one DB without set A's MAGs and their grouped references, and one without set B's.

**DBs**
* Built by recruit._prepare in work dirs under /mnt/hot/read_credit_tiers/<S>/<arm>, never in a run dir.
* The held-out arm uses bins_dir = reduced bins (held-out contigs removed). The leave-out arms use exclude_mags.
* `refs.ensure_ref_contigs` is replaced by a read-only lookup that raises on a missing reference, so nothing is written
  to cache/ref_contigs.
* **Plan checks:**
  * held-out: every MAG in M keeps its grouped reference;
  * leave-out: none of the set's grouped references is in genomes.tsv, as a group or as a decoy.

**Classification**
* Production arguments (job.json classify_args) with `--backend gpu`, code snapshot reads_route_2026-12-05.
* One GPU job at a time, on FM's RTX 5070 Ti.

**Null arm** (R2_B_D2 only, before the others)
* The DB is rebuilt through the same path with nothing removed, and its build key must equal the run's recruit/db key.
* The first 200,000 production unbinned pairs are classified on it.
* Their calls must match the stored reads_all.reads.tsv.gz pair for pair on status, best_genome, best_identity and
  tier. Otherwise the arms stop.

**Scoring**
* The credit rule is the E0 rule (`e0_emulation.py`, the same function, imported): best_identity ≥ t, best and tied
  genomes on one leaf, and that leaf a target MAG's. So a pair goes only to the best-fitting MAG among all hits.
* **c(t):** the share of held-out own pairs credited to their own MAG.
* **f(t):** the share of leave-out pairs credited to any target MAG.
* Q and N are computed on pairs pooled over the six samples. The per-MAG mean is reported beside them.
* Bootstrap: 1,000 resamples of MAGs, seed 0.

**Argmax, ties and edges**
* Grid G = {0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.985, 0.99, 0.995, 0.998}.
* t_P = argmax_G Q. Ties go to the higher t.
* t_L = argmax of N over t ∈ G, t < t_P. Ties go to the higher t.
  * If max N ≤ 0, or no t < t_P exists, there is no L tier (t_L = t_P).

**Guards: report to Andrew before any production use if any of these hold**
* t_P is the grid floor (0.80) or the grid top (0.998);
* fewer than 10 left-out MAGs (pooled) have a DB genome at skani ANI ≥ 85, so f rests on too few relatives;
* the bootstrap puts less than half its mass on t_P's grid point and its neighbours.

**Also reported**
* Wrong-MAG credit inside the held-out arm.
* Each left-out MAG's closest DB genome, by ANI band: ≥ 95, 90–95, 85–90, 80–85, none.
* L-tier pairs per sample in production at the chosen t_L, from the stored calls.

## 8. Results (2026-12-08, arms DONE 12:29 PM CST)

Null arm PASSED 11:40 AM CST: 200,000 R2_B_D2 pairs, 0 differences from the stored production calls. All plan checks
passed. 125 test MAGs; 1,540,870 held-out own pairs; 9,573,126 leave-out pairs (results/arms_result.json,
by_mag.tsv).

**Frozen rule (§7):** **t_P = 0.96, t_L = 0.94**, no guard fired.
* Pooled and per-MAG mean agree.
* Bootstrap of t_P: 0.96 in 910 of 1,000; 998 of 1,000 on 0.95–0.97.
* Bootstrap of t_L: 0.94 in 772 of 1,000.

| t | c | f | Q = c − 5f | N (vs 0.96) | held-out wrong-MAG |
|---|---|---|---|---|---|
| 0.90 | 0.8202 | 0.0267 | 0.687 | −0.002 | 17,548 |
| 0.94 | 0.8143 | 0.0129 | 0.750 | +0.006 | 10,006 |
| 0.95 | 0.8105 | 0.0099 | 0.761 | +0.005 | 8,319 |
| 0.96 | 0.8032 | 0.0074 | 0.766 | | 6,965 |
| 0.97 | 0.7851 | 0.0052 | 0.759 | | 5,619 |
| 0.98 | 0.7563 | 0.0037 | 0.738 | | 4,673 |
| 0.99 | 0.6632 | 0.0024 | 0.651 | | 3,291 |
| 0.995 | 0.5196 | 0.0016 | 0.512 | | 2,298 |

**Target-leaf support** (support_target.py, committed before any leave-arm calls; the stratification below is post
hoc):
* The frozen guard counts any DB genome: 69 of 125 left-out MAGs have one at ANI ≥ 85, so the guard passed.
* Only genomes on a target leaf can receive credit. Just 9 left-out MAGs have one at ANI ≥ 85 (5 more at 80–85).
* The other 111 have none within skani's range (about 80).

False credit by stratum (posthoc.py strata, results/posthoc_strata.json):

| left-out MAGs (closest creditable genome) | n | f@0.94 | f@0.96 | f@0.98 | f@0.995 | Q-optimal t_P / t_L |
|---|---|---|---|---|---|---|
| ≥ 85 ANI ("congener") | 9 | 0.0782 | 0.0355 | 0.0091 | 0.0010 | 0.98 / 0.96 |
| < 85 | 116 | | | | | 0.95 / 0.92 |
| ≥ 80 ANI | 14 | | | | | 0.98 / 0.96 |
| < 80 (none in skani range) | 111 | 0.0055 | 0.0042 | 0.0030 | 0.0016 | 0.94 / 0.90 |

How to read this:
* **The pooled optimum follows the arms' mix.** 87% of leave-out pairs come from distant MAGs, so the pooled 0.96
  reflects which MAGs were in M. The share of production's pool that comes from congeners of target MAGs is unknown.
* **A worst-case choice, not a mix-free one.** Maximise the lower of the two strata's Q (c shared).
  * t_P = 0.98 and t_L = 0.96 at either cut.
  * That is the congener optimum: the congener stratum is the lower of the two at every t from 0.80 to 0.99.
  * Bootstrap, MAGs resampled within strata (seed 0): 0.98 in 957 of 1,000 at cut 85, 840 of 1,000 at cut 80.
  * Q at 0.98 is 0.741 distant and 0.711 congener (cut 85); at 0.96 it is 0.782 and 0.626.
* **The congener evidence is thin and concentrated.** At cut 85 one MAG holds 34% of the congener false pairs at
  0.96, and five MAGs hold 79% (cut 80: 26% and 62%).

Where the false credit goes (posthoc.py trace, results/posthoc_trace.tsv; 71,288 false pairs at ≥ 0.96). There are two
kinds, roughly half each:
* **Relatives.**
  * What it is: the left-out MAG's reads spread over most of its contigs, credited through another MAG's own
    contigs at 0.96–0.99 and almost never at exact match.
  * Example: R2_B_D2 metabat2.bin.055 → maxbin2.Bin.022, 9,075 pairs on 164 of 172 contigs, 48 exact. Also
    R1_A_D2 Bin.020_sub, R1_B_D1 bin.106, Bin.022_sub, Bin.018_sub and R2_A_D1 Bin.007.
  * A higher t removes this kind.
* **Shared sequence.**
  * What it is: pairs from a subset of the left-out MAG's contigs, credited through another MAG's grouped reference,
    often at exact match. 45.9% of the false pairs go through grouped references.
  * Example: R2_B_D2 bin.004_sub → Bin.065, 90% on one 73-kb contig, 791 exact. Also R2_A_D1 bin.009 (2,148 of
    2,916 exact), SF2_A_H2O bin.011_sub and Bin.085_sub (both into Bin.054's reference), and R1_A_D2 bin.093.
  * Likely cause: mis-binned contigs, which is label noise, or mobile elements shared with the reference isolate. No
    threshold removes it, and it is most of the 0.16% exact-match floor.

**Today's 0.995 is an exact-match threshold** (posthoc.py quant). No held-out pair has best_identity between 0.9934 and
1.0; all 816,466 above 0.9934 are 1.0000, because identities are per-mate block ratios. So c, f and Q are identical
at 0.995 and 0.998.

**The arm rates do not transfer to production** (posthoc.py transfer, results/posthoc_transfer.json).
* Production's credited pairs at each grid t were fitted as own·c(t) + foreign·f(t).
* The two-point solve (0.995, 0.96) needs 1.03 billion foreign pairs, more than the 726.3 M pool.
* The best fit (NNLS, relative error) misses by −17% to +23%, systematically.
* So the purity of a P tier in production is not measured by the arms. The arms rank the thresholds; they do not say
  what share of production's P credit is correct.

Production (production_tiers_report.py; 39 runs, 726.3 M unbinned pairs; RECRUITED today at 0.995 = 3,988,896, all
exact matches). Purity unmeasured:

| t_P / t_L | P pairs | L pairs |
|---|---|---|
| 0.96 / 0.94 (frozen) | 11,308,415 | 1,902,881 |
| 0.98 / 0.96 (post hoc worst case) | 9,127,691 | 2,180,724 |

The choice is Andrew's: the frozen 0.96 / 0.94, the post-hoc worst case 0.98 / 0.96, or more arms first. Step 8 stays
held, and the tiers are not implemented, until he picks.

## 9. Extension, option C (Andrew 2026-12-08 ~1:35 PM CST: "yes, proceed with option c"). Frozen before any extension output (~1:40 PM CST)

**Data**
* The other 33 salterns combined_031 runs, through the same arms as §7:
  * M = eligible ∩ grouped;
  * sets, labels, held-out contigs, cap, plan checks, GPU classify and credit rule unchanged.
* 31 runs have test MAGs (280 MAGs). R2A_B_D1 and R2_restored_H2O have none.
* A sample whose labels, extract, build or plan check fails is left out and reported, never silently dropped.

**Strata**
* Fixed by DB composition, not by any call.
* A left-out MAG is a *congener* when its closest creditable genome in its leave-arm DB is at ANI ≥ 85. A creditable
  genome is one on a target leaf (support_target.py's definition: skani dist, defaults).
* Otherwise it is *distant*.

**Decision rule.** The worst-case rule, applied to all 37 runs with test MAGs pooled (the 6 of §7 + the 31):
* c(t) is pooled own credit over all test MAGs.
* f_s(t) is pooled false credit within stratum s.
* Q_s(t) = c(t) − 5 f_s(t).
* t_P = argmax_t min_s Q_s(t), ties to the higher t.
* t_L = argmax over t < t_P of min_s N_s(t), where N_s(t) = [c(t) − c(t_P)] − [f_s(t) − f_s(t_P)]. Ties go to the
  higher t. If the max is ≤ 0 there is no L tier.

**Reported with it**
* Bootstrap: 1,000 replicates, seed 0, MAGs resampled within strata (c from all MAGs resampled). Mass on t_P and its
  neighbours.
* Replication on the 31 new runs alone. Say so if its t_P differs from the primary by more than one grid step.
* The range of t_P when each congener MAG is left out in turn.
* Cut 80 as a sensitivity check.
* The frozen pooled rule of §7 on the same data.
* The relatives / shared-sequence trace of the new runs.
* Production P/L pairs at the chosen thresholds, with purity unmeasured (§8).

**Guards** (reported, not overridden)
* fewer than 20 congener MAGs means the congener stratum is unsupported;
* t_P at a grid edge;
* bootstrap mass < 0.5.

**Run**
* Two CPU prep lanes (labels, extract, three builds) and one GPU lane (classify, per-MAG counts, support).
* Driver run_ext.sh; work /mnt/hot/read_credit_tiers; results under results/ext/.

## 10. Extension results (option C, DONE 3:02 PM CST 2026-12-08)

**Coverage.** All 31 runs with test MAGs completed; no prep, plan-check or GPU failure; none left out. Pooled with §7:
37 runs, 405 test MAGs, 5,496,637 held-out own pairs and 32,464,710 leave-out pairs (results/ext/ext_result.json;
by_mag/, support/).

**Frozen §9 rule (worst case over strata, cut 85): t_P = 0.98, t_L = 0.96.**
* Congener stratum: 17 MAGs, 1.59 M pairs. Distant stratum: 388 MAGs, 30.9 M pairs.
* Bootstrap of t_P: 0.98 in 995 of 1,000 (0.97 in 5). Bootstrap of t_L: 0.96 in 951 of 1,000.
* Replication on the 31 new runs alone (8 congener MAGs): 0.98 / 0.96.
* Leaving out each congener MAG in turn: 0.98 all 17 times.
* Cut 80 (28 congener MAGs): 0.98 / 0.96.
* The frozen pooled rule of §7 on the same data gives 0.95 / 0.94; the distant stratum dominates its pairs.
* **Guard fired:** only 17 congener MAGs, below the frozen minimum of 20, so the stratum counts as unsupported under
  §9. It is reported, not overridden. Every check above points the same way.

| t | c | f congener | f distant | Q congener | Q distant | min Q | held-out wrong-MAG |
|---|---|---|---|---|---|---|---|
| 0.94 | 0.8084 | 0.0733 | 0.0058 | 0.442 | 0.780 | 0.442 | 36,638 |
| 0.95 | 0.8041 | 0.0511 | 0.0049 | 0.549 | 0.780 | 0.549 | 31,548 |
| 0.96 | 0.7962 | 0.0336 | 0.0041 | 0.628 | 0.775 | 0.628 | 27,060 |
| 0.97 | 0.7769 | 0.0188 | 0.0034 | 0.683 | 0.760 | 0.683 | 22,248 |
| 0.98 | 0.7463 | 0.0102 | 0.0029 | 0.695 | 0.732 | **0.695** | 18,338 |
| 0.985 | 0.7174 | 0.0074 | 0.0026 | 0.681 | 0.704 | 0.681 | 16,559 |
| 0.99 | 0.6507 | 0.0044 | 0.0022 | 0.629 | 0.640 | 0.629 | 13,944 |
| 0.995 (today, exact match) | 0.5081 | 0.0026 | 0.0016 | 0.495 | 0.500 | 0.495 | 10,577 |

**Against today's exact-match rule**, 0.98 credits:
* 47% more own pairs (c 0.746 vs 0.508);
* 1.8 times the false credit per foreign pair in the distant stratum (f 0.0029 vs 0.0016), and 3.9 times in
  the congener stratum (0.0102 vs 0.0026).

Held-out wrong-MAG credit at 0.98 is 18,338 of 4,102,336 credited own pairs (0.45%).

**Where the false credit goes** (posthoc trace of all 37 runs: results/posthoc_trace.tsv and
results/ext/posthoc_trace.tsv; 181,486 false pairs at ≥ 0.96):
* 29.8% are exact matches (54,125). No threshold removes these. The other 70% sit below exact match: today's 0.995
  removes all of them, and 0.98 removes part.
* 57.4% go through a grouped reference (104,238).
* Credited only through a grouped reference: 43,296 pairs, 61.3% exact.
* Credited only through another MAG's own contigs: 69,978 pairs, 2.0% exact.
* Through both routes: 68,212 pairs, 26,189 exact.
* By batch: the first six runs had 21.5% exact and 45.9% through references; the 31 new runs 35.2% and 64.9%.
* Exact, reference-mediated credit points to mis-binned contigs, or to sequence shared with the reference isolate.
  Candidate fixes, if Andrew wants them, are a rule outside the threshold: exclude grouped references that also match
  another MAG of the run, or add a decoy check on shared contigs.

**The 17 congeners are mostly partial relatives.**
* skani ANI to the closest creditable genome is 85.7–90.9, but over only 2–33% of the left-out MAG (AF_query); 6 of
  the 17 are under 15%.
* Only R2_B_D2 metabat2.bin.055 is a genome-wide relative (AF_query 73%). It has 2,511 false pairs at 0.98, 17% of them
  exact.
* The largest case, R2_restored_C_black metabat2.bin.063_sub (2,897 at 0.98), is 71% exact, which looks like shared
  sequence rather than relatedness.
* At 0.96 the top five congener MAGs hold 47% of the congener false pairs. In the first six runs it was 79% of 9 MAGs,
  at the same threshold.

**The price of the worst-case rule.**
* The distant stratum is 388 of 405 MAGs and 95% of the leave-out pairs. Its Q is 0.732 at 0.98, against 0.780 at
  its own optimum, 0.94–0.95.
* The §7 pooled rule on all 37 runs gives 0.95 / 0.94, down from 0.96 / 0.94 on the first six.

**The guard cannot be cleared by more of these arms.** All 39 runs are now used, two of them without test MAGs.
Reaching 20 congeners at cut 85 would take a new design, such as cross-sample arms (reads of one run's MAG against
another run's DB where a congener is a target), with its own freeze. The replication rests on 8 congeners; cut 80's
28 is a sensitivity check, not the guard.

**Production** (results/ext/production_tiers.tsv; 39 runs; 726.3 M unbinned pairs):
* P (≥ 0.98): 9,127,691 pairs.
* L (0.96 to < 0.98): 2,180,724 pairs.
* RECRUITED today: 3,988,896.
* Purity is unmeasured (§8: the arm rates do not transfer to production).

**Not done until Andrew says so:** implementing the tiers (recruit/read_credit_tiers.parquet; P and L pairs leave
step 8's pool), telling the taxfold session to fold only pairs in neither tier, and releasing step 8.

## 11. Adopted 2026-12-08 ~7:35 PM CST: t_P = 0.98, t_L = 0.96 (Andrew: "yes adopt the .98/.96 threshold ratio")

**Correction to §2.** "A new table, nothing else changes" cannot work, because cluster.py (frozen, hashed) defines step
8's pool as the pairs of recruit/read_assignments.parquet whose status is not RECRUITED or CLUSTER_CREDIT. So step 6
writes the tiers into that table.

**Production rule** (recruit.write_read_assignments, parameter read_credit = {t_P, t_L}):
* A pair becomes RECRUITED, credited to MAG m, when:
  * its call is classified;
  * the tie list is not truncated;
  * the best and every tied genome sit on one leaf, and that leaf is target MAG m's;
  * the parsed best_identity is ≥ t_L.
* credit_tier is P at ≥ t_P, otherwise L.
* Every RECRUITED row of the species-leaf rule is P (E0: all at identity 1.0).
* CLUSTER_CREDIT and every other status are unchanged.
* The mag_read_lca rank column (tier) stays as it is.

**Accounting.** summary.json 'reads' gains credit_tiers: the thresholds, P and L pair counts, per-MAG P and L with the
MAG's ref_class (no-reference MAGs listed apart), and every status transition.

**Existing runs.** Re-imported from their stored GPU calls (recruit-import-reads, from a new code snapshot), one pilot
run first. Acceptance checks, all required:
* credited rows equal credit_rule.call_table at 0.98 / 0.96 (ordinal, MAG, tier);
* per-run counts equal results/ext/production_tiers.tsv;
* row count unchanged;
* every old RECRUITED row is now P with the same MAG;
* CLUSTER_CREDIT untouched;
* the only transition is LOW_IDENTITY → RECRUITED;
* gate applied before and after, and the DB hash unchanged;
* cluster.read_pool_ordinals returns the old pool minus the promoted pairs.

**Consequences**
* E0 no longer reproduces RECRUITED at 0.995 on the new tables.
* RECRUITED means credited at P or L.

**Re-import result (2026-12-08, 7:56–8:47 PM CST).** reimport.py (code snapshot read_tiers_2026-12-08 = 7ed69fc;
refs read-only; originals backed up in /mnt/hot/read_credit_tiers/reimport_backup/<S>) re-imported all 39 runs.
Pilot first: R2_B_H2O. Then the other 38 in three units, each set to stop at its first failure.

| | before | after |
|---|---|---|
| RECRUITED pairs | 3,988,896 (all now P, same MAG) | 11,308,415: P 9,127,691, L 2,180,724 |
| step-8 read pool (not RECRUITED / CLUSTER_CREDIT) | 722,214,507 | 714,894,988 (−7,319,519) |

* **All 21 checks pass on every run** (results/reimport/<S>.json). The P and L counts equal
  results/ext/production_tiers.tsv on every run.
* **One transition only:** 7,319,519 pairs went LOW_IDENTITY → RECRUITED, each to the MAG its old row already named.
* **Unchanged:** the 66,980 CLUSTER_CREDIT rows, the identity and tier columns, plan.json and every summary.json
  section other than 'reads'.
* **Gate and DB:** the gate was applied before and after each import, and the DB hash did not change.
* **Step-8 snapshot prod_v3_2026-12-06** accepts all 39 runs: pipeline.whole_pool_reads_db returns the DB key, and
  gate_check('cluster') is ok / applied. Its cluster.py is byte-identical to the frozen one.
* **No-reference MAGs:** 891 of the 1,390 credited MAG entries have no grouped reference. By ref_class: own_decoy 385
  (325,191 pairs), no_reference 485 (151,717) and cluster 21 (2,723). Their P + L credit, 479,631 pairs (4.2%), comes
  from their own contigs only, since a shared (cluster) reference sits on a separate leaf. The arms calibrated only
  grouped-reference MAGs.
* **Concentration:** one MAG, R2A_A_H2O__maxbin2.Bin.018 (grouped), holds 3,066,087 of the 11,308,415 credited pairs
  (27%): P 2,578,088, L 487,999. Its run, R2A_A_H2O, holds 2,620,205 of the 7,319,519 promoted pairs (36%).
* **Resume safety:** the prod_v3 driver's dry run on R2_B_H2O plans recruit as 'skip (done)'; pipeline.json marks
  recruit done on all 39. A recruit rerun (--redo or --only recruit) from a snapshot before 7ed69fc would rewrite
  the tables without tiers and return the promoted pairs to the pool. Run any such rerun from read_tiers_2026-12-08
  or later. Before step 8, the parquet metadata key read_credit (or reimport.py verify <S>) shows the tiers are in
  place.
