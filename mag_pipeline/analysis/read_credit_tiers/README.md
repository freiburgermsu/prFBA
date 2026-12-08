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
