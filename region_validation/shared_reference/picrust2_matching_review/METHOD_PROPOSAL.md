# The proposed method: neighbourhood-consensus gene content for prFBA

Written 2026-12-09, late evening CST, at Andrew's request: "elaborate this new proposed method. specifically, how does this
relate to gene probabilities; how is phylogenetic distance weighted into the gene capture; how does this affect the flux
behavior of the metabolic models".

It builds on `PILOT_RESULTS.md` (arm C) and `README.md` §4 items 1–2. New numbers come from `elaborate_check.py`, a post hoc,
descriptive read-out on the pilot's 2,900 cells. Output is in `pilot_out/elaborate_check.log` and `.json`; it ran on FM's CPU
as set arithmetic, with no GPU path. **No genome or metabolic model was built for this document.** The flux section therefore
separates what has been measured from what is expected.

## 1. The method in one paragraph

For a query 16S, take prFBA's own stage-0 hits (coverage ≥ 0.90, |SW − edlib| ≤ 0.02), rank them by identity and keep one
genome per species, up to K = 100 neighbours. Weight each neighbour by its 16S identity relative to the best hit:

  w_j = exp(−(id_1 − id_j) / τ),  τ = 0.02

For every function f carried by any neighbour (a PGFam, RAST role, EC or reaction), compute its weighted prevalence:

  q_f = Σ_j w_j · x_jf / Σ_j w_j,  x_jf = 1 if neighbour j carries f

The synthetic genome then contains f exactly when q_f ≥ 0.5, and f's probability is q_f. The vote has a single parameter, τ,
plus the choices of K and the threshold.

Two pieces are optional:
- **E3's clade prior.** Add α · π_family(f) to the numerator and α = 2 to the denominator, with π_family(f) the share of the
  anchor's family members carrying f. It added +0.0007 macro F1 in Stage E.
- **A recalibration map** for q (section 3).

That is arm C of the pilot.
- It ties PICRUSt2 (0.765 vs 0.766 population EC F1).
- It beats the old forced copy or union by +0.032 [0.024, 0.038].
- It needs no tree and no placement.

## 2. How it relates to gene probabilities

### What prFBA does today

| Step | Current rule | Where |
|---|---|---|
| Which genes exist | The **union** of the n selected reference genomes, merged by RAST function string | `bvbrc_to_kbase_genome.py` l.1100–1197 |
| Gene probability, n = 1 | **p = 1 for every gene** (k/n with k = n = 1) | same |
| Gene probability, n ≥ 2, `--pfunc kn` | k/n, the share of the n genomes carrying the function | same |
| Gene probability, n ≥ 2, `--pfunc e3` (the builder's default since 2026-11-12; `d100_pipeline.sh` pins `kn` to reproduce the deployments) | E3's q, but **only for genes already in the union** | `pfunc_estimator.reweight_asv` |
| Reaction probability | max over the reaction's genes; 0 for a gene-less or gapfilled reaction | `prfba_objective.set_reaction_probabilities` |
| How p is used | prFBA holds biomass ≥ 95% of max and minimises Σ max(0.01, 1 − p_r)·\|v_r\| + ex_weight·Σ\|v_ex\| | `prfba_objective.run_prfba` |

Two properties follow:
- **Membership and probability come from different rules.** Membership is decided by the copy or union. The probability can
  lower a gene's price but cannot add a gene a relative carries, or remove one the copied genome alone carries.
- **Most genomes carry no probability information.** In the pilot's old forced arm, 1,765 of 2,897 answered cells (61%) copy
  one genome. The shipped exact-tie selector copies one genome in 86% of answered cells (`README.md` §1). For those genomes
  every gene has p = 1, so the prFBA objective prices every gene-backed reaction the same (0.01) and cannot prefer one
  pathway over another on genetic evidence.

### What the proposal changes

- **One quantity, q, decides both membership and probability.** The gene set is {f : q_f ≥ 0.5}, and each member keeps
  p = q_f, or a calibrated q (below).
- **The probability is graded at n = 1 too.** A copied genome no longer gets p = 1 everywhere.
- **Genes are added and removed, not only re-priced.** Compared with the old forced set, on the pilot cells
  (`elaborate_check.log` §3):

| Cells | Kept | Added | Added and true | Dropped | Dropped but true |
|---|---|---|---|---|---|
| all 2,900 | 394 | 51 | 51% | 90 | 31% |
| old method copied 1 genome (1,765) | 365 | 69 | 52% | 65 | 33% |
| old method took a union, n ≥ 2 (1,132) | 439 | 22 | 44% | 130 | 29% |
| rank-1 < 0.865, old rule abstains (381) | 249 | 73 | 31% | 85 | 19% |

  Columns 2–4 and 6 are mean ECs per cell; columns 5 and 7 are the share of those ECs that are true.

  - **Net effect per genome.** The vote keeps the old set's recall: about 26 true ECs gained against about 28 lost. It removes
    about 38 false ECs (63 false dropped, 25 false added). That is the precision gain behind the F1 result.
  - **The union cells (n ≥ 2) mostly shed false ECs.** The union over-includes, so these cells drop 130 per genome.
  - **The single-copy cells mostly swap accessory genes.** About 69 come in and 65 go out.
- **The ceiling.** A true EC that no neighbour carries cannot be predicted by any neighbourhood method. That is 4.4 of 438
  true ECs per cell (1.0%).

### How good is q as a probability?

The pilot's candidate (cell, EC) pairs are every EC carried by a neighbour, by an old rep or by the truth: 3.8 million pairs
in the 2,882 cells with ≥ 3 neighbours.

| | Brier | Pairs given p = 1 | True rate at p = 1 |
|---|---|---|---|
| Old k/n (legacy forced reps) | 0.149 | 1.21 M | 0.775 |
| Vote q | **0.100** | 0.09 M (q = 1) | 0.986 |

- q ranks and scales far better than k/n.
- **q is not calibrated in absolute terms.** In the middle of the range it overstates the true rate by about 0.08–0.09: pairs
  with q in [0.5, 0.6) are true 46% of the time, and q in [0.6, 0.7) only 57%.
- The bias depends on how far away the query's nearest relative is (`elaborate_check.log` §2b):

| Rank-1 identity | Brier q (old k/n) | Pairs with q ≥ 0.5: mean q / true rate | Pairs with q in [0.4, 0.6): mean q / true rate |
|---|---|---|---|
| ≥ 0.945 | 0.097 (0.143) | 0.866 / 0.844 | 0.497 / 0.481 |
| 0.865–0.945 | 0.100 (0.150) | 0.844 / 0.794 | 0.498 / 0.433 |
| < 0.865 | 0.109 (0.156) | 0.778 / **0.521** | 0.495 / **0.237** |

**Implication for the probabilities prFBA writes on genes.** Use q as is for membership: the pilot validated q ≥ 0.5. Map q
through a calibration conditioned on rank-1 identity before it becomes a gene probability.
- The map must be fitted out of sample, by fold, as Stage E's E4 was not: it was in-sample and capped at 0.943.
- Near the species level the map is almost the identity. Below the family floor it roughly halves mid-range q.

### Where the sub-threshold functions could go (untested proposal)

A function with 0 < q < 0.5 is carried by some relatives but not by most.
- **Today.** Such a function is in the genome at p = 1 if the copied genome has it, and absent otherwise.
- **Proposed.** Leave it out of the genome, but offer it to the gapfiller as a preferred candidate, with a penalty that falls
  as q rises.
- **Why.** Stage O found that gapfilled reactions are supported by the true genome only 8.4% of the time. A gapfiller that
  prefers reactions a relative actually carries should do better.
- **Gap.** Production gapfilling does not read p today: member gapfill has no `reaction_scores` (E3 downstream study), so this
  needs wiring and its own test.

### Complexes and reactions

Production assigns a reaction the max of its genes' probabilities, which treats every GPR as an OR. Per-gene thresholding can
then keep three of four subunits of a complex.
- **Fix.** Compute q for the set-valued function instead: the weighted share of neighbours carrying *all* of a role's ECs or
  subunits.
- `objective_tuning.est_role_probabilities` already does this (`e & m == m`), with an isotonic-map hook.
- Doing the consensus at the role or reaction level, the vocabulary the ModelSEED template maps to reactions, avoids
  half-built complexes and dead-end pathways.
- **Correction (2026-12-11).** At the draft stage a half-built complex does not lose its reaction. MSBuilder adds a
  complex's reaction when any of its triggering subunit roles is present, so keeping three of four subunits still builds the
  reaction (with a partial GPR). The risk above is therefore a GPR that overstates the evidence, not a missing reaction. The
  consensus run kept PGFam families as the unit (Andrew's decision), and its reaction-level vote (Refinement 1) adds only
  reactions (`CONSENSUS_RESULTS.md`, Part 2).

## 3. How phylogenetic distance is weighted

### The kernel

Distance enters only through 16S identity to the query, relative to the best hit. Weight by identity gap below the best hit:

| Gap | 0 | 0.005 | 0.01 | 0.02 | 0.03 | 0.04 | 0.06 | 0.10 |
|---|---|---|---|---|---|---|---|---|
| Weight | 1.00 | 0.78 | 0.61 | 0.37 | 0.22 | 0.14 | 0.05 | 0.007 |

For scale, prFBA's tiers sit at 0.987 (species), 0.945 (genus) and 0.865 (family). A neighbour one genus-tier step (~0.04)
behind the best hit weighs about 1/7 of it.

### What the kernel does in practice

This is the pilot, τ = 0.02, K = 100, cells with ≥ 3 neighbours (`elaborate_check.log` §1):

| Rank-1 identity | Effective neighbours, median [IQR] | Top neighbour's weight share, median [IQR] | Gap holding half the weight, median |
|---|---|---|---|
| all | 39 [15, 68] | 7.6% [4.1, 16.6] | 0.024 |
| ≥ 0.865 | 36 [13, 66] | 8.0% [4.3, 17.4] | 0.023 |
| < 0.865 | 61 [34, 82] | 5.0% [3.0, 9.8] | 0.025 |

Effective neighbours = (Σw)² / Σw².

So the method is a **broad local consensus**, not a soft copy. The nearest genome usually carries under a tenth of the vote,
and about 40 effective relatives decide each function. Distant queries have a flatter identity profile, so their consensus
is even broader: 61 effective neighbours.

### Why this weighting, and not none or a sharper one

Population F1 of the vote on the pilot cells, as τ and K vary. This is a descriptive sweep, not a tuning: C was fixed by
Stage E before the pilot.

| τ (K = 100) | 0.005 | 0.01 | **0.02** | 0.05 | 0.1 | ∞ (flat majority) |
|---|---|---|---|---|---|---|
| F1 | 0.747 | 0.761 | **0.765** | 0.750 | 0.739 | 0.730 |

| K (τ = 0.02) | 5 | 10 | 25 | 50 | **100** |
|---|---|---|---|---|---|
| F1 | 0.757 | 0.763 | 0.767 | 0.767 | **0.765** |

(The old forced copy scores 0.733 and nn1 0.732.)

- **A very sharp kernel** (τ 0.005) collapses towards copying the top few hits.
- **A flat kernel** (an unweighted majority of the top 100) is *worse* than copying, because it lets distant genera outvote
  close relatives.
- **The useful range is narrow,** τ ≈ 0.01–0.02. Beyond the first ~25 neighbours, K hardly matters, because the kernel has
  already given them almost no weight.

### What the kernel does not capture

1. **Absolute distance.** Because the kernel is relative to the best hit, a query whose best hit is 0.88 gets the same weight
   profile as one whose best hit is 0.99. That is why q is over-confident far from the reference (the table in §2).
   - E3's clade prior does not fix this. With Σw at a median 13 (≥ 0.865) and 20 (< 0.865), the α = 2 prior carries 14% and
     9% of the estimate respectively. It shrinks *less* for distant queries, the opposite of what the calibration needs.
   - **Remedies:** a calibration map conditioned on rank-1 identity (§2), or a prior weight α that grows as rank-1 identity
     falls.
2. **Tree topology.** 16S identity to the query is not a path on the tree. Two neighbours at 0.95 can be sisters, or lie on
   opposite sides of the query. Parsimony on a tree counts a clade once and sees which side the query branches from.
   - In the pilot this mattered only below the family floor. There, parsimony on PICRUSt2's placement tree beat the vote by
     +0.023 [0.005, 0.045].
   - Above the floor, the vote was as good or better: local HSP − vote = −0.0067 [−0.011, −0.002].
3. **Sampling density.** A heavily sequenced genus gets many neighbours. Species deduplication (production) removes
   near-copies, but a genus with 40 sequenced species still outvotes a sister genus with 3.
   - **Remedy (untested, `README.md` §4 item 2):** average within genus first, then weight the genera.

## 4. How this affects the flux behaviour of the models

### What has been measured, and what has not

| Change | Measured flux effect | Source |
|---|---|---|
| Re-pricing only (E3's q on the existing union genes), n ≥ 2 | Truth-absent gene-backed flux (Stage O's TAF, flux through reactions the true genome lacks, as a share of its denominator D) falls by 0.0172 [0.0118, 0.0221], past the SESOI | Stage O, confirm half |
| Re-pricing only, n = 1 | Not established: −0.005 [−0.011, +0.006] | Stage O |
| Re-pricing only, 80 production models | Growth unchanged; median 1.7% of flux re-routed | E3 downstream study, `deployment_d100/downstream_e3` |
| **Adding and dropping genes (this proposal)** | **Not measured.** No model has been built from a consensus genome. | — |

Everything below about membership changes is a mechanism or expectation, not a result.

### The three ways the method reaches the flux

1. **Which reactions exist, and so which phenotypes are possible.** FBA can only route flux through reactions in the model.
   - Adding about 51 ECs and dropping about 90 per genome changes which substrates support growth, which by-products can be
     secreted, and which cofactors must be imported.
   - Accessory catabolic pathways are the most strain-variable functions. Examples are sugar and aromatic utilisation, which
     drive Biolog-type phenotypes.
   - A copied genome brings *its* accessory set; of the ECs the vote drops from a copied genome, 33% are true. The vote
     replaces that set with the clade's common one.
   - **Expected:** fewer false growth calls on substrates only the copied relative can use, and some true accessory
     capabilities lost. The pilot's gene-level numbers (true ECs gained ≈ lost, false ECs −38 per genome) suggest phenotype
     precision should improve with recall roughly unchanged. That is a prediction, not a measurement.
2. **How flux is routed among alternatives (the prFBA objective).**
   - Today, 61–86% of genomes have p = 1 on every gene, so all gene-backed reactions cost 0.01. Among isozymes or alternative
     pathways, the LP then chooses only by stoichiometry and total flux.
   - With q, the cost becomes max(0.01, 1 − q). Every included reaction has q ≥ 0.5, so it costs at most 0.5, while gapfilled
     and gene-less reactions cost 1.
   - The LP will therefore prefer the pathway most relatives carry. This is the mechanism Stage O measured at n ≥ 2. Extending
     it to n = 1 is the new part.
   - Stage O's n = 1 test gave no clear gain. It re-priced only, so it tested this channel alone, without the membership
     change.
   - Use calibrated q here, or distant genomes will look more certain than they are.
3. **Gapfilling.**
   - A consensus genome carries more of its clade's core pathways and fewer idiosyncratic ones. It may need fewer gapfilled
     reactions for biomass on the gapfill medium; dropped accessory genes may need more on other media. The net effect is
     unknown.
   - This matters because gapfilled reactions are forced for growth (median 100% active) and are rarely genetically supported
     (8.4%).
   - Offering sub-threshold relatives' reactions to the gapfiller first (§2) is the lever that would make the gapfilled part
     of the network more plausible.

### Risks specific to this method

- **Mosaic networks.** The genome is assembled from many relatives, so it can combine pathway variants that no single real
  organism carries.
  - That can create redundant routes, or energy-generating cycles (ATP from nothing).
  - The C12 ATP-loop gate must be re-run on consensus-built models; the gem-flux pilot already gates 2 of 11 bacterial models
    after glucose gapfill.
  - Computing q at the role or complex level (§2) limits half-built complexes. It does not prevent mosaic loops.
- **Models below the family floor.** prFBA abstains there today. The vote would produce a genome (pilot F1 0.58 vs PICRUSt2
  0.60) whose q is the least calibrated (§2).
  - Whether to build those models, abstain as now, or build them only with calibrated q and a flag is a design decision, and
    it is yours.
- **Donor sequences.** An added function needs a protein: for example, the PATRIC feature of the highest-weight neighbour that
  carries it.
  - This means fetching features from more genomes than today's n reps.
  - Under the BV-BRC-annotation-only rule, PATRIC features only, which also removes the mixed-vocabulary problem that left
    about 55% of E3 features on k/n.

### The test that would settle the flux question

Add a consensus-genome arm to the two harnesses that already exist:
- **Stage O's harness** (the 360 amplicons). Reads out truth-absent flux and the confirm-half split.
- **The GEM flux validation** (`gem_flux_validation/`, running now in another session). Compares a truth-genome GEM with the
  probabilistic-genome GEM on Biolog C/N/P/S and the 54 ATP media, with pFBA/FVA and prFBA fluxes.

Compare three genomes for each amplicon:
- the old copy or union with k/n;
- the old set with E3 (today's shipped default);
- the consensus set with calibrated q.

Score growth or no-growth agreement with the truth GEM per medium, flux agreement, the number of gapfilled reactions, and
the ATP-loop gate rate. Pre-register the rule first, as for the pilot.

## 5. Decisions this needs from you

1. **Membership threshold.** Keep q ≥ 0.5, as validated, or keep all q > 0 at low p and let the LP price them? The latter
   enables more pathways, including many false ones (q < 0.5 pairs are true 3–38% of the time).
2. **Below the family floor.** Build, abstain, or build with a flag?
3. **Unit of consensus.** PGFam (the cache and E3 code exist), or role/reaction (aligned with the template, handles complexes)?
4. **Scope of the next run.** The full EC-level benchmark on all 63,871 cells (the vote takes minutes), or go straight to the
   flux harnesses above.
