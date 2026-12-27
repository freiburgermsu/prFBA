# GEM flux validation: truth-genome GEM vs probabilistic-genome GEM on media panels

Status: design frozen 2026-12-09 ~9:30 PM CST, after the truth-only pilot (below) and
before any probabilistic-genome model was built. Changes after this point are listed under
"Amendments" with their reason. Amendment 1 (10:05 PM CST) was made before any
probabilistic-genome model was built or scored. Amendment 2 (10:45 to about 11:10 PM CST)
changes scoring only and was made while the main run was in progress, with partial per-arm
medians on 19 to 29 organisms seen (see the amendment). Amendment 3 (about 11:20 PM CST to
12:20 AM CST on 12-10) also changes scoring and reporting only, with medians on 52 organisms
seen. Post-run additions (2026-12-10 morning) add reports and reproducibility only; see
the end of "Amendments". Amendment 4 (2026-12-11) extends the MAG arm down to 0.02%
completeness on the same organisms, after the main results were known.

## Question

The 16S region validation and the synthetic-MAG validation on the 10,000-organism panel score
the selected reference genomes against the source organism at the gene level (PGFam gene
capture). Neither scores the object prFBA actually simulates: the metabolic model. Here, for a
sample of panel organisms, the **true source genome** and the **probabilistic genome** prFBA
builds for that organism from its 16S amplicon or its synthetic MAG are reconstructed into GEMs
by one procedure, and the two models are compared on media panels: growth, ATP yield and flux
distributions.

## What is held fixed (only gene content varies)

- **Genome to model input:** one feature per distinct BV-BRC PATRIC function string of the
  genome set, which is the production merge's key, with the string as its RAST term, unsplit
  (production default). Truth is the same merge over the source genome alone.
- **Draft:** production's rule, `MSBuilder(...).build_base_model(id, "0",
  allow_all_non_grp_reactions=True, annotate_with_rast=False)` plus ATPM.
- **Template:** set from the source organism's true lineage (`phenotype_arm.template_for`)
  and identical for every arm of one organism.
- **ATP correction and gapfill:** the A-C13 phenotype pass's inlined `build_and_gapfill`
  (`phenotype_fold.gapfill_block`), with MSATPCorrection on the 54 ModelSEED ATP media against
  Core-V6, then MSGapfill, then the gapfiller's reversals applied.
- **Gapfill medium: KBase `Carbon-D-Glucose`** (glucose 5, O2 10, NH3, Pi, SO4, metals). It
  is not one of the scored Biolog media (Minimal = 0 in `media_list_with_meta.txt`). Six
  Biolog media offer no compound beyond it and are not scored (Amendment 2), so no scored
  medium is the gapfill medium in disguise.
- **Pins:** ModelSEEDpy c2e31a0 (clone via PYTHONPATH, checked at start), ModelSEEDTemplates
  21a8084 (`-c12run`) and ModelSEEDDatabase e8446e3e. Gurobi 13.0.1 runs with one thread per
  worker.
- **Compute:** Gurobi on CPU. Gapfilling (about two thirds of a model's time: 69% in the
  glucose pilot, 66% in the main run) and ATP correction (25% in both) have no GPU path. MSCommunity's batched GPU LP solver (PDHG on cupy) was
  tried on the 329 Biolog growth LPs of two saved models on 2026-12-09: it did not converge
  at tolerances 1e-4 to 1e-8, called growth wrongly on 83 to 322 of the 329 media, and took
  2.9 to 110 s against Gurobi's 1.4 to 1.8 s. MSCommunity's CPU backend on the same LPs
  agreed with Gurobi on 329 of 329 (largest difference 6e-14), so the LPs were built
  correctly. Andrew's decision: everything runs on Gurobi on CPU.

## Pilot (truth models only, 15 genomes: 6 gram-negative, 5 gram-positive, 4 archaea)

Readouts were chosen from truth-model variation alone (`data/pilot/`, `scripts/pilot.py`,
summary `scripts/pilot_summary.py` -> `data/pilot/pilot_summary.json`). The numbers below are
from the re-run with Amendment 1; the first run is kept in `data/pilot_prefix_v0/`.
- **Gapfilled on complete medium:** all 15 truth models pass the gate and grow, and grow on 0
  of the 329 Biolog media, which reproduces the 2026-10-13 dead-panel result (SPEC D11) on
  genome-built models with current pins. Complete-medium gapfilling only adds what a rich
  medium lacks, so biosynthesis is never completed.
- **Gapfilled on glucose minimal:** every truth model grows on glucose. Those that pass the
  gates grow on 8–14 Carbon, 1–7 Nitrogen, 1–2 Phosphate and 1–2 Sulfate media
  (gram-negative, 5 of 6), on 2–6 Carbon, 1–7 Nitrogen, 1–2 Phosphate and 1 Sulfate
  (gram-positive, 4 of 5), and on 2, 2, 1 and 1 (archaea, 1 of 4).
- **ATP loops (gate failures on glucose):** 5 of 15 truth models make ATP from water and
  protons (sanity gate ATPM 100–1000): 1 of 6 gram-negative, 1 of 5 gram-positive, 3 of 4
  archaea. The drafts after ATP correction are clean (genome-scale ATP on `empty` = 0 in all
  15); each loop runs through 1–3 reactions the glucose gapfill added (for example
  NaMN adenylyltransferase and NAD-pyrophosphatase run backwards, rxn02155/rxn02154, beside
  acetate kinase and phosphotransacetylase; or PQQ methanol dehydrogenase rxn00847 with
  rxn00430 and rxn00749). ModelSEEDpy's own `MSGapfill.integrate_gapfill_solution` gives the
  same reaction sets and directions in all 5 (`scripts/diag/diag_gf3.py`,
  `data/diag/diag_gf3.jsonl`), and each
  integrated model fails the gapfiller's own `empty` ATP test condition: the pinned MSGapfill
  returns solutions that violate its test conditions. **Not repaired:** the gate stays as
  specified, a gated model is counted (Denominators), and the gate pass rate per arm is
  reported as a result. A loop-pruning step would be a non-production step that could act
  differently on truth and arms. The pre-fix claim that minimal-medium gapfilling fails the
  gate (phenotype_arm docstrings, 2026-10-13) holds for a minority of bacteria (2 of 11 here)
  and most archaea, not in general.
- **ATP media:** the core ATP vector is positive on 0–18 of the 53 substantive media
  (`empty` excluded), and the genome-scale vector after glucose gapfill on 6–26 for the
  models that pass the gates.
- **Time:** 76–168 s per model (median 96–136 s by template), of which the gapfill takes
  41–117 s and ATP correction 9–41 s.

## Sample and arms (`scripts/plan.py`, `data/main/plan.json`)

- **Pool:** 1,654 panel organisms for which, under self-exclusion, both 16S arms answer and
  the 100%-complete, 0%-contaminated synthetic MAG resolves (FullLength16S and V4 at
  exclude_0.987; MAG exclude, panel sketch). The pool is conditioned on all three answering.
  Every number from it is quoted with that condition.
- **Sample:** 195 bacteria, proportionally stratified by template x V4 selection size
  (1 | 2 | >=3), ranked by sha256("gemflux-v1|"+genome_id), plus all 5 pool archaea.
- **Arms:**

| arm | genomes merged | role |
|---|---|---|
| truth | the source genome | reference |
| s16_fl_excl | FullLength16S, self-excluded at 0.987 | primary 16S |
| s16_v4_excl | V4, self-excluded at 0.987 | primary 16S |
| s16_fl_incl | FullLength16S, self-included | near-ceiling |
| s16_v4_incl | V4, self-included | near-ceiling |
| mag_c100_excl | MAG 100% complete, 0% contamination, ANI-95 exclusion | primary MAG |
| mag_c50_excl | MAG 50% complete, 0% contamination | completeness |
| null_family | one other panel genome of the family, another genus | taxonomy floor |
| null_template | one other panel genome on the template, another phylum | floor |

- **Selection checks:** 16S references are recomputed from the 100-hit records with the
  shipped exact-tie union selector (P3 on, as the builders run it). They equal
  `prfba_selection.json` in 800 of 800 lists. MAG picks are recomputed from the stored panel
  skani hits and equal the stored anchor and n_selected in 400 of 400.
- **Weights** (read by the prFBA objective only; the model depends only on the function set):
  k/n. For 16S arms with two or more genomes this is replaced by the shipped E3 estimate,
  computed leak-free as in the 10k-panel gate: the source and its species are kept out of the
  clade prior under exclusion. MAG arms keep k/n, as the MAG pipeline ships.

## Readouts (one model per distinct function set; `scripts/run_models.py`)

- **Gates:** `sanity_gate` (no biomass and no ATP on water and protons), growth on the
  gapfill medium, no gapfill error, and genome-scale ATP on `empty` == 0.
- **Biolog panel:** bio1 on 329 media (167 C, 85 N, 47 P, 30 S), growth call at > 1e-5.
- **ATP-correction media:** the core ATP vector of the draft, and the genome-scale ATP yield
  after gapfill, on the 53 substantive media (positive at > 1e-6).
- **Fluxes:** pFBA on glucose, on complete medium, and on every Biolog medium where the truth
  model or the arm's model grows. FVA (95% of optimum) on glucose for every rxn reaction.
- **prFBA:** the tuned objective (exchange weight 1, linear cost, gapfilled p = 0, bio1 floor
  95%, carbon uptake <= 100) on glucose, with the arm's shipped weights and with two-tier
  weights (every gene-backed p = 1).
- **Structure:** draft and final reaction sets, and gapfill burden.

## Metrics (one cell = organism x arm, scored against that organism's truth model)

1. **PRIMARY, growth phenotype:** Jaccard of the growth-positive Biolog media sets, over
   organisms whose truth model grows on at least one scored Biolog medium (informative).
   Hamming, sensitivity, precision and MCC over the 323 scored calls are reported beside it
   (329 Biolog media less the 6 of Amendment 2).
2. **PRIMARY, flux:** Ruzicka similarity of the pFBA flux vectors on glucose,
   S = sum_r [same sign] min(|a_r|,|b_r|) / sum_r max(|a_r|,|b_r|), over the union of rxn
   reactions (absent = 0), plus the same on exchange fluxes.
3. Per-medium flux agreement: the mean internal and exchange Ruzicka, and the log2 growth
   ratio, over media where both models grow.
4. ATP-correction media: Jaccard and Hamming of the positive sets, and Spearman of the yields,
   for the core and genome-scale vectors. A truth vector with no positive medium is
   unscoreable for that vector (D18 analogue).
5. Face-robust check of item 2: Jaccard of the FVA-required reaction sets (the 95% range
   excludes 0) on glucose.
6. prFBA weighting effect, at n >= 2 only:
   Ruzicka(arm prFBA with shipped weights, truth prFBA two-tier) minus
   Ruzicka(arm prFBA two-tier, truth prFBA two-tier).
7. Context: reaction-set Jaccard (draft, final), gapfill burden, and PGFam F1 of the exact
   references. Spearman of PGFam F1 against items 1 and 2 across cells.

## Denominators and statistics

- A truth model that fails a gate makes its organism unscoreable, counted. A gated arm model
  is excluded from that arm's metrics and counted. An arm with no references (MAG c50
  abstention, a null without a candidate) is counted as abstained and not scored. All
  headline numbers are conditional on answering, and the pool's conditioning is stated.
- Arm summaries are medians and means with 95% bootstrap intervals over organisms (2,000
  resamples, seed 1729).
- Paired comparisons (each method arm against null_family and null_template; FL vs V4 vs MAG)
  use the Wilcoxon signed-rank test on organisms scoreable in both arms, with BH-FDR across
  the declared family of tests. The family is the six method arms against each null plus
  FL excl vs V4 excl, MAG c100 vs FL excl and MAG c100 vs V4 excl, on the Biolog Jaccard,
  internal and exchange Ruzicka: 45 tests.
- The headline is over all scoreable organisms; archaea (5) are also reported separately, and
  a sensitivity analysis excludes them.
- **Identity control:** the truth model is rebuilt from scratch for 20 organisms and must
  reproduce the reaction set, gapfill solution, Biolog vector and glucose growth exactly.

## Amendments

### Amendment 1 (2026-12-09 ~10:05 PM CST): integrate the gapfiller's auto-sinks

Made before any probabilistic-genome model was built or scored; the main-run smoke had built
one truth model, which was deleted.
- **Change:** besides its template reactions, the gapfill solution's auto-sink demand
  reactions are integrated with the solution's direction (`DM_` of `MSGapfill.auto_sink`:
  cpd01042 p-cresol, cpd02701 S-adenosyl-4-methylthio-2-oxobutanoate, cpd03091
  5'-deoxyadenosine, cpd11416 biomass, cpd15302 glycogen(n-1)). A solution reaction that is
  neither a template reaction, an auto-sink nor an exchange now aborts the build instead of
  being dropped silently, and every exchange of the solution must exist after integration.
  The gapfill record lists the sinks (`gapfill.sinks`), and the identity control compares
  them.
- **Why:** `phenotype_fold.gapfill_block`, whose integration this design copies, keeps only
  solution reactions whose id is a template reaction. MSGapfill adds a demand reaction to its
  gapfill model for each auto-sink compound the draft lacks. A glucose solution that completes
  biotin synthesis needs `DM_cpd02701_c0` for the byproduct of BioA's S-adenosylmethionine
  amino donor. Dropping it left biomass infeasible: in the first pilot, 4 of 5 gram-positive
  truth models gapfilled on glucose did not grow on glucose (one not even on complete medium).
  With the sink integrated, all 4 grow (0.21–0.76). Complete-medium gapfilling supplies
  biotin and never needs a sink (0 of 15 pilot solutions), which is why the production
  phenotype pass, which gapfills on complete medium, never met it.
- **Check:** ModelSEEDpy's own integration gives the same reaction set as the amended rule on
  the 6 genomes checked. Only the gapfilled reactions' bounds differ: ±100 there, ±1000 here,
  as `gapfill_block` sets them.
- The rule is applied identically to the truth model and every arm.

### Amendment 2 (2026-12-09, ~10:45 to ~11:10 PM CST): scoring fixes from the code review

Scoring only; no model is rebuilt. Made after an adversarial code review of `score.py`
(two verifiers per finding), while the main run was in progress. The edits were made over
about 25 minutes, and during them the revised scorer was tested on copies of the 19 to 29
rows then finished, printing per-arm medians; the review's verifiers also quoted per-cell
values from the first 15 to 21 rows. So these choices were not blind to partial results.
Two safeguards follow from that: the as-frozen Biolog metric (all 329 media) is reported as a
labelled sensitivity (`biolog_jaccard_329`), and the paired tests are also computed over the
27-test family the scorer declared before the amendment (`paired_family27`, its own BH), with
the number of tests whose call at q < 0.05 is the same in both families
(`family_agreement`).
- **Six Biolog media are not scored.** A Biolog medium whose available compounds (maxFlux >
  0) are a subset of the gapfill medium's tests no substrate: Carbon-a-D-Glucose,
  Nitrogen-Ammonia, Phosphate-Phosphate and Sulfate-Sulfate (glucose/NH3/Pi/SO4 base media),
  Carbon-D-Glucose-Palsson (glucose capped at 1.8), and Phosphate-D-Mannose-1-Phosphate (its
  named substrate is missing from its definition). Growth on the first five is not strictly
  forced (they lack the gapfill medium's Ni and molybdate, and their bounds differ), but every
  model in the first 15 rows grew on all five (the full-run count is
  `meta.nontest_growth`), so they were shared positives in every cell, nulls included:
  a null_family cell scored Biolog Jaccard 1.0 from them alone, and the informative filter
  could never fail. The rule is computed from the pinned media file (`score.nontest_biolog`)
  and applies to every Biolog readout, including the informative filter and the per-medium
  flux means. 323 media are scored.
- **ATP Hamming** is now unscoreable when the truth vector has no positive medium, as item 4
  says; it was computed regardless.
- **Paired family:** all six method arms are tested against each null, as written above; the
  code had tested three (27 tests).
- **Archaea are reported separately** (`arms_archaea`), and the bacteria-only sensitivity
  covers the internal and exchange Ruzicka and the Biolog Jaccard and repeats the paired
  family with its own BH (`paired_bacteria`).
- **Gate pass rate per arm** is also reported over every organism with a row, truth-gated
  ones included (`meta.gate_rate_all_organisms`), so arm rates are comparable with the
  truth's. The arm metrics stay conditional on a scoreable truth.
- **Item 7** is also reported pooled over all scored cells (`f1_spearman_pooled`), and over the
  cells of the self-excluded 16S arms, MAG c100 and the two nulls
  (`f1_spearman_pooled_excl_and_nulls`, the cells F17C plots: the self-included arms are the
  truth's own model for 196 of 200 organisms with full-length 16S and 60 of 200 with V4
  (`meta.plan_same_model_as_truth`), and MAG c50 is the c100 model for 181 of 196 organisms), beside the
  per-arm values. Cells of one organism are not independent, so both are descriptive.
- Item 3 also reports the signed mean log2 growth ratio beside the mean absolute one.
- **Genome-scale ATP values are not yields**, so item 4's Spearman is reported for the core
  vector only. The core vector (MSATPCorrection) takes up each substrate at 1, as
  `atp_medias.tsv` gives it. The genome-scale vector (`phenotype_arm.atp_yield_vector` on
  `load_atp_media_panel`) opens every medium compound at 1000 and caps every other exchange's
  excretion at 100, and ATPM at 1000. Its optima are set by those caps: re-solving the truth
  model of 1094.9 reproduced the stored Glc.O2 1000, Glc 287.5, Pyr.O2 237.5 and Ac.O2 212.5
  (50 acetate x 4.25 under the CO2 cap), against yields of 21.25, 4.75, 7.125 and 4.25 at an
  uptake of 1, and in the first 21 rows 1,051 of 2,928 positive entries were exactly 1000.
  The positive sets (Jaccard, Hamming) and the empty-medium gate do not depend on the values
  and are kept.
- **Placeholder families:** `select_10k.py` fills a missing NCBI rank with
  `unclassified_<rank>:<name>`, so the plan's `null_family` guard against a source without a
  family never fired, and 4 sources drew a "family" null that shares only a class or phylum
  (3066226.3, 1697795.5, 1378168.13, 2060325.13; median PGFam F1 0.25, as for the other-phylum
  null, against 0.52 for the 179 real family nulls). These cells are scored as abstained
  (`abstain_reason: placeholder_family`), as DESIGN's rule for a null without a candidate
  says. Nulls whose genus label is a placeholder within a real family are kept.
- **PGFam F1 is unscoreable** when no selected reference carries a PGFam (upstream's
  `pred_empty`); it was recorded as 0 in 6 cells whose GEMs were built from 54 to 1,399
  function strings.

### Amendment 3 (2026-12-09 ~11:20 PM to 2026-12-10 ~12:20 AM CST): second code review

Scoring and reporting only; no model is rebuilt and the primary metrics are unchanged. Made
after a second adversarial review (of `score.py`, `tables.py`, the generated paper text and the
decks), while the main run was in progress; the revised scorer was again tested on a copy of the
52 rows then finished, printing per-arm medians, so these choices were not blind to partial
results either.
- **Biolog companion metrics cover the Jaccard's organisms.** Hamming distance, sensitivity,
  precision, MCC, and the gained and lost counts are now scored only where the truth model grows
  on at least one scored Biolog medium, as the Jaccard is. Before, Hamming and the gained and
  lost counts were scored for every organism, and precision wherever the prediction grew on a
  medium, uninformative truths included, so their summaries covered other organisms than the
  Jaccard's; and MCC was left undefined when the prediction grew on nothing, which dropped
  exactly the worst predictions. MCC is now 0 where it is undefined (the prediction grows on no scored medium or on all of them);
  precision is left undefined when the prediction grows on none, and those cells are counted
  per arm (`n_biolog_pred_empty`).
- **Abstentions by reason over the plan** (`meta.plan_abstentions`): of the 200 organisms,
  null_family abstains for 8 whose family holds no other genus in the panel and for 13 whose
  NCBI family is a placeholder (4 of these drew a placeholder-family null, scored as abstained
  under Amendment 2; 9 had no candidate); mag_c50_excl abstains for 4. Each arm's abstentions
  among the scoreable organisms keep their reason (`arms.<arm>.abstain_reasons`).
- **Identity of arm models** recorded over the plan: `meta.plan_same_model_as_truth` (the
  self-included arms whose function set equals the truth's: 196 full-length, 60 V4) and
  `meta.plan_c50_same_model_as_c100` (181).
- **Generated text and slides are guarded.** `scripts/paper_text.py` and the GEM slides choose
  every result-dependent word (direction, significance, order, equality, "all") from the numbers
  with one predicate per claim; a paired call is "ahead" only at BH q < 0.05 over at least 5
  organisms, with the direction from the median difference and the mean breaking a zero median.


### Post-run additions (2026-12-10, ~9:40 to ~10:45 AM CST): after the scored results

Made after an independent verification of the generated text, decks and manuscript
(five checkers, two refuters per finding), with every result known, and checked by a second
verification of the changed text (four checkers, two refuters per finding). None changes a metric,
a test or a call in the declared family; each adds a report or makes one reproducible.
- **The as-planned Biolog score in the paired family** (`paired_329`): the 45 declared tests
  with `biolog_jaccard_329` in place of `biolog_jaccard`, BH over the same 45. Amendment 2's
  safeguard reported the 329-media medians but no test on them, and the medians reverse V4 and
  the same-family baseline (0.56 against 0.57). On this family one call changes: V4 against the
  same-family baseline on growth sets is no longer ahead (median difference 0, q = 0.74). The
  paper and RESULTS.md report it.
- **Reproducible flux similarity.** `ruzicka()` summed over a set, whose iteration order changes
  with Python's per-process hash seed, so a rerun of `score.py` differed in the last digit and
  could turn an exact tie (a zero paired difference, which Wilcoxon drops) into a nonzero one.
  It now uses `math.fsum` over sorted keys; two runs under different `PYTHONHASHSEED` give
  byte-identical `cells.csv` and `summary.json`, and no reported value (at 3 decimals), zero or
  call differs from the run the text was first written from.
- **Where the ATP loops come from** (`scripts/diag/loop_origin.py`, `data/main/loop_origin.json`):
  for each of the 166 distinct gated models (181 builds, 251 cells), switching off the
  reactions the glucose gapfill added (`gapfill.new_rxn` and `sinks`; reversals left open, which
  can only add flux) removes the ATP from water and protons in all 166, the 31 truth models
  included. This confirms on the main run the pilot's finding that the ATP-corrected drafts
  are loop-free and that each loop needs a gapfilled reaction; which reactions carry each
  loop (1 to 3 in the pilot) and the upstream-integration check were traced on the pilot only.

### Amendment 4 (2026-12-11, written ~2:40 to ~2:50 PM CST, before any of its models was built): the MAG arm down to 0.02% completeness

Asked by Andrew on 12-11 ("build and test this same panel against MAGs down to and below the 1%
completion level until the simulated function matches that of the V4"; "yes, run the direct test"),
after the main results. **Not blind:** the main run's results were known, and so was a post-hoc
floor analysis (`scripts/diag/mag_lowc_picks.py`, `data/main/mag_lowc_{picks,bounds}.json`, 12-10).
That analysis recomputed the MAG picks at 90% to 1% and scored every changed pick that had not been
built at 0. Under that floor the MAG arm stayed ahead of V4 at every completeness to 1% on Biolog,
to 10% on internal flux and to 30% on exchange flux. Those rows are floors, not estimates; this
amendment replaces them with built models.
- **Method unchanged since the run, so the main test is not rerun.**
  - Commits after the run's `e3414a1` touch `gem_flux_validation/`, the decks and figures, and
    `mag_pipeline/`.
  - The `mag_pipeline/` changes are read-mapping flags for metagenome reads (`-N`, `-p`), gene DNA
    in built genomes (functions, aliases and k/n unchanged: `analysis/gene_dna`), and memory floors.
  - The selection, synthesis, E3 and objective code last changed on 11-15.
  - The pins are unchanged: ModelSEEDpy c2e31a0, templates 21a8084, ModelSEEDDatabase e8446e3e.
  - The extension uses the same code and pins.
- **Drafts:** none are new. Every tier's panel skani hits already exist (`plan_lowc.py`'s docstring
  lists them):
  - the main grid: 90, 70, 50 and 30%;
  - the low-completeness sweep (`synth_mags.py`, whole fragments): 25, 20, 15, 10, 7, 5, 3, 2 and 1%;
  - the sub-1% sweep (`lowc_sub1/synth_trunc.py`, the overshooting fragment cut, so a draft's size
    tracks its target): 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03 and 0.02%. Its 2% and 1% bridge the
    two generators.
- **Sample:** the same 200 organisms. Only organisms with a scoreable truth (169) are built and scored.
- **Exclusion regimes** (`lowc_sub1/REPORT.md`):
  - **`fixed` (primary).** The main run's rule (`gemrun`), plus the references the source's own 100%
    draft finds at ANI ≥ 95. A few-kb draft can read a same-species reference below 95 and keep it.
    `fixed` equals `gemrun` at 100% (checked 200/200), so its 100% arm is the main run's.
  - **`gemrun`** is reported for continuity.
  - **`v4matched`** (sensitivity) also removes the panel genomes the V4 cell removed. It has its own
    100% arm, and only 80 of 200 organisms resolve under it at 100%.
- **Picks:** `plan_lowc.py` (`data/lowc/plan.json`), the main run's selection code.
  - Checks, all 200/200: gemrun 100% and 50% picks equal the main plan's, and fixed equals gemrun
    at 100%.
  - 282 distinct function sets were not built in the main run. 227 belong to organisms with a
    scoreable truth.
- **Build:** `run_lowc.py` (unit `gemflux-lowc`, FM, Gurobi on CPU, 10 workers).
  - It uses `run_models.build_model` and the main run's readouts.
  - pFBA runs on every medium where the model or the truth model grows. The truth's growth set comes
    from the main run's record; the truth is not rebuilt.
  - prFBA objective readouts are not computed.
  - **Identity control:** 10 organisms' main-run MAG 100% models are rebuilt in this runner and must
    reproduce the main record (`identity_control.compare`). Their pFBA flux differences are reported.
- **Scoring:** `score_lowc.py` applies `score.score_cell` and `score.model_gates` unchanged, against
  the main run's truth record. A cell whose function set was built in the main run takes the main
  run's model record.
- **Comparison:** per regime, tier and primary readout (Biolog Jaccard, internal and exchange
  Ruzicka), the MAG arm against `s16_v4_excl` on organisms scoreable in both. Each comparison
  reports n, the median and mean difference, and the 95% bootstrap CI of the mean (2,000 resamples,
  seed 1729). The test is Wilcoxon signed-rank.
  - The `fixed` family is every tier below 100% × 3 readouts, BH over 66 tests. `gemrun` has its own
    66-test family, and `v4matched` its own 69, since it includes its own 100% arm.
  - **Ahead** follows the main family's rule: q < 0.05 over ≥ 5 organisms, with the direction from
    the median and the mean breaking a zero median.
- **"Matches V4"** is declared per readout and for all three together. The tiers are walked from
  100% down through `synth_mags` to 1%, then `synth_trunc` from 0.5% to 0.02%.
  - The **first tier at which the MAG arm is not ahead** is reported, with at least 20 pairs.
  - So is the **highest tier below which it is never ahead again**.
  - **Parity** means the mean difference's CI includes 0. **Crossover** means V4 is ahead by the
    same rule.
  - If the arm is still ahead at the last tier with ≥ 20 pairs, the result is "not reached before
    the MAG arm stops answering". The tiers below are reported descriptively.
  - The answer rate is reported per tier: an abstaining MAG gives no model.
- **Scorer test (~3:05 PM CST, before the build finished).** `score_lowc.py` was run on the
  smoke run's output: one organism's new model, plus every cell whose model the main run had
  built. So per-tier paired results were seen on those cells only, mostly organisms whose picks
  match their 100% picks, before the full build finished.
  - Its V4 and MAG 100% cells reproduced the main run's `cells.csv` (1,437 of 1,437 values).
  - One change followed: the 100% row of `fixed` and `gemrun` now carries the main family's
    test (q from BH over 45, with n and p asserted equal). It is not in the extension's family,
    and without that test it read as "not distinguishable".
  - No rule above was changed.
- **Scorer additions (~3:20 PM CST, after the smoke-partial numbers, before the full scores).**
  None changes a declared call; each adds a report or closes a gap in a declared rule.
  - **Changing population.** The organisms that answer differ from tier to tier, so a tier's lead
    can grow without any change in quality: at 0.5% the paired lead was larger than at 100%, while
    56 of 59 cells were their own 100% model. Each tier therefore also reports:
    - `c100_diff_on_tier_pairs`: the 100% MAG − V4 difference on that tier's paired organisms;
    - `vs_own_c100`: the tier's MAG score against the same organism's own 100% MAG score (median,
      mean, bootstrap CI, Wilcoxon, the fraction with an identical model). This is the readout
      that isolates completeness.
  - **Pair floor on `never_ahead_from`.** It now counts only tiers with ≥ 20 pairs, like
    `first_not_ahead`. A tier with fewer pairs is "not distinguishable" through lost power, not a
    match.
  - **Parity and crossover are emitted per tier.** Parity is the mean difference's CI including 0;
    crossover is V4 ahead. Each is also given per readout as its first tier with ≥ 20 pairs.
  - **`same_model_as_v4`** counts paired organisms whose MAG and V4 arms have the same function set,
    which makes their tie true by construction.
- **Results and post-verification changes (~4:25 to ~5:10 PM CST, after the full scores).**
  The full scores were read first. A verification workflow then tried to refute them (findings
  in `data/lowc/RESULTS_lowc.md`, "Caveats"). No declared call changed; the changes below
  are wording, added reports, and one fix that does not touch the results.
  - **Result under `fixed` (primary).** The MAG arm is still significantly ahead of V4 on all
    three readouts at 0.2%, the last level with ≥ 20 pairs (36 pairs). The walk ends "not
    reached". Below that level, too few MAGs answer to test a match.
  - **Verdict wording.** "Matched at X" became "no longer significantly ahead from X". The
    verdict also states whether the mean difference's CI includes 0 there (parity) or still
    excludes 0 (lost significance). Under `v4matched` the 100% row is the second case on
    Biolog and internal flux.
  - **Added to the scorer (`score_lowc.py`).**
    - `median_src_bp_scored` (the drafts behind the paired tests), next to the median over all
      drafts.
    - `vs_own_c100.changed_models_only`.
    - `q_bh_testable_only`: BH over the tests with n ≥ 5. It is a sensitivity only; calls stay
      on the declared family.
    - The printout no longer shows a placeholder difference for tests with n < 5.
  - **Re-scored after these changes.** `cells.csv` is byte-identical. Every declared field in
    `summary.json` is unchanged (n, differences, p, q, call, parity, crossover, `vs_own_c100`,
    the matches-V4 points); only the verdict wording differs.
  - **`results_lowc.py` computes the numbers on its page.** That includes the caveats: the
    completeness control, composition, the population view, the exclusion asymmetry and the
    generator switch. Three things are typed in: the run's clock times, the worker count, and
    caveat 8's counts (5 of 12 and 50 of 93), which come from the verification's pFBA check.
  - **The method audit covered committed code only.** The consensus vote
    (`region_validation/shared_reference/picrust2_matching_review/`, another session's) is a
    candidate under evaluation and is not adopted into prFBA. That session runs its own GEM
    harness on it (`consensus-gem-run`, launched 12-11 2:07 PM CST), so it is not repeated
    here.
  - **Per-process temp file names in `run_lowc.py` and `run_models.py`.** Two workers building
    the same function set could race on one `.tmp` path. This run's 215 model files and
    identity control are unaffected.
  - **Key verification finding: exclusion asymmetry.** It bears on the main result too.
    - For 118 of 169 scoreable organisms, the MAG's 100% pick is a genome that V4's
      `exclude_0.987` rule removed. The lead comes mostly from those organisms (Biolog median
      +0.30, against 0 on the other 51).
    - `v4matched` removes those genomes from the MAG too. Under it, the MAG is not
      significantly ahead at any level.
    - A V4 arm under the MAG's species-level rule was sized, not built
      (`scripts/diag/v4ani95_picks.py`, `data/lowc/v4ani95_picks.json`). 472 of its 724
      distinct picks lie outside the MAG's 9,997-genome skani panel, so their ANI to the
      source must be computed before such an arm is fair.

### Post-hoc addition (2026-12-20, ~5:40 PM CST, after every result): the MAG arm's self-inclusion counterpart

Asked by Andrew on 12-20 for the overview deck's glucose-flux figure ("do the missing self-inclusion tests so that
all of the dashed bars are included in the figure"). The figure draws a source-kept (self-included) bar behind each
16S arm; the MAG arm had none. **Not blind, and degenerate by construction**, as the checks show.
- **Arm `mag_c100_incl`:** the main run's 100%-complete, 0%-contaminated draft (`c100_x0`) with its panel skani
  hits as returned, i.e. `mag_validation`'s `include` regime: no `score_mag.exclude_hits`. Selection, weights (k/n)
  and scoring are the main run's.
- **Script:** `scripts/mag_incl.py`, output `data/mag_incl/` (`plan.json`, `cells.csv`, `summary.json`). Nothing is
  synthesized, searched or built: every function set it needs is already built in the main run.
- **Checks (all passed):**
  - the recomputed picks equal `mag_validation/out/mag_cells_all.csv`'s include rows (anchor and count), 200/200;
  - every pick is the source genome alone, 200/200 (a complete draft finds its own genome at skani ANI 99.98 to 100);
  - so the arm's function set is the truth's (equal `fn_digest`), 200/200, and its model is the truth model;
  - the scorer reproduces the main run's `s16_fl_incl` cells whose model is the truth's (495 of 495 values).
- **Result:** 169 organisms with a scoreable truth; internal and exchange glucose flux Ruzicka 1.00 for all 169,
  Biolog Jaccard 1.00 for all 153 with an informative truth. These are the ceiling, not a measurement: the arm
  cannot score below 1. The 16S self-included arms are close to that: `s16_fl_incl` is the truth's own model for
  196 of 200 organisms (165 of its 169 scored cells; internal flux median 1.00, mean 0.995), `s16_v4_incl` for 60
  of 200 (52 of 168; median 0.92, mean 0.78). Of the three self-included bars, only V4's sits clearly below 1.
- **No counterpart for the two baselines.** `null_family` and `null_template` are other organisms' genomes by
  design, so "source kept" does not exist for them.
