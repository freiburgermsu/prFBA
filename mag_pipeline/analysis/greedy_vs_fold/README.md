# Greedy genomes: build them, or fold their abundance into the nearest QC-passing MAG?

Andrew, 2026-12-11 ~3:15 PM CST: "evaluate the gene capture and phenotypic performance of the greedy genomes and their
resulting GEMs to elucidate whether it is worth building them as separate genomes or just adding their abundances to
the closest QC-passing MAGs."

The salterns greedy genomes have no truth genome. So the test borrows truth organisms from `gem_flux_validation`,
whose 200 organisms already have truth GEMs, Biolog/flux readouts and PGFam F1. It compares two kinds of stand-in
genome, each matched to what the salterns data show:
- the genome a greedy cover builds (a reference at the observed identity tier);
- the MAG a fold would use (a genome at the observed taxonomic distance).

## Step 0 (done before the design below, 2026-12-11 ~3:28 PM CST; `step0_distance.py`, `results/step0_R2_C_D2.json`)

**Source.** The taxfold session's production greedy build of R2_C_D2 (G1m, then the genus fold; read-only). The
22 final MAGs with step-1 references stand as the QC-passing MAGs (production folds onto every one of them).

**Folded vs left standing.**
- The genus fold moved 0.69 M free read pairs into MAGs.
- 6,853 greedy genomes with 2.05 M read pairs stay separate, 75% of the greedy mass.

**The nearest QC-passing MAG of those 2.05 M read pairs** shares at most:

| finest shared rank | share of the read pairs |
|---|---:|
| species or genus | 0.8% |
| family | 14.5% |
| order | 9.3% |
| class | 11.8% |
| phylum | 15.7% |
| none: another phylum | 46.3% |
| unknown: top reference has no phylum | 1.5% |

- Ranks are GTDB for family, genus and species (the fold's own names) and NCBI above (lineages.tsv has no GTDB
  order, class or phylum). MAG lineages are their step-1 references' lineages, not capped by tier.
- **21% of the read pairs are archaeal** (NCBI kingdom Methanobacteriati: haloarchaea), and all 22 MAGs are bacteria.
- **The standing genomes are mostly single-reference:** 88% of the mass has 1 reference, 7% 2, and 5% 3 to 5.
- **Their top-reference identity tier:** species 45%, genus 55%.

## Design (declared 2026-12-11, ~3:40 PM CST, before any new model is built)

**Organisms.** The 200 of `gem_flux_validation/data/main/plan.json`: 195 bacteria and 5 archaea. Truth models,
gates and scoreability are taken as they are there (169 scoreable).

**New arms.**
- One panel genome each, because 88% of the standing mass is single-reference.
- Ranked by sha256(salt "greedyfold-v1" | source | candidate).
- Candidates must be in the PGFam cache, as for the nulls (`plan.null_picks`).

| arm | the genome | stands for |
|---|---|---|
| `g_species` | another genome of the source's species | a species-tier greedy genome |
| `g_genus` | same genus, another species | a genus-tier greedy genome |
| `f_family` = `null_family` (built) | same family, another genus | fold to a MAG sharing a family |
| `f_order` | same order, another family | fold, order |
| `f_class` | same class, another order | fold, class |
| `f_phylum` | same phylum, another class | fold, phylum |
| `f_other` = `null_template` (built) | same template, another phylum | fold, no shared phylum |
| `f_domain` (5 archaea only, reported apart) | a bacterial genome | an archaeon folded into a bacterial MAG |

**Readouts and metrics.** Exactly `gem_flux_validation`'s frozen ones:
- **Phenotype:** Biolog growth-set Jaccard, the primary readout.
- **Flux:** glucose pFBA Ruzicka, internal and exchange.
- **Gene capture:** PGFam F1, recall and precision of the arm genome against the truth genome.

**The two options, per organism.**
- **Separate:** S = 0.447 g_species + 0.553 g_genus, the tier mix of step 0.
- **Fold:** F = 0.149 f_family + 0.095 f_order + 0.121 f_class + 0.161 f_phylum + 0.474 f_other. These are step
  0's rank shares, renormalized after dropping species/genus (0.8%) and unknown (1.5%).
- An organism enters only when every arm in the mix answers and passes its gates.
  - Each arm's own result is also reported on its own answering set.
  - The mixes are recomputed on the pooled step-0 distribution of every sample built by scoring time, as a
    sensitivity; R2_C_D2's mix is primary.

**Criterion.**
- D = S − F per organism, its median with a 95% bootstrap interval (2,000 resamples, seed 1729), plus Wilcoxon.
- The smallest difference that counts is 0.05 (absolute Jaccard or F1).
- **Build them:** D's interval is above +0.05 for Biolog Jaccard *and* for PGFam F1.
- **Fold:** D's interval is below −0.05 for both.
- **No practical difference:** D's interval is within ±0.05 for both. Folding is then the simpler option, and the
  choice is Andrew's.
- **Anything else** (mixed signs, or an interval crossing ±0.05) is reported as is; the call is Andrew's.

**Context reported beside the criterion, without a criterion:**
- the fluxes;
- the archaea (`f_domain` against `g_*`);
- how much folding would inflate each MAG's abundance in R2_C_D2: the standing mass split onto the nearest MAGs,
  over their own credited pairs.

**What this does not test.**
- It tests the genome a greedy cover builds from a reference at the observed tier. It does not test whether short
  reads pick the right reference; that is the cpg_assign work.
- A real-data link would be species that are a QC-passing MAG in one sample and a greedy genome in another. It is
  checked for existence after the lane, not promised.

**Compute.**
- Model builds and LP solves are Gurobi on CPU, with no GPU path (MSCommunity's GPU PDHG did not converge,
  2026-12-09).
- New models: at most 5 per bacterium plus 1 per archaeon, under 1,000, fewer after abstentions and models shared
  by identical function sets.
- They run with `gem_flux_validation`'s own builder and pinned ModelSEEDpy. They go to TF if its environment
  matches; otherwise to FM with few workers beside the lane.

## Amendment 1 (2026-12-11, 4:20 PM CST, before any arm is picked or built)

**1. The greedy arms are matched on ANI, not on names.**
- Step 0 puts the standing genomes' top-reference identity at:
  - species tier: 0.950 to 0.998, read-weighted median 0.973;
  - genus tier: 0.915 to 0.950, median 0.933.
- So a same-species name would allow near-clones, and a same-genus name would allow ANI in the 80s. Instead:
  - `g_species`: a panel genome at ANI [95.0, 99.8] to the source;
  - `g_genus`: ANI [91.5, 95.0).
- ANI is skani of the source's 100%-complete synthetic MAG (c100_x0) against the panel, from the MAG validation's
  stored hits (read-only).
- Of the 200 organisms, 60 have a `g_species` candidate and 79 a `g_genus` one, before the PGFam and scoreability
  filters.

**2. The rule compares each greedy tier with the fold on its own organisms, since few organisms have both tiers.**
- D_species = g_species − F, on organisms where `g_species` answers.
- D_genus = g_genus − F, on organisms where `g_genus` answers.
- F is the step-0 mix over the f arms that answer for that organism, weights renormalized. The all-five-answer set is
  a sensitivity.
- **Build them:** both D intervals are above +0.05 for Biolog Jaccard and for PGFam F1.
- **Fold:** both are below −0.05.
- **No practical difference:** both are within ±0.05.
- **Anything else** is reported as is.
- S (the tier mix) is reported on organisms with both tiers, without a criterion.

**3. f arms are built only for organisms where a g arm answers,** since only they enter a comparison.

**4. `f_domain` is dropped.** The frozen rule builds every arm on the source's template, so an archaeon folded into a
bacterial MAG cannot be modelled faithfully. The archaeal 21% is reported descriptively.

**5. Genomes.**
- The shared `bvbrc_cache/kbase_genome_cache` is read only.
- A picked genome it lacks is fetched into a private cache, `/mnt/warm/greedy_vs_fold/genome_cache`.
- Rows and models go to `/mnt/warm/greedy_vs_fold`.

**6. Compute.**
- FM, few workers at low priority. Each organism starts only while FM has ≥ 80 GB available, so the step-7/8 lane's
  67 GB start condition keeps priority.
- TF is saturated (load 34 on 24 threads at 3:32 PM CST), and the inputs (PGFam cache, genome cache) live on FM.

## Amendment 2 (2026-12-11, ~5:10 PM CST, before any new model is built or any g arm is scored on a model)

**1. Only reliable skani hits count for the greedy arms.**
- A dry run of the scorer showed that v1's picks rested on spurious hits. The dry run used the PGFam F1 values the
  plan stores; no model had been built.
  - Several hits aligned only 0.02-0.15% of the source (`Align_fraction_query`).
  - One 24-PGFam genome was picked 8 times, for sources in different phyla.
  - These "same-species" picks had PGFam F1 of 0.006 to 0.10.
- v1 applied no alignment-fraction gate. v2 counts only hits that pass the MAG validation's own reliability gate,
  `AF_query >= mag_skani_hits.ANI_KNOBS["cov_min"]` (15%).
  - This is the project's existing value, not tuned here.
  - The candidate counts hardly depend on it: 41 `g_species` and 56 `g_genus` organisms at 15% and at 30%, and
    41 and 55 at 50%.
- v1's plan is kept as `/mnt/warm/greedy_vs_fold/plan_v1_no_af_gate.json`.
- v2 has 254 new models. 64 organisms with a scoreable truth carry 211 of them, plus 6 identity rebuilds.
- Its picks look sane:
  - median PGFam F1: `g_species` 0.90, `g_genus` 0.87, f arms 0.24 to 0.49;
  - no genome is reused more than 3 times in an arm.
- Disclosure: v1's pre-build PGFam difference (median D +0.47 for `g_species`) was seen before this amendment.
  The gate is the existing value and moves the counts little, so it was not chosen on that outcome.

**2. Placeholder ranks abstain.**
- The main run's Amendment 2 (`score.arm_reps`) abstains `null_family` when the source's family is an
  `unclassified_` placeholder. The scorer mirrors that for `f_family`.
- The scorer extends it to `f_order`, `f_class` and `f_phylum`, each at its own rank.
- Among the 78 organisms with a g arm, this affects 2 `f_family`, 1 `f_order` and 2 `f_class` picks.

**3. The builds move to TF.**
- FM's memory is held by the step-7/8 lane, so the 80 GB gate never opened (0 organisms in 20 min).
  - During SF2's contig map, FM had 27 GB available.
  - Its read-map guard needs 59 GB.
- TF has 58 GB available. Its CPUs are saturated (load ~34 on 24 threads), so the builds run at nice 19.
- TF works from a local mirror under `~/tf_runs/greedyfold`, not the sshfs mount of FM:
  - the pinned ModelSEEDpy c2e31a0, templates 21a8084 and ModelSEEDDatabase e8446e3e;
  - the repo's .py files, the main run's rows and plan;
  - the 295 genome dicts the builds read.
- Paths are rewritten in the TF copies only. Diffed against FM, `gf_core.py` and `run_greedyfold.py` differ in path
  strings alone.
- The venv is `~/venvs/greedyfold`: Python 3.12.3, and 81 packages pinned to FM's versions. These include cobra
  0.29.1, optlang 1.9.1, gurobipy 13.0.1, numpy 2.4.6, scipy 1.17.1 and pandas 3.0.3.
- **Machine gate.** Two identity organisms (2494326.3 and 2894156.4, the first two by the run's own sha256 order) run
  first. The full run starts only if:
  - both of their `null_family` rebuilds are identical to the FM-built main records;
  - their pFBA maximum difference is about 0.
- The gate matters because `f_family` and `f_other` (62% of F's weight) are the FM-built main models, while every new
  model is TF-built. If the gate fails, the run stops and is reported; machines are not mixed.
- Rows and models are copied back to `/mnt/warm/greedy_vs_fold` for scoring.

**4. A context readout:** PGFam D over every pick, before model gates (`D_pgfam_before_model_gates`). The criterion
stays on the gated cells.

## Result (scored 2026-12-12, ~6:05 PM CST; `score_greedyfold.py` → `results/greedyfold_summary.json`, `results/greedyfold_cells.csv`)

**Verdict under the declared criterion: build them.**
Both D intervals are above +0.05 for Biolog Jaccard and for PGFam F1, so separate greedy genomes beat folding their
read mass into the nearest QC-passing MAG.

**Checks first.**
- The TF run finished at 6:03 PM CST on 12-11: the 2 gate organisms, then 62 of 62 (204 new models and 4 identity
  rebuilds).
- Identity: all 6 rebuilds (the 2 gate organisms and 4 in the run) are identical to the FM-built main records, with
  a pFBA maximum difference of 0. TF-built and FM-built models can therefore share an F.
- `f_family` and `f_other` match the main run's `null_family` and `null_template` cells on status and all three
  primary readouts: 338 of 338.

**D = g − F per organism** (F = step 0's fold mix over the f arms that answer, renormalized). Median D, bootstrap 95%
interval of the median, Wilcoxon p, and the share of organisms with D > 0:

| | readout | n | median D | 95% CI | p | D > 0 |
|---|---|---:|---:|---|---:|---:|
| species tier | Biolog Jaccard | 29 | +0.70 | [+0.57, +0.78] | 4e-6 | 93% |
| | PGFam F1 | 32 | +0.57 | [+0.54, +0.59] | 5e-10 | 100% |
| | glucose flux, internal | 32 | +0.52 | [+0.44, +0.62] | 9e-9 | 94% |
| | glucose flux, exchange | 32 | +0.45 | [+0.31, +0.58] | 8e-8 | 91% |
| genus tier | Biolog Jaccard | 40 | +0.66 | [+0.57, +0.77] | 4e-12 | 98% |
| | PGFam F1 | 42 | +0.52 | [+0.49, +0.54] | 5e-13 | 100% |
| | glucose flux, internal | 42 | +0.40 | [+0.30, +0.53] | 1e-12 | 98% |
| | glucose flux, exchange | 42 | +0.22 | [+0.09, +0.38] | 5e-8 | 88% |

**Each arm alone** (medians, on its own answering set):

| arm | Biolog Jaccard | PGFam F1 | answered of 169 |
|---|---:|---:|---:|
| `g_species` (ANI 95.0–99.8) | 0.92 | 0.91 | 33 |
| `g_genus` (ANI 91.5–95.0) | 0.84 | 0.88 | 42 |
| `f_family` | 0.29 | 0.55 | 133 |
| `f_order` | 0.15 | 0.45 | 45 |
| `f_class` | 0.14 | 0.39 | 46 |
| `f_phylum` | 0.07 | 0.33 | 48 |
| `f_other` (another phylum) | 0.09 | 0.27 | 141 |

**The verdict does not rest on the fold mix.** Against the closest fold alone (`f_family`, a MAG sharing a family),
the greedy genome still wins clearly:
- Biolog: species +0.48 [+0.36, +0.70], genus +0.47 [+0.33, +0.62];
- PGFam: species +0.40 [+0.33, +0.44], genus +0.31 [+0.27, +0.38].

Every other fold rank is further away and gives larger D. The all-five-answer sensitivity agrees: Biolog species
+0.74 [+0.69, +0.84] (n 8) and genus +0.60 [+0.30, +0.78] (n 14); PGFam +0.54 and +0.49.

**Context, without a criterion.**
- **Folding would inflate MAG abundances** (R2_C_D2, `fold_inflation.py`).
  - The genus fold alone multiplies a fold-target MAG's read pairs by a median ×1.18 (max ×3.03; 5 of 22 MAGs
    over ×2).
  - Folding all standing mass onto the nearest MAG gives a median ×1.63 (max ×6.15; 8 of 22 over ×2).
  - 0.98 M pairs have no MAG sharing their phylum, 46% of the MAGs' own credited total. Folding has no faithful
    target for these.
- **Archaea.** 21% of R2_C_D2's standing pairs are haloarchaeal, and all 22 MAGs are bacteria. Folding them would
  give archaeal reads a bacterial model. Amendment 1 dropped `f_domain`, so this is not scored.

**Limits.**
- The truth organisms are borrowed from `gem_flux_validation`, not salterns organisms.
- A greedy genome is modelled as a panel genome at the observed ANI tier. The test does not ask whether short reads
  pick the right reference; that is the cpg_assign work.
- n is 29 to 42 per tier (8 to 14 in the all-five sensitivity), because few panel organisms have a reliable
  same-species or same-genus neighbour.
- Two design items were not run:
  - the S tier mix on organisms with both tiers;
  - the fold mix recomputed on the pooled step-0 distribution of every built sample.
  Neither can change the verdict, because every single fold rank, including the closest, gives intervals above
  +0.05 on both primary readouts.
- Amendment 2's disclosure stands: v1's pre-build PGFam difference was seen before the AF gate.

**What it means for the pipeline.** Building greedy genomes as separate genomes, with objects and GEMs, is supported
over folding their abundance into MAGs. Whether to build their objects (all greedy genomes, or only pooled ones;
with gene DNA) stays Andrew's decision. The greedy stage keeps `object_status` "deferred" until then.
