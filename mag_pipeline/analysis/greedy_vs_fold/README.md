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
