# Vote scope: could the consensus vote change the MAG pipeline's step-1 genomes?

Date: 2026-12-17 (CST). Read-only analysis; no genome was built or changed.

## Why

On 2026-12-17 at 9:25 AM CST, Andrew wrote, in taxfold's session, that the consensus vote applies to "every implementation of prFBA, including the MAG pipeline, unless there is compelling evidence to selectively apply this approach to some applications versus others".
Taxfold assesses the port, the callers outside mag_pipeline, and a pre-declared GEM test.
Two witnesses for those pre-declarations:
- `gem_flux_validation/VOTE_MAG_ARMS_PREDECLARE.md`: sha256 `d9ef6938086100d8432350bb93937cad86109d5f52aa8f74bffc3134424e9b8f`, mtime 9:34:40 AM CST.
- `gem_flux_validation/E3_N1_FLUX_PREDECLARE.md`: sha256 `47adc8fc937419f451bae9fab740bb7ac0c30af38705329b5ff8305834fee4ed`, mtime 9:48:57 AM CST.

This folder answers taxfold's question for step 1 (`synth.py`, one synthetic genome per MAG).
How often could the vote give a different family set than the exact-tie union the pipeline uses now?

## Method

`vote_shares.py` (header documents every rule):
- **Population:** every MAG with status `built` in `final/manifest.json` of the 39 salterns runs. That is 909 built MAGs; the 485 abstained MAGs never reach the vote.
- **Inputs per MAG:**
  - the selection audit `final/selection.json`, the record `build_for_asv` holds;
  - the raw skani list `iter<j>/hits_mapped.json`, for the accepted iteration j.
- **Neighbour rule:** the vote's own, reproduced from the port: stage-0 survivors sorted by identity, one per species, K = 100, w = exp(-(id1 - id)/0.02), falling back to the selected reps at w = 1.
- **Stage 0:** it has no genome-scale definition, so eight variants are reported (`RULES` in the script).

Each record is classified three ways:
- **A, can change:** the rank-1 neighbour holds w1/Σw ≤ 0.5, or the vote falls back to 2 or more reps.
  - When w1/Σw > 0.5, the vote's set is exactly the rank-1 neighbour's families.
  - A is therefore an upper bound on records the vote actually changes.
- **B:** the rank-1 neighbour is not a selected reference.
- **Provably union:** n_selected = 1 and one of the following holds:
  - the vote falls back to the single rep;
  - w1/Σw > 0.5, the rank-1 neighbour is the rep, and the rep's genome dict carries PGFam ids. A rep without any is dropped by the keep filter, unless it is the only neighbour; that case ends in D6, where the builder keeps the union genome.

## Checks

- **Neighbour lists match the port.** On all 909 records, my lists equal two port functions and each other, with 0 mismatches:
  - `pfunc_estimator.neighbours_from_decisions(reps_first=False)` of the vote worktree, sha256 `f380dd27…ca68a` at 9:34 AM CST;
  - `neighbours_from_hits` on the raw record.
- **Two independent recomputations match count for count:** plain Python and pandas, written from the definitions without reading this script (workflow wf_0682d03a-3bc).
- **An adversarial definitions review** found two counting errors, both fixed here:
  - a fallback to 2 reps is not the union;
  - a rep without PGFam ids makes "provably union" false.

  It also caught a mislabel: an identity-only stage 0 on the raw record is not the benchmark's rule.

## Results

Shares are of the 909 built MAGs.

| variant | stage 0 | fallback | A can change | B rank-1 not rep | provably union |
|---|---|---|---|---|---|
| port (as shipped) | audit, coverage ≥ 0.90, ANI ≥ 86.5 | 810 | 1 (0.1%) | 0 | 908 (99.9%) |
| raw_16s (benchmark rule on the raw record) | raw, coverage ≥ 0.90, ANI ≥ 86.5 | 810 | 1 | 0 | 908 |
| **ani_knobs** (taxfold's pre-declared primary) | audit, coverage ≥ 0.15, ANI ≥ 83 | 0 | **88 (9.7%)** | 0 | 817 (89.9%) |
| raw_ani_knobs | raw, AF_query ≥ 15, ANI ≥ 83 | 0 | 99 (10.9%) | 4 (0.4%) | 805 (88.6%) |
| audit | audit, ANI ≥ 86.5 | 61 | 73 (8.0%) | 0 | 832 (91.5%) |
| audit83 (= ani_knobs here) | audit, ANI ≥ 83 | 0 | 88 | 0 | 817 |
| raw_id_only (no code runs this) | raw, ANI ≥ 86.5 | 36 | 177 (19.5%) | 162 (17.8%) | 650 (71.5%) |
| raw_afref (no code runs this) | raw, ANI ≥ 86.5, AF_ref ≥ 90 | 727 | 1 | 2 | 906 |

ani_knobs, A by tier:

| rank-1 ANI | ≥ 99 | 97–99 | 95–97 | 90–95 | 86.5–90 | 83–86.5 |
|---|---|---|---|---|---|---|
| A | 0/347 | 4/173 | 3/71 | 41/136 | 29/121 | 11/61 |

| selection tier | species | genus | family |
|---|---|---|---|
| A | 7/591 | 79/296 | 2/22 |

What the table shows:
1. **The shipped port is a no-op on MAG step-1 genomes.**
   - Its 16S stage 0 demands coverage ≥ 0.90. For a MAG record that coverage is AF_query, so 810 of 909 fall back to the rep.
   - The one exception is a MAG with two tied reps, R1_C_H2O metabat2.bin.014_sub.
2. **With the MAG selector's own ANI_KNOBS stage 0, the vote could change about 10% of step-1 genomes.**
   - Almost all are genus- and family-tier MAGs with a rank-1 ANI below 95.
   - It never moves the rank-1 neighbour off the selected reference.
3. **The identity-only raw variant (B 17.8%) is not a risk any code runs.**
   - The 162 B cases are minority hits that synth's majority filter removes; 159 have AF below the selector's 15% gate, with a median AF_query of 0.72%.
   - Under the ANI_KNOBS coverage term on the raw record, B is 4.

## Keep filter and the PGFam store

`--pgfam` streams the shared `bvbrc_cache/genome_gene_families.json` read-only and fetches nothing.
- **Coverage of the cache:**
  - It holds 1,001 of the 2,465 genomes these neighbour lists need.
  - It lacks the selected rep for 179 of the 250 unique reps.
- **Agreement with the genome dicts:** for the 71 reps it does hold, the cached PGFam set equals the pgfam ids of the rep's genome dict (`mag_pipeline/cache/genomes`) in all 71.

Without fetching (the port's `--pfunc-no-fetch`), under ani_knobs:
- **57.9% end in D6:** no usable neighbour, and the union genome is kept.
- **15.0% would anchor the vote on another species:** the rep is dropped for lack of a cached set.

All 250 reps' dicts are in `mag_pipeline/cache/genomes`, and 246 carry PGFam ids.
A MAG caller can therefore pass the reps' sets from those dicts rather than depend on the shared cache or a BV-BRC fetch.

## Not covered here

- **Cluster and fragment genomes.** `cluster_pgenome.py` builds the `_c` genomes and `fragments.py` the fragment genomes, both with `build_for_asv`, from records without `decisions` and with up to 5 reps.
  - The vote there always falls back to the reps at w = 1, i.e. an equal-weight majority vote.
  - At n ≥ 3 it drops families held by fewer than half the reps.
  - At n = 2 it keeps every family, but each family gets one donor, so the second rep's function strings in shared families are lost.
  - Pilot R2A_B_H2O_v2 has n = 1/2/3/4/5 for 1179/458/211/120/348 cluster genomes.
- **Store vs dict for the reps missing from the cache.** It cannot be checked without fetching.

## Files

- `vote_shares.py`: the analysis (`--pgfam` for the keep-filter pass, about 1 minute on FM, CPU only).
- `results/per_record.tsv`: one row per built MAG and variant.
- `results/summary.json`: shares and counts, overall, by rank-1 ANI tier and by selection tier, with the checks.
- `results/pgfam_membership.json`: the memo of the PGFam cache pass (which genome ids are present, and the reps' sets).
