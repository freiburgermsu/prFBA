# Dropped DAS Tool candidates: would they pass CheckM2 + GUNC, and can refinement rescue the near misses?

Written 2026-12-21, 10:07 PM CST, before any of these bins was scored for this test.
Andrew, 2026-12-21 (about 10:04 PM CST): "yes, perform the GUNC+CheckM2 test before DAS on the 234 bins that were dropped. also consider running the MAG refinement pipeline on the candidates that are ~10-20% away from passing thresholds or could otherwise be improved sufficiently to then become passing"

## The bins

234 candidates from the 15 salterns samples binned on FM (`scripts/candidates.py`, the 2026-12-20 definition):
- made by MetaBAT2 (30), MaxBin2 (148) or CONCOCT (56), and not selected by DAS Tool;
- less than half of their sequence is in any DAS bin;
- DAS's marker-gene completeness is at least 50%. By DAS's redundancy, 44 are under 10% and 190 are at or above it.

The other 24 samples (poplar) are not covered.

## What is known

- **Already seen for 3 of the 15 samples** (R2_C_D2, R2A_B_H2O, R2_restored_H2O): tonight's re-binning test scored their raw bins of 250 kb or more, and its cells were read. No count for these 234 was made from it.
- **Production refinement** (1,394 MAGs, 39 samples, `combined_031`) turned these failing bins into kept MAGs:

  | Failing because | Kept after refinement |
  |---|---|
  | GUNC only (contamination < 10) | 90 of 189 |
  | contamination 10 to 20 | 17 of 120 |
  | contamination 20 to 30 | 9 of 39 |
  | contamination 30 to 50 | 2 of 22 |
  | contamination 50 or more | 0 of 3 |
  | completeness 40 to 50 | 0 of 44 |

  Refinement only removes contigs, so it cannot fix low completeness.

## Part 1. CheckM2 + GUNC on all 234

- **Keep rule** (production's): CheckM2 completeness ≥ 50, contamination < 10, GUNC pass.
- Each candidate is scored twice:
  - **whole**, as the binner made it;
  - **exclusive**, without contigs that already sit in a kept MAG (`keep_final = 1`) of the sample, because a contig can belong to one MAG only. **The exclusive version decides.**
- GUNC runs on versions with completeness ≥ 50.

## Part 2. Refinement of the near misses

- **Eligible:** exclusive version, completeness ≥ 50, and either contamination 10 to 50 or a GUNC fail with contamination < 50. Reported by band; "10 to 20% away" is contamination 10 to 30, or GUNC only.
- **Method:** production's own refinement loop (steps 1 to 5; code snapshot `prod_gate_2026-12-04`, rule `combined`, `delta_matches=0.2`, `noown_median_slack=0.05`), one run per sample, in this test's own folder.
- **Differences from production, stated:**
  - A run holds only the sample's near misses, not its DAS bins, so competitor references from the other MAGs are missing.
  - CheckM2 and GUNC search through the sequence cache of the re-binning test (block size 0.5). There it matched production within 0.7 completeness and 0.51 contamination.
- **Too incomplete** (completeness 40 to 50, contamination < 10): counted. Each is also merged with an overlapping candidate of the same organism from another binner (skani ANI ≥ 95, or half of the smaller bin's sequence shared), then scored and, if eligible, refined. Exploratory.

## What counts as a rescued genome

Bins from the three binners can be the same genome, and may already be represented.
1. Passing versions are taken in order of completeness − 5 × contamination. One is accepted if at most 10% of its sequence is in an accepted one; the shared contigs are then removed and it is scored again.
2. Each accepted genome is compared with the kept MAGs by skani (ANI ≥ 95, aligned fraction ≥ 50 on either side):
   - **new**: no kept MAG of its sample is the same species;
   - **duplicate**: one is;
   - and, apart, whether the species is new to the whole 39-sample collection.

Reported: passing as they are, passing after refinement, new and duplicate genomes, median completeness and contamination, HQ count (≥ 90 and < 5), sequence gained; and by sample.

**Production's DAS with GUNC-failing bins removed first** is the GD arm of the re-binning test (5 samples). Its result is reported beside this one, not repeated.

## Limits

- Everything is written under `/mnt/hot/prfba_taxfold_runs/explore_ab/predas/` and this folder. No MAG set, run or DAS output is changed. Adopting any genome is Andrew's decision, and means new input bins for the MAG pipeline.
- CPU only: CheckM2, GUNC (both DIAMOND), skani and minimap2 have no GPU path in our stack. 8 threads at low priority.
