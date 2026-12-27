# Vote vs union on the GEM-harness MAG arms: result

Pre-declaration: `VOTE_MAG_ARMS_PREDECLARE.md` (sha256 d9ef6938...9b8f, unchanged).
Run: unit `votemag-run-full`, FM, 11:46 AM to 2:10 PM CST 2026-12-17 (CPU only: gapfilling and LPs have no GPU path; 5 workers, peak 7.5 GB).
Code and outputs: `region_validation/shared_reference/picrust2_matching_review/consensus/flux_gem_mag.py`, `flux_gem_mag_score.py`, `work/flux_gem_mag/summary.json`.
The code was reviewed and independently verified before the full run (workflow w2t6bxm1t).

## Decision

Neither H nor G holds, so the vote applies to the MAG pipeline (Andrew's default).
The run is complete: 200 of 200 organisms, no error rows, no missing vote arm.
Neither arm is low-powered: the vote changes the family set of 40 of 161 (mag_c100_excl) and 40 of 157 (mag_c50_excl) organisms in the decision population.

## Primary contrasts (vote minus union, paired Wilcoxon, BH over 4)

| Metric | Arm | n | Mean difference [95% CI] | Median | BH q |
|---|---|---|---|---|---|
| Biolog Jaccard | mag_c100_excl | 146 | +0.0021 [-0.0075, +0.0125] | 0 | 0.48 |
| Internal glucose flux Ruzicka | mag_c100_excl | 162 | +0.0033 [-0.0080, +0.0144] | 0 | 0.34 |
| Biolog Jaccard | mag_c50_excl | 142 | +0.0087 [-0.0004, +0.0187] | 0 | 0.34 |
| Internal glucose flux Ruzicka | mag_c50_excl | 158 | +0.0043 [-0.0057, +0.0153] | 0 | 0.48 |

H (any primary q < 0.05 with a negative mean) is false in both arms.
All four mean differences are positive, none is significant, and most organisms tie (the vote equals the union for about 75% of organisms).

## Secondary: PGFam F1 (vote minus union, decision population)

mag_c100_excl +0.0069 [0.0042, 0.0103], n 161; mag_c50_excl +0.0064 [0.0036, 0.0094], n 157.
G (CI wholly below 0) is false in every population reported.

## Controls

Union re-solved at p = 1 equals the stored solution on 396 of 396 (Ruzicka 1.0).
Where the vote's function set equals the union's, the rebuilt vote model equals the stored union model on 133 of 133 (gapfill, final model, Biolog, flux), so the primary differences carry no rebuild noise.
Neighbourhood checks: picks equal stored 400/400, stage-0 parity 396/396, no leaks in 1,188 neighbour lists.
