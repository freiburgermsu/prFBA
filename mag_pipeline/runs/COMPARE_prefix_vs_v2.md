# Refine runs compared

| run | KEEP | HQ | MAGs changed | contigs removed | Mbp removed | statuses | flagged but kept (why) | cap exemptions | CheckM2 Δcont median (better/worse) | CheckM2 Δcomp | CheckM2 ΔQ | CheckM1 fixed, iteration-0 set | CheckM1 fixed, final set |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| prefix-competitive | 11 → 12 | 7 → 9 | 18 | 1469 | 4.15 | ABSTAINED_NO_CHANGE 3, CONVERGED 21, FROZEN_QC 2, IDENTITY_CONFLICT 1, MINORITY_ANCHOR 1 | gate_rejected 129 | 0 | -1.07 (8/0) | -1.26 | +3.55 | n 18; contamination -2.12 (10 better, 0 worse); completeness +0.00; Q +9.99 | n 18; contamination -2.10 (10 better, 0 worse); completeness -0.07; Q +9.73 |
| v2-competitive | 11 → 12 | 7 → 9 | 18 | 1477 | 4.17 | ABSTAINED_NO_CHANGE 3, CONVERGED 21, FROZEN_QC 2, IDENTITY_CONFLICT 1, MINORITY_ANCHOR 1 | gate_rejected 129 | 0 | -1.07 (8/0) | -1.26 | +3.55 | n 18; contamination -2.12 (10 better, 0 worse); completeness +0.00; Q +9.99 | n 18; contamination -2.10 (10 better, 0 worse); completeness -0.07; Q +9.73 |
| prefix-combined | 11 → 14 | 7 → 9 | 18 | 1459 | 4.04 | ABSTAINED_NO_CHANGE 3, CONVERGED 18, FROZEN_QC 3, IDENTITY_CONFLICT 2, MINORITY_ANCHOR 2 | capped 2, gate_rejected 140 | 0 | -0.33 (7/0) | -0.83 | +0.91 | n 18; contamination -0.49 (8 better, 0 worse); completeness +0.00; Q +2.45 | n 18; contamination -1.03 (8 better, 0 worse); completeness +0.00; Q +5.15 |
| v2-combined | 11 → 15 | 7 → 9 | 19 | 1468 | 4.15 | ABSTAINED_NO_CHANGE 3, CONVERGED 18, FROZEN_QC 2, IDENTITY_CONFLICT 2, MAX_ITER 1, MINORITY_ANCHOR 2 | gate_rejected 136, max_iter 1 | 0 | -0.26 (7/0) | -0.85 | +0.70 | n 19; contamination -0.47 (8 better, 0 worse); completeness +0.00; Q +2.35 | n 19; contamination -0.51 (8 better, 0 worse); completeness +0.00; Q +2.55 |

MAGs whose status, removed bp or final KEEP/HQ differ between the runs (K = KEEP, H = HQ):

| MAG | prefix-competitive: status, Mbp removed, CheckM2 cont 0 → final, CheckM1 cont Δ (iter0 set), KEEP/HQ final | v2-competitive: status, Mbp removed, CheckM2 cont 0 → final, CheckM1 cont Δ (iter0 set), KEEP/HQ final | prefix-combined: status, Mbp removed, CheckM2 cont 0 → final, CheckM1 cont Δ (iter0 set), KEEP/HQ final | v2-combined: status, Mbp removed, CheckM2 cont 0 → final, CheckM1 cont Δ (iter0 set), KEEP/HQ final |
|---|---|---|---|---|
| maxbin2.Bin.005 | CONVERGED, 0.02, 0.0 → 0.0, +0.0, -- | CONVERGED, 0.02, 0.0 → 0.0, +0.0, -- | FROZEN_QC, 0.00, 0.0 → 0.0, –, -- | MAX_ITER, 0.12, 0.0 → 0.0, +0.0, K- |
| maxbin2.Bin.017 | CONVERGED, 0.13, 6.1 → 2.0, -3.5, KH | CONVERGED, 0.13, 6.1 → 2.0, -3.5, KH | CONVERGED, 0.14, 6.1 → 2.0, -3.5, KH | CONVERGED, 0.14, 6.1 → 2.0, -3.5, KH |
| maxbin2.Bin.019 | FROZEN_QC, 0.04, 1.2 → 1.1, +0.0, -- | FROZEN_QC, 0.04, 1.2 → 1.1, +0.0, -- | MINORITY_ANCHOR, 0.25, 1.2 → 1.3, -0.5, K- | MINORITY_ANCHOR, 0.25, 1.2 → 1.3, -0.5, K- |
| maxbin2.Bin.020 | CONVERGED, 0.07, 3.8 → 3.7, -2.1, -- | CONVERGED, 0.08, 3.8 → 3.7, -2.1, -- | CONVERGED, 0.09, 3.8 → 4.1, -2.1, -- | CONVERGED, 0.09, 3.8 → 4.1, -2.1, -- |
| maxbin2.Bin.027 | CONVERGED, 0.00, 0.2 → 0.2, –, KH | CONVERGED, 0.00, 0.2 → 0.2, –, KH | CONVERGED, 0.06, 0.2 → 0.3, +0.0, KH | CONVERGED, 0.06, 0.2 → 0.3, +0.0, KH |
| maxbin2.Bin.030 | CONVERGED, 0.05, 6.2 → 3.3, -5.2, -- | CONVERGED, 0.05, 6.2 → 3.3, -5.2, -- | CONVERGED, 0.15, 6.2 → 2.9, -5.2, -- | CONVERGED, 0.15, 6.2 → 2.9, -5.2, -- |
| maxbin2.Bin.033 | CONVERGED, 0.00, 45.4 → 45.4, -0.3, -- | CONVERGED, 0.00, 45.4 → 45.4, -0.3, -- | CONVERGED, 0.00, 45.4 → 45.4, -0.3, -- | CONVERGED, 0.00, 45.4 → 45.4, -0.3, -- |
| maxbin2.Bin.049 | CONVERGED, 0.44, 28.4 → 11.4, -15.0, -- | CONVERGED, 0.44, 28.4 → 11.4, -15.0, -- | CONVERGED, 0.44, 28.4 → 11.4, -15.0, -- | CONVERGED, 0.44, 28.4 → 11.4, -15.0, -- |
| maxbin2.Bin.054_sub | CONVERGED, 0.43, 14.0 → 0.0, -22.3, KH | CONVERGED, 0.43, 14.0 → 0.0, -22.3, KH | CONVERGED, 0.45, 14.0 → 0.0, -22.3, KH | CONVERGED, 0.44, 14.0 → 0.0, -22.3, KH |
| maxbin2.Bin.055 | CONVERGED, 0.72, 12.8 → 0.7, -16.6, -- | CONVERGED, 0.74, 12.8 → 0.3, -16.6, -- | IDENTITY_CONFLICT, 0.00, 12.8 → 12.8, –, -- | IDENTITY_CONFLICT, 0.00, 12.8 → 12.8, –, -- |
| maxbin2.Bin.058 | CONVERGED, 0.44, 38.5 → 24.3, -22.5, -- | CONVERGED, 0.44, 38.5 → 24.3, -22.5, -- | CONVERGED, 0.44, 38.5 → 24.3, -22.5, -- | CONVERGED, 0.44, 38.5 → 24.3, -22.5, -- |
| maxbin2.Bin.060 | CONVERGED, 1.29, 29.7 → 6.6, -52.4, -- | CONVERGED, 1.29, 29.7 → 6.6, -52.4, -- | CONVERGED, 1.31, 29.7 → 6.2, -53.3, -- | CONVERGED, 1.31, 29.7 → 6.2, -53.3, -- |
| maxbin2.Bin.066_sub | CONVERGED, 0.06, 41.4 → 39.8, -2.2, -- | CONVERGED, 0.07, 41.4 → 39.8, -2.2, -- | CONVERGED, 0.13, 41.4 → 39.8, -0.5, -- | CONVERGED, 0.13, 41.4 → 39.9, -0.5, -- |
| maxbin2.Bin.072_sub | CONVERGED, 0.09, 4.4 → 3.9, +0.0, -- | CONVERGED, 0.09, 4.4 → 3.9, +0.0, -- | CONVERGED, 0.25, 4.4 → 4.0, +0.0, K- | CONVERGED, 0.25, 4.4 → 4.0, +0.0, K- |
| metabat2.bin.017 | CONVERGED, 0.30, 16.7 → 12.1, -4.2, -- | CONVERGED, 0.30, 16.7 → 12.1, -4.2, -- | FROZEN_QC, 0.26, 16.7 → 12.6, -4.1, -- | FROZEN_QC, 0.26, 16.7 → 12.6, -4.1, -- |
| metabat2.bin.028 | CONVERGED, 0.00, 0.0 → 0.0, –, KH | CONVERGED, 0.00, 0.0 → 0.0, –, KH | CONVERGED, 0.01, 0.0 → 0.0, +0.0, KH | CONVERGED, 0.01, 0.0 → 0.0, +0.0, KH |

## Contig-level differences (pairs in the order given)

### prefix-competitive vs v2-competitive
* removed only in v2-competitive: 9 contigs, 0.026 Mbp
  * by MAG: maxbin2.Bin.055 5, maxbin2.Bin.020 3, maxbin2.Bin.066_sub 1
  * decisions: REMOVE_COMPETITOR 9
* removed only in prefix-competitive: 1 contigs, 0.005 Mbp
  * by MAG: maxbin2.Bin.054_sub 1
  * decisions: REMOVE_COMPETITOR 1

### prefix-combined vs v2-combined
* removed only in v2-combined: 10 contigs, 0.122 Mbp
  * by MAG: maxbin2.Bin.005 7, maxbin2.Bin.020 2, maxbin2.Bin.066_sub 1
  * decisions: REMOVE_COMPETITOR 5, REMOVE_TAXONOMY 4, REMOVE_COMP_COV 1
* removed only in prefix-combined: 1 contigs, 0.010 Mbp
  * by MAG: maxbin2.Bin.054_sub 1
  * decisions: REMOVE_TAXONOMY 1

