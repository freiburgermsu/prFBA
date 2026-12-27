# Metabolic models: PGFam, string and role votes (p10kfix model setup)

Written 2026-12-22 7:48 PM CST. Values and paired differences with 95% intervals; no thresholds. fv1 snapshot: 7,080 genomes, records e01239f831e8.
ModelSEEDpy: ModelSEEDpy-p10kfix. Each value compares an arm's model with the organism's own model, built the same way. An arm's mean covers the organisms scored in that arm, a paired difference those scored in both. Every readout of score.py is in the JSON.

## Split strings

Organisms: ok 200.

| Model | Organisms | Missing or failed | Make ATP from nothing | prFBA solve failed | Pass all gates | Gated by |
|---|---|---|---|---|---|---|
| truth | 200 | 0 | 0 | 0 | 200 | – |
| pgfam_fl | 200 | 0 | 0 | 0 | 200 | – |
| string_fl | 200 | 0 | 0 | 0 | 200 | – |
| role_fl | 200 | 0 | 0 | 0 | 200 | – |
| pgfam_v4 | 200 | 0 | 0 | 0 | 200 | – |
| string_v4 | 200 | 0 | 0 | 0 | 200 | – |
| role_v4 | 200 | 0 | 0 | 0 | 200 | – |

**Full-length 16S**: mean per organism, and mean paired difference

| Readout | PGFam vote | String vote | Role vote | String − PGFam | Role − PGFam | Role − string |
|---|---|---|---|---|---|---|
| Biolog growth, Jaccard | 0.506 (0.466 to 0.545) | 0.520 (0.482 to 0.560) | 0.524 (0.485 to 0.563) | +0.015 (-0.002 to 0.033) | +0.018 (-0.000 to 0.038) | +0.004 (-0.005 to 0.012) |
| Biolog growth, MCC | 0.629 (0.587 to 0.667) | 0.645 (0.607 to 0.683) | 0.647 (0.608 to 0.684) | +0.017 (-0.001 to 0.035) | +0.018 (-0.000 to 0.037) | +0.002 (-0.008 to 0.012) |
| Glucose fluxes, internal | 0.622 (0.586 to 0.659) | 0.628 (0.592 to 0.664) | 0.637 (0.600 to 0.674) | +0.005 (-0.009 to 0.020) | +0.014 (0.001 to 0.030) | +0.009 (-0.001 to 0.020) |
| Glucose fluxes, exchange | 0.774 (0.737 to 0.810) | 0.781 (0.744 to 0.816) | 0.787 (0.750 to 0.824) | +0.007 (-0.005 to 0.020) | +0.013 (0.001 to 0.027) | +0.006 (0.000 to 0.013) |
| Biolog-media fluxes, internal | 0.637 (0.600 to 0.670) | 0.640 (0.606 to 0.673) | 0.650 (0.618 to 0.683) | +0.008 (-0.006 to 0.023) | +0.015 (0.002 to 0.032) | +0.008 (0.001 to 0.015) |
| Required reactions, Jaccard | 0.807 (0.791 to 0.824) | 0.813 (0.796 to 0.830) | 0.814 (0.798 to 0.831) | +0.006 (0.002 to 0.010) | +0.007 (0.003 to 0.011) | +0.001 (-0.001 to 0.004) |
| Core ATP media, Jaccard | 0.730 (0.682 to 0.775) | 0.750 (0.702 to 0.795) | 0.759 (0.711 to 0.804) | +0.020 (0.002 to 0.042) | +0.029 (0.007 to 0.054) | +0.009 (-0.001 to 0.023) |
| Genome-scale ATP media, Jaccard | 0.823 (0.796 to 0.851) | 0.829 (0.801 to 0.857) | 0.833 (0.805 to 0.860) | +0.006 (-0.006 to 0.018) | +0.010 (-0.004 to 0.024) | +0.004 (-0.002 to 0.011) |
| Reactions with a gene, Jaccard | 0.799 (0.775 to 0.820) | 0.809 (0.787 to 0.830) | 0.812 (0.790 to 0.833) | +0.010 (0.007 to 0.014) | +0.014 (0.009 to 0.018) | +0.003 (0.001 to 0.006) |
| Final reactions, Jaccard | 0.815 (0.797 to 0.832) | 0.825 (0.807 to 0.841) | 0.826 (0.809 to 0.843) | +0.009 (0.006 to 0.013) | +0.011 (0.008 to 0.014) | +0.002 (-0.000 to 0.003) |
| Gapfilled reactions | 114.930 (106.620 to 123.860) | 114.300 (106.235 to 123.160) | 113.230 (105.110 to 122.105) | -0.630 (-1.715 to 0.340) | -1.700 (-2.875 to -0.635) | -1.070 (-1.460 to -0.690) |
| Gapfilled reactions the organism has a gene for | 0.086 (0.073 to 0.101) | 0.079 (0.066 to 0.093) | 0.074 (0.062 to 0.087) | -0.007 (-0.011 to -0.004) | -0.013 (-0.016 to -0.009) | -0.005 (-0.007 to -0.004) |
| prFBA fluxes, p = 1 | 0.622 (0.587 to 0.659) | 0.625 (0.589 to 0.661) | 0.637 (0.601 to 0.672) | +0.003 (-0.010 to 0.017) | +0.015 (0.000 to 0.031) | +0.012 (0.004 to 0.021) |
| prFBA fluxes, p = vote share | 0.611 (0.578 to 0.644) | 0.614 (0.581 to 0.648) | 0.621 (0.588 to 0.655) | +0.004 (-0.009 to 0.017) | +0.011 (-0.003 to 0.026) | +0.007 (-0.001 to 0.016) |

**V4**: mean per organism, and mean paired difference

| Readout | PGFam vote | String vote | Role vote | String − PGFam | Role − PGFam | Role − string |
|---|---|---|---|---|---|---|
| Biolog growth, Jaccard | 0.391 (0.354 to 0.428) | 0.431 (0.392 to 0.469) | 0.437 (0.398 to 0.476) | +0.040 (0.020 to 0.062) | +0.046 (0.025 to 0.069) | +0.006 (0.000 to 0.011) |
| Biolog growth, MCC | 0.518 (0.480 to 0.556) | 0.555 (0.513 to 0.594) | 0.559 (0.517 to 0.599) | +0.037 (0.018 to 0.057) | +0.041 (0.021 to 0.062) | +0.004 (-0.002 to 0.010) |
| Glucose fluxes, internal | 0.559 (0.525 to 0.593) | 0.572 (0.535 to 0.608) | 0.581 (0.544 to 0.617) | +0.013 (0.001 to 0.025) | +0.022 (0.008 to 0.037) | +0.009 (0.001 to 0.017) |
| Glucose fluxes, exchange | 0.716 (0.677 to 0.753) | 0.724 (0.685 to 0.762) | 0.730 (0.690 to 0.767) | +0.008 (-0.004 to 0.020) | +0.014 (-0.002 to 0.030) | +0.006 (-0.004 to 0.017) |
| Biolog-media fluxes, internal | 0.585 (0.552 to 0.619) | 0.594 (0.558 to 0.628) | 0.607 (0.572 to 0.641) | +0.006 (-0.005 to 0.016) | +0.018 (0.005 to 0.031) | +0.012 (0.004 to 0.021) |
| Required reactions, Jaccard | 0.772 (0.756 to 0.789) | 0.783 (0.765 to 0.799) | 0.785 (0.768 to 0.801) | +0.010 (0.006 to 0.014) | +0.013 (0.008 to 0.018) | +0.003 (-0.001 to 0.006) |
| Core ATP media, Jaccard | 0.687 (0.638 to 0.734) | 0.693 (0.641 to 0.739) | 0.718 (0.673 to 0.764) | +0.006 (-0.006 to 0.018) | +0.031 (0.010 to 0.056) | +0.025 (0.009 to 0.048) |
| Genome-scale ATP media, Jaccard | 0.779 (0.749 to 0.807) | 0.791 (0.761 to 0.819) | 0.799 (0.769 to 0.826) | +0.012 (0.002 to 0.023) | +0.020 (0.007 to 0.035) | +0.008 (-0.000 to 0.018) |
| Reactions with a gene, Jaccard | 0.747 (0.725 to 0.768) | 0.762 (0.739 to 0.782) | 0.767 (0.744 to 0.787) | +0.014 (0.010 to 0.019) | +0.019 (0.014 to 0.025) | +0.005 (0.003 to 0.007) |
| Final reactions, Jaccard | 0.771 (0.753 to 0.787) | 0.784 (0.765 to 0.800) | 0.788 (0.769 to 0.804) | +0.013 (0.009 to 0.017) | +0.017 (0.013 to 0.021) | +0.004 (0.002 to 0.006) |
| Gapfilled reactions | 110.345 (103.015 to 118.100) | 110.605 (102.955 to 118.585) | 108.510 (101.080 to 116.395) | +0.260 (-1.070 to 1.625) | -1.835 (-3.250 to -0.365) | -2.095 (-2.695 to -1.575) |
| Gapfilled reactions the organism has a gene for | 0.110 (0.096 to 0.125) | 0.102 (0.090 to 0.117) | 0.095 (0.083 to 0.108) | -0.007 (-0.011 to -0.003) | -0.015 (-0.020 to -0.010) | -0.008 (-0.010 to -0.006) |
| prFBA fluxes, p = 1 | 0.568 (0.531 to 0.603) | 0.573 (0.537 to 0.608) | 0.585 (0.548 to 0.621) | +0.006 (-0.007 to 0.018) | +0.018 (0.003 to 0.033) | +0.012 (0.005 to 0.020) |
| prFBA fluxes, p = vote share | 0.552 (0.518 to 0.584) | 0.561 (0.527 to 0.594) | 0.568 (0.534 to 0.601) | +0.010 (-0.001 to 0.021) | +0.016 (0.004 to 0.030) | +0.007 (-0.002 to 0.016) |

