# Stage O: PGFam, string and role votes (repaired model setup)

Written 2026-12-22 10:26 PM CST. Values and paired differences with 95% intervals; no thresholds. fv1 snapshot: 6,079 genomes, records 542ed93e428b.
ModelSEEDpy: ModelSEEDpy-c2e31a0-gfcand. 360 of 360 amplicons scored in every arm.
Averages use Stage O's population weights (87% with one selected genome); intervals: bootstrap over holdout groups. Lower truth-absent flux is better.
The truth ECs come from the organism's own strings, not limited to the benchmark's EC universe: they equal the stored Stage O truth in 39 of 360 amplicons, the PGFam-role truth in 360. Do not compare these values with the stored runs.

| Arm | Built | Status | Make ATP or biomass from nothing |
|---|---|---|---|
| PGFam vote | 360 | ok 360 | 0 |
| String vote | 360 | ok 360 | 0 |
| Role vote | 360 | ok 360 | 0 |

**All answered amplicons**

| Readout | PGFam vote | String vote | Role vote | String − PGFam | Role − PGFam | Role − string |
|---|---|---|---|---|---|---|
| Truth-absent flux, p = 1, truth: own strings' ECs | 0.092 (0.068 to 0.118) | 0.089 (0.068 to 0.114) | 0.091 (0.071 to 0.117) | -0.003 (-0.013 to 0.007) | -0.001 (-0.014 to 0.013) | +0.002 (-0.003 to 0.010) |
| the same, truth also accepts the PGFam role set | 0.091 (0.067 to 0.117) | 0.089 (0.068 to 0.113) | 0.091 (0.070 to 0.116) | -0.003 (-0.013 to 0.007) | -0.001 (-0.014 to 0.013) | +0.002 (-0.003 to 0.010) |
| Truth-absent flux, tuned objective, truth: own strings' ECs | 0.082 (0.060 to 0.107) | 0.079 (0.058 to 0.102) | 0.080 (0.059 to 0.106) | -0.004 (-0.016 to 0.006) | -0.003 (-0.015 to 0.012) | +0.001 (-0.005 to 0.010) |
| the same, PGFam role set accepted | 0.082 (0.059 to 0.107) | 0.078 (0.058 to 0.102) | 0.079 (0.059 to 0.106) | -0.004 (-0.016 to 0.006) | -0.002 (-0.015 to 0.012) | +0.001 (-0.005 to 0.010) |
| Gene-backed reactions the organism has | 0.858 (0.838 to 0.878) | 0.859 (0.838 to 0.879) | 0.855 (0.835 to 0.876) | +0.001 (-0.003 to 0.004) | -0.003 (-0.007 to 0.000) | -0.004 (-0.006 to -0.002) |
| the same, PGFam role set accepted | 0.861 (0.841 to 0.880) | 0.861 (0.840 to 0.881) | 0.857 (0.837 to 0.878) | +0.000 (-0.003 to 0.003) | -0.004 (-0.007 to -0.000) | -0.004 (-0.006 to -0.002) |
| Organism's reactions recovered | 0.808 (0.779 to 0.835) | 0.823 (0.793 to 0.848) | 0.830 (0.800 to 0.856) | +0.014 (0.009 to 0.020) | +0.022 (0.015 to 0.028) | +0.008 (0.005 to 0.010) |
| Gene-backed reactions | 767.235 (724.062 to 806.805) | 782.555 (738.756 to 821.334) | 794.322 (748.951 to 833.654) | +15.320 (8.861 to 21.852) | +27.087 (18.817 to 34.631) | +11.767 (8.763 to 14.484) |
| Gapfilled reactions | 80.807 (74.774 to 86.246) | 78.251 (72.432 to 83.547) | 77.240 (71.387 to 82.464) | -2.556 (-4.366 to -1.236) | -3.567 (-5.665 to -2.005) | -1.011 (-1.453 to -0.654) |

**Two or more selected genomes**

| Readout | PGFam vote | String vote | Role vote | String − PGFam | Role − PGFam | Role − string |
|---|---|---|---|---|---|---|
| Truth-absent flux, p = 1, truth: own strings' ECs | 0.079 (0.066 to 0.101) | 0.083 (0.069 to 0.106) | 0.083 (0.068 to 0.108) | +0.004 (-0.007 to 0.015) | +0.004 (-0.006 to 0.016) | -0.000 (-0.003 to 0.004) |
| the same, truth also accepts the PGFam role set | 0.076 (0.063 to 0.097) | 0.080 (0.067 to 0.101) | 0.080 (0.066 to 0.102) | +0.004 (-0.005 to 0.013) | +0.004 (-0.003 to 0.013) | -0.000 (-0.003 to 0.004) |
| Truth-absent flux, tuned objective, truth: own strings' ECs | 0.072 (0.056 to 0.100) | 0.073 (0.058 to 0.095) | 0.071 (0.056 to 0.093) | +0.000 (-0.015 to 0.012) | -0.002 (-0.020 to 0.010) | -0.002 (-0.005 to 0.000) |
| the same, PGFam role set accepted | 0.069 (0.052 to 0.096) | 0.070 (0.056 to 0.091) | 0.068 (0.054 to 0.088) | +0.001 (-0.013 to 0.010) | -0.002 (-0.018 to 0.008) | -0.002 (-0.005 to -0.000) |
| Gene-backed reactions the organism has | 0.865 (0.842 to 0.880) | 0.873 (0.850 to 0.887) | 0.870 (0.846 to 0.884) | +0.008 (0.005 to 0.012) | +0.004 (0.002 to 0.009) | -0.003 (-0.005 to -0.002) |
| the same, PGFam role set accepted | 0.868 (0.844 to 0.883) | 0.875 (0.852 to 0.889) | 0.872 (0.848 to 0.886) | +0.007 (0.005 to 0.011) | +0.004 (0.001 to 0.008) | -0.003 (-0.005 to -0.002) |
| Organism's reactions recovered | 0.836 (0.820 to 0.859) | 0.840 (0.824 to 0.862) | 0.848 (0.834 to 0.869) | +0.004 (0.001 to 0.006) | +0.012 (0.008 to 0.015) | +0.008 (0.006 to 0.010) |
| Gene-backed reactions | 791.907 (760.045 to 820.271) | 789.273 (756.459 to 815.941) | 801.153 (767.530 to 827.356) | -2.634 (-7.780 to 1.061) | +9.247 (3.077 to 13.160) | +11.880 (9.418 to 13.567) |
| Gapfilled reactions | 76.140 (70.686 to 79.862) | 75.848 (70.581 to 79.540) | 74.873 (69.564 to 78.527) | -0.292 (-0.799 to 0.346) | -1.267 (-1.879 to -0.545) | -0.976 (-1.282 to -0.676) |

