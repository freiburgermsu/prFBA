# A1 read-pair bar: result

Written 2026-12-16, about 2:00 PM CST. The rule is in RULE.md: the SPEC was written at 1:26 PM CST and the implementation choices at 1:30 PM CST (file mtime 1:30:48 PM; the heading there says ~1:35 PM, corrected at the end of RULE.md), before any alignment.
Two foreground pilots of one arm (R1_A_D2 heldout) followed at about 1:32 to 1:34 PM CST. They were deleted, and the arm was rerun in the unit.
Nothing here is adopted or wired into the pipeline.
The ask quoted in the SPEC came from workflow script text, and runs/ORCHESTRATOR_TODO.md still lists the read-pair bar as open.
This is a measurement and a candidate bar for Andrew to decide on.

## Answer

* The pooled primary F1 is highest at **coverage: any, identity >= 0.92**.
  * F1 0.300, precision 0.252, recall 0.372 (negatives weighted to equal positives within each sample).
* Taxfold's proposed bar, cov >= 0.8 and id >= 0.96, scores F1 0.015 there: precision 0.531, recall 0.008.
* No bar separates own pairs from foreign pairs well. The best F1 on the whole surface is 0.30.
  * F1 favours the loose bar because each bar's precision stays low and the loose bar keeps the most recall.
  * With natural counts (7.6 negatives per positive), the argmax bar's precision is 0.061.
* Production consequence: the argmax bar would credit **4,009,623 of the 4,543,048** MAG-placed no-hit read pairs (88%).
  Taxfold's bar credits 186,652.
* The argmax is stable under the bootstrap (0.849 of the mass on it, 0.894 with its neighbours).
* It moves under every weighting and population sensitivity, to identity bars from 0.85 to 0.95. Only natural counts add a coverage floor (0.3). Every variant's argmax is much looser than taxfold's bar.
* The surface is a nearly flat ridge along coverage "any": no bar at all scores F1 0.294, against 0.300 at the argmax. In practice the argmax says "credit almost everything that was placed".

## What was measured

* **Truth:** the read_credit_tiers arms, 37 samples (the 6 primary and the 31 extension runs), 405 test MAGs.
  * Positives: held-out own pairs of each test MAG (heldout arm: the MAG's held-out contigs are missing from its bin).
  * Negatives: pairs of left-out MAGs (leaveA / leaveB arms: the MAG and its grouped reference are missing from the DB).
* **Primary population** (what would reach A1): not credited by the step-6 tiers at t_L 0.96, no reference genome among the call's best, tied or second genomes, and at least one mate aligned to a MAG of the arm DB.
* **Alignment:** step 8's minimap2 2.28 with cpg_hits.READ_ARGS (`-x sr -c -N 1000 -p 0.2 --secondary=yes --frag=no`) against the arm DB's MAG contigs. Each pair's (score, m, c) per MAG comes from cpg_assign.iter_matches, the function behind hits.npz.
* **Placement:** the MAG with the highest summed alignment score; exact ties are never credited.
* **Population size:** 41,682 positives and 315,609 negatives (all 37 samples have both).

| | own pairs placed on their own MAG | own pairs placed on another MAG | foreign pairs placed on a MAG |
|---|---|---|---|
| pairs (placed, not tied) | 18,191 | 23,000 | 308,806 |
| median coverage c/L | 0.38 | 0.47 | 0.36 |
| share with coverage >= 0.8 | 14.5% | 18.7% | 12.2% |
| median identity m/c | 0.959 | 0.938 | 0.940 |
| share with identity >= 0.92 | 85.2% | 70.8% | 72.1% |

* More own pairs land on a wrong MAG than on their own. Those count as false positives when they pass a bar.
* Coverage does not separate own from foreign pairs. Identity separates them a little.

## Argmax and taxfold's bar

| bar | weighting | F1 | precision | recall | TP | FP | FN |
|---|---|---|---|---|---|---|---|
| cov any, id >= 0.92 (argmax) | balanced per sample | 0.300 | 0.252 | 0.372 | 15,495 | 46,064 | 26,187 |
| cov any, id >= 0.92 (argmax) | natural counts | 0.105 | 0.061 | 0.372 | 15,495 | 238,990 | 26,187 |
| cov >= 0.8, id >= 0.96 (taxfold) | balanced per sample | 0.015 | 0.531 | 0.008 | 316 | 279 | 41,366 |
| cov >= 0.8, id >= 0.96 (taxfold) | natural counts | 0.015 | 0.265 | 0.008 | 316 | 876 | 41,366 |

FP counts foreign pairs (weighted) plus own pairs credited to a wrong MAG. Under natural counts, FP = 222,709 foreign + 16,281 wrong-MAG at the argmax, and 712 + 164 at taxfold's bar.

## F1 surface (primary population, balanced weights)

Rows: coverage >=. Columns: identity >=.

| cov \ id | any | 0.8 | 0.85 | 0.9 | 0.92 | 0.94 | 0.95 | 0.96 | 0.97 | 0.98 | 0.99 | 0.995 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| any | 0.294 | 0.294 | 0.294 | 0.297 | **0.300** | 0.290 | 0.274 | 0.254 | 0.233 | 0.203 | 0.167 | 0.153 |
| 0.3 | 0.253 | 0.253 | 0.253 | 0.252 | 0.249 | 0.225 | 0.196 | 0.159 | 0.131 | 0.104 | 0.076 | 0.057 |
| 0.4 | 0.206 | 0.206 | 0.206 | 0.201 | 0.190 | 0.154 | 0.119 | 0.081 | 0.058 | 0.041 | 0.027 | 0.017 |
| 0.5 | 0.174 | 0.174 | 0.174 | 0.168 | 0.158 | 0.122 | 0.088 | 0.058 | 0.041 | 0.029 | 0.017 | 0.012 |
| 0.6 | 0.132 | 0.132 | 0.132 | 0.127 | 0.118 | 0.087 | 0.061 | 0.040 | 0.028 | 0.018 | 0.010 | 0.007 |
| 0.7 | 0.116 | 0.116 | 0.116 | 0.111 | 0.102 | 0.070 | 0.044 | 0.026 | 0.017 | 0.010 | 0.006 | 0.004 |
| 0.8 | 0.098 | 0.098 | 0.098 | 0.094 | 0.085 | 0.054 | 0.030 | 0.015 | 0.009 | 0.005 | 0.003 | 0.002 |
| 0.9 | 0.079 | 0.079 | 0.079 | 0.076 | 0.068 | 0.039 | 0.018 | 0.006 | 0.004 | 0.002 | 0.001 | 0.001 |
| 0.95 | 0.068 | 0.068 | 0.068 | 0.065 | 0.058 | 0.032 | 0.013 | 0.003 | 0.002 | 0.001 | 0.001 | 0.000 |
| 1 | 0.047 | 0.047 | 0.047 | 0.045 | 0.041 | 0.022 | 0.008 | 0.002 | 0.001 | 0.001 | 0.000 | 0.000 |

Precision (same layout, selected rows). It reaches 0.8 to 1.0 only at coverage >= 0.6 with identity >= 0.98, where recall is 1% or less.

| cov \ id | any | 0.8 | 0.85 | 0.9 | 0.92 | 0.94 | 0.95 | 0.96 | 0.97 | 0.98 | 0.99 | 0.995 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| any | 0.222 | 0.222 | 0.222 | 0.233 | 0.252 | 0.279 | 0.294 | 0.309 | 0.319 | 0.332 | 0.329 | 0.315 |
| 0.3 | 0.226 | 0.226 | 0.227 | 0.243 | 0.275 | 0.339 | 0.392 | 0.453 | 0.499 | 0.537 | 0.585 | 0.593 |
| 0.5 | 0.216 | 0.216 | 0.216 | 0.228 | 0.256 | 0.313 | 0.381 | 0.472 | 0.555 | 0.591 | 0.689 | 0.691 |
| 0.8 | 0.221 | 0.221 | 0.221 | 0.225 | 0.249 | 0.301 | 0.363 | 0.531 | 0.718 | 0.811 | 0.890 | 0.912 |
| 1 | 0.220 | 0.220 | 0.220 | 0.224 | 0.244 | 0.277 | 0.326 | 0.587 | 0.734 | 0.750 | 0.887 | 1.000 |

Recall (same layout, selected rows).

| cov \ id | any | 0.8 | 0.85 | 0.9 | 0.92 | 0.94 | 0.95 | 0.96 | 0.97 | 0.98 | 0.99 | 0.995 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| any | 0.436 | 0.436 | 0.436 | 0.410 | 0.372 | 0.302 | 0.257 | 0.216 | 0.184 | 0.147 | 0.112 | 0.101 |
| 0.3 | 0.287 | 0.287 | 0.287 | 0.262 | 0.227 | 0.169 | 0.131 | 0.097 | 0.075 | 0.058 | 0.041 | 0.030 |
| 0.5 | 0.145 | 0.145 | 0.145 | 0.133 | 0.114 | 0.076 | 0.049 | 0.031 | 0.021 | 0.015 | 0.009 | 0.006 |
| 0.8 | 0.063 | 0.063 | 0.063 | 0.059 | 0.051 | 0.030 | 0.016 | 0.008 | 0.004 | 0.002 | 0.001 | 0.001 |
| 1 | 0.026 | 0.026 | 0.026 | 0.025 | 0.022 | 0.011 | 0.004 | 0.001 | 0.000 | 0.000 | 0.000 | 0.000 |

All 120 cells, with precision, recall and the sensitivity F1s, are in f1_surface.tsv.

## Taxfold's named bars

| bar | F1 | precision | recall | F1 natural | F1 neg x0.25 | F1 neg x4 |
|---|---|---|---|---|---|---|
| cols>=100 | 0.240 | 0.223 | 0.261 | 0.093 | 0.293 | 0.140 |
| cols>=150 | 0.172 | 0.216 | 0.143 | 0.080 | 0.197 | 0.114 |
| cov>=0.5 | 0.174 | 0.216 | 0.145 | 0.081 | 0.200 | 0.114 |
| cov>=0.8 | 0.098 | 0.221 | 0.063 | 0.061 | 0.106 | 0.077 |
| cov>=0.5&id>=0.95 | 0.088 | 0.381 | 0.049 | 0.074 | 0.090 | 0.080 |
| cov>=0.8&id>=0.95 | 0.030 | 0.363 | 0.016 | 0.029 | 0.031 | 0.029 |
| cov>=0.8&id>=0.96 | 0.015 | 0.531 | 0.008 | 0.015 | 0.015 | 0.015 |
| cov>=0.8&id>=0.97 | 0.009 | 0.718 | 0.004 | 0.009 | 0.009 | 0.009 |

None beats the grid argmax. The best named bar is cols >= 100 (F1 0.240).

## Sensitivity

| variant | argmax | F1 there | F1 at the primary argmax | changes |
|---|---|---|---|---|
| primary (balanced per sample) | cov any, id >= 0.92 | 0.300 | 0.300 | |
| natural counts | cov >= 0.3, id >= 0.95 | 0.131 | 0.105 | yes |
| negatives x0.25 | cov any, id >= 0.85 | 0.391 | 0.383 | yes |
| negatives x4 | cov any, id >= 0.94 | 0.166 | 0.161 | yes |
| secondary population (conditions 1 and 2 dropped; 619,790 pos / 2,261,599 neg) | cov any, id >= 0.95 | 0.280 | 0.256 | yes |
| strict no-hit (also no scored candidate on a reference; 15,765 / 81,467) | cov any, id >= 0.85 | 0.270 | 0.266 | yes |
| placement by matched bases (the build's similarity) | cov any, id >= 0.92 | 0.301 | 0.301 | no |

* The argmax moves under weighting and population, from id >= 0.85 to id >= 0.95.
* Only natural counts set a coverage floor, at 0.3.
* Every variant's argmax is far looser than taxfold's bar. At taxfold's bar, F1 is 0.015 (primary), 0.107 (secondary) and 0.009 (strict).

## Stability and replication

* Bootstrap over test MAGs within samples (1,000 resamples, seed 0):
  * 0.849 of the mass on the argmax;
  * 0.894 on it and its grid neighbours (cov any or 0.3; id 0.90, 0.92 or 0.94);
  * the rest on cov any with id >= 0.85 (0.106; two identity steps away).
* Replication:
  * 6 primary samples alone: cov any, id >= 0.94 (F1 0.249; one step from the pooled argmax; 0.246 at the pooled argmax).
  * 31 extension samples alone: cov any, id >= 0.92 (F1 0.320), the same as pooled.

## Per sample at the argmax

Positives and negatives are pair counts in the primary population, with the secondary population beside them.

| sample | set | test MAGs | positives | negatives | pos (secondary) | neg (secondary) | F1 argmax | precision | recall | F1 taxfold |
|---|---|---|---|---|---|---|---|---|---|---|
| R1_A_D2 | primary | 25 | 2,307 | 28,172 | 35,756 | 185,033 | 0.320 | 0.273 | 0.387 | 0.018 |
| R1_B_D1 | primary | 25 | 3,529 | 24,191 | 52,642 | 213,969 | 0.202 | 0.172 | 0.246 | 0.006 |
| R2_B_D2 | primary | 25 | 2,001 | 26,461 | 65,279 | 298,457 | 0.274 | 0.234 | 0.331 | 0.019 |
| R2_A_D1 | primary | 21 | 2,558 | 21,082 | 37,534 | 117,321 | 0.228 | 0.195 | 0.274 | 0.022 |
| SF2_C_H2O | primary | 15 | 110 | 3,571 | 14,007 | 21,445 | 0.474 | 0.377 | 0.636 | 0.036 |
| SF2_A_H2O | primary | 14 | 813 | 3,771 | 15,260 | 45,407 | 0.185 | 0.158 | 0.224 | 0.000 |
| R1_A_D1 | extension | 22 | 2,121 | 22,792 | 31,216 | 131,737 | 0.355 | 0.302 | 0.430 | 0.016 |
| R1_A_H2O | extension | 2 | 1,675 | 5,801 | 7,447 | 13,797 | 0.104 | 0.088 | 0.127 | 0.019 |
| R1_B_D2 | extension | 20 | 946 | 14,435 | 28,202 | 142,337 | 0.376 | 0.316 | 0.463 | 0.037 |
| R1_B_H2O | extension | 4 | 5,039 | 6,138 | 16,446 | 13,638 | 0.153 | 0.128 | 0.188 | 0.006 |
| R1_C_D1 | extension | 18 | 1,578 | 15,540 | 20,173 | 106,060 | 0.211 | 0.179 | 0.256 | 0.005 |
| R1_C_D2 | extension | 16 | 1,651 | 18,769 | 22,094 | 115,246 | 0.171 | 0.149 | 0.200 | 0.002 |
| R1_C_H2O | extension | 5 | 2,324 | 4,780 | 8,470 | 16,718 | 0.583 | 0.485 | 0.731 | 0.017 |
| R2A_A_D1 | extension | 5 | 162 | 2,692 | 1,844 | 10,628 | 0.368 | 0.309 | 0.457 | 0.000 |
| R2A_A_D2 | extension | 4 | 41 | 742 | 1,060 | 4,983 | 0.631 | 0.492 | 0.878 | 0.000 |
| R2A_A_H2O | extension | 11 | 472 | 4,078 | 6,562 | 26,113 | 0.414 | 0.356 | 0.496 | 0.025 |
| R2A_B_D2 | extension | 4 | 12 | 692 | 421 | 1,985 | 0.299 | 0.233 | 0.417 | 0.000 |
| R2A_B_H2O | extension | 8 | 308 | 1,489 | 5,384 | 7,144 | 0.603 | 0.487 | 0.789 | 0.019 |
| R2A_C_D1 | extension | 3 | 33 | 666 | 901 | 2,416 | 0.499 | 0.398 | 0.667 | 0.000 |
| R2A_C_D2 | extension | 11 | 730 | 11,867 | 7,748 | 32,772 | 0.283 | 0.246 | 0.333 | 0.008 |
| R2A_C_H2O | extension | 7 | 111 | 829 | 2,091 | 13,087 | 0.450 | 0.373 | 0.568 | 0.086 |
| R2_A_D2 | extension | 4 | 212 | 1,174 | 16,524 | 68,999 | 0.632 | 0.497 | 0.868 | 0.107 |
| R2_A_H2O | extension | 3 | 579 | 1,703 | 14,664 | 72,090 | 0.302 | 0.257 | 0.364 | 0.034 |
| R2_B_D1 | extension | 14 | 600 | 7,842 | 7,773 | 40,674 | 0.436 | 0.354 | 0.567 | 0.020 |
| R2_B_H2O | extension | 3 | 74 | 978 | 4,859 | 18,779 | 0.589 | 0.477 | 0.770 | 0.078 |
| R2_C_D1 | extension | 18 | 1,854 | 15,971 | 33,927 | 113,080 | 0.363 | 0.302 | 0.455 | 0.007 |
| R2_C_D2 | extension | 11 | 714 | 7,039 | 10,070 | 41,663 | 0.386 | 0.321 | 0.485 | 0.008 |
| R2_C_H2O | extension | 3 | 254 | 1,713 | 18,998 | 73,937 | 0.325 | 0.267 | 0.417 | 0.031 |
| R2_restored_C_black | extension | 17 | 1,135 | 11,072 | 25,717 | 119,506 | 0.453 | 0.371 | 0.583 | 0.009 |
| R2_restored_D_shore | extension | 8 | 1,208 | 14,460 | 11,374 | 39,776 | 0.229 | 0.189 | 0.291 | 0.005 |
| SF2_A_D1 | extension | 4 | 262 | 1,239 | 3,555 | 3,681 | 0.499 | 0.395 | 0.679 | 0.008 |
| SF2_A_D2 | extension | 11 | 1,006 | 5,662 | 11,751 | 20,568 | 0.446 | 0.353 | 0.605 | 0.023 |
| SF2_B_D1 | extension | 6 | 938 | 1,296 | 10,603 | 3,689 | 0.466 | 0.382 | 0.598 | 0.036 |
| SF2_B_D2 | extension | 7 | 1,264 | 2,193 | 12,026 | 6,413 | 0.281 | 0.224 | 0.374 | 0.020 |
| SF2_B_H2O | extension | 14 | 1,077 | 6,705 | 10,931 | 28,996 | 0.141 | 0.126 | 0.160 | 0.002 |
| SF2_C_D1 | extension | 7 | 882 | 2,989 | 10,532 | 17,631 | 0.538 | 0.427 | 0.727 | 0.031 |
| SF2_C_D2 | extension | 10 | 1,102 | 15,015 | 35,949 | 71,824 | 0.362 | 0.293 | 0.474 | 0.023 |

Per-sample F1 at the argmax ranges from 0.10 (R1_A_H2O) to 0.63 (R2_A_D2, R2A_A_D2).

## Production consequence (27 samples)

* taxfold's placed_on_mag() and evidence() reproduce its totals exactly: 4,543,048 placed pairs and 186,652 at cov >= 0.8 and id >= 0.96 (gate passed).
* A pair with no alignment to its placed MAG (14 pairs) passes no bar.

| sample | placed read pairs | argmax (cov any, id >= 0.92) | taxfold (cov >= 0.8, id >= 0.96) |
|---|---|---|---|
| R1_A_D1 | 88,313 | 63,206 | 535 |
| R1_A_D2 | 107,817 | 82,690 | 567 |
| R1_A_H2O | 2,712,973 | 2,632,797 | 160,610 |
| R1_B_D1 | 83,800 | 59,689 | 488 |
| R1_B_D2 | 87,932 | 62,289 | 494 |
| R1_B_H2O | 137,899 | 122,180 | 11,917 |
| R1_C_D1 | 51,331 | 37,269 | 312 |
| R1_C_D2 | 58,330 | 40,319 | 347 |
| R1_C_H2O | 102,307 | 88,356 | 3,318 |
| R2A_A_D1 | 33,867 | 22,164 | 119 |
| R2A_A_D2 | 36,374 | 25,080 | 99 |
| R2A_A_H2O | 102,144 | 89,973 | 206 |
| R2A_B_D1 | 17,571 | 13,106 | 122 |
| R2A_B_D2 | 28,456 | 17,356 | 48 |
| R2A_B_H2O | 33,211 | 27,050 | 110 |
| R2A_C_D1 | 48,471 | 33,910 | 1,139 |
| R2A_C_D2 | 77,690 | 50,935 | 279 |
| R2A_C_H2O | 32,089 | 26,100 | 124 |
| R2_A_D1 | 104,713 | 74,862 | 516 |
| R2_A_D2 | 77,863 | 50,610 | 257 |
| R2_A_H2O | 71,629 | 57,359 | 1,157 |
| R2_B_D1 | 54,720 | 39,890 | 318 |
| R2_B_D2 | 114,192 | 80,630 | 644 |
| R2_B_H2O | 60,790 | 49,609 | 1,136 |
| R2_C_D1 | 76,247 | 54,381 | 376 |
| R2_C_D2 | 58,751 | 40,965 | 361 |
| R2_C_H2O | 83,568 | 66,848 | 1,053 |
| **total** | **4,543,048** | **4,009,623** | **186,652** |

* R1_A_H2O holds 2.63 M of the 4.01 M pairs the argmax bar would credit (66%), and 160,610 of taxfold's 186,652 (86%).
* In the test, R1_A_H2O has the worst per-sample result at the argmax: F1 0.104, precision 0.088, recall 0.127, on only 2 test MAGs (1,675 positives, 5,801 negatives).
  So the sample that dominates the production credit is the one where the bar is least trustworthy.

## Caveats

* **The arms are not production.** Production's placed pairs align more fully than the arms' population.
  * Production: median coverage 0.50, 36% at coverage >= 0.8, 88% at identity >= 0.92.
  * Arms (all placed pairs in the population): median coverage 0.36 to 0.47, 12% to 19% at coverage >= 0.8.
  * The held-out positives are, by design, pairs from contigs missing from their bin, so they align to the bin only in part. This penalises coverage bars.
* **Condition (2) is a proxy.** Step 8's no_hit means no alignment to its whole reference DB. The arms only see the step-1 references in each sample's step-6 DB. The strict variant (no scored candidate on any of those references) moves the argmax to id >= 0.85, not towards taxfold's bar.
* **F1 weights recall and precision equally.** Under the balanced weighting, 3 of 4 pairs credited at the argmax are foreign or on a wrong MAG. Under natural counts it is 94 of 100. If precision matters more for A1's flagged count, F1 is the wrong objective, and the precision table is the one to read.
* **Wrong-MAG credit is large.** More own pairs land on a wrong MAG (23,000) than on their own (18,191), at any bar.

## Deviations from the SPEC

* **Placement score.** The SPEC's alignment-score placement was used. The build's similarity is matched bases (cpg_assign.setup: Hm = m), not the score. Placement by matched bases was run as a sensitivity, and the argmax does not change.
* **Mappings file ordinal.** calls.mappings.parquet's read_ordinal is the pair's position in the arm's FASTQ, not the raw ordinal. It was mapped back; this matters only for the strict variant.
* **minimap2 threads.** minimap2 ran with -t 1 in each of 4 parallel workers, not -t 7 in one. minimap2's output does not depend on -t.
* **Thread budget.** For about 12 minutes (1:35 to 1:47 PM CST) the production unit (one Python thread) ran beside the 4 arm workers (each minimap2 -t 1 with a gzip -1 pipe). That is 5 busy threads plus 4 light gzip processes, so the process count briefly exceeded 8.
* **Production no-alignment pairs.** At coverage "any", a pair with c = 0 would pass m >= id x c trivially. Such pairs (14) were required to have c > 0. Taxfold's own bars all imply c > 0.
* **Argmax domain.** The argmax was taken over the 120 grid cells. The 8 named bars were scored beside them; none beats the argmax.
* **Freeze time.** RULE.md's implementation-choices heading says ~1:35 PM; they were written at 1:30 PM (mtime), before any alignment. Two foreground pilots of R1_A_D2 heldout (1:32 to 1:34 PM) were deleted and rerun in the unit.
* **Taxfold's file is untracked.** placed_on_mag_evidence.py has no commit in taxfold's tree; its sha256 is recorded (dfb7647a...) and checked before loading.

## Files and compute

* Code: a1_pair_bar.py (`arm`, `all`, `score`, `tables`, `production`). RULE.md holds the frozen rule.
* Results here: f1_surface.tsv, per_sample.tsv, bootstrap.json, result.json, production_credit.tsv, production_credit.json.
* Intermediates in /mnt/hot/a1_pair_bar (948 MB): per arm mags_reads.paf.gz, pairs.parquet (no sequences), done.json; production/<S>.npz (c, m, L, fid, target per placed pair); logs.
* Units (FM, nice 10):
  * a1-pair-bar-arms, 1:34 to 1:48 PM CST, 111 arms, 9.8 GB peak;
  * a1-pair-bar-prod, 1:35 to 1:47 PM, 15.2 GB peak;
  * a1-pair-bar-score, 1:48 to 1:55 PM.
* Everything ran on CPU. minimap2 has to produce step 8's alignment scores, and there is no GPU path for it here.
* Read-only on /mnt/hot/read_credit_tiers, /mnt/hot/prfba_taxfold_runs and ~/Documents/prFBA-taxfold. The magp-greedyB-* units were not touched. Nothing was committed.
