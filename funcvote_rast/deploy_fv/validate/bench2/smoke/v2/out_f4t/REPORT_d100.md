# Species-count domain filter on the genus-held-out 16S benchmark: depth 100 (SMOKE TEST, NOT A VERDICT)

Written 2026-12-25 8:06 AM CST. Specification: bench2/PREDECLARE.md with amendment 1, fixed before scoring. PrGR gene content (no prFBA simulation). Depth 100: primary (the decision follows depth 100).

147 cells, 143 query sequences, 50 holdout groups. Intervals: 95% cluster bootstrap over holdout groups (2,000 draws, seed 1729, percentile; ec_score.Boot). Differences are paired per cell, with filter minus without. An abstained cell scores 0.

## Verdict

**SMOKE_harm**: SMOKE TEST ON A SUBSET, NOT A VERDICT. R2 fails: the default is NOT changed, and the harm goes to Andrew. (R1 fails too.) Depth 200 is not scored in this folder yet: the depth comparison is pending.

Default changes: **False** (the decision follows depth 100 and needs R1, R2, R3 and clean controls). Controls gate (fail-closed, added on top of R1-R3; it never changes the outcome code): pair integrity clean; reproduction of the stored benchmark clean (required at depth 100).

| Part of the rule | Population ΔF1 (ecf) | Cells | Result |
|---|---|---|---|
| R1 pgfam (A (pgfam arm, package default)) | +0.023148 (-0.016761 to +0.059533) | 147 | FAILS |
| R1 role (B (role arm, deployed function-string configuration)) | +0.013213 (-0.025945 to +0.050454) | 147 | FAILS |
| R2 pgfam, Bacteria | +0.033736 (+0.002711 to +0.066899) | 143 | holds |
| R2 pgfam, Archaea | -0.355371 (-0.355371 to -0.355371) | 4 | FAILS |
| R2 role, Bacteria | +0.023523 (-0.006619 to +0.056408) | 143 | FAILS |
| R2 role, Archaea | -0.355371 (-0.355371 to -0.355371) | 4 | FAILS |

| R3, truth domain | Wrong-domain answered cells, without → with | Rank-1 corrections vs harms (queries) | the same in cells (not the rule's unit) | Result |
|---|---|---|---|---|
| Bacteria | 83 → 0 | 75 vs 0 | 75 vs 0 | holds |
| Archaea | 4 → 0 | 4 vs 0 | 4 vs 0 | holds |

Information only (not the rule): R3 without the queries that have cells of both truth domains: Bacteria 83 → 0 wrong-domain cells, 75 vs 0 (would hold); Archaea 4 → 0 wrong-domain cells, 4 vs 0 (would hold).

Information only (not the rule): rank-1 corrections vs harms among queries answered in at least one condition: Bacteria 75 vs 0 (would hold; 6 queries abstained in both conditions hold 0 corrections and 0 harms); Archaea 4 vs 0 (would hold; 0 queries abstained in both conditions hold 0 corrections and 0 harms).

R1 FAILS, R2 FAILS, R3 holds. Depth 200 verdict: not compared (not scored in this folder yet).

## Population F1 (primary regime)

**EC F1, benchmark's PGFam-based truth (primary)**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 147 | 0.5882 (0.4932 to 0.6784) | 0.6113 (0.5092 to 0.7035) | +0.02315 (-0.01676 to +0.05953) | 80 / 40 | 0 |
| All cells | role | 147 | 0.6045 (0.5055 to 0.6977) | 0.6177 (0.5156 to 0.7105) | +0.01321 (-0.02595 to +0.05045) | 75 / 49 | 0 |
| All cells | cvmap | 147 | 0.5903 (0.4954 to 0.6801) | 0.6097 (0.5097 to 0.7029) | +0.01935 (-0.02171 to +0.05800) | 82 / 40 | 0 |
| Outside the 263 pilot groups | pgfam | 114 | 0.5854 (0.4547 to 0.6914) | 0.6007 (0.4603 to 0.7106) | +0.01535 (-0.03131 to +0.06032) | 58 / 31 | 0 |
| Outside the 263 pilot groups | role | 114 | 0.6019 (0.4655 to 0.7088) | 0.6069 (0.4652 to 0.7178) | +0.00493 (-0.03987 to +0.04965) | 53 / 39 | 0 |
| Outside the 263 pilot groups | cvmap | 114 | 0.5876 (0.4568 to 0.6938) | 0.5996 (0.4586 to 0.7072) | +0.01199 (-0.03652 to +0.05904) | 60 / 31 | 0 |
| Bacteria cells | pgfam | 143 | 0.5947 (0.4891 to 0.6906) | 0.6284 (0.5237 to 0.7145) | +0.03374 (+0.00271 to +0.06690) | 80 / 36 | 0 |
| Bacteria cells | role | 143 | 0.6114 (0.5013 to 0.7104) | 0.6349 (0.5291 to 0.7211) | +0.02352 (-0.00662 to +0.05641) | 75 / 45 | 0 |
| Bacteria cells | cvmap | 143 | 0.5964 (0.4905 to 0.6924) | 0.6267 (0.5211 to 0.7138) | +0.03039 (+0.00051 to +0.06479) | 82 / 36 | 0 |
| Archaea cells | pgfam | 4 | 0.3554 (0.3554 to 0.3554) | 0.0000 (0.0000 to 0.0000) | -0.35537 (-0.35537 to -0.35537) | 0 / 4 | 0 |
| Archaea cells | role | 4 | 0.3554 (0.3554 to 0.3554) | 0.0000 (0.0000 to 0.0000) | -0.35537 (-0.35537 to -0.35537) | 0 / 4 | 0 |
| Archaea cells | cvmap | 4 | 0.3753 (0.3753 to 0.3753) | 0.0000 (0.0000 to 0.0000) | -0.37528 (-0.37528 to -0.37528) | 0 / 4 | 0 |

**EC F1, organism's own strings**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 147 | 0.6050 (0.5087 to 0.6966) | 0.6429 (0.5355 to 0.7402) | +0.03798 (-0.01467 to +0.08435) | 93 / 27 | 0 |
| All cells | role | 147 | 0.6351 (0.5327 to 0.7307) | 0.6527 (0.5447 to 0.7505) | +0.01756 (-0.03116 to +0.06452) | 74 / 50 | 0 |
| Outside the 263 pilot groups | pgfam | 114 | 0.6041 (0.4733 to 0.7109) | 0.6354 (0.4896 to 0.7494) | +0.03137 (-0.03155 to +0.09030) | 69 / 20 | 0 |
| Outside the 263 pilot groups | role | 114 | 0.6355 (0.4978 to 0.7463) | 0.6442 (0.4952 to 0.7588) | +0.00867 (-0.04954 to +0.06508) | 51 / 41 | 0 |
| Bacteria cells | pgfam | 143 | 0.6089 (0.5013 to 0.7051) | 0.6609 (0.5496 to 0.7507) | +0.05198 (+0.01423 to +0.09402) | 93 / 23 | 0 |
| Bacteria cells | role | 143 | 0.6400 (0.5280 to 0.7392) | 0.6710 (0.5573 to 0.7620) | +0.03098 (-0.00463 to +0.07245) | 74 / 46 | 0 |
| Archaea cells | pgfam | 4 | 0.4624 (0.4624 to 0.4624) | 0.0000 (0.0000 to 0.0000) | -0.46244 (-0.46244 to -0.46244) | 0 / 4 | 0 |
| Archaea cells | role | 4 | 0.4624 (0.4624 to 0.4624) | 0.0000 (0.0000 to 0.0000) | -0.46244 (-0.46244 to -0.46244) | 0 / 4 | 0 |

**Template-reaction F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 147 | 0.5997 (0.5039 to 0.6970) | 0.6448 (0.5372 to 0.7429) | +0.04510 (-0.00707 to +0.08879) | 88 / 32 | 0 |
| All cells | role | 147 | 0.6346 (0.5307 to 0.7336) | 0.6565 (0.5471 to 0.7554) | +0.02195 (-0.02610 to +0.06510) | 68 / 53 | 0 |
| Outside the 263 pilot groups | pgfam | 114 | 0.6016 (0.4701 to 0.7112) | 0.6365 (0.4882 to 0.7491) | +0.03488 (-0.02504 to +0.08862) | 66 / 25 | 0 |
| Outside the 263 pilot groups | role | 114 | 0.6357 (0.4950 to 0.7478) | 0.6469 (0.4951 to 0.7608) | +0.01119 (-0.04510 to +0.06288) | 48 / 43 | 0 |
| Bacteria cells | pgfam | 143 | 0.6036 (0.4958 to 0.7061) | 0.6628 (0.5497 to 0.7547) | +0.05928 (+0.02089 to +0.09769) | 88 / 28 | 0 |
| Bacteria cells | role | 143 | 0.6394 (0.5248 to 0.7436) | 0.6749 (0.5593 to 0.7672) | +0.03548 (+0.00022 to +0.07287) | 68 / 49 | 0 |
| Archaea cells | pgfam | 4 | 0.4617 (0.4617 to 0.4617) | 0.0000 (0.0000 to 0.0000) | -0.46167 (-0.46167 to -0.46167) | 0 / 4 | 0 |
| Archaea cells | role | 4 | 0.4617 (0.4617 to 0.4617) | 0.0000 (0.0000 to 0.0000) | -0.46167 (-0.46167 to -0.46167) | 0 / 4 | 0 |

**Named-function F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 147 | 0.4831 (0.4000 to 0.5729) | 0.5463 (0.4536 to 0.6273) | +0.06316 (+0.00995 to +0.11637) | 101 / 26 | 0 |
| All cells | role | 147 | 0.5205 (0.4313 to 0.6177) | 0.5645 (0.4702 to 0.6477) | +0.04397 (-0.01006 to +0.09878) | 78 / 51 | 0 |
| Outside the 263 pilot groups | pgfam | 114 | 0.4894 (0.3796 to 0.5869) | 0.5407 (0.4151 to 0.6390) | +0.05131 (-0.00323 to +0.11499) | 75 / 20 | 0 |
| Outside the 263 pilot groups | role | 114 | 0.5296 (0.4116 to 0.6341) | 0.5584 (0.4291 to 0.6583) | +0.02874 (-0.02182 to +0.09009) | 56 / 40 | 0 |
| Bacteria cells | pgfam | 143 | 0.4895 (0.3967 to 0.5819) | 0.5616 (0.4667 to 0.6377) | +0.07205 (+0.02153 to +0.12484) | 101 / 22 | 0 |
| Bacteria cells | role | 143 | 0.5279 (0.4286 to 0.6279) | 0.5802 (0.4814 to 0.6572) | +0.05231 (+0.00185 to +0.10625) | 78 / 47 | 0 |
| Archaea cells | pgfam | 4 | 0.2544 (0.2544 to 0.2544) | 0.0000 (0.0000 to 0.0000) | -0.25437 (-0.25437 to -0.25437) | 0 / 4 | 0 |
| Archaea cells | role | 4 | 0.2544 (0.2544 to 0.2544) | 0.0000 (0.0000 to 0.0000) | -0.25437 (-0.25437 to -0.25437) | 0 / 4 | 0 |

## Matched answered subset (SPEC D7) and changed cells

Matched: 130 cells both conditions answer, plus 0 newly answered (amendment 1); 11 newly abstained cells are outside it. Changed: cells of queries whose neighbour list, representatives or abstention changed ({'nb_changed': 131, 'reps_changed': 87, 'abst_changed': 11, 'any': 131}).

| Subset | Population | Measure | Arm | Denominator (cells) | Mean without | Mean with | Δ |
|---|---|---|---|---|---|---|---|
| Matched | All cells | ecf | pgfam | 130 | 0.6315 (0.5272 to 0.7316) | 0.6912 (0.5715 to 0.7709) | +0.05972 (+0.01188 to +0.10972) |
| Matched | All cells | ecf | role | 130 | 0.6499 (0.5411 to 0.7518) | 0.6984 (0.5772 to 0.7802) | +0.04849 (+0.00337 to +0.09690) |
| Matched | All cells | ecf | cvmap | 130 | 0.6333 (0.5276 to 0.7341) | 0.6894 (0.5705 to 0.7681) | +0.05613 (+0.01038 to +0.10353) |
| Matched | All cells | ec | pgfam | 130 | 0.6464 (0.5381 to 0.7478) | 0.7270 (0.6052 to 0.8033) | +0.08058 (+0.02800 to +0.13329) |
| Matched | All cells | ec | role | 130 | 0.6806 (0.5667 to 0.7846) | 0.7381 (0.6153 to 0.8164) | +0.05749 (+0.00586 to +0.11241) |
| Matched | All cells | rx | pgfam | 130 | 0.6420 (0.5323 to 0.7511) | 0.7291 (0.6073 to 0.8082) | +0.08707 (+0.03251 to +0.14150) |
| Matched | All cells | rx | role | 130 | 0.6815 (0.5666 to 0.7900) | 0.7424 (0.6165 to 0.8243) | +0.06090 (+0.01043 to +0.11483) |
| Matched | All cells | fn | pgfam | 130 | 0.5256 (0.4287 to 0.6226) | 0.6177 (0.5112 to 0.6836) | +0.09214 (+0.02828 to +0.15635) |
| Matched | All cells | fn | role | 130 | 0.5678 (0.4637 to 0.6739) | 0.6383 (0.5286 to 0.7079) | +0.07043 (+0.00637 to +0.13912) |
| Matched | Bacteria cells | ecf | pgfam | 130 | 0.6315 (0.5272 to 0.7316) | 0.6912 (0.5715 to 0.7709) | +0.05972 (+0.01188 to +0.10972) |
| Matched | Bacteria cells | ecf | role | 130 | 0.6499 (0.5411 to 0.7518) | 0.6984 (0.5772 to 0.7802) | +0.04849 (+0.00337 to +0.09690) |
| Matched | Bacteria cells | ecf | cvmap | 130 | 0.6333 (0.5276 to 0.7341) | 0.6894 (0.5705 to 0.7681) | +0.05613 (+0.01038 to +0.10353) |
| Matched | Bacteria cells | ec | pgfam | 130 | 0.6464 (0.5381 to 0.7478) | 0.7270 (0.6052 to 0.8033) | +0.08058 (+0.02800 to +0.13329) |
| Matched | Bacteria cells | ec | role | 130 | 0.6806 (0.5667 to 0.7846) | 0.7381 (0.6153 to 0.8164) | +0.05749 (+0.00586 to +0.11241) |
| Matched | Bacteria cells | rx | pgfam | 130 | 0.6420 (0.5323 to 0.7511) | 0.7291 (0.6073 to 0.8082) | +0.08707 (+0.03251 to +0.14150) |
| Matched | Bacteria cells | rx | role | 130 | 0.6815 (0.5666 to 0.7900) | 0.7424 (0.6165 to 0.8243) | +0.06090 (+0.01043 to +0.11483) |
| Matched | Bacteria cells | fn | pgfam | 130 | 0.5256 (0.4287 to 0.6226) | 0.6177 (0.5112 to 0.6836) | +0.09214 (+0.02828 to +0.15635) |
| Matched | Bacteria cells | fn | role | 130 | 0.5678 (0.4637 to 0.6739) | 0.6383 (0.5286 to 0.7079) | +0.07043 (+0.00637 to +0.13912) |
| Matched | Archaea cells | ecf | pgfam | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | ecf | role | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | ecf | cvmap | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | ec | pgfam | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | ec | role | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | rx | pgfam | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | rx | role | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | fn | pgfam | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Matched | Archaea cells | fn | role | 0 | n = 0 (not evaluable) | n = 0 (not evaluable) | n = 0 (not evaluable) |
| Changed | All cells | ecf | pgfam | 131 | 0.6600 (0.6028 to 0.7253) | 0.6860 (0.6291 to 0.7424) | +0.02598 (-0.01757 to +0.06587) |
| Changed | All cells | ecf | role | 131 | 0.6783 (0.6188 to 0.7441) | 0.6931 (0.6345 to 0.7503) | +0.01483 (-0.02837 to +0.05387) |
| Changed | All cells | ecf | cvmap | 131 | 0.6624 (0.6053 to 0.7282) | 0.6842 (0.6249 to 0.7432) | +0.02172 (-0.02244 to +0.06309) |
| Changed | All cells | ec | pgfam | 131 | 0.6788 (0.6213 to 0.7434) | 0.7215 (0.6599 to 0.7825) | +0.04262 (-0.01386 to +0.09413) |
| Changed | All cells | ec | role | 131 | 0.7127 (0.6521 to 0.7776) | 0.7324 (0.6712 to 0.7925) | +0.01970 (-0.03361 to +0.07010) |
| Changed | All cells | rx | pgfam | 131 | 0.6729 (0.6067 to 0.7456) | 0.7236 (0.6613 to 0.7852) | +0.05061 (-0.00524 to +0.09999) |
| Changed | All cells | rx | role | 131 | 0.7121 (0.6441 to 0.7821) | 0.7367 (0.6746 to 0.7964) | +0.02463 (-0.02845 to +0.07105) |
| Changed | All cells | fn | pgfam | 131 | 0.5421 (0.4694 to 0.6185) | 0.6130 (0.5585 to 0.6671) | +0.07088 (+0.01142 to +0.12928) |
| Changed | All cells | fn | role | 131 | 0.5841 (0.5062 to 0.6636) | 0.6334 (0.5778 to 0.6891) | +0.04934 (-0.00962 to +0.10877) |
| Changed | Bacteria cells | ecf | pgfam | 127 | 0.6696 (0.6118 to 0.7354) | 0.7076 (0.6674 to 0.7555) | +0.03799 (+0.00515 to +0.07128) |
| Changed | Bacteria cells | ecf | role | 127 | 0.6884 (0.6292 to 0.7529) | 0.7149 (0.6736 to 0.7633) | +0.02649 (-0.00575 to +0.06129) |
| Changed | Bacteria cells | ecf | cvmap | 127 | 0.6715 (0.6132 to 0.7373) | 0.7057 (0.6622 to 0.7540) | +0.03422 (+0.00218 to +0.06916) |
| Changed | Bacteria cells | ec | pgfam | 127 | 0.6857 (0.6267 to 0.7510) | 0.7442 (0.6992 to 0.7910) | +0.05853 (+0.01900 to +0.10032) |
| Changed | Bacteria cells | ec | role | 127 | 0.7206 (0.6581 to 0.7869) | 0.7555 (0.7114 to 0.8017) | +0.03489 (-0.00418 to +0.07770) |
| Changed | Bacteria cells | rx | pgfam | 127 | 0.6796 (0.6130 to 0.7561) | 0.7463 (0.7008 to 0.7961) | +0.06674 (+0.02681 to +0.10543) |
| Changed | Bacteria cells | rx | role | 127 | 0.7200 (0.6516 to 0.7913) | 0.7599 (0.7159 to 0.8084) | +0.03995 (+0.00173 to +0.07967) |
| Changed | Bacteria cells | fn | pgfam | 127 | 0.5512 (0.4778 to 0.6276) | 0.6323 (0.5928 to 0.6758) | +0.08112 (+0.02616 to +0.13564) |
| Changed | Bacteria cells | fn | role | 127 | 0.5944 (0.5156 to 0.6759) | 0.6533 (0.6138 to 0.6951) | +0.05891 (+0.00277 to +0.11574) |
| Changed | Archaea cells | ecf | pgfam | 4 | 0.3554 (0.3554 to 0.3554) | 0.0000 (0.0000 to 0.0000) | -0.35537 (-0.35537 to -0.35537) |
| Changed | Archaea cells | ecf | role | 4 | 0.3554 (0.3554 to 0.3554) | 0.0000 (0.0000 to 0.0000) | -0.35537 (-0.35537 to -0.35537) |
| Changed | Archaea cells | ecf | cvmap | 4 | 0.3753 (0.3753 to 0.3753) | 0.0000 (0.0000 to 0.0000) | -0.37528 (-0.37528 to -0.37528) |
| Changed | Archaea cells | ec | pgfam | 4 | 0.4624 (0.4624 to 0.4624) | 0.0000 (0.0000 to 0.0000) | -0.46244 (-0.46244 to -0.46244) |
| Changed | Archaea cells | ec | role | 4 | 0.4624 (0.4624 to 0.4624) | 0.0000 (0.0000 to 0.0000) | -0.46244 (-0.46244 to -0.46244) |
| Changed | Archaea cells | rx | pgfam | 4 | 0.4617 (0.4617 to 0.4617) | 0.0000 (0.0000 to 0.0000) | -0.46167 (-0.46167 to -0.46167) |
| Changed | Archaea cells | rx | role | 4 | 0.4617 (0.4617 to 0.4617) | 0.0000 (0.0000 to 0.0000) | -0.46167 (-0.46167 to -0.46167) |
| Changed | Archaea cells | fn | pgfam | 4 | 0.2544 (0.2544 to 0.2544) | 0.0000 (0.0000 to 0.0000) | -0.25437 (-0.25437 to -0.25437) |
| Changed | Archaea cells | fn | role | 4 | 0.2544 (0.2544 to 0.2544) | 0.0000 (0.0000 to 0.0000) | -0.25437 (-0.25437 to -0.25437) |

Both answered only (130 cells): ecf Δ pgfam +0.05972 (+0.01188 to +0.10972); role +0.04849 (+0.00337 to +0.09690); cvmap +0.05613 (+0.01038 to +0.10353).

## Domain correctness

Stage 1's domains (the cached panel domain map); each cell under its own truth domain. Rank-1 corrections: the rank-1 hit is of the wrong domain and the filter removes it; harms: of the right domain and removed. Counted per (query, truth domain) pair and, beside it, per cell.

| Truth | Cells | Wrong-domain answered cells | fixed by abstention | fixed, answered right | still wrong | newly wrong | Mean wrong-domain vote weight | Cells with any | Corrections / harms (queries) | (cells) | Rank-1 of the wrong domain (queries) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Bacteria | 143 | 83 → 0 | 7 | 76 | 0 | 0 | 0.27810 → 0.00000 | 127 → 0 | 75 / 0 | 75 / 0 | 75 (0 kept) |
| Archaea | 4 | 4 → 0 | 4 | 0 | 0 | 0 | 1.00000 → – | 4 → 0 | 4 / 0 | 4 / 0 | 4 (0 kept) |
| all | 147 | 87 → 0 | 11 | 76 | 0 | 0 | 0.29858 → 0.00000 | 131 → 0 | 79 / 0 | 79 / 0 | 79 (0 kept) |

Information only: the rule's rank-1 counts split by whether the query is answered in at least one condition (a rank-1 drop on a query abstained in both conditions changes no answer); (query, truth domain) pairs.

| Truth | Corrections / harms, all queries (the rule) | Answered in at least one condition | Abstained in both: queries | their corrections / harms |
|---|---|---|---|---|
| Bacteria | 75 / 0 | 75 / 0 | 6 | 0 / 0 |
| Archaea | 4 / 0 | 4 / 0 | 0 | 0 / 0 |
| all | 79 / 0 | 79 / 0 | 6 | 0 / 0 |

Rank-1 corrections and harms whose query ends in a new abstention ((query, truth domain) pairs): Bacteria 7 of 75 corrections, 0 of 0 harms; Archaea 4 of 4 corrections, 0 of 0 harms.

Filter decision : kept domain, by truth domain ((query, truth domain) pairs):

| Decision | Bacteria | Archaea |
|---|---|---|
| filtered:Archaea | 0 | 4 |
| filtered:Bacteria | 135 | 0 |
| sole_domain:Bacteria | 4 | 0 |

**0 queries with cells of both truth domains** (in the population, each cell under its own truth):

| md5 | Fold | Cells B/A | Decision | Kept | Species B/A | Rank-1 (dropped) | Rep domains before → after | Answered w/o → with | ecf Δ pgfam / role |
|---|---|---|---|---|---|---|---|---|---|

## Archaea (amendment 1)

Changed archaeal cells: 4; mean ecf Δ on them: pgfam -0.35537 (-0.35537 to -0.35537); role -0.35537 (-0.35537 to -0.35537); cvmap -0.37528 (-0.37528 to -0.37528).

**4 archaeal cells whose ecf F1 falls in at least one arm:**

| md5 | Region | Fold | Rank-1 identity | Best identity before → after | Filter domain (decision) | Species B/A | Rank-1 (dropped) | Answered w/o → with | Δ pgfam | Δ role | Δ cvmap |
|---|---|---|---|---|---|---|---|---|---|---|---|
| d582c6d55a31 | V3-V4 | 4 | 0.8857 | 0.8857 → 0.8371 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3371 | -0.3371 | -0.3534 |
| 155689868bdc | V4 | 4 | 0.8892 | 0.8892 → 0.8165 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3371 | -0.3371 | -0.3534 |
| ddf1a6fc0fc3 | V3-V4 | 4 | 0.8916 | 0.8916 → 0.8449 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3736 | -0.3736 | -0.3972 |
| 2d914e0951d5 | V4 | 4 | 0.8978 | 0.8978 → 0.8275 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3736 | -0.3736 | -0.3972 |

## Counts

Newly abstained: 11 queries (stage-1 flag 11), 11 cells {'Bacteria': 7, 'Archaea': 4}. Newly answered: 0 queries (stage-1 flag 0), 0 cells. Abstained cells: 6 without, 17 with.

Genome 1503470.4 (empty function record): 10 queries hold it as a representative, 10 as the sole one before and 10 after (10 cells); left as fv_bench handles them.

Cells where the role arm predicts at least one EC: 0 without, 0 with (amendment 1 expected the role arm to answer from neighbours). 10 of these 10 queries have this genome as their only neighbour, so every arm predicts nothing there and the cell scores 0.

| md5 | Fold | Cells | Sole before/after | Answered w/o → with | Neighbours w/o / with | Role functions w/o / with | PGFam-vote strings w/o / with | Role ECs > 0 (cells) w/o / with | PGFam ECs > 0 (cells) w/o / with |
|---|---|---|---|---|---|---|---|---|---|
| f51731168b30 | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 085295e0cf34 | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 6b5f3f6aa3b0 | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 406c031835bb | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 620008efb544 | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 42ac1b29bda1 | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 4576a7e45c64 | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 615254725975 | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| eb4e33a5e72d | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 339c5871bbae | 4 | 1 | True/True | True → True | 1 / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |

## Controls

- Unchanged queries' cells answered in both runs: 10; cells with any differing count (ec, ecu, ecf, rx, fn; every arm): 0; non-zero Δ: none; informational (fnb, fns, ecfree, which depend on the loaded genome set): none. Excluded for a control mismatch: 0 queries.
- 'without' against fv_bench's stored cells (pilot + rest): 141 of 141 cells compared; 0 with any differing count ; informational none.
- ec_score.Boot self-check (P1 CV − exact_tie, population): stored {'est': 0.0237, 'ci95': [0.0216, 0.0257]}, recomputed {'est': 0.0237, 'ci95': [0.0216, 0.0257]}: equal.
- Truth sizes: {'nt_ecf_srcs_with_two_values': 0, 'nt_ecf_zero_cells': 0, 'nt_ecf_unknown_cells': 6, 'nt_ec_srcs_with_two_values': 0, 'nt_ec_zero_cells': 0, 'nt_ec_unknown_cells': 6, 'nt_rx_srcs_with_two_values': 0, 'nt_rx_zero_cells': 0, 'nt_rx_unknown_cells': 6, 'nt_fn_srcs_with_two_values': 0, 'nt_fn_zero_cells': 0, 'nt_fn_unknown_cells': 6, 'nt_ecf_equals_n_truth_ec': 141, 'nt_ecf_compared': 141, 'n_truth_ec_zero_cells_all': 0, 'nt_ecf_source': 'benchmark n_truth_ec (equal to nt_ecf on every answered cell)', 'note_unknown': 'ec, rx, fn: a cell abstained in both runs whose source genome has no answered cell has no known truth size; it stays in the denominator and scores 0 in both conditions'}.
- Pilot membership (fv_bench's list vs the consensus table): equal in 147 of 147 cells.
- Stage-1/stage-2 integrity (the stage-1 files both runs used are the files scored here, each run used stage 1's side, output hashes): 0 failures ; md5s {'integrity_failed_md5s': 0, 'nb_unchanged_ne_fvbench_md5s': 0, 'examples': []}.

| Fold | Queries | Reps = stored | Abstention = stored | Neighbours = fv_bench | Lose hits | Reps change | Neighbours change | Newly abstain | Newly answer | Species-dedup collisions (filtered) | Peak GB | Filter commit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 143 | 143 | 143 | 143 | 139 | 87 | 127 | 11 | 0 | 0 | 0.91 | a4fc044 |

- Stage 2 'without': 48 s, peak 8.51 GB, store records 90b53fb484d8; overrides {'inputs': "stage 1 'before'", 'reps_differ_from_stored': 0, 'nb_from_stage1_changed': 127, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 10, 'newly_abstained_md5': 11, 'newly_answered_md5': 0}; checks {md5s: 143, cells: 147, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 127, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 1246, genomes_loaded_union: 1246, answered_cells_status: 141, answered_cells_counted: 141, answered_cells_equal: True, folds_built: [4], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 131, 'picrust2_f1_equals_benchmark': 141, 'cells': 141}.
- Stage 2 'with': 49 s, peak 8.5 GB, store records 90b53fb484d8; overrides {'inputs': "stage 1 'after'", 'reps_differ_from_stored': 76, 'nb_from_stage1_changed': 116, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 10, 'newly_abstained_md5': 11, 'newly_answered_md5': 0}; checks {md5s: 143, cells: 147, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 127, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 1221, genomes_loaded_union: 1246, answered_cells_status: 130, answered_cells_counted: 130, answered_cells_equal: True, folds_built: [4], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 9, 'picrust2_f1_equals_benchmark': 130, 'cells': 130}.

## Definitions

- Population F1: every in-scope cell; an abstained cell scores 0; a cell with an empty truth in a measure is unscoreable there in both conditions (counted in 'Unscoreable'). ecf's truth exists for every cell (the benchmark's n_truth_ec). For ec, rx and fn a cell abstained in both runs whose source genome has no answered cell has no known truth size: it stays in the denominator at 0 in both conditions.
- Arms: pgfam = configuration A (the shipped PGFam consensus vote with donor strings and F2), role = configuration B (the deployed function-string configuration), cvmap = the CV vote through the family→EC map (secondary).
- Selected genome of the wrong domain: any representative whose domain differs from the cell's truth domain. Wrong-domain vote weight: the share of the neighbour list's weight on genomes of another domain.
- Inputs: {'without': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/s2/f4t_d100_without', 'with': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/s2/f4t_d100_with', 'stage1': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/targeted/sel/d100', 'cells': '/home/freiburger/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/consensus/work/ec/ec_scored_cells.csv.gz', 'stage1_sha256': {4: '5176f62a31c404a17ec7b40cdab5095cd4caebdc7ddba10415efb18b6eba610e'}, 'stage2_outputs_sha256': {'without': {'cells_all.parquet': '87d5c326707746c9d9c0b1a89ee2d82e04bc7b7566c5970f6761f647c586cc1b', 'meta_all.json': '18e54b7810210be899bbe253fbeb285d512a5d291bbdd90d9156da883886957a', 'status.parquet': '393291fe47fe5cc59a0d367b039965e0cdfff4d3969b929c5a5fcf6b6b0ad1fb'}, 'with': {'cells_all.parquet': '0c94d60ee17ef2c70fb1f6ff388fd8a66ac121e3c8bdc22e262be721de001cb4', 'meta_all.json': '3a5577b235251623f1bbd682e8f5d5cd1b8ddc77c9b619fc7b1c2df0e2c9a37d', 'status.parquet': '44876b817f1bb54d031d3a23e5d05843d96207be4c853c49f27f4e9df91bf05e'}}}.

