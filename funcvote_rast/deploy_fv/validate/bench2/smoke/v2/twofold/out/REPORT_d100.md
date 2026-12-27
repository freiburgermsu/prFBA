# Species-count domain filter on the genus-held-out 16S benchmark: depth 100 (SMOKE TEST, NOT A VERDICT)

Written 2026-12-25 8:06 AM CST. Specification: bench2/PREDECLARE.md with amendment 1, fixed before scoring. PrGR gene content (no prFBA simulation). Depth 100: primary (the decision follows depth 100).

467 cells, 444 query sequences, 239 holdout groups. Intervals: 95% cluster bootstrap over holdout groups (2,000 draws, seed 1729, percentile; ec_score.Boot). Differences are paired per cell, with filter minus without. An abstained cell scores 0.

## Verdict

**SMOKE_harm**: SMOKE TEST ON A SUBSET, NOT A VERDICT. R2 fails: the default is NOT changed, and the harm goes to Andrew. (R1 fails too.) Depth 200 is not scored in this folder yet: the depth comparison is pending.

Default changes: **False** (the decision follows depth 100 and needs R1, R2, R3 and clean controls). Controls gate (fail-closed, added on top of R1-R3; it never changes the outcome code): pair integrity clean; reproduction of the stored benchmark clean (required at depth 100).

| Part of the rule | Population ΔF1 (ecf) | Cells | Result |
|---|---|---|---|
| R1 pgfam (A (pgfam arm, package default)) | +0.007335 (-0.004826 to +0.020035) | 467 | FAILS |
| R1 role (B (role arm, deployed function-string configuration)) | +0.004123 (-0.007654 to +0.016179) | 467 | FAILS |
| R2 pgfam, Bacteria | +0.011299 (+0.000600 to +0.024614) | 429 | holds |
| R2 pgfam, Archaea | -0.037407 (-0.112298 to +0.000000) | 38 | FAILS |
| R2 role, Bacteria | +0.007802 (-0.002186 to +0.019993) | 429 | holds |
| R2 role, Archaea | -0.037407 (-0.112298 to +0.000000) | 38 | FAILS |

| R3, truth domain | Wrong-domain answered cells, without → with | Rank-1 corrections vs harms (queries) | the same in cells (not the rule's unit) | Result |
|---|---|---|---|---|
| Bacteria | 84 → 0 | 77 vs 0 | 77 vs 0 | holds |
| Archaea | 8 → 4 | 5 vs 0 | 5 vs 0 | holds |

Information only (not the rule): R3 without the queries that have cells of both truth domains: Bacteria 84 → 0 wrong-domain cells, 77 vs 0 (would hold); Archaea 8 → 4 wrong-domain cells, 5 vs 0 (would hold).

Information only (not the rule): rank-1 corrections vs harms among queries answered in at least one condition: Bacteria 76 vs 0 (would hold; 42 queries abstained in both conditions hold 1 corrections and 0 harms); Archaea 4 vs 0 (would hold; 2 queries abstained in both conditions hold 1 corrections and 0 harms).

R1 FAILS, R2 FAILS, R3 holds. Depth 200 verdict: not compared (not scored in this folder yet).

## Population F1 (primary regime)

**EC F1, benchmark's PGFam-based truth (primary)**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 467 | 0.6520 (0.6050 to 0.6908) | 0.6593 (0.6126 to 0.6972) | +0.00734 (-0.00483 to +0.02003) | 91 / 48 | 0 |
| All cells | role | 467 | 0.6620 (0.6139 to 0.7013) | 0.6662 (0.6185 to 0.7048) | +0.00412 (-0.00765 to +0.01618) | 84 / 64 | 0 |
| All cells | cvmap | 467 | 0.6545 (0.6077 to 0.6931) | 0.6606 (0.6133 to 0.6984) | +0.00615 (-0.00605 to +0.01889) | 94 / 48 | 0 |
| Outside the 263 pilot groups | pgfam | 343 | 0.6628 (0.6093 to 0.7077) | 0.6680 (0.6152 to 0.7149) | +0.00515 (-0.00921 to +0.02029) | 67 / 37 | 0 |
| Outside the 263 pilot groups | role | 343 | 0.6735 (0.6185 to 0.7186) | 0.6751 (0.6220 to 0.7222) | +0.00163 (-0.01270 to +0.01645) | 61 / 50 | 0 |
| Outside the 263 pilot groups | cvmap | 343 | 0.6660 (0.6124 to 0.7112) | 0.6701 (0.6171 to 0.7169) | +0.00404 (-0.01085 to +0.02021) | 70 / 37 | 0 |
| Bacteria cells | pgfam | 429 | 0.6468 (0.5996 to 0.6886) | 0.6581 (0.6115 to 0.6990) | +0.01130 (+0.00060 to +0.02461) | 91 / 44 | 0 |
| Bacteria cells | role | 429 | 0.6571 (0.6099 to 0.6989) | 0.6649 (0.6174 to 0.7061) | +0.00780 (-0.00219 to +0.01999) | 84 / 60 | 0 |
| Bacteria cells | cvmap | 429 | 0.6489 (0.6020 to 0.6907) | 0.6591 (0.6121 to 0.7002) | +0.01019 (-0.00010 to +0.02299) | 94 / 44 | 0 |
| Archaea cells | pgfam | 38 | 0.7102 (0.5695 to 0.8202) | 0.6728 (0.4717 to 0.8199) | -0.03741 (-0.11230 to +0.00000) | 0 / 4 | 0 |
| Archaea cells | role | 38 | 0.7175 (0.5755 to 0.8276) | 0.6801 (0.4764 to 0.8275) | -0.03741 (-0.11230 to +0.00000) | 0 / 4 | 0 |
| Archaea cells | cvmap | 38 | 0.7177 (0.5777 to 0.8269) | 0.6782 (0.4752 to 0.8251) | -0.03950 (-0.11859 to +0.00000) | 0 / 4 | 0 |

**EC F1, organism's own strings**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 467 | 0.6737 (0.6258 to 0.7125) | 0.6857 (0.6385 to 0.7231) | +0.01203 (-0.00387 to +0.02825) | 105 / 35 | 1 |
| All cells | role | 467 | 0.6901 (0.6417 to 0.7298) | 0.6956 (0.6479 to 0.7337) | +0.00552 (-0.00935 to +0.02054) | 86 / 62 | 1 |
| Outside the 263 pilot groups | pgfam | 343 | 0.6884 (0.6332 to 0.7337) | 0.6989 (0.6442 to 0.7474) | +0.01046 (-0.00881 to +0.03077) | 78 / 27 | 0 |
| Outside the 263 pilot groups | role | 343 | 0.7063 (0.6487 to 0.7523) | 0.7092 (0.6537 to 0.7578) | +0.00290 (-0.01500 to +0.02231) | 62 / 49 | 0 |
| Bacteria cells | pgfam | 429 | 0.6687 (0.6207 to 0.7122) | 0.6861 (0.6369 to 0.7282) | +0.01742 (+0.00392 to +0.03365) | 105 / 31 | 1 |
| Bacteria cells | role | 429 | 0.6859 (0.6378 to 0.7298) | 0.6962 (0.6467 to 0.7386) | +0.01033 (-0.00159 to +0.02539) | 86 / 58 | 1 |
| Archaea cells | pgfam | 38 | 0.7297 (0.6042 to 0.8249) | 0.6810 (0.4801 to 0.8245) | -0.04868 (-0.14613 to +0.00000) | 0 / 4 | 0 |
| Archaea cells | role | 38 | 0.7377 (0.6100 to 0.8361) | 0.6891 (0.4864 to 0.8349) | -0.04868 (-0.14613 to +0.00000) | 0 / 4 | 0 |

**Template-reaction F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 467 | 0.6708 (0.6217 to 0.7107) | 0.6851 (0.6369 to 0.7231) | +0.01433 (-0.00146 to +0.03082) | 96 / 42 | 1 |
| All cells | role | 467 | 0.6903 (0.6405 to 0.7306) | 0.6972 (0.6482 to 0.7357) | +0.00686 (-0.00794 to +0.02133) | 81 / 62 | 1 |
| Outside the 263 pilot groups | pgfam | 343 | 0.6860 (0.6307 to 0.7317) | 0.6977 (0.6421 to 0.7457) | +0.01170 (-0.00707 to +0.03082) | 72 / 33 | 0 |
| Outside the 263 pilot groups | role | 343 | 0.7067 (0.6482 to 0.7533) | 0.7104 (0.6539 to 0.7590) | +0.00372 (-0.01324 to +0.02080) | 59 / 49 | 0 |
| Bacteria cells | pgfam | 429 | 0.6673 (0.6177 to 0.7125) | 0.6872 (0.6376 to 0.7291) | +0.01992 (+0.00566 to +0.03638) | 96 / 38 | 1 |
| Bacteria cells | role | 429 | 0.6878 (0.6384 to 0.7327) | 0.6996 (0.6489 to 0.7418) | +0.01178 (-0.00026 to +0.02627) | 81 / 58 | 1 |
| Archaea cells | pgfam | 38 | 0.7100 (0.5846 to 0.8042) | 0.6614 (0.4633 to 0.8039) | -0.04860 (-0.14589 to +0.00000) | 0 / 4 | 0 |
| Archaea cells | role | 38 | 0.7185 (0.5935 to 0.8160) | 0.6699 (0.4700 to 0.8131) | -0.04860 (-0.14589 to +0.00000) | 0 / 4 | 0 |

**Named-function F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 467 | 0.5712 (0.5265 to 0.6084) | 0.5912 (0.5499 to 0.6241) | +0.02001 (+0.00242 to +0.04119) | 119 / 35 | 1 |
| All cells | role | 467 | 0.5958 (0.5503 to 0.6347) | 0.6097 (0.5674 to 0.6444) | +0.01385 (-0.00267 to +0.03406) | 92 / 66 | 1 |
| Outside the 263 pilot groups | pgfam | 343 | 0.5849 (0.5350 to 0.6274) | 0.6020 (0.5538 to 0.6441) | +0.01715 (-0.00067 to +0.03970) | 90 / 28 | 0 |
| Outside the 263 pilot groups | role | 343 | 0.6118 (0.5604 to 0.6549) | 0.6214 (0.5720 to 0.6642) | +0.00958 (-0.00629 to +0.03061) | 69 / 52 | 0 |
| Bacteria cells | pgfam | 429 | 0.5659 (0.5222 to 0.6080) | 0.5901 (0.5490 to 0.6269) | +0.02416 (+0.00537 to +0.04605) | 118 / 31 | 1 |
| Bacteria cells | role | 429 | 0.5915 (0.5459 to 0.6347) | 0.6089 (0.5665 to 0.6466) | +0.01746 (+0.00004 to +0.03887) | 92 / 61 | 1 |
| Archaea cells | pgfam | 38 | 0.6305 (0.4880 to 0.7463) | 0.6037 (0.4134 to 0.7457) | -0.02677 (-0.08038 to +0.00001) | 1 / 4 | 0 |
| Archaea cells | role | 38 | 0.6449 (0.4998 to 0.7603) | 0.6181 (0.4256 to 0.7600) | -0.02678 (-0.08039 to +0.00000) | 0 / 5 | 0 |

## Matched answered subset (SPEC D7) and changed cells

Matched: 410 cells both conditions answer, plus 0 newly answered (amendment 1); 11 newly abstained cells are outside it. Changed: cells of queries whose neighbour list, representatives or abstention changed ({'nb_changed': 163, 'reps_changed': 88, 'abst_changed': 11, 'any': 163}).

| Subset | Population | Measure | Arm | Denominator (cells) | Mean without | Mean with | Δ |
|---|---|---|---|---|---|---|---|
| Matched | All cells | ecf | pgfam | 410 | 0.7320 (0.6871 to 0.7689) | 0.7510 (0.7051 to 0.7825) | +0.01899 (+0.00302 to +0.04053) |
| Matched | All cells | ecf | role | 410 | 0.7434 (0.6985 to 0.7798) | 0.7588 (0.7127 to 0.7902) | +0.01533 (+0.00062 to +0.03587) |
| Matched | All cells | ecf | cvmap | 410 | 0.7346 (0.6896 to 0.7716) | 0.7525 (0.7071 to 0.7835) | +0.01786 (+0.00243 to +0.03824) |
| Matched | All cells | ec | pgfam | 410 | 0.7556 (0.7088 to 0.7925) | 0.7813 (0.7360 to 0.8106) | +0.02567 (+0.00712 to +0.04966) |
| Matched | All cells | ec | role | 410 | 0.7743 (0.7268 to 0.8108) | 0.7926 (0.7465 to 0.8219) | +0.01825 (+0.00120 to +0.04124) |
| Matched | All cells | rx | pgfam | 410 | 0.7528 (0.7055 to 0.7914) | 0.7806 (0.7345 to 0.8111) | +0.02779 (+0.00815 to +0.05277) |
| Matched | All cells | rx | role | 410 | 0.7750 (0.7269 to 0.8129) | 0.7943 (0.7464 to 0.8252) | +0.01928 (+0.00246 to +0.04289) |
| Matched | All cells | fn | pgfam | 410 | 0.6442 (0.6008 to 0.6815) | 0.6736 (0.6323 to 0.7015) | +0.02938 (+0.00751 to +0.05808) |
| Matched | All cells | fn | role | 410 | 0.6723 (0.6267 to 0.7098) | 0.6947 (0.6528 to 0.7225) | +0.02236 (+0.00156 to +0.05119) |
| Matched | Bacteria cells | ecf | pgfam | 378 | 0.7263 (0.6744 to 0.7664) | 0.7469 (0.6980 to 0.7802) | +0.02060 (+0.00349 to +0.04107) |
| Matched | Bacteria cells | ecf | role | 378 | 0.7380 (0.6867 to 0.7776) | 0.7546 (0.7051 to 0.7887) | +0.01663 (+0.00078 to +0.03636) |
| Matched | Bacteria cells | ecf | cvmap | 378 | 0.7286 (0.6779 to 0.7684) | 0.7480 (0.6989 to 0.7813) | +0.01937 (+0.00283 to +0.03919) |
| Matched | Bacteria cells | ec | pgfam | 378 | 0.7511 (0.6985 to 0.7930) | 0.7789 (0.7291 to 0.8108) | +0.02785 (+0.00752 to +0.05098) |
| Matched | Bacteria cells | ec | role | 378 | 0.7706 (0.7186 to 0.8105) | 0.7904 (0.7396 to 0.8222) | +0.01980 (+0.00157 to +0.04232) |
| Matched | Bacteria cells | rx | pgfam | 378 | 0.7500 (0.6963 to 0.7932) | 0.7802 (0.7300 to 0.8128) | +0.03015 (+0.00919 to +0.05466) |
| Matched | Bacteria cells | rx | role | 378 | 0.7733 (0.7199 to 0.8150) | 0.7942 (0.7436 to 0.8276) | +0.02092 (+0.00280 to +0.04371) |
| Matched | Bacteria cells | fn | pgfam | 378 | 0.6380 (0.5897 to 0.6791) | 0.6699 (0.6269 to 0.6993) | +0.03188 (+0.00794 to +0.06005) |
| Matched | Bacteria cells | fn | role | 378 | 0.6671 (0.6167 to 0.7083) | 0.6913 (0.6467 to 0.7215) | +0.02426 (+0.00183 to +0.05177) |
| Matched | Archaea cells | ecf | pgfam | 32 | 0.7989 (0.7112 to 0.8596) | 0.7989 (0.7112 to 0.8596) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ecf | role | 32 | 0.8076 (0.7203 to 0.8681) | 0.8076 (0.7203 to 0.8681) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ecf | cvmap | 32 | 0.8054 (0.7183 to 0.8669) | 0.8054 (0.7183 to 0.8669) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ec | pgfam | 32 | 0.8087 (0.7306 to 0.8655) | 0.8087 (0.7306 to 0.8655) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ec | role | 32 | 0.8183 (0.7391 to 0.8740) | 0.8183 (0.7391 to 0.8740) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | rx | pgfam | 32 | 0.7854 (0.7045 to 0.8421) | 0.7854 (0.7045 to 0.8421) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | rx | role | 32 | 0.7955 (0.7123 to 0.8530) | 0.7955 (0.7123 to 0.8530) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | fn | pgfam | 32 | 0.7169 (0.6235 to 0.7883) | 0.7169 (0.6235 to 0.7883) | +0.00000 (+0.00000 to +0.00001) |
| Matched | Archaea cells | fn | role | 32 | 0.7341 (0.6415 to 0.8027) | 0.7340 (0.6414 to 0.8027) | -0.00000 (-0.00001 to +0.00000) |
| Changed | All cells | ecf | pgfam | 163 | 0.6773 (0.6261 to 0.7340) | 0.6983 (0.6464 to 0.7464) | +0.02102 (-0.01598 to +0.05304) |
| Changed | All cells | ecf | role | 163 | 0.6945 (0.6417 to 0.7496) | 0.7063 (0.6524 to 0.7541) | +0.01181 (-0.02354 to +0.04348) |
| Changed | All cells | ecf | cvmap | 163 | 0.6800 (0.6284 to 0.7360) | 0.6976 (0.6444 to 0.7466) | +0.01761 (-0.02053 to +0.05157) |
| Changed | All cells | ec | pgfam | 163 | 0.6964 (0.6450 to 0.7518) | 0.7308 (0.6762 to 0.7779) | +0.03440 (-0.01076 to +0.07654) |
| Changed | All cells | ec | role | 163 | 0.7272 (0.6730 to 0.7826) | 0.7430 (0.6878 to 0.7899) | +0.01578 (-0.02887 to +0.05580) |
| Changed | All cells | rx | pgfam | 163 | 0.6932 (0.6353 to 0.7558) | 0.7342 (0.6791 to 0.7832) | +0.04097 (-0.00585 to +0.07988) |
| Changed | All cells | rx | role | 163 | 0.7284 (0.6693 to 0.7886) | 0.7480 (0.6919 to 0.7965) | +0.01961 (-0.02532 to +0.05661) |
| Changed | All cells | fn | pgfam | 163 | 0.5622 (0.4989 to 0.6273) | 0.6194 (0.5732 to 0.6596) | +0.05721 (+0.00706 to +0.10401) |
| Changed | All cells | fn | role | 163 | 0.6019 (0.5344 to 0.6677) | 0.6415 (0.5933 to 0.6814) | +0.03960 (-0.00895 to +0.08699) |
| Changed | Bacteria cells | ecf | pgfam | 157 | 0.6896 (0.6367 to 0.7429) | 0.7204 (0.6835 to 0.7580) | +0.03087 (+0.00259 to +0.05946) |
| Changed | Bacteria cells | ecf | role | 157 | 0.7074 (0.6537 to 0.7602) | 0.7287 (0.6907 to 0.7673) | +0.02132 (-0.00633 to +0.05120) |
| Changed | Bacteria cells | ecf | cvmap | 157 | 0.6921 (0.6385 to 0.7460) | 0.7200 (0.6810 to 0.7597) | +0.02785 (+0.00016 to +0.05804) |
| Changed | Bacteria cells | ec | pgfam | 157 | 0.7064 (0.6520 to 0.7611) | 0.7539 (0.7148 to 0.7916) | +0.04750 (+0.01475 to +0.08361) |
| Changed | Bacteria cells | ec | role | 157 | 0.7383 (0.6823 to 0.7924) | 0.7665 (0.7281 to 0.8047) | +0.02816 (-0.00456 to +0.06620) |
| Changed | Bacteria cells | rx | pgfam | 157 | 0.7032 (0.6419 to 0.7655) | 0.7575 (0.7168 to 0.7959) | +0.05429 (+0.02016 to +0.08698) |
| Changed | Bacteria cells | rx | role | 157 | 0.7398 (0.6774 to 0.7984) | 0.7719 (0.7307 to 0.8100) | +0.03212 (-0.00024 to +0.06575) |
| Changed | Bacteria cells | fn | pgfam | 157 | 0.5745 (0.5085 to 0.6389) | 0.6404 (0.6066 to 0.6736) | +0.06587 (+0.01991 to +0.11236) |
| Changed | Bacteria cells | fn | role | 157 | 0.6157 (0.5440 to 0.6813) | 0.6633 (0.6284 to 0.6978) | +0.04759 (+0.00040 to +0.09577) |
| Changed | Archaea cells | ecf | pgfam | 6 | 0.3561 (0.2400 to 0.4752) | 0.1192 (0.0000 to 0.4752) | -0.23691 (-0.35537 to +0.00000) |
| Changed | Archaea cells | ecf | role | 6 | 0.3556 (0.2368 to 0.4752) | 0.1187 (0.0000 to 0.4752) | -0.23691 (-0.35537 to +0.00000) |
| Changed | Archaea cells | ecf | cvmap | 6 | 0.3638 (0.2496 to 0.4322) | 0.1136 (0.0000 to 0.4322) | -0.25019 (-0.37528 to +0.00000) |
| Changed | Archaea cells | ec | pgfam | 6 | 0.4361 (0.2918 to 0.4752) | 0.1278 (0.0000 to 0.4752) | -0.30829 (-0.46244 to +0.00000) |
| Changed | Archaea cells | ec | role | 6 | 0.4364 (0.2933 to 0.4752) | 0.1281 (0.0000 to 0.4752) | -0.30829 (-0.46244 to +0.00000) |
| Changed | Archaea cells | rx | pgfam | 6 | 0.4318 (0.2892 to 0.4617) | 0.1241 (0.0000 to 0.4552) | -0.30778 (-0.46167 to +0.00000) |
| Changed | Archaea cells | rx | role | 6 | 0.4310 (0.2842 to 0.4617) | 0.1232 (0.0000 to 0.4552) | -0.30778 (-0.46167 to +0.00000) |
| Changed | Archaea cells | fn | pgfam | 6 | 0.2410 (0.1645 to 0.2642) | 0.0715 (0.0000 to 0.2642) | -0.16956 (-0.25437 to +0.00011) |
| Changed | Archaea cells | fn | role | 6 | 0.2422 (0.1714 to 0.2642) | 0.0726 (0.0000 to 0.2642) | -0.16960 (-0.25437 to +0.00000) |

Both answered only (410 cells): ecf Δ pgfam +0.01899 (+0.00302 to +0.04053); role +0.01533 (+0.00062 to +0.03587); cvmap +0.01786 (+0.00243 to +0.03824).

## Domain correctness

Stage 1's domains (the cached panel domain map); each cell under its own truth domain. Rank-1 corrections: the rank-1 hit is of the wrong domain and the filter removes it; harms: of the right domain and removed. Counted per (query, truth domain) pair and, beside it, per cell.

| Truth | Cells | Wrong-domain answered cells | fixed by abstention | fixed, answered right | still wrong | newly wrong | Mean wrong-domain vote weight | Cells with any | Corrections / harms (queries) | (cells) | Rank-1 of the wrong domain (queries) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Bacteria | 429 | 84 → 0 | 7 | 77 | 0 | 0 | 0.10122 → 0.00000 | 157 → 0 | 77 / 0 | 77 / 0 | 77 (0 kept) |
| Archaea | 38 | 8 → 4 | 4 | 0 | 4 | 0 | 0.21985 → 0.12500 | 8 → 4 | 5 / 0 | 5 / 0 | 10 (5 kept) |
| all | 467 | 92 → 4 | 11 | 77 | 4 | 0 | 0.11136 → 0.00976 | 165 → 4 | 82 / 0 | 82 / 0 | 87 (5 kept) |

Information only: the rule's rank-1 counts split by whether the query is answered in at least one condition (a rank-1 drop on a query abstained in both conditions changes no answer); (query, truth domain) pairs.

| Truth | Corrections / harms, all queries (the rule) | Answered in at least one condition | Abstained in both: queries | their corrections / harms |
|---|---|---|---|---|
| Bacteria | 77 / 0 | 76 / 0 | 42 | 1 / 0 |
| Archaea | 5 / 0 | 4 / 0 | 2 | 1 / 0 |
| all | 82 / 0 | 80 / 0 | 44 | 2 / 0 |

Rank-1 corrections and harms whose query ends in a new abstention ((query, truth domain) pairs): Bacteria 7 of 77 corrections, 0 of 0 harms; Archaea 4 of 5 corrections, 0 of 0 harms.

Filter decision : kept domain, by truth domain ((query, truth domain) pairs):

| Decision | Bacteria | Archaea |
|---|---|---|
| filtered:Archaea | 0 | 6 |
| filtered:Bacteria | 225 | 4 |
| sole_domain:Archaea | 0 | 23 |
| sole_domain:Bacteria | 185 | 1 |

**0 queries with cells of both truth domains** (in the population, each cell under its own truth):

| md5 | Fold | Cells B/A | Decision | Kept | Species B/A | Rank-1 (dropped) | Rep domains before → after | Answered w/o → with | ecf Δ pgfam / role |
|---|---|---|---|---|---|---|---|---|---|

## Archaea (amendment 1)

Changed archaeal cells: 6; mean ecf Δ on them: pgfam -0.23691 (-0.35537 to +0.00000); role -0.23691 (-0.35537 to +0.00000); cvmap -0.25019 (-0.37528 to +0.00000).

**4 archaeal cells whose ecf F1 falls in at least one arm:**

| md5 | Region | Fold | Rank-1 identity | Best identity before → after | Filter domain (decision) | Species B/A | Rank-1 (dropped) | Answered w/o → with | Δ pgfam | Δ role | Δ cvmap |
|---|---|---|---|---|---|---|---|---|---|---|---|
| d582c6d55a31 | V3-V4 | 4 | 0.8857 | 0.8857 → 0.8371 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3371 | -0.3371 | -0.3534 |
| 155689868bdc | V4 | 4 | 0.8892 | 0.8892 → 0.8165 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3371 | -0.3371 | -0.3534 |
| ddf1a6fc0fc3 | V3-V4 | 4 | 0.8916 | 0.8916 → 0.8449 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3736 | -0.3736 | -0.3972 |
| 2d914e0951d5 | V4 | 4 | 0.8978 | 0.8978 → 0.8275 | Archaea (filtered) | 1/99 | Bacteria (True) | True → False | -0.3736 | -0.3736 | -0.3972 |

## Counts

Newly abstained: 11 queries (stage-1 flag 11), 11 cells {'Bacteria': 7, 'Archaea': 4}. Newly answered: 0 queries (stage-1 flag 0), 0 cells. Abstained cells: 46 without, 57 with.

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

- Unchanged queries' cells answered in both runs: 258; cells with any differing count (ec, ecu, ecf, rx, fn; every arm): 0; non-zero Δ: none; informational (fnb, fns, ecfree, which depend on the loaded genome set): none. Excluded for a control mismatch: 0 queries.
- 'without' against fv_bench's stored cells (pilot + rest): 421 of 421 cells compared; 0 with any differing count ; informational none.
- ec_score.Boot self-check (P1 CV − exact_tie, population): stored {'est': 0.0237, 'ci95': [0.0216, 0.0257]}, recomputed {'est': 0.0237, 'ci95': [0.0216, 0.0257]}: equal.
- Truth sizes: {'nt_ecf_srcs_with_two_values': 0, 'nt_ecf_zero_cells': 0, 'nt_ecf_unknown_cells': 44, 'nt_ec_srcs_with_two_values': 0, 'nt_ec_zero_cells': 1, 'nt_ec_unknown_cells': 44, 'nt_rx_srcs_with_two_values': 0, 'nt_rx_zero_cells': 1, 'nt_rx_unknown_cells': 44, 'nt_fn_srcs_with_two_values': 0, 'nt_fn_zero_cells': 1, 'nt_fn_unknown_cells': 44, 'nt_ecf_equals_n_truth_ec': 421, 'nt_ecf_compared': 421, 'n_truth_ec_zero_cells_all': 0, 'nt_ecf_source': 'benchmark n_truth_ec (equal to nt_ecf on every answered cell)', 'note_unknown': 'ec, rx, fn: a cell abstained in both runs whose source genome has no answered cell has no known truth size; it stays in the denominator and scores 0 in both conditions'}.
- Pilot membership (fv_bench's list vs the consensus table): equal in 467 of 467 cells.
- Stage-1/stage-2 integrity (the stage-1 files both runs used are the files scored here, each run used stage 1's side, output hashes): 0 failures ; md5s {'integrity_failed_md5s': 0, 'nb_unchanged_ne_fvbench_md5s': 0, 'examples': []}.

| Fold | Queries | Reps = stored | Abstention = stored | Neighbours = fv_bench | Lose hits | Reps change | Neighbours change | Newly abstain | Newly answer | Species-dedup collisions (filtered) | Peak GB | Filter commit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 301 | 301 | 301 | 301 | 96 | 1 | 31 | 0 | 0 | 0 | 0.92 | a4fc044 |
| 4 | 143 | 143 | 143 | 143 | 139 | 87 | 127 | 11 | 0 | 0 | 0.91 | a4fc044 |

- Stage 2 'without': 106 s, peak 8.51 GB, store records c8a8a18ca4c2; overrides {'inputs': "stage 1 'before'", 'reps_differ_from_stored': 0, 'nb_from_stage1_changed': 158, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 242, 'newly_abstained_md5': 11, 'newly_answered_md5': 0}; checks {md5s: 444, cells: 467, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 158, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 4789, genomes_loaded_union: 4789, answered_cells_status: 421, answered_cells_counted: 421, answered_cells_equal: True, folds_built: [1, 4], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 411, 'picrust2_f1_equals_benchmark': 421, 'cells': 421}.
- Stage 2 'with': 113 s, peak 8.51 GB, store records c8a8a18ca4c2; overrides {'inputs': "stage 1 'after'", 'reps_differ_from_stored': 77, 'nb_from_stage1_changed': 147, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 242, 'newly_abstained_md5': 11, 'newly_answered_md5': 0}; checks {md5s: 444, cells: 467, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 158, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 4762, genomes_loaded_union: 4789, answered_cells_status: 410, answered_cells_counted: 410, answered_cells_equal: True, folds_built: [1, 4], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 269, 'picrust2_f1_equals_benchmark': 410, 'cells': 410}.

## Definitions

- Population F1: every in-scope cell; an abstained cell scores 0; a cell with an empty truth in a measure is unscoreable there in both conditions (counted in 'Unscoreable'). ecf's truth exists for every cell (the benchmark's n_truth_ec). For ec, rx and fn a cell abstained in both runs whose source genome has no answered cell has no known truth size: it stays in the denominator at 0 in both conditions.
- Arms: pgfam = configuration A (the shipped PGFam consensus vote with donor strings and F2), role = configuration B (the deployed function-string configuration), cvmap = the CV vote through the family→EC map (secondary).
- Selected genome of the wrong domain: any representative whose domain differs from the cell's truth domain. Wrong-domain vote weight: the share of the neighbour list's weight on genomes of another domain.
- Inputs: {'without': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/twofold/s2_without', 'with': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/twofold/s2_with', 'stage1': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/twofold/sel/d100', 'cells': '/home/freiburger/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/consensus/work/ec/ec_scored_cells.csv.gz', 'stage1_sha256': {1: 'ae1feef10d5ca07a4191425f3bf591ae3a1244fe446790e93a7a9569cb6eef99', 4: '5176f62a31c404a17ec7b40cdab5095cd4caebdc7ddba10415efb18b6eba610e'}, 'stage2_outputs_sha256': {'without': {'cells_all.parquet': 'e1c5dc1b0d75d334361d6795304f04853e5badc5f78c9f043fe8bcdfc7d0c433', 'meta_all.json': 'c0ca82e613c65a15abe7192bc57e2c778dfa6114ceb012728f9518948f2ec285', 'status.parquet': 'ed3ceeca1b0f933a452be01abd922257c1429aefc9e89462a7445d8e0da24b67'}, 'with': {'cells_all.parquet': '65ba60e5ea3f51355dfc0c39f88002bb4bfc33fba1fe273458c348227a3f534d', 'meta_all.json': 'df466a6c6c13512ab72cda874a117bba3ec1a00c53e753fb87d96c80c98b3187', 'status.parquet': '50200daaa8a06fccd8f8f80c06c0c99eef1eb6710644a2cdefa40f8246d31df6'}}}.

