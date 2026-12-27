# Species-count domain filter on the genus-held-out 16S benchmark: depth 200

Written 2026-12-25 9:36 AM CST. Specification: bench2/PREDECLARE.md with amendment 1, fixed before scoring. PrGR gene content (no prFBA simulation). Depth 200: sensitivity only (the decision follows depth 100).

63,871 cells, 57,304 query sequences, 2,376 holdout groups. Intervals: 95% cluster bootstrap over holdout groups (2,000 draws, seed 1729, percentile; ec_score.Boot). Differences are paired per cell, with filter minus without. An abstained cell scores 0.

## Verdict

**harm**: R3 fails: the default is NOT changed, and the harm goes to Andrew. (R1 fails too.) Archaea is not clearly positive (amendment 1): the default is NOT changed and the result goes to Andrew. Depth 200 is the sensitivity analysis: if its verdict differs from depth 100's, both go to Andrew; the decision follows depth 100.

Default changes: **None** (the decision follows depth 100 and needs R1, R2, R3 and clean controls). Controls gate (fail-closed, added on top of R1-R3; it never changes the outcome code): pair integrity clean; reproduction of the stored benchmark clean (information at this depth).

| Part of the rule | Population ΔF1 (ecf) | Cells | Result |
|---|---|---|---|
| R1 pgfam (A (pgfam arm, package default)) | -0.000028 (-0.000221 to +0.000171) | 63871 | FAILS |
| R1 role (B (role arm, deployed function-string configuration)) | -0.000106 (-0.000307 to +0.000078) | 63871 | FAILS |
| R2 pgfam, Bacteria | -0.000001 (-0.000196 to +0.000222) | 59721 | holds |
| R2 pgfam, Archaea | -0.000422 (-0.001249 to -0.000015) | 4150 | holds |
| R2 role, Bacteria | -0.000084 (-0.000293 to +0.000114) | 59721 | holds |
| R2 role, Archaea | -0.000415 (-0.001250 to -0.000026) | 4150 | holds |

| R3, truth domain | Wrong-domain answered cells, without → with | Rank-1 corrections vs harms (queries) | the same in cells (not the rule's unit) | Result |
|---|---|---|---|---|
| Bacteria | 235 → 3 | 286 vs 0 | 301 vs 0 | holds |
| Archaea | 216 → 219 | 12 vs 11 | 12 vs 11 | FAILS |

Information only (not the rule): R3 without the queries that have cells of both truth domains: Bacteria 235 → 3 wrong-domain cells, 286 vs 0 (would hold); Archaea 207 → 210 wrong-domain cells, 12 vs 11 (would fail).

Information only (not the rule): rank-1 corrections vs harms among queries answered in at least one condition: Bacteria 212 vs 0 (would hold; 6174 queries abstained in both conditions hold 74 corrections and 0 harms); Archaea 5 vs 8 (would fail; 299 queries abstained in both conditions hold 7 corrections and 3 harms).

R1 FAILS, R2 holds, R3 FAILS. Depth 100 verdict: harm (agrees).

## Population F1 (primary regime)

**EC F1, benchmark's PGFam-based truth (primary)**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 63,871 | 0.7063 (0.6791 to 0.7268) | 0.7063 (0.6791 to 0.7267) | -0.00003 (-0.00022 to +0.00017) | 1747 / 1373 | 0 |
| All cells | role | 63,871 | 0.7129 (0.6852 to 0.7337) | 0.7128 (0.6850 to 0.7336) | -0.00011 (-0.00031 to +0.00008) | 1610 / 1636 | 0 |
| All cells | cvmap | 63,871 | 0.7086 (0.6821 to 0.7280) | 0.7086 (0.6822 to 0.7280) | +0.00001 (-0.00019 to +0.00021) | 1818 / 1396 | 0 |
| Outside the 263 pilot groups | pgfam | 32,092 | 0.6949 (0.6819 to 0.7071) | 0.6948 (0.6818 to 0.7072) | -0.00007 (-0.00038 to +0.00024) | 1139 / 942 | 0 |
| Outside the 263 pilot groups | role | 32,092 | 0.7009 (0.6878 to 0.7132) | 0.7007 (0.6876 to 0.7131) | -0.00018 (-0.00048 to +0.00012) | 1031 / 1144 | 0 |
| Outside the 263 pilot groups | cvmap | 32,092 | 0.6980 (0.6851 to 0.7104) | 0.6980 (0.6851 to 0.7104) | -0.00003 (-0.00034 to +0.00029) | 1198 / 956 | 0 |
| Bacteria cells | pgfam | 59,721 | 0.7034 (0.6726 to 0.7270) | 0.7034 (0.6726 to 0.7270) | -0.00000 (-0.00020 to +0.00022) | 1737 / 1346 | 0 |
| Bacteria cells | role | 59,721 | 0.7099 (0.6784 to 0.7338) | 0.7098 (0.6783 to 0.7338) | -0.00008 (-0.00029 to +0.00011) | 1601 / 1603 | 0 |
| Bacteria cells | cvmap | 59,721 | 0.7054 (0.6754 to 0.7281) | 0.7054 (0.6754 to 0.7282) | +0.00004 (-0.00016 to +0.00026) | 1810 / 1365 | 0 |
| Archaea cells | pgfam | 4,150 | 0.7483 (0.7095 to 0.7844) | 0.7479 (0.7092 to 0.7840) | -0.00042 (-0.00125 to -0.00002) | 10 / 27 | 0 |
| Archaea cells | role | 4,150 | 0.7564 (0.7181 to 0.7925) | 0.7560 (0.7179 to 0.7920) | -0.00042 (-0.00125 to -0.00003) | 9 / 33 | 0 |
| Archaea cells | cvmap | 4,150 | 0.7546 (0.7158 to 0.7915) | 0.7542 (0.7155 to 0.7910) | -0.00043 (-0.00131 to -0.00002) | 8 / 31 | 0 |

**EC F1, organism's own strings**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 63,871 | 0.7218 (0.6996 to 0.7374) | 0.7219 (0.6998 to 0.7374) | +0.00006 (-0.00017 to +0.00033) | 1898 / 1219 | 7 |
| All cells | role | 63,871 | 0.7305 (0.7085 to 0.7461) | 0.7304 (0.7085 to 0.7461) | -0.00007 (-0.00031 to +0.00015) | 1711 / 1534 | 7 |
| Outside the 263 pilot groups | pgfam | 32,092 | 0.7174 (0.7049 to 0.7293) | 0.7175 (0.7049 to 0.7294) | +0.00006 (-0.00031 to +0.00044) | 1252 / 825 | 0 |
| Outside the 263 pilot groups | role | 32,092 | 0.7262 (0.7135 to 0.7382) | 0.7261 (0.7133 to 0.7382) | -0.00015 (-0.00051 to +0.00021) | 1103 / 1071 | 0 |
| Bacteria cells | pgfam | 59,721 | 0.7190 (0.6934 to 0.7378) | 0.7191 (0.6936 to 0.7378) | +0.00010 (-0.00014 to +0.00040) | 1888 / 1193 | 7 |
| Bacteria cells | role | 59,721 | 0.7276 (0.7019 to 0.7464) | 0.7276 (0.7019 to 0.7462) | -0.00004 (-0.00027 to +0.00020) | 1703 / 1499 | 7 |
| Archaea cells | pgfam | 4,150 | 0.7615 (0.7236 to 0.7952) | 0.7610 (0.7233 to 0.7949) | -0.00052 (-0.00161 to -0.00002) | 10 / 26 | 0 |
| Archaea cells | role | 4,150 | 0.7715 (0.7337 to 0.8053) | 0.7709 (0.7332 to 0.8051) | -0.00052 (-0.00160 to -0.00002) | 8 / 35 | 0 |

**Template-reaction F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 63,871 | 0.7165 (0.6944 to 0.7318) | 0.7166 (0.6945 to 0.7318) | +0.00010 (-0.00014 to +0.00039) | 1892 / 1197 | 7 |
| All cells | role | 63,871 | 0.7275 (0.7056 to 0.7428) | 0.7275 (0.7055 to 0.7426) | -0.00005 (-0.00028 to +0.00018) | 1711 / 1540 | 7 |
| Outside the 263 pilot groups | pgfam | 32,092 | 0.7138 (0.7010 to 0.7261) | 0.7139 (0.7011 to 0.7262) | +0.00011 (-0.00027 to +0.00049) | 1239 / 819 | 0 |
| Outside the 263 pilot groups | role | 32,092 | 0.7249 (0.7119 to 0.7374) | 0.7248 (0.7117 to 0.7373) | -0.00011 (-0.00047 to +0.00026) | 1111 / 1064 | 0 |
| Bacteria cells | pgfam | 59,721 | 0.7151 (0.6906 to 0.7330) | 0.7152 (0.6908 to 0.7332) | +0.00014 (-0.00010 to +0.00046) | 1880 / 1171 | 7 |
| Bacteria cells | role | 59,721 | 0.7259 (0.7013 to 0.7438) | 0.7259 (0.7012 to 0.7438) | -0.00002 (-0.00025 to +0.00024) | 1702 / 1508 | 7 |
| Archaea cells | pgfam | 4,150 | 0.7371 (0.6989 to 0.7712) | 0.7366 (0.6987 to 0.7709) | -0.00053 (-0.00161 to -0.00001) | 12 / 26 | 0 |
| Archaea cells | role | 4,150 | 0.7503 (0.7123 to 0.7847) | 0.7498 (0.7120 to 0.7842) | -0.00052 (-0.00160 to -0.00002) | 9 / 32 | 0 |

**Named-function F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 63,871 | 0.6232 (0.6056 to 0.6350) | 0.6235 (0.6059 to 0.6352) | +0.00025 (+0.00001 to +0.00055) | 2572 / 1347 | 7 |
| All cells | role | 63,871 | 0.6418 (0.6236 to 0.6539) | 0.6419 (0.6238 to 0.6540) | +0.00010 (-0.00014 to +0.00035) | 2253 / 1726 | 7 |
| Outside the 263 pilot groups | pgfam | 32,092 | 0.6220 (0.6108 to 0.6324) | 0.6222 (0.6110 to 0.6327) | +0.00025 (-0.00013 to +0.00066) | 1624 / 941 | 0 |
| Outside the 263 pilot groups | role | 32,092 | 0.6404 (0.6289 to 0.6510) | 0.6404 (0.6289 to 0.6510) | +0.00002 (-0.00034 to +0.00039) | 1397 / 1217 | 0 |
| Bacteria cells | pgfam | 59,721 | 0.6187 (0.5979 to 0.6336) | 0.6190 (0.5982 to 0.6338) | +0.00029 (+0.00005 to +0.00063) | 2558 / 1318 | 7 |
| Bacteria cells | role | 59,721 | 0.6374 (0.6160 to 0.6528) | 0.6375 (0.6162 to 0.6530) | +0.00013 (-0.00012 to +0.00042) | 2247 / 1691 | 7 |
| Archaea cells | pgfam | 4,150 | 0.6885 (0.6499 to 0.7245) | 0.6881 (0.6496 to 0.7242) | -0.00034 (-0.00095 to -0.00001) | 14 / 29 | 0 |
| Archaea cells | role | 4,150 | 0.7050 (0.6657 to 0.7414) | 0.7047 (0.6657 to 0.7410) | -0.00032 (-0.00092 to -0.00002) | 6 / 35 | 0 |

## Matched answered subset (SPEC D7) and changed cells

Matched: 56,982 cells both conditions answer, plus 0 newly answered (amendment 1); 39 newly abstained cells are outside it. Changed: cells of queries whose neighbour list, representatives or abstention changed ({'nb_changed': 4458, 'reps_changed': 245, 'abst_changed': 39, 'any': 4458}).

| Subset | Population | Measure | Arm | Denominator (cells) | Mean without | Mean with | Δ |
|---|---|---|---|---|---|---|---|
| Matched | All cells | ecf | pgfam | 56,982 | 0.7914 (0.7783 to 0.8003) | 0.7917 (0.7788 to 0.8005) | +0.00026 (+0.00010 to +0.00049) |
| Matched | All cells | ecf | role | 56,982 | 0.7988 (0.7855 to 0.8080) | 0.7990 (0.7857 to 0.8081) | +0.00017 (+0.00000 to +0.00037) |
| Matched | All cells | ecf | cvmap | 56,982 | 0.7939 (0.7819 to 0.8020) | 0.7942 (0.7823 to 0.8022) | +0.00029 (+0.00013 to +0.00052) |
| Matched | All cells | ec | pgfam | 56,982 | 0.8088 (0.8019 to 0.8130) | 0.8091 (0.8023 to 0.8134) | +0.00039 (+0.00021 to +0.00070) |
| Matched | All cells | ec | role | 56,982 | 0.8185 (0.8120 to 0.8227) | 0.8187 (0.8123 to 0.8229) | +0.00024 (+0.00006 to +0.00048) |
| Matched | All cells | rx | pgfam | 56,982 | 0.8029 (0.7957 to 0.8075) | 0.8033 (0.7962 to 0.8079) | +0.00043 (+0.00023 to +0.00077) |
| Matched | All cells | rx | role | 56,982 | 0.8152 (0.8086 to 0.8197) | 0.8154 (0.8088 to 0.8200) | +0.00026 (+0.00009 to +0.00053) |
| Matched | All cells | fn | pgfam | 56,982 | 0.6984 (0.6937 to 0.7035) | 0.6988 (0.6942 to 0.7041) | +0.00048 (+0.00027 to +0.00086) |
| Matched | All cells | fn | role | 56,982 | 0.7192 (0.7144 to 0.7241) | 0.7195 (0.7147 to 0.7244) | +0.00031 (+0.00011 to +0.00062) |
| Matched | Bacteria cells | ecf | pgfam | 53,158 | 0.7900 (0.7758 to 0.7998) | 0.7903 (0.7762 to 0.8000) | +0.00028 (+0.00012 to +0.00053) |
| Matched | Bacteria cells | ecf | role | 53,158 | 0.7972 (0.7826 to 0.8075) | 0.7974 (0.7828 to 0.8076) | +0.00019 (+0.00002 to +0.00040) |
| Matched | Bacteria cells | ecf | cvmap | 53,158 | 0.7922 (0.7790 to 0.8011) | 0.7925 (0.7793 to 0.8014) | +0.00031 (+0.00015 to +0.00056) |
| Matched | Bacteria cells | ec | pgfam | 53,158 | 0.8075 (0.8001 to 0.8122) | 0.8079 (0.8007 to 0.8126) | +0.00042 (+0.00022 to +0.00076) |
| Matched | Bacteria cells | ec | role | 53,158 | 0.8172 (0.8102 to 0.8217) | 0.8174 (0.8106 to 0.8219) | +0.00026 (+0.00008 to +0.00051) |
| Matched | Bacteria cells | rx | pgfam | 53,158 | 0.8031 (0.7961 to 0.8080) | 0.8036 (0.7966 to 0.8085) | +0.00046 (+0.00026 to +0.00083) |
| Matched | Bacteria cells | rx | role | 53,158 | 0.8153 (0.8087 to 0.8201) | 0.8156 (0.8090 to 0.8204) | +0.00028 (+0.00011 to +0.00056) |
| Matched | Bacteria cells | fn | pgfam | 53,158 | 0.6949 (0.6893 to 0.6990) | 0.6954 (0.6899 to 0.6996) | +0.00052 (+0.00029 to +0.00093) |
| Matched | Bacteria cells | fn | role | 53,158 | 0.7159 (0.7103 to 0.7199) | 0.7162 (0.7106 to 0.7202) | +0.00034 (+0.00014 to +0.00067) |
| Matched | Archaea cells | ecf | pgfam | 3,824 | 0.8117 (0.7884 to 0.8331) | 0.8116 (0.7883 to 0.8330) | -0.00007 (-0.00019 to +0.00000) |
| Matched | Archaea cells | ecf | role | 3,824 | 0.8205 (0.7975 to 0.8415) | 0.8205 (0.7974 to 0.8415) | -0.00006 (-0.00014 to -0.00001) |
| Matched | Archaea cells | ecf | cvmap | 3,824 | 0.8185 (0.7955 to 0.8400) | 0.8185 (0.7955 to 0.8399) | -0.00005 (-0.00012 to -0.00000) |
| Matched | Archaea cells | ec | pgfam | 3,824 | 0.8259 (0.8058 to 0.8443) | 0.8259 (0.8057 to 0.8443) | -0.00006 (-0.00016 to +0.00000) |
| Matched | Archaea cells | ec | role | 3,824 | 0.8367 (0.8170 to 0.8550) | 0.8367 (0.8170 to 0.8549) | -0.00006 (-0.00013 to -0.00001) |
| Matched | Archaea cells | rx | pgfam | 3,824 | 0.7995 (0.7771 to 0.8188) | 0.7994 (0.7771 to 0.8188) | -0.00008 (-0.00023 to +0.00001) |
| Matched | Archaea cells | rx | role | 3,824 | 0.8137 (0.7925 to 0.8330) | 0.8137 (0.7924 to 0.8329) | -0.00007 (-0.00017 to -0.00001) |
| Matched | Archaea cells | fn | pgfam | 3,824 | 0.7469 (0.7233 to 0.7694) | 0.7468 (0.7232 to 0.7692) | -0.00008 (-0.00024 to +0.00001) |
| Matched | Archaea cells | fn | role | 3,824 | 0.7648 (0.7412 to 0.7870) | 0.7647 (0.7412 to 0.7870) | -0.00006 (-0.00015 to -0.00001) |
| Changed | All cells | ecf | pgfam | 4,458 | 0.7626 (0.7501 to 0.7727) | 0.7622 (0.7498 to 0.7726) | -0.00040 (-0.00314 to +0.00221) |
| Changed | All cells | ecf | role | 4,458 | 0.7736 (0.7615 to 0.7835) | 0.7721 (0.7601 to 0.7824) | -0.00151 (-0.00421 to +0.00107) |
| Changed | All cells | ecf | cvmap | 4,458 | 0.7654 (0.7534 to 0.7752) | 0.7655 (0.7536 to 0.7756) | +0.00013 (-0.00261 to +0.00273) |
| Changed | All cells | ec | pgfam | 4,458 | 0.7850 (0.7755 to 0.7931) | 0.7859 (0.7770 to 0.7940) | +0.00089 (-0.00233 to +0.00425) |
| Changed | All cells | ec | role | 4,458 | 0.8010 (0.7918 to 0.8087) | 0.7999 (0.7913 to 0.8079) | -0.00105 (-0.00419 to +0.00207) |
| Changed | All cells | rx | pgfam | 4,458 | 0.7891 (0.7789 to 0.7976) | 0.7905 (0.7808 to 0.7986) | +0.00140 (-0.00189 to +0.00490) |
| Changed | All cells | rx | role | 4,458 | 0.8077 (0.7980 to 0.8154) | 0.8070 (0.7975 to 0.8150) | -0.00076 (-0.00389 to +0.00230) |
| Changed | All cells | fn | pgfam | 4,458 | 0.6533 (0.6428 to 0.6634) | 0.6568 (0.6467 to 0.6674) | +0.00351 (+0.00014 to +0.00726) |
| Changed | All cells | fn | role | 4,458 | 0.6834 (0.6736 to 0.6932) | 0.6848 (0.6752 to 0.6948) | +0.00140 (-0.00182 to +0.00482) |
| Changed | Bacteria cells | ecf | pgfam | 4,406 | 0.7659 (0.7541 to 0.7761) | 0.7659 (0.7540 to 0.7760) | -0.00001 (-0.00271 to +0.00257) |
| Changed | Bacteria cells | ecf | role | 4,406 | 0.7769 (0.7654 to 0.7870) | 0.7758 (0.7642 to 0.7856) | -0.00114 (-0.00380 to +0.00134) |
| Changed | Bacteria cells | ecf | cvmap | 4,406 | 0.7686 (0.7573 to 0.7785) | 0.7692 (0.7578 to 0.7790) | +0.00053 (-0.00209 to +0.00301) |
| Changed | Bacteria cells | ec | pgfam | 4,406 | 0.7880 (0.7789 to 0.7961) | 0.7894 (0.7805 to 0.7974) | +0.00139 (-0.00178 to +0.00456) |
| Changed | Bacteria cells | ec | role | 4,406 | 0.8039 (0.7953 to 0.8119) | 0.8034 (0.7947 to 0.8112) | -0.00058 (-0.00357 to +0.00237) |
| Changed | Bacteria cells | rx | pgfam | 4,406 | 0.7921 (0.7824 to 0.8006) | 0.7940 (0.7849 to 0.8021) | +0.00192 (-0.00135 to +0.00524) |
| Changed | Bacteria cells | rx | role | 4,406 | 0.8108 (0.8014 to 0.8188) | 0.8105 (0.8012 to 0.8185) | -0.00027 (-0.00341 to +0.00265) |
| Changed | Bacteria cells | fn | pgfam | 4,406 | 0.6566 (0.6460 to 0.6666) | 0.6605 (0.6502 to 0.6710) | +0.00387 (+0.00060 to +0.00747) |
| Changed | Bacteria cells | fn | role | 4,406 | 0.6869 (0.6767 to 0.6967) | 0.6887 (0.6790 to 0.6985) | +0.00172 (-0.00133 to +0.00494) |
| Changed | Archaea cells | ecf | pgfam | 52 | 0.4854 (0.4176 to 0.5446) | 0.4517 (0.3436 to 0.5336) | -0.03370 (-0.09664 to -0.00192) |
| Changed | Archaea cells | ecf | role | 52 | 0.4954 (0.4239 to 0.5593) | 0.4623 (0.3517 to 0.5470) | -0.03312 (-0.09760 to -0.00288) |
| Changed | Archaea cells | ecf | cvmap | 52 | 0.4899 (0.4208 to 0.5548) | 0.4560 (0.3478 to 0.5440) | -0.03396 (-0.10175 to -0.00239) |
| Changed | Archaea cells | ec | pgfam | 52 | 0.5338 (0.4591 to 0.6102) | 0.4923 (0.3739 to 0.5929) | -0.04150 (-0.12502 to -0.00199) |
| Changed | Archaea cells | ec | role | 52 | 0.5478 (0.4707 to 0.6290) | 0.5065 (0.3839 to 0.6130) | -0.04138 (-0.12537 to -0.00266) |
| Changed | Archaea cells | rx | pgfam | 52 | 0.5343 (0.4540 to 0.6154) | 0.4917 (0.3690 to 0.5958) | -0.04256 (-0.12440 to -0.00112) |
| Changed | Archaea cells | rx | role | 52 | 0.5476 (0.4652 to 0.6307) | 0.5058 (0.3811 to 0.6101) | -0.04180 (-0.12509 to -0.00264) |
| Changed | Archaea cells | fn | pgfam | 52 | 0.3686 (0.2797 to 0.4735) | 0.3419 (0.2330 to 0.4588) | -0.02674 (-0.07140 to -0.00113) |
| Changed | Archaea cells | fn | role | 52 | 0.3868 (0.2947 to 0.4960) | 0.3616 (0.2498 to 0.4805) | -0.02521 (-0.07051 to -0.00261) |

Both answered only (56,982 cells): ecf Δ pgfam +0.00026 (+0.00010 to +0.00049); role +0.00017 (+0.00000 to +0.00037); cvmap +0.00029 (+0.00013 to +0.00052).

## Domain correctness

Stage 1's domains (the cached panel domain map); each cell under its own truth domain. Rank-1 corrections: the rank-1 hit is of the wrong domain and the filter removes it; harms: of the right domain and removed. Counted per (query, truth domain) pair and, beside it, per cell.

| Truth | Cells | Wrong-domain answered cells | fixed by abstention | fixed, answered right | still wrong | newly wrong | Mean wrong-domain vote weight | Cells with any | Corrections / harms (queries) | (cells) | Rank-1 of the wrong domain (queries) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Bacteria | 59,721 | 235 → 3 | 34 | 198 | 3 | 0 | 0.00394 → 0.00006 | 4,405 → 3 | 286 / 0 | 301 / 0 | 289 (3 kept) |
| Archaea | 4,150 | 216 → 219 | 5 | 0 | 211 | 8 | 0.05791 → 0.05727 | 227 → 219 | 12 / 11 | 12 / 11 | 306 (294 kept) |
| all | 63,871 | 451 → 222 | 39 | 198 | 214 | 8 | 0.00757 → 0.00390 | 4,632 → 222 | 298 / 11 | 313 / 11 | 595 (297 kept) |

Information only: the rule's rank-1 counts split by whether the query is answered in at least one condition (a rank-1 drop on a query abstained in both conditions changes no answer); (query, truth domain) pairs.

| Truth | Corrections / harms, all queries (the rule) | Answered in at least one condition | Abstained in both: queries | their corrections / harms |
|---|---|---|---|---|
| Bacteria | 286 / 0 | 212 / 0 | 6174 | 74 / 0 |
| Archaea | 12 / 11 | 5 / 8 | 299 | 7 / 3 |
| all | 298 / 11 | 217 / 8 | 6473 | 81 / 3 |

Rank-1 corrections and harms whose query ends in a new abstention ((query, truth domain) pairs): Bacteria 32 of 286 corrections, 0 of 0 harms; Archaea 5 of 12 corrections, 0 of 11 harms.

Filter decision : kept domain, by truth domain ((query, truth domain) pairs):

| Decision | Bacteria | Archaea |
|---|---|---|
| filtered:Archaea | 0 | 386 |
| filtered:Bacteria | 20588 | 211 |
| sole_domain:Archaea | 3 | 2920 |
| sole_domain:Bacteria | 33122 | 94 |

**20 queries with cells of both truth domains** (in the population, each cell under its own truth):

| md5 | Fold | Cells B/A | Decision | Kept | Species B/A | Rank-1 (dropped) | Rep domains before → after | Answered w/o → with | ecf Δ pgfam / role |
|---|---|---|---|---|---|---|---|---|---|
| 0bd277b1b9fd | 1 | 2/1 | sole_domain | Bacteria | 200/0 | Bacteria (False) |  →  | False → False | [0.0, 0.0, 0.0] / [0.0, 0.0, 0.0] |
| 135d83ba10c3 | 0 | 2/1 | filtered | Bacteria | 198/2 | Bacteria (False) |  →  | False → False | [0.0, 0.0, 0.0] / [0.0, 0.0, 0.0] |
| 259ff7799ef5 | 3 | 2/1 | sole_domain | Bacteria | 200/0 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0, 0.0] / [0.0, 0.0, 0.0] |
| 285dd0730da3 | 0 | 1/1 | filtered | Bacteria | 199/1 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| 2915e0127998 | 0 | 1/1 | sole_domain | Bacteria | 200/0 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| 2c91500ec98a | 0 | 1/1 | filtered | Bacteria | 199/1 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| 3e22aed8f35b | 1 | 1/1 | filtered | Bacteria | 198/2 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0] / [0.0, 0.0] |
| 3f95da710cd0 | 1 | 1/1 | filtered | Bacteria | 199/1 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0] / [0.0014, 0.0007] |
| 47e0260fe322 | 0 | 2/1 | filtered | Bacteria | 198/2 | Bacteria (False) |  →  | False → False | [0.0, 0.0, 0.0] / [0.0, 0.0, 0.0] |
| 4e4a6abbf4c7 | 0 | 1/1 | filtered | Bacteria | 199/1 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| 52fdfd3f9c02 | 0 | 1/1 | sole_domain | Bacteria | 200/0 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| 5697f25a41c2 | 3 | 1/1 | filtered | Bacteria | 197/3 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0] / [0.0, 0.0] |
| 5be96cd7f865 | 0 | 1/1 | filtered | Bacteria | 199/1 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| 86e5e1358a60 | 3 | 2/1 | sole_domain | Bacteria | 200/0 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0, 0.0] / [0.0, 0.0, 0.0] |
| 9b63b4bb7465 | 3 | 1/1 | filtered | Bacteria | 197/3 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0] / [0.0, 0.0] |
| a75440fb4d27 | 0 | 1/1 | filtered | Bacteria | 199/1 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| b8ecdd9161a9 | 3 | 2/1 | sole_domain | Bacteria | 200/0 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0, 0.0] / [0.0, 0.0, 0.0] |
| c0eab9112198 | 1 | 1/1 | filtered | Bacteria | 197/3 | Bacteria (False) |  →  | False → False | [0.0, 0.0] / [0.0, 0.0] |
| c3577e8ec546 | 3 | 2/1 | sole_domain | Bacteria | 200/0 | Bacteria (False) | Bacteria → Bacteria | True → True | [0.0, 0.0, 0.0] / [0.0, 0.0, 0.0] |
| ce7f9d6b28fd | 3 | 1/1 | filtered | Bacteria | 199/1 | Bacteria (False) | Bacteria,Bacteria → Bacteria,Bacteria | True → True | [0.0, 0.0] / [0.0, 0.0] |

## Archaea (amendment 1)

Changed archaeal cells: 52; mean ecf Δ on them: pgfam -0.03370 (-0.09664 to -0.00192); role -0.03312 (-0.09760 to -0.00288); cvmap -0.03396 (-0.10175 to -0.00239).

**37 archaeal cells whose ecf F1 falls in at least one arm:**

| md5 | Region | Fold | Rank-1 identity | Best identity before → after | Filter domain (decision) | Species B/A | Rank-1 (dropped) | Answered w/o → with | Δ pgfam | Δ role | Δ cvmap |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 642ce445816f | V3-V4 | 3 | 0.9101 | 0.9101 → 0.9101 | Bacteria (filtered) | 196/4 | Bacteria (False) | True → True | 0.0036 | -0.0048 | 0.0059 |
| 0af20ef75403 | V4 | 3 | 0.9116 | 0.9116 → 0.9116 | Bacteria (filtered) | 197/3 | Bacteria (False) | True → True | -0.0013 | 0.0026 | -0.003 |
| f6a62e6d0d92 | V4-V5 | 3 | 0.9128 | 0.9128 → 0.9128 | Bacteria (filtered) | 196/4 | Bacteria (False) | True → True | 0.0026 | -0.0059 | -0.0003 |
| 6ac8c67e7969 | V4-V5_944R | 3 | 0.9198 | 0.9198 → 0.9198 | Bacteria (filtered) | 196/4 | Bacteria (False) | True → True | -0.0009 | -0.0106 | -0.0002 |
| 626aee5b3dd4 | V7-V9 | 3 | 0.9281 | 0.9281 → 0.9281 | Bacteria (filtered) | 197/3 | Bacteria (False) | True → True | -0.0007 | -0.002 | -0.0016 |
| 2cf315b65046 | V4 | 2 | 0.9178 | 0.9178 → 0.9178 | Archaea (filtered) | 1/199 | Archaea (False) | True → True | 0.0021 | -0.0255 | -0.0012 |
| 1e29a34f99ed | V4-V5 | 2 | 0.9231 | 0.9231 → 0.9231 | Archaea (filtered) | 1/199 | Archaea (False) | True → True | -0.0038 | -0.0081 | -0.0093 |
| 8827cfe23d30 | V7-V9 | 0 | 0.8951 | 0.8951 → 0.8951 | Bacteria (filtered) | 198/2 | Bacteria (False) | True → True | -0.0033 | -0.0009 | -0.0036 |
| b67b1a1f09bf | V7-V9 | 1 | 0.8988 | 0.8988 → 0.7939 | Archaea (filtered) | 1/199 | Bacteria (True) | True → False | -0.0629 | -0.0629 | -0.0701 |
| 62ac0f12d464 | V4 | 3 | 0.8870 | 0.887 → 0.887 | Bacteria (filtered) | 198/2 | Bacteria (False) | True → True | -0.0016 | 0.0016 | -0.0018 |
| 3da232ca61d3 | V4-V5_944R | 3 | 0.8844 | 0.8844 → 0.8844 | Bacteria (filtered) | 198/2 | Bacteria (False) | True → True | -0.0005 | -0.0034 | -0.0005 |
| 0ff8e00700e0 | V4 | 3 | 0.9386 | 0.9386 → 0.9386 | Bacteria (filtered) | 197/3 | Bacteria (False) | True → True | 0.0 | -0.0011 | -0.0016 |
| 6a08a8a9e49b | V4-V5_944R | 3 | 0.9335 | 0.9335 → 0.9335 | Bacteria (filtered) | 198/2 | Bacteria (False) | True → True | -0.0011 | -0.0055 | -0.0031 |
| 301da6a0b9ce | V3-V4 | 2 | 0.8747 | 0.8747 → 0.8712 | Bacteria (filtered) | 197/3 | Archaea (True) | True → True | -0.0552 | -0.0505 | -0.0449 |
| 2f7da04f9d2c | V4 | 2 | 0.8818 | 0.8818 → 0.8767 | Bacteria (filtered) | 198/2 | Archaea (True) | True → True | -0.0251 | -0.012 | -0.0014 |
| 21d134c68da4 | V4-V5 | 2 | 0.8942 | 0.8942 → 0.8846 | Bacteria (filtered) | 198/2 | Archaea (True) | True → True | -0.0226 | -0.0327 | -0.0211 |
| 064ccdcd6324 | V4-V5_944R | 2 | 0.9027 | 0.9027 → 0.8938 | Bacteria (filtered) | 198/2 | Archaea (True) | True → True | -0.0109 | -0.0087 | -0.0119 |
| aee06fb6d3f3 | V4 | 3 | 0.9281 | 0.9281 → 0.9281 | Bacteria (filtered) | 197/3 | Bacteria (False) | True → True | -0.0015 | 0.0005 | -0.0021 |
| 5852d63cecc5 | V7-V9 | 1 | 0.9373 | 0.9373 → 0.9373 | Bacteria (filtered) | 195/5 | Bacteria (False) | True → True | 0.003 | -0.0025 | 0.0006 |
| 739905fe37b1 | V3-V4 | 2 | 0.9570 | 0.957 → 0.957 | Bacteria (filtered) | 197/3 | Bacteria (False) | True → True | 0.0017 | -0.0008 | 0.0018 |
| 71836bd04ccb | V4-V5_944R | 2 | 0.9733 | 0.9733 → 0.9733 | Bacteria (filtered) | 199/1 | Bacteria (False) | True → True | -0.0026 | -0.0017 | -0.0028 |
| a93b7fcc0be4 | V7-V9 | 3 | 0.8947 | 0.8947 → 0.8947 | Bacteria (filtered) | 196/4 | Bacteria (False) | True → True | 0.0042 | -0.0033 | 0.0043 |
| ca49b9f4fa13 | V7-V9 | 4 | 0.9406 | 0.9406 → 0.9406 | Bacteria (filtered) | 196/4 | Bacteria (False) | True → True | 0.0018 | -0.0023 | 0.0037 |
| e48d624b31ed | V3-V4 | 2 | 0.8745 | 0.8745 → 0.8694 | Bacteria (filtered) | 196/4 | Archaea (True) | True → True | -0.0604 | -0.037 | -0.0351 |
| fce38bcec2d4 | V4 | 2 | 0.9075 | 0.9075 → 0.887 | Bacteria (filtered) | 198/2 | Archaea (True) | True → True | -0.0445 | -0.0121 | -0.0135 |
| 895bb2b040fc | V4-V5 | 2 | 0.9080 | 0.908 → 0.895 | Bacteria (filtered) | 198/2 | Archaea (True) | True → True | -0.0237 | -0.0091 | -0.0125 |
| dedd03e56717 | V4-V5_944R | 2 | 0.9131 | 0.9131 → 0.8953 | Bacteria (filtered) | 198/2 | Archaea (True) | True → True | -0.0164 | -0.0044 | -0.0071 |
| f05be9911498 | V7-V9 | 2 | 0.9050 | 0.905 → 0.905 | Bacteria (filtered) | 198/2 | Bacteria (False) | True → True | -0.0014 | -0.0026 | -0.0032 |
| 2e77647142e7 | V7-V9 | 3 | 0.8892 | 0.8892 → 0.8892 | Bacteria (filtered) | 198/2 | Bacteria (False) | True → True | -0.0017 | -0.0058 | -0.0018 |
| d582c6d55a31 | V3-V4 | 4 | 0.8857 | 0.8857 → 0.8371 | Archaea (filtered) | 1/199 | Bacteria (True) | True → False | -0.3371 | -0.3371 | -0.3534 |
| 155689868bdc | V4 | 4 | 0.8892 | 0.8892 → 0.8165 | Archaea (filtered) | 1/199 | Bacteria (True) | True → False | -0.3371 | -0.3371 | -0.3534 |
| ddf1a6fc0fc3 | V3-V4 | 4 | 0.8916 | 0.8916 → 0.8449 | Archaea (filtered) | 1/199 | Bacteria (True) | True → False | -0.3736 | -0.3736 | -0.3972 |
| 2d914e0951d5 | V4 | 4 | 0.8978 | 0.8978 → 0.8275 | Archaea (filtered) | 1/199 | Bacteria (True) | True → False | -0.3736 | -0.3736 | -0.3972 |
| b49ec90d4fdc | V4 | 4 | 0.9658 | 0.9658 → 0.9658 | Bacteria (filtered) | 199/1 | Bacteria (False) | True → True | 0.0 | -0.0006 | 0.0 |
| 88bbb99c3951 | V4-V5_944R | 4 | 0.9577 | 0.9577 → 0.9577 | Bacteria (filtered) | 197/3 | Bacteria (False) | True → True | 0.0 | 0.0005 | -0.0006 |
| 4e297941a51a | V3-V4 | 1 | 0.9058 | 0.9058 → 0.9058 | Bacteria (filtered) | 194/6 | Bacteria (False) | True → True | -0.0118 | -0.0005 | -0.0235 |
| 169825ad9d79 | V4 | 1 | 0.9281 | 0.9281 → 0.9281 | Bacteria (filtered) | 197/3 | Bacteria (False) | True → True | -0.0184 | -0.0046 | -0.0225 |

## Counts

Newly abstained: 37 queries (stage-1 flag 37), 39 cells {'Bacteria': 34, 'Archaea': 5}. Newly answered: 0 queries (stage-1 flag 0), 0 cells. Abstained cells: 6,850 without, 6,889 with.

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

- Unchanged queries' cells answered in both runs: 52,563; cells with any differing count (ec, ecu, ecf, rx, fn; every arm): 0; non-zero Δ: none; informational (fnb, fns, ecfree, which depend on the loaded genome set): none. Excluded for a control mismatch: 0 queries.
- 'without' against fv_bench's stored cells (pilot + rest): 57,021 of 57,021 cells compared; 0 with any differing count ; informational none.
- ec_score.Boot self-check (P1 CV − exact_tie, population): stored {'est': 0.0237, 'ci95': [0.0216, 0.0257]}, recomputed {'est': 0.0237, 'ci95': [0.0216, 0.0257]}: equal.
- Truth sizes: {'nt_ecf_srcs_with_two_values': 0, 'nt_ecf_zero_cells': 0, 'nt_ecf_unknown_cells': 2607, 'nt_ec_srcs_with_two_values': 0, 'nt_ec_zero_cells': 7, 'nt_ec_unknown_cells': 2607, 'nt_rx_srcs_with_two_values': 0, 'nt_rx_zero_cells': 7, 'nt_rx_unknown_cells': 2607, 'nt_fn_srcs_with_two_values': 0, 'nt_fn_zero_cells': 7, 'nt_fn_unknown_cells': 2607, 'nt_ecf_equals_n_truth_ec': 57021, 'nt_ecf_compared': 57021, 'n_truth_ec_zero_cells_all': 0, 'nt_ecf_source': 'benchmark n_truth_ec (equal to nt_ecf on every answered cell)', 'note_unknown': 'ec, rx, fn: a cell abstained in both runs whose source genome has no answered cell has no known truth size; it stays in the denominator and scores 0 in both conditions'}.
- Pilot membership (fv_bench's list vs the consensus table): equal in 63,871 of 63,871 cells.
- Stage-1/stage-2 integrity (the stage-1 files both runs used are the files scored here, each run used stage 1's side, output hashes): 0 failures ; md5s {'integrity_failed_md5s': 0, 'nb_unchanged_ne_fvbench_md5s': 0, 'examples': []}.

| Fold | Queries | Reps = stored | Abstention = stored | Neighbours = fv_bench | Lose hits | Reps change | Neighbours change | Newly abstain | Newly answer | Species-dedup collisions (filtered) | Peak GB | Filter commit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 12770 | 12770 | 12770 | 12770 | 1954 | 27 | 266 | 11 | 0 | 0 | 0.82 | a4fc044 |
| 1 | 11103 | 11103 | 11103 | 11103 | 5235 | 46 | 950 | 6 | 0 | 0 | 0.93 | a4fc044 |
| 2 | 11221 | 11221 | 11221 | 11221 | 5216 | 41 | 1138 | 7 | 0 | 0 | 0.92 | a4fc044 |
| 3 | 10850 | 10850 | 10850 | 10850 | 4039 | 33 | 735 | 2 | 0 | 0 | 0.92 | a4fc044 |
| 4 | 11360 | 11360 | 11360 | 11360 | 4728 | 87 | 1053 | 11 | 0 | 0 | 0.91 | a4fc044 |

- Stage 2 'without': 495 s, peak 9.85 GB, store records 008cd44f9b98; overrides {'inputs': "stage 1 'before'", 'reps_differ_from_stored': 0, 'nb_from_stage1_changed': 4142, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 46700, 'newly_abstained_md5': 37, 'newly_answered_md5': 0}; checks {md5s: 57304, cells: 63871, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 4142, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 8460, genomes_loaded_union: 8460, answered_cells_status: 57021, answered_cells_counted: 57021, answered_cells_equal: True, folds_built: [0, 1, 2, 3, 4], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 57002, 'picrust2_f1_equals_benchmark': 57021, 'cells': 57021}.
- Stage 2 'with': 489 s, peak 9.85 GB, store records 008cd44f9b98; overrides {'inputs': "stage 1 'after'", 'reps_differ_from_stored': 197, 'nb_from_stage1_changed': 4105, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 46700, 'newly_abstained_md5': 37, 'newly_answered_md5': 0}; checks {md5s: 57304, cells: 63871, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 4142, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 8459, genomes_loaded_union: 8460, answered_cells_status: 56982, answered_cells_counted: 56982, answered_cells_equal: True, folds_built: [0, 1, 2, 3, 4], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 53788, 'picrust2_f1_equals_benchmark': 56982, 'cells': 56982}.

## Definitions

- Population F1: every in-scope cell; an abstained cell scores 0; a cell with an empty truth in a measure is unscoreable there in both conditions (counted in 'Unscoreable'). ecf's truth exists for every cell (the benchmark's n_truth_ec). For ec, rx and fn a cell abstained in both runs whose source genome has no answered cell has no known truth size: it stays in the denominator at 0 in both conditions.
- Arms: pgfam = configuration A (the shipped PGFam consensus vote with donor strings and F2), role = configuration B (the deployed function-string configuration), cvmap = the CV vote through the family→EC map (secondary).
- Selected genome of the wrong domain: any representative whose domain differs from the cell's truth domain. Wrong-domain vote weight: the share of the neighbour list's weight on genomes of another domain.
- Inputs: {'without': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/stage2/d200_without', 'with': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/stage2/d200_with', 'stage1': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/sel/d200', 'cells': '/home/freiburger/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/consensus/work/ec/ec_scored_cells.csv.gz', 'stage1_sha256': {0: '0b73bda256d7c900ff6bbf7bf8f6568ff80cfd2e193bd83ea317e047de0121b9', 1: '98f559b57bd1eb70f26666361b8dbf5973f7dae37184bd7c5ae1561cfce84436', 2: '1964982dad4b4c7d12cb9c4eded9eb5e7c9c15d3674e6dcff0c5ae56b066cd22', 3: '776dade7283eb4c12fc87c7aa5f2851a514cf770ed4cc1ab7cf560c1de59b785', 4: '84e7d31b0fb1c53f708336a6443ee8095b2543844fac32446275bba6b32852a6'}, 'stage2_outputs_sha256': {'without': {'cells_all.parquet': 'fa80d9a88e0bb3d1c9443cec069c84bbe2a75a6e47f1f27446c64daaef52c13c', 'meta_all.json': '8364008fd0491e32443e83733c3829ff0ef73d9615d2c5f291279c5afba8578b', 'status.parquet': '1fcf6527d13b4d84472f3dc333d90e0bf8bf345b3e6c5e72ca16651998318ddc'}, 'with': {'cells_all.parquet': '18b76e29b5a400daf09216a7de050f3892577a34f0d3c9b09a9bf4df07990746', 'meta_all.json': '673dae24bc5b1bd1e240782ac546ec86620e01a592f12d9e3564c68662c7227c', 'status.parquet': '2f51a0b5c7fd688f7862a2c18da35d99345df6e0fdaa70dc82068abe9e20cf99'}}}.

