# Species-count domain filter on the genus-held-out 16S benchmark: depth 200 (SMOKE TEST, NOT A VERDICT)

Written 2026-12-25 8:06 AM CST. Specification: bench2/PREDECLARE.md with amendment 1, fixed before scoring. PrGR gene content (no prFBA simulation). Depth 200: sensitivity only (the decision follows depth 100).

320 cells, 301 query sequences, 189 holdout groups. Intervals: 95% cluster bootstrap over holdout groups (2,000 draws, seed 1729, percentile; ec_score.Boot). Differences are paired per cell, with filter minus without. An abstained cell scores 0.

## Verdict

**SMOKE_harm**: SMOKE TEST ON A SUBSET, NOT A VERDICT. R3 fails: the default is NOT changed, and the harm goes to Andrew. (R1 fails too.) Archaea is not clearly positive (amendment 1): the default is NOT changed and the result goes to Andrew. Depth 200 is the sensitivity analysis: if its verdict differs from depth 100's, both go to Andrew; the decision follows depth 100.

Default changes: **None** (the decision follows depth 100 and needs R1, R2, R3 and clean controls). Controls gate (fail-closed, added on top of R1-R3; it never changes the outcome code): pair integrity clean; reproduction of the stored benchmark clean (information at this depth).

| Part of the rule | Population ΔF1 (ecf) | Cells | Result |
|---|---|---|---|
| R1 pgfam (A (pgfam arm, package default)) | +0.000053 (-0.000016 to +0.000133) | 320 | FAILS |
| R1 role (B (role arm, deployed function-string configuration)) | -0.000043 (-0.000103 to +0.000019) | 320 | FAILS |
| R2 pgfam, Bacteria | +0.000059 (-0.000016 to +0.000148) | 286 | holds |
| R2 pgfam, Archaea | +0.000000 (+0.000000 to +0.000000) | 34 | holds |
| R2 role, Bacteria | -0.000048 (-0.000121 to +0.000023) | 286 | holds |
| R2 role, Archaea | +0.000000 (+0.000000 to +0.000000) | 34 | holds |

| R3, truth domain | Wrong-domain answered cells, without → with | Rank-1 corrections vs harms (queries) | the same in cells (not the rule's unit) | Result |
|---|---|---|---|---|
| Bacteria | 1 → 0 | 2 vs 0 | 2 vs 0 | holds |
| Archaea | 4 → 4 | 1 vs 0 | 1 vs 0 | FAILS |

Information only (not the rule): R3 without the queries that have cells of both truth domains: Bacteria 1 → 0 wrong-domain cells, 2 vs 0 (would hold); Archaea 4 → 4 wrong-domain cells, 1 vs 0 (would fail).

Information only (not the rule): rank-1 corrections vs harms among queries answered in at least one condition: Bacteria 1 vs 0 (would hold; 36 queries abstained in both conditions hold 1 corrections and 0 harms); Archaea 0 vs 0 (would fail; 2 queries abstained in both conditions hold 1 corrections and 0 harms).

R1 FAILS, R2 holds, R3 FAILS. Depth 100 verdict: SMOKE_harm (agrees).

## Population F1 (primary regime)

**EC F1, benchmark's PGFam-based truth (primary)**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 320 | 0.6813 (0.6389 to 0.7164) | 0.6813 (0.6390 to 0.7164) | +0.00005 (-0.00002 to +0.00013) | 10 / 9 | 0 |
| All cells | role | 320 | 0.6885 (0.6456 to 0.7236) | 0.6884 (0.6455 to 0.7236) | -0.00004 (-0.00010 to +0.00002) | 11 / 14 | 0 |
| All cells | cvmap | 320 | 0.6839 (0.6422 to 0.7188) | 0.6840 (0.6422 to 0.7189) | +0.00006 (-0.00001 to +0.00015) | 10 / 9 | 0 |
| Outside the 263 pilot groups | pgfam | 229 | 0.7014 (0.6650 to 0.7342) | 0.7015 (0.6650 to 0.7343) | +0.00004 (-0.00003 to +0.00014) | 8 / 7 | 0 |
| Outside the 263 pilot groups | role | 229 | 0.7091 (0.6718 to 0.7426) | 0.7091 (0.6718 to 0.7426) | -0.00001 (-0.00007 to +0.00006) | 10 / 10 | 0 |
| Outside the 263 pilot groups | cvmap | 229 | 0.7051 (0.6684 to 0.7387) | 0.7051 (0.6684 to 0.7387) | +0.00005 (-0.00003 to +0.00015) | 8 / 7 | 0 |
| Bacteria cells | pgfam | 286 | 0.6729 (0.6281 to 0.7114) | 0.6729 (0.6282 to 0.7116) | +0.00006 (-0.00002 to +0.00015) | 10 / 9 | 0 |
| Bacteria cells | role | 286 | 0.6800 (0.6357 to 0.7188) | 0.6799 (0.6356 to 0.7187) | -0.00005 (-0.00012 to +0.00002) | 11 / 14 | 0 |
| Bacteria cells | cvmap | 286 | 0.6751 (0.6314 to 0.7143) | 0.6752 (0.6316 to 0.7145) | +0.00007 (-0.00001 to +0.00017) | 10 / 9 | 0 |
| Archaea cells | pgfam | 34 | 0.7519 (0.6316 to 0.8334) | 0.7519 (0.6316 to 0.8334) | +0.00000 (+0.00000 to +0.00000) | 0 / 0 | 0 |
| Archaea cells | role | 34 | 0.7601 (0.6398 to 0.8420) | 0.7601 (0.6398 to 0.8420) | +0.00000 (+0.00000 to +0.00000) | 0 / 0 | 0 |
| Archaea cells | cvmap | 34 | 0.7580 (0.6376 to 0.8394) | 0.7580 (0.6376 to 0.8394) | +0.00000 (+0.00000 to +0.00000) | 0 / 0 | 0 |

**EC F1, organism's own strings**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 320 | 0.7053 (0.6634 to 0.7414) | 0.7054 (0.6634 to 0.7415) | +0.00010 (+0.00001 to +0.00018) | 13 / 7 | 1 |
| All cells | role | 320 | 0.7155 (0.6728 to 0.7522) | 0.7154 (0.6727 to 0.7522) | -0.00003 (-0.00011 to +0.00005) | 14 / 11 | 1 |
| Outside the 263 pilot groups | pgfam | 229 | 0.7304 (0.6937 to 0.7636) | 0.7305 (0.6938 to 0.7637) | +0.00008 (-0.00001 to +0.00020) | 10 / 6 | 0 |
| Outside the 263 pilot groups | role | 229 | 0.7416 (0.7042 to 0.7748) | 0.7416 (0.7042 to 0.7749) | +0.00003 (-0.00004 to +0.00009) | 13 / 7 | 0 |
| Bacteria cells | pgfam | 286 | 0.6987 (0.6530 to 0.7385) | 0.6988 (0.6531 to 0.7387) | +0.00011 (+0.00000 to +0.00020) | 13 / 7 | 1 |
| Bacteria cells | role | 286 | 0.7089 (0.6630 to 0.7491) | 0.7089 (0.6630 to 0.7491) | -0.00003 (-0.00012 to +0.00005) | 14 / 11 | 1 |
| Archaea cells | pgfam | 34 | 0.7611 (0.6444 to 0.8395) | 0.7611 (0.6444 to 0.8395) | +0.00000 (+0.00000 to +0.00000) | 0 / 0 | 0 |
| Archaea cells | role | 34 | 0.7701 (0.6535 to 0.8487) | 0.7701 (0.6535 to 0.8487) | +0.00000 (+0.00000 to +0.00000) | 0 / 0 | 0 |

**Template-reaction F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 320 | 0.7035 (0.6608 to 0.7402) | 0.7037 (0.6608 to 0.7406) | +0.00021 (-0.00007 to +0.00062) | 9 / 8 | 1 |
| All cells | role | 320 | 0.7160 (0.6724 to 0.7529) | 0.7159 (0.6723 to 0.7528) | -0.00010 (-0.00035 to +0.00004) | 13 / 11 | 1 |
| Outside the 263 pilot groups | pgfam | 229 | 0.7280 (0.6907 to 0.7599) | 0.7282 (0.6910 to 0.7602) | +0.00024 (-0.00009 to +0.00078) | 7 / 6 | 0 |
| Outside the 263 pilot groups | role | 229 | 0.7420 (0.7036 to 0.7755) | 0.7420 (0.7036 to 0.7754) | -0.00001 (-0.00012 to +0.00009) | 11 / 8 | 0 |
| Bacteria cells | pgfam | 286 | 0.6993 (0.6524 to 0.7397) | 0.6995 (0.6527 to 0.7398) | +0.00023 (-0.00008 to +0.00068) | 9 / 8 | 1 |
| Bacteria cells | role | 286 | 0.7121 (0.6657 to 0.7529) | 0.7120 (0.6656 to 0.7527) | -0.00012 (-0.00039 to +0.00005) | 12 / 11 | 1 |
| Archaea cells | pgfam | 34 | 0.7392 (0.6230 to 0.8169) | 0.7392 (0.6230 to 0.8169) | +0.00000 (+0.00000 to +0.00000) | 0 / 0 | 0 |
| Archaea cells | role | 34 | 0.7487 (0.6319 to 0.8268) | 0.7487 (0.6319 to 0.8268) | +0.00001 (+0.00000 to +0.00005) | 1 / 0 | 0 |

**Named-function F1**

| Population | Arm | Cells | Without | With | Δ (with − without) | Cells up / down | Unscoreable |
|---|---|---|---|---|---|---|---|
| All cells | pgfam | 320 | 0.6118 (0.5739 to 0.6439) | 0.6119 (0.5741 to 0.6440) | +0.00012 (+0.00003 to +0.00024) | 18 / 9 | 1 |
| All cells | role | 320 | 0.6306 (0.5927 to 0.6641) | 0.6305 (0.5927 to 0.6641) | -0.00004 (-0.00015 to +0.00005) | 14 / 14 | 1 |
| Outside the 263 pilot groups | pgfam | 229 | 0.6324 (0.5995 to 0.6642) | 0.6326 (0.5996 to 0.6644) | +0.00014 (+0.00003 to +0.00030) | 15 / 8 | 0 |
| Outside the 263 pilot groups | role | 229 | 0.6527 (0.6188 to 0.6851) | 0.6527 (0.6189 to 0.6851) | +0.00003 (-0.00003 to +0.00010) | 13 / 11 | 0 |
| Bacteria cells | pgfam | 286 | 0.6043 (0.5640 to 0.6398) | 0.6044 (0.5641 to 0.6399) | +0.00014 (+0.00003 to +0.00027) | 17 / 9 | 1 |
| Bacteria cells | role | 286 | 0.6234 (0.5822 to 0.6604) | 0.6233 (0.5822 to 0.6603) | -0.00005 (-0.00017 to +0.00005) | 14 / 14 | 1 |
| Archaea cells | pgfam | 34 | 0.6748 (0.5547 to 0.7593) | 0.6748 (0.5547 to 0.7593) | +0.00000 (+0.00000 to +0.00001) | 1 / 0 | 0 |
| Archaea cells | role | 34 | 0.6909 (0.5726 to 0.7758) | 0.6909 (0.5726 to 0.7758) | +0.00000 (+0.00000 to +0.00000) | 0 / 0 | 0 |

## Matched answered subset (SPEC D7) and changed cells

Matched: 280 cells both conditions answer, plus 0 newly answered (amendment 1); 0 newly abstained cells are outside it. Changed: cells of queries whose neighbour list, representatives or abstention changed ({'nb_changed': 32, 'reps_changed': 1, 'abst_changed': 0, 'any': 32}).

| Subset | Population | Measure | Arm | Denominator (cells) | Mean without | Mean with | Δ |
|---|---|---|---|---|---|---|---|
| Matched | All cells | ecf | pgfam | 280 | 0.7786 (0.7577 to 0.7959) | 0.7787 (0.7578 to 0.7960) | +0.00006 (-0.00002 to +0.00015) |
| Matched | All cells | ecf | role | 280 | 0.7868 (0.7664 to 0.8038) | 0.7868 (0.7663 to 0.8038) | -0.00005 (-0.00012 to +0.00002) |
| Matched | All cells | ecf | cvmap | 280 | 0.7816 (0.7614 to 0.7984) | 0.7817 (0.7614 to 0.7985) | +0.00007 (-0.00001 to +0.00017) |
| Matched | All cells | ec | pgfam | 280 | 0.8065 (0.7890 to 0.8217) | 0.8066 (0.7891 to 0.8219) | +0.00011 (+0.00001 to +0.00022) |
| Matched | All cells | ec | role | 280 | 0.8180 (0.8008 to 0.8328) | 0.8180 (0.8008 to 0.8328) | -0.00003 (-0.00012 to +0.00005) |
| Matched | All cells | rx | pgfam | 280 | 0.8044 (0.7849 to 0.8215) | 0.8046 (0.7851 to 0.8217) | +0.00024 (-0.00007 to +0.00068) |
| Matched | All cells | rx | role | 280 | 0.8186 (0.7998 to 0.8349) | 0.8185 (0.7997 to 0.8348) | -0.00012 (-0.00037 to +0.00005) |
| Matched | All cells | fn | pgfam | 280 | 0.6995 (0.6806 to 0.7163) | 0.6996 (0.6808 to 0.7165) | +0.00014 (+0.00004 to +0.00028) |
| Matched | All cells | fn | role | 280 | 0.7210 (0.7023 to 0.7373) | 0.7209 (0.7023 to 0.7373) | -0.00005 (-0.00016 to +0.00006) |
| Matched | Bacteria cells | ecf | pgfam | 248 | 0.7760 (0.7548 to 0.7945) | 0.7761 (0.7548 to 0.7945) | +0.00007 (-0.00002 to +0.00017) |
| Matched | Bacteria cells | ecf | role | 248 | 0.7841 (0.7636 to 0.8020) | 0.7841 (0.7636 to 0.8020) | -0.00006 (-0.00014 to +0.00002) |
| Matched | Bacteria cells | ecf | cvmap | 248 | 0.7786 (0.7584 to 0.7960) | 0.7787 (0.7584 to 0.7961) | +0.00008 (-0.00001 to +0.00019) |
| Matched | Bacteria cells | ec | pgfam | 248 | 0.8062 (0.7885 to 0.8215) | 0.8063 (0.7887 to 0.8217) | +0.00012 (+0.00001 to +0.00024) |
| Matched | Bacteria cells | ec | role | 248 | 0.8180 (0.8010 to 0.8326) | 0.8180 (0.8009 to 0.8325) | -0.00004 (-0.00014 to +0.00006) |
| Matched | Bacteria cells | rx | pgfam | 248 | 0.8068 (0.7873 to 0.8241) | 0.8071 (0.7874 to 0.8244) | +0.00027 (-0.00008 to +0.00079) |
| Matched | Bacteria cells | rx | role | 248 | 0.8216 (0.8023 to 0.8383) | 0.8215 (0.8020 to 0.8382) | -0.00014 (-0.00045 to +0.00005) |
| Matched | Bacteria cells | fn | pgfam | 248 | 0.6972 (0.6787 to 0.7137) | 0.6974 (0.6789 to 0.7138) | +0.00016 (+0.00004 to +0.00030) |
| Matched | Bacteria cells | fn | role | 248 | 0.7193 (0.7006 to 0.7356) | 0.7192 (0.7005 to 0.7356) | -0.00005 (-0.00019 to +0.00006) |
| Matched | Archaea cells | ecf | pgfam | 32 | 0.7989 (0.7112 to 0.8596) | 0.7989 (0.7112 to 0.8596) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ecf | role | 32 | 0.8076 (0.7203 to 0.8681) | 0.8076 (0.7203 to 0.8681) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ecf | cvmap | 32 | 0.8054 (0.7183 to 0.8669) | 0.8054 (0.7183 to 0.8669) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ec | pgfam | 32 | 0.8087 (0.7306 to 0.8655) | 0.8087 (0.7306 to 0.8655) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | ec | role | 32 | 0.8183 (0.7391 to 0.8740) | 0.8183 (0.7391 to 0.8740) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | rx | pgfam | 32 | 0.7854 (0.7045 to 0.8421) | 0.7854 (0.7045 to 0.8421) | +0.00000 (+0.00000 to +0.00000) |
| Matched | Archaea cells | rx | role | 32 | 0.7955 (0.7123 to 0.8530) | 0.7955 (0.7123 to 0.8530) | +0.00002 (+0.00000 to +0.00006) |
| Matched | Archaea cells | fn | pgfam | 32 | 0.7169 (0.6235 to 0.7883) | 0.7169 (0.6235 to 0.7883) | +0.00000 (+0.00000 to +0.00001) |
| Matched | Archaea cells | fn | role | 32 | 0.7341 (0.6415 to 0.8027) | 0.7341 (0.6415 to 0.8027) | +0.00000 (+0.00000 to +0.00000) |
| Changed | All cells | ecf | pgfam | 32 | 0.7481 (0.6945 to 0.7956) | 0.7486 (0.6949 to 0.7962) | +0.00053 (-0.00014 to +0.00128) |
| Changed | All cells | ecf | role | 32 | 0.7608 (0.7054 to 0.8107) | 0.7604 (0.7043 to 0.8103) | -0.00043 (-0.00103 to +0.00021) |
| Changed | All cells | ecf | cvmap | 32 | 0.7521 (0.6979 to 0.8008) | 0.7527 (0.6986 to 0.8014) | +0.00062 (-0.00008 to +0.00144) |
| Changed | All cells | ec | pgfam | 32 | 0.7684 (0.7206 to 0.8098) | 0.7693 (0.7213 to 0.8109) | +0.00095 (+0.00012 to +0.00182) |
| Changed | All cells | ec | role | 32 | 0.7865 (0.7364 to 0.8291) | 0.7863 (0.7363 to 0.8289) | -0.00028 (-0.00108 to +0.00047) |
| Changed | All cells | rx | pgfam | 32 | 0.7761 (0.7273 to 0.8192) | 0.7781 (0.7299 to 0.8215) | +0.00206 (-0.00055 to +0.00586) |
| Changed | All cells | rx | role | 32 | 0.7953 (0.7447 to 0.8383) | 0.7943 (0.7440 to 0.8378) | -0.00103 (-0.00336 to +0.00044) |
| Changed | All cells | fn | pgfam | 32 | 0.6446 (0.5949 to 0.6910) | 0.6458 (0.5960 to 0.6927) | +0.00121 (+0.00033 to +0.00232) |
| Changed | All cells | fn | role | 32 | 0.6752 (0.6222 to 0.7233) | 0.6748 (0.6215 to 0.7230) | -0.00040 (-0.00146 to +0.00053) |
| Changed | Bacteria cells | ecf | pgfam | 30 | 0.7741 (0.7343 to 0.8103) | 0.7747 (0.7346 to 0.8107) | +0.00056 (-0.00016 to +0.00141) |
| Changed | Bacteria cells | ecf | role | 30 | 0.7878 (0.7468 to 0.8235) | 0.7873 (0.7462 to 0.8237) | -0.00046 (-0.00112 to +0.00021) |
| Changed | Bacteria cells | ecf | cvmap | 30 | 0.7795 (0.7406 to 0.8145) | 0.7801 (0.7408 to 0.8149) | +0.00066 (-0.00011 to +0.00160) |
| Changed | Bacteria cells | ec | pgfam | 30 | 0.7940 (0.7623 to 0.8220) | 0.7950 (0.7633 to 0.8227) | +0.00101 (+0.00010 to +0.00193) |
| Changed | Bacteria cells | ec | role | 30 | 0.8134 (0.7806 to 0.8406) | 0.8131 (0.7801 to 0.8406) | -0.00030 (-0.00113 to +0.00049) |
| Changed | Bacteria cells | rx | pgfam | 30 | 0.8030 (0.7742 to 0.8302) | 0.8052 (0.7757 to 0.8320) | +0.00220 (-0.00060 to +0.00654) |
| Changed | Bacteria cells | rx | role | 30 | 0.8237 (0.7930 to 0.8498) | 0.8226 (0.7916 to 0.8502) | -0.00112 (-0.00368 to +0.00049) |
| Changed | Bacteria cells | fn | pgfam | 30 | 0.6733 (0.6396 to 0.7047) | 0.6746 (0.6406 to 0.7059) | +0.00129 (+0.00036 to +0.00246) |
| Changed | Bacteria cells | fn | role | 30 | 0.7057 (0.6693 to 0.7382) | 0.7052 (0.6688 to 0.7382) | -0.00043 (-0.00161 to +0.00054) |
| Changed | Archaea cells | ecf | pgfam | 2 | 0.3576 (0.2400 to 0.4752) | 0.3576 (0.2400 to 0.4752) | +0.00000 (+0.00000 to +0.00000) |
| Changed | Archaea cells | ecf | role | 2 | 0.3560 (0.2368 to 0.4752) | 0.3560 (0.2368 to 0.4752) | +0.00000 (+0.00000 to +0.00000) |
| Changed | Archaea cells | ecf | cvmap | 2 | 0.3409 (0.2496 to 0.4322) | 0.3409 (0.2496 to 0.4322) | +0.00000 (+0.00000 to +0.00000) |
| Changed | Archaea cells | ec | pgfam | 2 | 0.3835 (0.2918 to 0.4752) | 0.3835 (0.2918 to 0.4752) | +0.00000 (+0.00000 to +0.00000) |
| Changed | Archaea cells | ec | role | 2 | 0.3843 (0.2933 to 0.4752) | 0.3843 (0.2933 to 0.4752) | +0.00000 (+0.00000 to +0.00000) |
| Changed | Archaea cells | rx | pgfam | 2 | 0.3722 (0.2892 to 0.4552) | 0.3722 (0.2892 to 0.4552) | +0.00000 (+0.00000 to +0.00000) |
| Changed | Archaea cells | rx | role | 2 | 0.3697 (0.2842 to 0.4552) | 0.3699 (0.2847 to 0.4552) | +0.00025 (+0.00000 to +0.00051) |
| Changed | Archaea cells | fn | pgfam | 2 | 0.2143 (0.1645 to 0.2642) | 0.2144 (0.1646 to 0.2642) | +0.00005 (+0.00000 to +0.00011) |
| Changed | Archaea cells | fn | role | 2 | 0.2178 (0.1714 to 0.2642) | 0.2178 (0.1714 to 0.2642) | +0.00000 (+0.00000 to +0.00000) |

Both answered only (280 cells): ecf Δ pgfam +0.00006 (-0.00002 to +0.00015); role -0.00005 (-0.00012 to +0.00002); cvmap +0.00007 (-0.00001 to +0.00017).

## Domain correctness

Stage 1's domains (the cached panel domain map); each cell under its own truth domain. Rank-1 corrections: the rank-1 hit is of the wrong domain and the filter removes it; harms: of the right domain and removed. Counted per (query, truth domain) pair and, beside it, per cell.

| Truth | Cells | Wrong-domain answered cells | fixed by abstention | fixed, answered right | still wrong | newly wrong | Mean wrong-domain vote weight | Cells with any | Corrections / harms (queries) | (cells) | Rank-1 of the wrong domain (queries) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Bacteria | 286 | 1 → 0 | 0 | 1 | 0 | 0 | 0.00350 → 0.00000 | 30 → 0 | 2 / 0 | 2 / 0 | 2 (0 kept) |
| Archaea | 34 | 4 → 4 | 0 | 0 | 4 | 0 | 0.12233 → 0.12500 | 4 → 4 | 1 / 0 | 1 / 0 | 6 (5 kept) |
| all | 320 | 5 → 4 | 0 | 1 | 4 | 0 | 0.01708 → 0.01429 | 34 → 4 | 3 / 0 | 3 / 0 | 8 (5 kept) |

Information only: the rule's rank-1 counts split by whether the query is answered in at least one condition (a rank-1 drop on a query abstained in both conditions changes no answer); (query, truth domain) pairs.

| Truth | Corrections / harms, all queries (the rule) | Answered in at least one condition | Abstained in both: queries | their corrections / harms |
|---|---|---|---|---|
| Bacteria | 2 / 0 | 1 / 0 | 36 | 1 / 0 |
| Archaea | 1 / 0 | 0 / 0 | 2 | 1 / 0 |
| all | 3 / 0 | 1 / 0 | 38 | 2 / 0 |

Rank-1 corrections and harms whose query ends in a new abstention ((query, truth domain) pairs): Bacteria 0 of 2 corrections, 0 of 0 harms; Archaea 0 of 1 corrections, 0 of 0 harms.

Filter decision : kept domain, by truth domain ((query, truth domain) pairs):

| Decision | Bacteria | Archaea |
|---|---|---|
| filtered:Archaea | 0 | 5 |
| filtered:Bacteria | 138 | 4 |
| sole_domain:Archaea | 0 | 20 |
| sole_domain:Bacteria | 133 | 1 |

**0 queries with cells of both truth domains** (in the population, each cell under its own truth):

| md5 | Fold | Cells B/A | Decision | Kept | Species B/A | Rank-1 (dropped) | Rep domains before → after | Answered w/o → with | ecf Δ pgfam / role |
|---|---|---|---|---|---|---|---|---|---|

## Archaea (amendment 1)

Changed archaeal cells: 2; mean ecf Δ on them: pgfam +0.00000 (+0.00000 to +0.00000); role +0.00000 (+0.00000 to +0.00000); cvmap +0.00000 (+0.00000 to +0.00000).

**0 archaeal cells whose ecf F1 falls in at least one arm:**

| md5 | Region | Fold | Rank-1 identity | Best identity before → after | Filter domain (decision) | Species B/A | Rank-1 (dropped) | Answered w/o → with | Δ pgfam | Δ role | Δ cvmap |
|---|---|---|---|---|---|---|---|---|---|---|---|

## Counts

Newly abstained: 0 queries (stage-1 flag 0), 0 cells {'Bacteria': 0, 'Archaea': 0}. Newly answered: 0 queries (stage-1 flag 0), 0 cells. Abstained cells: 40 without, 40 with.

Genome 1503470.4 (empty function record): 0 queries hold it as a representative, 0 as the sole one before and 0 after (0 cells); left as fv_bench handles them.

## Controls

- Unchanged queries' cells answered in both runs: 248; cells with any differing count (ec, ecu, ecf, rx, fn; every arm): 0; non-zero Δ: none; informational (fnb, fns, ecfree, which depend on the loaded genome set): none. Excluded for a control mismatch: 0 queries.
- 'without' against fv_bench's stored cells (pilot + rest): 280 of 280 cells compared; 0 with any differing count ; informational none.
- ec_score.Boot self-check (P1 CV − exact_tie, population): stored {'est': 0.0237, 'ci95': [0.0216, 0.0257]}, recomputed {'est': 0.0237, 'ci95': [0.0216, 0.0257]}: equal.
- Truth sizes: {'nt_ecf_srcs_with_two_values': 0, 'nt_ecf_zero_cells': 0, 'nt_ecf_unknown_cells': 38, 'nt_ec_srcs_with_two_values': 0, 'nt_ec_zero_cells': 1, 'nt_ec_unknown_cells': 38, 'nt_rx_srcs_with_two_values': 0, 'nt_rx_zero_cells': 1, 'nt_rx_unknown_cells': 38, 'nt_fn_srcs_with_two_values': 0, 'nt_fn_zero_cells': 1, 'nt_fn_unknown_cells': 38, 'nt_ecf_equals_n_truth_ec': 280, 'nt_ecf_compared': 280, 'n_truth_ec_zero_cells_all': 0, 'nt_ecf_source': 'benchmark n_truth_ec (equal to nt_ecf on every answered cell)', 'note_unknown': 'ec, rx, fn: a cell abstained in both runs whose source genome has no answered cell has no known truth size; it stays in the denominator and scores 0 in both conditions'}.
- Pilot membership (fv_bench's list vs the consensus table): equal in 320 of 320 cells.
- Stage-1/stage-2 integrity (the stage-1 files both runs used are the files scored here, each run used stage 1's side, output hashes): 0 failures ; md5s {'integrity_failed_md5s': 0, 'nb_unchanged_ne_fvbench_md5s': 0, 'examples': []}.

| Fold | Queries | Reps = stored | Abstention = stored | Neighbours = fv_bench | Lose hits | Reps change | Neighbours change | Newly abstain | Newly answer | Species-dedup collisions (filtered) | Peak GB | Filter commit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 301 | 301 | 301 | 301 | 147 | 1 | 31 | 0 | 0 | 0 | 0.92 | a4fc044 |

- Stage 2 'without': 75 s, peak 8.33 GB, store records 5dbf604d1b34; overrides {'inputs': "stage 1 'before'", 'reps_differ_from_stored': 0, 'nb_from_stage1_changed': 31, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 232, 'newly_abstained_md5': 0, 'newly_answered_md5': 0}; checks {md5s: 301, cells: 320, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 31, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 4356, genomes_loaded_union: 4358, answered_cells_status: 280, answered_cells_counted: 280, answered_cells_equal: True, folds_built: [1], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 280, 'picrust2_f1_equals_benchmark': 280, 'cells': 280}.
- Stage 2 'with': 75 s, peak 8.33 GB, store records 5dbf604d1b34; overrides {'inputs': "stage 1 'after'", 'reps_differ_from_stored': 1, 'nb_from_stage1_changed': 31, 'nb_from_stage1_unfiltered': 0, 'nb_from_fvbench': 232, 'newly_abstained_md5': 0, 'newly_answered_md5': 0}; checks {md5s: 301, cells: 320, abst_before_ne_stored: 0, reps_before_ne_stored: 0, nb_before_ne_fvbench: 0, nb_before_compared: 31, nb_changed_flag_but_equal: 0, nb_unchanged_ne_fvbench: 0, genomes_this_condition: 4343, genomes_loaded_union: 4358, answered_cells_status: 280, answered_cells_counted: 280, answered_cells_equal: True, folds_built: [1], folds_built_equal: True}; ec.py controls {'cvmap_equals_benchmark_vote': 261, 'picrust2_f1_equals_benchmark': 280, 'cells': 280}.

## Definitions

- Population F1: every in-scope cell; an abstained cell scores 0; a cell with an empty truth in a measure is unscoreable there in both conditions (counted in 'Unscoreable'). ecf's truth exists for every cell (the benchmark's n_truth_ec). For ec, rx and fn a cell abstained in both runs whose source genome has no answered cell has no known truth size: it stays in the denominator at 0 in both conditions.
- Arms: pgfam = configuration A (the shipped PGFam consensus vote with donor strings and F2), role = configuration B (the deployed function-string configuration), cvmap = the CV vote through the family→EC map (secondary).
- Selected genome of the wrong domain: any representative whose domain differs from the cell's truth domain. Wrong-domain vote weight: the share of the neighbour list's weight on genomes of another domain.
- Inputs: {'without': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/s2/f1_d200_without', 'with': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/s2/f1_d200_with', 'stage1': '/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2/smoke/v2/sel/d200', 'cells': '/home/freiburger/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/consensus/work/ec/ec_scored_cells.csv.gz', 'stage1_sha256': {1: 'bfeac0bc232c519aa64a81ab79d289d11da1fcfc5cf7772cf70c39536396ae34'}, 'stage2_outputs_sha256': {'without': {'cells_all.parquet': 'e13fba90eaf556f1e6b113e07ca4b41772f9e17d2fdef9b25b49c70e3444f5f5', 'meta_all.json': 'ae6a89982da10ba8b218a9579cb09d782d19087c1c294ae1a86060a10be1177e', 'status.parquet': '47c447538b6b2bbc6aa2b51cdc76976d4704b90928902793871aad19839abb72'}, 'with': {'cells_all.parquet': '042a79ba66c050504f29f609536b958d4636773e2f432da474c3ce5d327cb6e4', 'meta_all.json': 'ffbdad7039ddcc92314978c0e0e93c2674c7ac30b4c8f8759908f72277ec2cd5', 'status.parquet': '712ee8f3b98bfc1ab7ecaca8a0c9ac97cac94a654d7067fdb9bfe799f5089727'}}}.

