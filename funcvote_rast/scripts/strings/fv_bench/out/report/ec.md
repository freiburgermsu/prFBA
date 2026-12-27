# Gene content: PGFam, string and role votes on the EC benchmark

Written 2026-12-22 3:03 PM CST. Values and paired differences with 95% intervals; no thresholds.
Intervals: bootstrap over holdout groups (2,000 draws, seed 1729).

## The 263 pilot groups

28,616 answered cells, 257 groups with answered cells, 4,169 organisms. fv1 snapshot: 8,048 genomes, records 5619f33b4632. The largest group holds 52% of the cells; the second table weighs every group the same.

| Mean per cell | PGFam vote | String vote | Role vote | PICRUSt2 |
|---|---|---|---|---|
| EC F1, truth from the organism's strings | 0.8065 (0.7845 to 0.8138) | 0.8140 (0.7931 to 0.8210) | 0.8161 (0.7948 to 0.8230) | – |
| the same, benchmark's EC universe | 0.8070 (0.7851 to 0.8143) | 0.8144 (0.7935 to 0.8214) | 0.8165 (0.7952 to 0.8234) | 0.7986 (0.7743 to 0.8069) |
| EC F1, benchmark's PGFam-based truth | 0.7972 (0.7650 to 0.8073) | 0.8035 (0.7713 to 0.8135) | 0.8051 (0.7727 to 0.8154) | 0.7996 (0.7767 to 0.8073) |
| Template-reaction F1 | 0.7988 (0.7740 to 0.8071) | 0.8085 (0.7850 to 0.8164) | 0.8109 (0.7873 to 0.8189) | – |
| Named-function F1, single functions | 0.6935 (0.6769 to 0.7022) | 0.7125 (0.6961 to 0.7203) | 0.7143 (0.6978 to 0.7219) | – |
| the same, EC numbers ignored | 0.6957 (0.6795 to 0.7042) | 0.7143 (0.6981 to 0.7220) | 0.7161 (0.6999 to 0.7237) | – |
| Named-function F1, whole strings | 0.6831 (0.6667 to 0.6918) | 0.7032 (0.6868 to 0.7110) | – | – |

| Mean of the group means | PGFam vote | String vote | Role vote | PICRUSt2 |
|---|---|---|---|---|
| EC F1, truth from the organism's strings | 0.7920 | 0.8012 | 0.8027 | – |
| the same, benchmark's EC universe | 0.7926 | 0.8016 | 0.8031 | 0.7763 |
| EC F1, benchmark's PGFam-based truth | 0.7644 | 0.7709 | 0.7716 | 0.7768 |
| Template-reaction F1 | 0.7826 | 0.7947 | 0.7968 | – |
| Named-function F1, single functions | 0.6888 | 0.7081 | 0.7095 | – |

| Paired difference | String − PGFam | Role − PGFam | Role − string | Role − PICRUSt2 |
|---|---|---|---|---|
| EC F1, truth from the organism's strings | +0.0075 (0.0070 to 0.0091) | +0.0096 (0.0089 to 0.0109) | +0.0021 (0.0015 to 0.0023) | – |
| the same, benchmark's EC universe | +0.0074 (0.0069 to 0.0089) | +0.0095 (0.0087 to 0.0108) | +0.0021 (0.0015 to 0.0023) | +0.0178 (0.0116 to 0.0269) |
| EC F1, benchmark's PGFam-based truth | +0.0062 (0.0055 to 0.0069) | +0.0079 (0.0066 to 0.0084) | +0.0017 (0.0009 to 0.0019) | +0.0055 (-0.0083 to 0.0098) |
| Template-reaction F1 | +0.0097 (0.0090 to 0.0118) | +0.0121 (0.0113 to 0.0143) | +0.0024 (0.0018 to 0.0029) | – |
| Named-function F1, single functions | +0.0190 (0.0173 to 0.0200) | +0.0208 (0.0188 to 0.0218) | +0.0018 (0.0013 to 0.0020) | – |
| the same, EC numbers ignored | +0.0185 (0.0169 to 0.0195) | +0.0203 (0.0184 to 0.0213) | +0.0018 (0.0014 to 0.0020) | – |
| Named-function F1, whole strings | +0.0200 (0.0183 to 0.0211) | – | – | – |

| Region | Cells | PGFam vote EC F1 | String − PGFam, EC | Role − PGFam, EC | Role − PGFam, EC (PGFam truth) | Role − PGFam, reactions |
|---|---|---|---|---|---|---|
| FullLength16S | 3,253 | 0.8115 (0.7849 to 0.8191) | +0.0065 (0.0056 to 0.0079) | +0.0086 (0.0071 to 0.0097) | +0.0069 (0.0047 to 0.0076) | +0.0108 (0.0093 to 0.0127) |
| V1-V2 | 2,774 | 0.8061 (0.7803 to 0.8144) | +0.0048 (0.0042 to 0.0072) | +0.0061 (0.0054 to 0.0086) | +0.0048 (0.0042 to 0.0060) | +0.0080 (0.0068 to 0.0110) |
| V1-V3 | 2,994 | 0.8097 (0.7803 to 0.8180) | +0.0054 (0.0047 to 0.0073) | +0.0069 (0.0060 to 0.0088) | +0.0054 (0.0043 to 0.0062) | +0.0081 (0.0071 to 0.0109) |
| V3-V4 | 3,572 | 0.8046 (0.7748 to 0.8132) | +0.0073 (0.0064 to 0.0086) | +0.0093 (0.0080 to 0.0104) | +0.0077 (0.0058 to 0.0084) | +0.0117 (0.0105 to 0.0135) |
| V4 | 4,081 | 0.8035 (0.7852 to 0.8108) | +0.0082 (0.0076 to 0.0095) | +0.0106 (0.0096 to 0.0116) | +0.0089 (0.0072 to 0.0095) | +0.0130 (0.0115 to 0.0152) |
| V4-V5 | 4,043 | 0.8067 (0.7854 to 0.8151) | +0.0086 (0.0076 to 0.0109) | +0.0108 (0.0096 to 0.0129) | +0.0090 (0.0074 to 0.0099) | +0.0141 (0.0126 to 0.0176) |
| V4-V5_944R | 3,982 | 0.8053 (0.7848 to 0.8136) | +0.0087 (0.0079 to 0.0106) | +0.0110 (0.0100 to 0.0127) | +0.0092 (0.0076 to 0.0100) | +0.0144 (0.0129 to 0.0174) |
| V7-V9 | 3,917 | 0.8060 (0.7863 to 0.8132) | +0.0088 (0.0081 to 0.0106) | +0.0114 (0.0103 to 0.0127) | +0.0094 (0.0077 to 0.0101) | +0.0143 (0.0129 to 0.0163) |

| Rank-1 identity | Cells | PGFam vote EC F1 | String − PGFam, EC | Role − PGFam, EC | Role − PGFam, EC (PGFam truth) | Role − PGFam, reactions |
|---|---|---|---|---|---|---|
| 0.865-0.945 | 16,508 | 0.7966 (0.7651 to 0.8073) | +0.0077 (0.0069 to 0.0100) | +0.0095 (0.0088 to 0.0117) | +0.0074 (0.0066 to 0.0082) | +0.0116 (0.0105 to 0.0145) |
| >=0.945 | 12,108 | 0.8200 (0.8115 to 0.8321) | +0.0072 (0.0062 to 0.0080) | +0.0097 (0.0079 to 0.0104) | +0.0085 (0.0064 to 0.0092) | +0.0128 (0.0109 to 0.0145) |

| PGFam share of the relatives' strings | Cells | PGFam vote EC F1 | String − PGFam, EC | Role − PGFam, EC | Role − PGFam, EC (PGFam truth) | Role − PGFam, reactions |
|---|---|---|---|---|---|---|
| 1 low | 9,539 | 0.7713 (0.7384 to 0.7870) | +0.0109 (0.0098 to 0.0133) | +0.0127 (0.0115 to 0.0149) | +0.0091 (0.0077 to 0.0103) | +0.0161 (0.0146 to 0.0192) |
| 2 mid | 9,538 | 0.8249 (0.8145 to 0.8434) | +0.0073 (0.0057 to 0.0079) | +0.0097 (0.0072 to 0.0104) | +0.0087 (0.0061 to 0.0095) | +0.0127 (0.0102 to 0.0138) |
| 3 high | 9,539 | 0.8233 (0.8171 to 0.8366) | +0.0042 (0.0032 to 0.0047) | +0.0064 (0.0046 to 0.0071) | +0.0059 (0.0040 to 0.0066) | +0.0076 (0.0056 to 0.0100) |

PGFam share thirds are cut at 0.919 and 0.946.

**EC numbers in the role key** ('X (EC 1.2.3.4)' and 'X' are different votes)

| Per cell | Value |
|---|---|
| Named functions among the relatives | 6509.1 |
| of those, carried under two or more keys | 175.09 (2.69%) |
| Functions that would win only without EC numbers in the key | 2.36 |
| of those, split between 'with' and 'without' an EC number | 2.13 |
| F1 change if EC numbers were ignored: EC F1, truth from the organism's strings | +0.0001 (-0.0002 to 0.0003) |
| F1 change if EC numbers were ignored: EC F1, benchmark's PGFam-based truth | +0.0000 (-0.0003 to 0.0001) |
| F1 change if EC numbers were ignored: Template-reaction F1 | +0.0003 (0.0001 to 0.0004) |
| F1 change if EC numbers were ignored: Named-function F1, single functions | -0.0001 (-0.0003 to 0.0000) |
| F1 change if EC numbers were ignored: the same, EC numbers ignored | +0.0003 (0.0001 to 0.0004) |

Checks: the PGFam vote recomputed from fv1 equals the stored benchmark vote in 28,608 of 28,616 cells; PICRUSt2's F1 equals the stored value in 28,616. Cells with a neighbour that only strings can use: 0.

## All other groups

28,405 answered cells, 2035 groups with answered cells, 4,290 organisms. fv1 snapshot: 8,420 genomes, records 8f70f70e4124. The largest group holds 2% of the cells; the second table weighs every group the same.

| Mean per cell | PGFam vote | String vote | Role vote | PICRUSt2 |
|---|---|---|---|---|
| EC F1, truth from the organism's strings | 0.8105 (0.8060 to 0.8149) | 0.8190 (0.8146 to 0.8233) | 0.8205 (0.8161 to 0.8248) | – |
| the same, benchmark's EC universe | 0.8111 (0.8065 to 0.8154) | 0.8193 (0.8149 to 0.8236) | 0.8208 (0.8165 to 0.8251) | 0.7956 (0.7907 to 0.8006) |
| EC F1, benchmark's PGFam-based truth | 0.7851 (0.7795 to 0.7903) | 0.7912 (0.7856 to 0.7965) | 0.7919 (0.7862 to 0.7972) | 0.7924 (0.7872 to 0.7974) |
| Template-reaction F1 | 0.8065 (0.8014 to 0.8114) | 0.8171 (0.8122 to 0.8218) | 0.8190 (0.8141 to 0.8238) | – |
| Named-function F1, single functions | 0.7027 (0.6976 to 0.7076) | 0.7222 (0.7170 to 0.7270) | 0.7235 (0.7184 to 0.7284) | – |
| the same, EC numbers ignored | 0.7047 (0.6996 to 0.7096) | 0.7238 (0.7186 to 0.7286) | 0.7251 (0.7200 to 0.7299) | – |
| Named-function F1, whole strings | 0.6928 (0.6876 to 0.6977) | 0.7133 (0.7081 to 0.7183) | – | – |

| Mean of the group means | PGFam vote | String vote | Role vote | PICRUSt2 |
|---|---|---|---|---|
| EC F1, truth from the organism's strings | 0.7968 | 0.8059 | 0.8073 | – |
| the same, benchmark's EC universe | 0.7974 | 0.8062 | 0.8076 | 0.7780 |
| EC F1, benchmark's PGFam-based truth | 0.7618 | 0.7681 | 0.7684 | 0.7743 |
| Template-reaction F1 | 0.7894 | 0.8007 | 0.8024 | – |
| Named-function F1, single functions | 0.6916 | 0.7115 | 0.7127 | – |

| Paired difference | String − PGFam | Role − PGFam | Role − string | Role − PICRUSt2 |
|---|---|---|---|---|
| EC F1, truth from the organism's strings | +0.0084 (0.0080 to 0.0089) | +0.0099 (0.0094 to 0.0104) | +0.0015 (0.0014 to 0.0016) | – |
| the same, benchmark's EC universe | +0.0083 (0.0078 to 0.0088) | +0.0098 (0.0093 to 0.0103) | +0.0015 (0.0014 to 0.0016) | +0.0252 (0.0227 to 0.0276) |
| EC F1, benchmark's PGFam-based truth | +0.0061 (0.0057 to 0.0065) | +0.0068 (0.0063 to 0.0072) | +0.0007 (0.0005 to 0.0008) | -0.0005 (-0.0028 to 0.0018) |
| Template-reaction F1 | +0.0106 (0.0100 to 0.0113) | +0.0125 (0.0118 to 0.0133) | +0.0019 (0.0016 to 0.0022) | – |
| Named-function F1, single functions | +0.0194 (0.0188 to 0.0201) | +0.0208 (0.0201 to 0.0215) | +0.0013 (0.0012 to 0.0014) | – |
| the same, EC numbers ignored | +0.0190 (0.0184 to 0.0197) | +0.0204 (0.0197 to 0.0211) | +0.0014 (0.0012 to 0.0015) | – |
| Named-function F1, whole strings | +0.0205 (0.0198 to 0.0212) | – | – | – |

| Region | Cells | PGFam vote EC F1 | String − PGFam, EC | Role − PGFam, EC | Role − PGFam, EC (PGFam truth) | Role − PGFam, reactions |
|---|---|---|---|---|---|---|
| FullLength16S | 3,137 | 0.8189 (0.8145 to 0.8237) | +0.0074 (0.0068 to 0.0081) | +0.0087 (0.0080 to 0.0095) | +0.0054 (0.0049 to 0.0062) | +0.0113 (0.0103 to 0.0123) |
| V1-V2 | 2,695 | 0.8174 (0.8127 to 0.8222) | +0.0057 (0.0052 to 0.0063) | +0.0068 (0.0062 to 0.0073) | +0.0044 (0.0040 to 0.0049) | +0.0083 (0.0075 to 0.0091) |
| V1-V3 | 2,854 | 0.8192 (0.8148 to 0.8237) | +0.0063 (0.0058 to 0.0069) | +0.0074 (0.0068 to 0.0080) | +0.0049 (0.0044 to 0.0054) | +0.0090 (0.0080 to 0.0099) |
| V3-V4 | 3,489 | 0.8063 (0.8015 to 0.8113) | +0.0082 (0.0076 to 0.0088) | +0.0096 (0.0089 to 0.0103) | +0.0065 (0.0059 to 0.0071) | +0.0123 (0.0113 to 0.0133) |
| V4 | 4,149 | 0.8021 (0.7965 to 0.8077) | +0.0093 (0.0087 to 0.0100) | +0.0111 (0.0105 to 0.0118) | +0.0082 (0.0076 to 0.0088) | +0.0138 (0.0128 to 0.0148) |
| V4-V5 | 4,138 | 0.8076 (0.8022 to 0.8127) | +0.0095 (0.0089 to 0.0101) | +0.0111 (0.0104 to 0.0117) | +0.0076 (0.0070 to 0.0083) | +0.0139 (0.0129 to 0.0150) |
| V4-V5_944R | 4,005 | 0.8092 (0.8039 to 0.8143) | +0.0096 (0.0090 to 0.0103) | +0.0114 (0.0107 to 0.0121) | +0.0077 (0.0072 to 0.0084) | +0.0145 (0.0135 to 0.0156) |
| V7-V9 | 3,938 | 0.8100 (0.8049 to 0.8147) | +0.0094 (0.0087 to 0.0101) | +0.0112 (0.0105 to 0.0120) | +0.0077 (0.0071 to 0.0083) | +0.0143 (0.0132 to 0.0155) |

| Rank-1 identity | Cells | PGFam vote EC F1 | String − PGFam, EC | Role − PGFam, EC | Role − PGFam, EC (PGFam truth) | Role − PGFam, reactions |
|---|---|---|---|---|---|---|
| 0.865-0.945 | 16,989 | 0.7917 (0.7863 to 0.7971) | +0.0091 (0.0085 to 0.0098) | +0.0106 (0.0099 to 0.0112) | +0.0067 (0.0062 to 0.0072) | +0.0131 (0.0123 to 0.0140) |
| >=0.945 | 11,416 | 0.8387 (0.8338 to 0.8434) | +0.0073 (0.0068 to 0.0079) | +0.0090 (0.0083 to 0.0096) | +0.0069 (0.0064 to 0.0074) | +0.0116 (0.0106 to 0.0126) |

| PGFam share of the relatives' strings | Cells | PGFam vote EC F1 | String − PGFam, EC | Role − PGFam, EC | Role − PGFam, EC (PGFam truth) | Role − PGFam, reactions |
|---|---|---|---|---|---|---|
| 1 low | 9,465 | 0.7757 (0.7689 to 0.7826) | +0.0137 (0.0128 to 0.0147) | +0.0152 (0.0142 to 0.0163) | +0.0090 (0.0082 to 0.0099) | +0.0180 (0.0166 to 0.0194) |
| 2 mid | 9,465 | 0.8203 (0.8153 to 0.8253) | +0.0077 (0.0072 to 0.0082) | +0.0095 (0.0089 to 0.0101) | +0.0073 (0.0066 to 0.0078) | +0.0125 (0.0115 to 0.0135) |
| 3 high | 9,475 | 0.8357 (0.8280 to 0.8433) | +0.0038 (0.0034 to 0.0042) | +0.0050 (0.0045 to 0.0055) | +0.0041 (0.0036 to 0.0046) | +0.0070 (0.0063 to 0.0078) |

PGFam share thirds are cut at 0.880 and 0.938.

**EC numbers in the role key** ('X (EC 1.2.3.4)' and 'X' are different votes)

| Per cell | Value |
|---|---|
| Named functions among the relatives | 6542.4 |
| of those, carried under two or more keys | 157.18 (2.40%) |
| Functions that would win only without EC numbers in the key | 2.081 |
| of those, split between 'with' and 'without' an EC number | 1.83 |
| F1 change if EC numbers were ignored: EC F1, truth from the organism's strings | -0.0001 (-0.0002 to -0.0001) |
| F1 change if EC numbers were ignored: EC F1, benchmark's PGFam-based truth | -0.0003 (-0.0003 to -0.0002) |
| F1 change if EC numbers were ignored: Template-reaction F1 | +0.0002 (0.0001 to 0.0003) |
| F1 change if EC numbers were ignored: Named-function F1, single functions | -0.0002 (-0.0002 to -0.0001) |
| F1 change if EC numbers were ignored: the same, EC numbers ignored | +0.0001 (0.0001 to 0.0001) |

Checks: the PGFam vote recomputed from fv1 equals the stored benchmark vote in 28,394 of 28,405 cells; PICRUSt2's F1 equals the stored value in 28,405. Cells with a neighbour that only strings can use: 0.

