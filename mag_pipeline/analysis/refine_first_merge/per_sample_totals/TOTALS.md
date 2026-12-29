# Refine-first merged runs: per-sample totals (all 39 salterns samples)

MAG pipeline session, 2026-12-29 CST.

The refine-first lanes finished at 7:14 AM CST on 12-29: 38 of 38 merged runs done, 0 failed.
- Every lane's log ends in DONE.
- In every lane, 20 genomes linked from production were rebuilt and came out byte-identical.
- SF2_C_D1 gains no genome and keeps its production run on both sides.

Made by `per_sample_totals.py` (reads only).
- Production = `runs/salterns_all/<S>.combined_031`; merged = `runs/salterns_rf/<S>.rf_merged`.
- Checksums of every file of the 38 merged runs, written before any later change: `../final_manifests_2026-12-29/`.
- Code they ran on: `runs/code_snapshots/rf_2026-12-28`, commit 24913c9, 199 files; checked against its SHA256SUMS on 12-29.

## Headline

- **Kept MAGs: 1,316, of which 514 are high-quality.** This is exactly the adopted plan: 1,316 = 1,051 + 264 + 1.
  - Production's own tables count 1,054 kept MAGs (505 HQ). Production was never re-finalized after the CheckM1 floor of 12-24, so they still include 3 MAGs the floor takes out of keep (R2A_B_H2O `maxbin2.Bin.005`, SF2_B_H2O `maxbin2.Bin.006`, SF2_C_H2O `metabat2.bin.058`). The merged runs apply the floor.
  - In the 38 merged runs, production had 1,383 MAGs, kept or not. Of these, 1,190 stay as they were, 66 are trimmed and 127 are withdrawn; 265 MAGs are added.
- **Greedy cover genomes:** 263,761 in production and 262,941 merged (−820). More contigs now sit in MAGs.
- **Genomes QC'd into the pool:** 9 in production and 7 merged, none high-quality in either.
- **A1 credit** (no-hit contigs and read pairs credited to QC-passing MAGs):
  - contigs 30,852 → 34,253;
  - read pairs 3,946,888 → 4,148,243.
- **Clearinghouse:**
  - contigs searched 1,325,803 → 1,302,522;
  - contigs called at species, genus or family 66,385 → 62,316.

## Per sample

| Sample | MAGs prod | MAGs merged | HQ prod | HQ merged | Greedy genomes prod | merged | A1 contigs prod | merged | Clearinghouse contig calls prod | merged |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| R1_A_D1 | 57 | 74 | 26 | 28 | 7,257 | 7,167 | 1,593 | 1,785 | 2,246 | 2,098 |
| R1_A_D2 | 56 | 68 | 37 | 39 | 7,429 | 7,343 | 1,373 | 1,439 | 1,783 | 1,736 |
| R1_A_H2O | 10 | 14 | 3 | 4 | 3,454 | 3,434 | 172 | 187 | 176 | 182 |
| R1_B_D1 | 55 | 64 | 36 | 36 | 7,699 | 7,669 | 1,219 | 1,255 | 4,327 | 3,912 |
| R1_B_D2 | 58 | 67 | 35 | 35 | 7,294 | 7,282 | 1,525 | 1,577 | 2,940 | 2,478 |
| R1_B_H2O | 17 | 23 | 5 | 5 | 4,025 | 3,966 | 179 | 213 | 321 | 322 |
| R1_C_D1 | 36 | 47 | 23 | 23 | 6,681 | 6,630 | 729 | 784 | 2,048 | 1,712 |
| R1_C_D2 | 36 | 43 | 20 | 20 | 6,736 | 6,702 | 713 | 723 | 2,256 | 2,069 |
| R1_C_H2O | 20 | 30 | 7 | 8 | 5,659 | 5,676 | 375 | 479 | 2,703 | 2,710 |
| R2A_A_D1 | 18 | 22 | 7 | 7 | 7,748 | 7,742 | 711 | 722 | 339 | 342 |
| R2A_A_D2 | 18 | 21 | 8 | 8 | 7,522 | 7,496 | 682 | 730 | 378 | 268 |
| R2A_A_H2O | 20 | 27 | 8 | 8 | 7,579 | 7,525 | 783 | 833 | 441 | 441 |
| R2A_B_D1 | 5 | 8 | 1 | 1 | 6,949 | 6,942 | 134 | 136 | 364 | 364 |
| R2A_B_D2 | 16 | 22 | 4 | 4 | 7,788 | 7,772 | 639 | 584 | 688 | 589 |
| R2A_B_H2O | 14 | 21 | 9 | 9 | 7,257 | 7,214 | 320 | 355 | 527 | 526 |
| R2A_C_D1 | 23 | 27 | 9 | 9 | 6,881 | 6,865 | 778 | 807 | 699 | 688 |
| R2A_C_D2 | 38 | 47 | 18 | 18 | 7,800 | 7,809 | 3,161 | 3,149 | 999 | 1,002 |
| R2A_C_H2O | 15 | 18 | 7 | 7 | 8,760 | 8,749 | 145 | 149 | 392 | 392 |
| R2_A_D1 | 62 | 76 | 29 | 29 | 8,620 | 8,593 | 2,405 | 2,547 | 8,282 | 7,850 |
| R2_A_D2 | 21 | 31 | 6 | 6 | 5,816 | 5,801 | 437 | 516 | 691 | 586 |
| R2_A_H2O | 23 | 26 | 10 | 10 | 1,370 | 1,381 | 502 | 509 | 72 | 72 |
| R2_B_D1 | 35 | 46 | 16 | 16 | 7,930 | 7,918 | 478 | 551 | 4,634 | 4,720 |
| R2_B_D2 | 75 | 89 | 35 | 35 | 8,586 | 8,549 | 2,491 | 2,611 | 9,207 | 8,342 |
| R2_B_H2O | 22 | 24 | 7 | 7 | 1,336 | 1,336 | 478 | 486 | 73 | 72 |
| R2_C_D1 | 50 | 62 | 23 | 23 | 7,703 | 7,625 | 634 | 1,303 | 2,723 | 2,492 |
| R2_C_D2 | 33 | 43 | 17 | 17 | 6,934 | 6,904 | 1,202 | 1,420 | 2,538 | 2,637 |
| R2_C_H2O | 21 | 22 | 8 | 9 | 1,324 | 1,336 | 577 | 613 | 88 | 89 |
| R2_restored_C_black | 43 | 54 | 23 | 23 | 7,817 | 7,765 | 868 | 1,159 | 2,628 | 2,068 |
| R2_restored_D_shore | 27 | 32 | 13 | 14 | 6,840 | 6,798 | 1,838 | 2,094 | 1,546 | 1,363 |
| R2_restored_H2O | 4 | 6 | 0 | 0 | 1,599 | 1,627 | 584 | 1,161 | 191 | 133 |
| SF2_A_D1 | 5 | 7 | 3 | 3 | 8,260 | 8,253 | 71 | 128 | 551 | 550 |
| SF2_A_D2 | 15 | 16 | 8 | 8 | 8,694 | 8,697 | 256 | 257 | 1,284 | 1,279 |
| SF2_A_H2O | 17 | 23 | 7 | 7 | 8,698 | 8,708 | 194 | 228 | 942 | 957 |
| SF2_B_D1 | 8 | 10 | 5 | 5 | 8,678 | 8,677 | 141 | 145 | 1,025 | 1,025 |
| SF2_B_D2 | 12 | 17 | 6 | 6 | 8,590 | 8,568 | 190 | 261 | 1,206 | 1,169 |
| SF2_B_H2O | 20 | 27 | 5 | 5 | 6,951 | 6,968 | 1,386 | 1,396 | 2,021 | 2,016 |
| SF2_C_D1 | 8 | 8 | 2 | 2 | 8,679 | 8,679 | 79 | 79 | 357 | 357 |
| SF2_C_D2 | 23 | 27 | 13 | 13 | 7,815 | 7,804 | 408 | 416 | 546 | 572 |
| SF2_C_H2O | 18 | 27 | 6 | 7 | 7,003 | 6,971 | 402 | 466 | 2,153 | 2,136 |
| **Total (39)** | 1,054 | 1,316 | 505 | 514 | 263,761 | 262,941 | 30,852 | 34,253 | 66,385 | 62,316 |

Columns, for production and the merged run:
- MAGs and HQ: kept MAGs from `pool/manifest.json`, cross-checked against the KEEP line of `PIPELINE_REPORT.md`. They are equal in every run.
- Greedy genomes: `greedy/summary.json` counts.genomes.
- A1 contigs: counts.a1.contigs_credited.
- Clearinghouse contig calls: species, genus or family calls in the joint set.

`per_sample_totals.tsv` and `.json` hold these columns and more (pooled genomes, A1 read pairs, contigs searched, read-profile share).
