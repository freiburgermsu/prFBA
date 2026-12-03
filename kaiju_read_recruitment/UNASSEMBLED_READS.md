# Unassembled reads: nucleotide LCA vs Kaiju, nanopore and Illumina (2026-12-02, 5:46–6:00 PM CST)

"Unassembled" = reads with no MAG hit under the 291-MAG nucleotide DB (`mag_read_lca.py` call `U`).
- Nanopore: the five seeded 100k subsamples, with the runs of `NUCLEOTIDE_LCA.md` §8.
- Illumina: fastp-trimmed R1 (`EmilyKin/meta/results/06_fastp_trim/CAN_*_R1.fastq.gz`), seeded Bernoulli subsample
  (p = 0.00323, seed 42; 250–323k reads per sample, 150–151 bp).
  - Nucleotide: `classify --preset sr --min-block 50 --cov-min 0.8`, other knobs at the defaults
    (`t_species` 0.95, `t_genus` 0.95, floor 0.80).
  - Protein: Kaiju 1.10.4 greedy, against the pilot's MAG-protein DB (same taxonomy, compared taxid for taxid).

Outputs are in `work/nt_lca/unassembled/`; scripts are `scripts/unasm_*`.

## 1. Are the unassembled reads short?

Nanopore: shorter than the reads that map, but not short reads.

| sample | unassembled | median length, unassembled (IQR) | median, recovered | < 200 bp | < 1 kb, unassembled vs recovered |
|---|---|---|---|---|---|
| CAN_1 | 17.4% | 776 (338–2,344) | 1,838 | 10.6% | 56.0% vs 35.9% |
| CAN_2 | 21.0% | 713 (268–2,249) | 2,054 | 16.6% | 57.7% vs 32.4% |
| CAN_3 | 19.5% | 835 (322–2,510) | 2,048 | 11.7% | 54.2% vs 32.9% |
| CAN_4 | 13.4% | 538 (273–1,827) | 1,387 | 16.3% | 64.6% vs 42.6% |
| CAN_5 | 13.8% | 445 (218–1,265) | 1,143 | 22.6% | 70.6% vs 46.4% |

- The median unassembled read is 2.4–2.9× shorter than a recovered one, and 54–71% are under 1 kb.
- Only 11–23% are under 200 bp, and a quarter are over 1.3–2.5 kb.
- About 70% have no alignment to any MAG at all; the rest align below the 80% / 200 bp rule.
- The true short-read case is Illumina (§3): 15–29% of its reads are unassembled.

## 2. Nanopore: what each method does with only the unassembled reads

| sample | nt + references: leaf / clade / U | Kaiju: leaf / clade / U | same MAG when both call a leaf | leaf calls as % of ALL reads: nt + refs / Kaiju |
|---|---|---|---|---|
| CAN_1 | 7.1 / 12.7 / 80.3% | 41.8 / 5.0 / 53.2% | 6.0% (of 688) | 1.23 / 7.25 |
| CAN_2 | 6.2 / 11.3 / 82.5% | 43.2 / 6.1 / 50.7% | 6.1% (of 716) | 1.29 / 9.04 |
| CAN_3 | 6.6 / 11.6 / 81.8% | 42.7 / 5.7 / 51.6% | 4.6% (of 744) | 1.29 / 8.34 |
| CAN_4 | 9.7 / 8.1 / 82.3% | 40.3 / 4.7 / 55.0% | 9.6% (of 595) | 1.30 / 5.39 |
| CAN_5 | 9.8 / 8.6 / 81.7% | 39.1 / 5.0 / 56.0% | 11.9% (of 545) | 1.34 / 5.38 |

- Kaiju calls a MAG leaf on about 40% of the unassembled reads, which is 5.4–9.0% of all reads. The leave-out test
  (`NUCLEOTIDE_LCA.md` §3) says 74% of such calls are false when the organism is absent.
- The nucleotide classifier credits about 1.3% of all reads to MAGs, and only through same-species references.
- The two agree on the MAG for 5–12% of the reads both place at a leaf. These reads come from genes the MAG
  assembly lacks.

## 3. Illumina short reads: all reads and the unassembled subset

| sample | reads | MAG hit (nt) | leaf calls: nt MAGs / nt + refs / Kaiju | same MAG when both call a leaf | L1 of per-MAG leaf shares, nt vs Kaiju | unassembled | on unassembled: nt + refs leaf / Kaiju leaf | same MAG (both leaf) |
|---|---|---|---|---|---|---|---|---|
| CAN_1 | 249,862 | 72.6% | 61.8 / 65.4 / 55.3% | 97.3% | 0.25 | 27.4% | 12.1 / 25.2% | 8.4% |
| CAN_2 | 322,675 | 70.9% | 59.8 / 63.3 / 54.8% | 97.2% | 0.27 | 29.1% | 10.8 / 25.9% | 7.1% |
| CAN_3 | 296,970 | 71.1% | 60.0 / 63.5 / 54.7% | 97.1% | 0.27 | 28.9% | 11.1 / 25.9% | 7.9% |
| CAN_4 | 304,509 | 81.3% | 75.2 / 77.6 / 65.6% | 98.4% | 0.14 | 18.7% | 12.3 / 23.8% | 12.5% |
| CAN_5 | 259,320 | 84.6% | 80.0 / 82.0 / 69.5% | 98.9% | 0.11 | 15.4% | 12.7 / 21.5% | 11.8% |

- The MAG-hit share (71–85%) matches the collaborator summary's "Illumina single-end recovers ~71%" for CAN_2.
- **On 150 bp reads, Kaiju calls fewer leaves than the nucleotide classifier** (55–70% vs 60–80%), the reverse of
  nanopore. A 150 bp read gives at most a 50-aa peptide, so many protein calls stop at a clade or fail.
- References add +2.0 to +3.6 points of leaf credit, a little more than on nanopore.
- On the unassembled reads:
  - Kaiju calls a leaf on 21–26% of them (3.3–7.5% of all reads);
  - the nucleotide classifier with references calls one on 11–13% (1.9–3.3% of all reads);
  - they agree on the MAG 7–13% of the time.
- Kaiju again inflates minor *Competibacteraceae* MAGs in every sample:

  | MAG | genus | nt leaf reads → Kaiju leaf reads |
  |---|---|---|
  | CAN_4_bin.25 | *Competibacter_A* | 127–186 → 1,650–2,081 |
  | CAN_4_bin.72 | *Competibacter_A* | 61–121 → 596–1,290 |
  | coasm_bin.365 | *Contendibacter* | ×4.2–4.4 (CAN_2–CAN_4) |

## 4. Illumina leave-one-MAG-out (CAN_2): nucleotide vs protein on short reads

Same design as the nanopore test: sets A and B; the removed MAGs' 136,351 Illumina reads (A 91,234, B 45,117). The
truth labels are the MAG-only nucleotide calls, which makes them circular for nucleotide own-read recall (as on
nanopore). The share credited to **another MAG's leaf**:

| | Kaiju, MAG proteins | nt, no tiers (floor 0.80) | nt, 0.95 (default) | nt, 0.985 | nt, 0.995 |
|---|---|---|---|---|---|
| set A | 49.4% | 39.6% | 28.0% | 13.0% | 4.8% |
| set B | 36.2% | 10.4% | 2.1% | 0.6% | 0.2% |
| **pooled** | **45.0%** | 30.0% | **19.4%** | 8.9% | 3.2% |
| own reads at the right leaf | 63.5% (leaf precision 0.953, a real cross-check) | 89.7% | 84.3% | 68.5% | 49.3% |

**Concentration.**
- CAN_2_bin.85 (*Competibacter*, 97.5% ANI to two other MAGs) accounts for 44,387 of the reads.
- Without it, false leaf credit at 0.95 is **6.3%** for the nucleotide classifier (per-MAG median 4.4%), against
  **46.3%** for Kaiju (median 41.6%).
- Kaiju's false credit is broad: it falls on almost every removed MAG. The nucleotide classifier's sits on the
  near-conspecific group.

**Thresholds.**
- Holding pooled false credit ≤ 5% needs `t_species` 0.995 on Illumina (own recall 49.3%), against 0.985 on nanopore.
  At equal identity a 150 bp read carries less evidence than a long read.
- The Phred-aware gate at `t_deficit` 0.005 gives 3.6% false credit with 52.1% recall.
- At 0.95, wrong-clade calls are 0.9% pooled. 61.7% of the removed MAGs' reads stay unclassified (Kaiju: 35.5%):
  without the right genome, most 150 bp reads find no ≥ 80% hit.

**Against nanopore.**
- Kaiju's false credit drops from 74.4% (nanopore) to 45.0% (Illumina). Short peptides more often tie or fail, so
  fewer reads reach a leaf.
- It is still 2.3× the nucleotide classifier's rate at the default threshold.

## 5. Summary

- The unassembled nanopore reads are shorter than mapped reads (median about 0.5–0.8 kb), but not short reads. The
  Illumina leftover is the short-read case.
- On both platforms the nucleotide classifier with same-species references is the method that credits unassembled
  reads to MAGs. It adds 1.2–1.3% of all nanopore reads and 1.9–3.3% of Illumina reads at leaf level, at about 4–6%
  false credit outside the near-conspecific *Competibacter* group.
- Kaiju reaches 2–7× more unassembled reads, but as leaf credit it is wrong 45% (Illumina) to 74% (nanopore) of the
  time when the organism is absent. Use it for clade mass, not MAG credit.
