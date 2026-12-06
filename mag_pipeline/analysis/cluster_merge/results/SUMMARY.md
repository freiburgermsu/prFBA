# Reference-free merges after V3: results (exploratory, 2026-12-06)

The plan, the bar and the grid are in PLAN.md (12:40 PM CST), written before any merge was scored. The parameters were chosen on tune1–3 only (`choice.json`, `dev.tsv`), then run once on FULL (`full.tsv`). Run 12:40 PM – 1:00 PM CST.

## Verdict

No reference-free merge is worth adopting over V3.
* **TNF**, composition only, passes the bar but gains almost nothing: 8.03 → 7.80 eligible clusters per organism.
* **BOTH0**, composition plus coverage, merges most of what V3 leaves (8.03 → 5.65). It misses the bar by one organism: 92 lead a cluster, against ≥ 93.
* **BOTH**, composition plus a looser coverage match, gets to 3.85 but keeps only 90 organisms.
* **COV**, coverage alone, has no setting on the tune designs that keeps every organism.

V3 stays in production.

## Features (reads only; the truth is used only for scoring)

* **Coverage:** sampled canonical 21-mers (1/8) counted over the reads being clustered, pooled per cluster. It tracks true organism coverage closely (Spearman 0.94 on tune1, clusters with ≥ 20 read pairs).
* **Composition:** the canonical tetranucleotide profile of a cluster's fragments.
* **Merge shape:** each rule merges a smaller cluster into its nearest larger one, with no chaining, after V3.

## FULL (120 organisms; bar: < 8.03 eligible per organism, ≥ 93 leading, purity ≥ 0.80, ARI ≥ 0.50)

| depth | rule | eligible / organism | leading | trace leading (of 30) | purity | ARI |
|---|---|---|---|---|---|---|
| 1 | V0 | 15.94 | 95 | 16 | 0.873 | 0.723 |
| 1 | V3 | 8.03 | 94 | 15 | 0.871 | 0.730 |
| 1 | TNF t 0.005 | 7.80 | 94 | 15 | 0.871 | 0.738 |
| 1 | BOTH0 t 0.015, f 1.25, c_min 1 | 5.65 | 92 | 14 | 0.870 | 0.774 |
| 1 | BOTH t 0.02, f 2, c_min 1 | 3.85 | 90 | 14 | 0.839 | 0.774 |
| 1/2 | V3 / BOTH0 / BOTH | 6.13 / 4.63 / 3.47 | 92 / 91 / 90 | | 0.865 / 0.864 / 0.843 | |
| 1/4 | V3 / BOTH0 / BOTH | 2.60 / 2.12 / 1.88 | 86 / 86 / 85 | | 0.832 / 0.831 / 0.826 | |

## What the strong merges lose (`lost_leaders_full_f1.txt`)

* **BOTH0 loses two organisms:**
  * a Mesoplasma at 0.77×, into its deliberately confusable congener at 1.64×;
  * a Halorientalis at 0.02×, into Natronococcus. Its only V3 cluster reads 3.8×, so it was mostly other organisms' reads.
* **BOTH loses those two plus:**
  * a Halorubrum strain at 3.3×, into another strain at 11.7×;
  * Halovenus, into Haloarcula.

These are close relatives at similar coverage. One simulated sample cannot separate them. Co-abundance across the 39 real samples, or strain-level signal, would be needed.

## Limits

* One simulated sample at low coverage (median 0.48×). A real salterns pool is deeper.
* The tune designs over-split much less than FULL (V3 about 1.2–2 clusters per organism), so the choice was made where the problem is small.
* BOTH's chosen setting sits at the edge of the grid.
* The TNF thresholds do not scale with cluster size.
