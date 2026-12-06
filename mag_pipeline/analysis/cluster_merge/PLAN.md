# Merging step-8 clusters without references: coverage and composition (exploratory, 2026-12-06)

Written 12:40 PM CST, before any merge was scored.

Andrew, 2026-12-06 ~12:27 PM CST: "yes, make V3 production for now and explore other non-reference methods of merging clusters on their coverage and internal likeness".

V3 (analysis/depth_rank) merges clusters whose lead reference lies in one ANI-85 neighbourhood. On FULL it leaves 8.03 eligible clusters per organism (V0 15.94). The remaining excess sits in organisms without a relative in the reference set (cover90 clusters median 8.5 vs 2.0), whose reads' best hits span about 88 neighbourhoods, so any reference-based merge is exhausted there. This study asks whether signals taken from the reads themselves can merge what V3 leaves.

## Feasibility (checked 12:35 PM CST)

* Every design keeps its pool reads with their sequences: `run/clusters/work/queries_reads.fa.gz` (`r<ordinal>/1`, `/2`; FULL 1,979,756 pairs = the pool, `pool.npz read_ordinal`), the pool contigs (`queries_contigs.fa`), and the truth (`truth/pairs.tsv.gz`, `truth/fragments.tsv`).
* The truth is used for scoring only. No feature reads it.
* Abundance spread (sources.tsv; read coverage = n_pairs x 300 / genome_bp):
  * FULL: 120 organisms, 2.0 M pairs. Coverage quantiles 0 / 10 / 50 / 90 / 100%: 0.02, 0.08, 0.48, 2.81, 26.7x.
  * tune1-3: 40 organisms each, 0.3 M pairs. Median 0.11-0.24x, max 4.1-5.7x.
  * The spread is realistic in shape: lognormal over three orders of magnitude. It is low in level, though: a real salterns sample has ~30 M pairs per sample, and its pool is deeper.
  * Coverage is only informative where it is well above 1x. In the simulation that is the abundant organisms, which are the ones that over-split at depth.
* Not available: co-abundance across samples (one simulated sample) and mate links between clusters (a read pair is one fragment, so mates are never split).

## Features (no reference, no truth)

1. **k-mer coverage.**
   * Canonical 21-mers of the pool reads, FracMinHash-sampled at 1/8.
   * Each sampled k-mer occurrence is counted over the reads of the (sub)sample being clustered; a depth subsample counts only its own reads.
   * A cluster's coverage is the pooled ratio over its read pairs: sum(count - 1) / number of sampled occurrences. A pair's own occurrence is removed.
   * Contig fragments use their sampled k-mers' counts in the read table. They are used only when a cluster has no read pair.
   * Real salterns pools would use all of a sample's reads for counting. In the simulation the pool is nearly the whole sample.
2. **Composition ("internal likeness").**
   * Canonical tetranucleotide counts (136) summed over a cluster's fragments: both mates of each pair, and contigs.
   * The frequency vector gets a pseudocount of 1 per tetranucleotide.
   * TNF distance = Euclidean distance between frequency vectors. GC is reported.

## Merge rules (applied to V3's labels; star merges, no chaining)

* Clusters are ordered by read pairs, smallest first.
* A donor merges into one receiver: the admissible larger cluster with the smallest TNF distance. A receiver is never itself merged away in the same pass.
* Admissible means all of the following:
  * both have >= `min_pairs` read pairs (fixed at 20, to keep TNF noise bounded);
  * the receiver holds more read pairs than the donor;
  * plus the rule's own conditions:

| rule | conditions | grid |
|---|---|---|
| COV (ablation) | both coverages >= c_min, \|ln(c_i/c_j)\| <= ln f; nearest by coverage | f in {1.25, 1.5, 2}, c_min in {0.5, 1, 2} |
| TNF (ablation) | TNF distance <= t | t in {0.005, 0.0075, 0.01, 0.015, 0.02} |
| BOTH | TNF distance <= t AND both coverages >= c_min AND \|ln ratio\| <= ln f | f x t x c_min = 3 x 5 x 3 |
| BOTH0 | as BOTH, and a donor below c_min may still merge on TNF distance <= t/2 if the receiver's coverage is within f of it | same grid |

## Readouts (per design, depth, rule and setting; depth_rank.score)

* eligible clusters per organism present;
* organisms leading >= 1 eligible cluster;
* purity, completeness and ARI over clustered read pairs (cluster_sim C2/C3 definitions);
* cover90 clusters, related / no relative;
* **trace readout:** of the organisms present in the lowest quartile of read pairs (truth, scoring only), how many still lead an eligible cluster.

## Development, choice and the bar (fixed now)

* **Development:** tune1, tune2 and tune3 (40 organisms each; the tuning study's designs), at full depth.
* **Choosing one setting per rule:** the largest summed drop in eligible clusters per organism versus V3, subject to:
  * organisms leading >= V3's on every tune design;
  * trace readout >= V3's;
  * purity >= V3 - 0.01 and ARI >= V3 - 0.01 on every tune design.
* **Confirmation:** each chosen setting runs once on FULL at f = 1 (seed r0 = the validated run), and at 1/2 and 1/4 depth (depth_rank's seeds, r1).
* **The bar (FULL, f = 1):** a rule is worth proposing only if:
  * eligible clusters per organism < 8.03 (V3);
  * organisms leading >= 93;
  * purity >= 0.80 (C2);
  * ARI >= 0.50 (C3).
* Results that miss the bar are reported as they are. Nothing is re-tuned on FULL.
* **Caveats:**
  * The tune designs over-split far less than FULL: about 2.7 clusters per organism, at 0.1-0.14 M informative fragments. Settings chosen there may be conservative.
  * Real pools are deeper, so coverage would be more informative there than here.
