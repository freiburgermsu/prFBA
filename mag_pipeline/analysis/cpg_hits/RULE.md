# Best hits of reads and contigs on the `_c` genomes' gene DNA: the rule

Written at 9:40 AM CST on Wed 2026-12-09, before any read or contig was mapped. RESULT.md will report what the rule
gives.

## Request

Andrew, 2026-12-09, about 9:30 AM CST: "now that the probabilistic genomes have their DNA, hit the reads/contigs against
these probabilistic DNA sequences to find their best hits".

## What exists already

- The 2,234 `_c` genomes of the R2A_B_H2O.v2 pilot carry gene DNA (`analysis/cluster_pgenome/`, amendment 4;
  objects in the git-ignored `runs/_cluster_pgenome/pilot_R2A_B_H2O_v2_nonpoolfold_dna/`).
  - Each holds one gene per function, from the first selected reference that carries the function. So its DNA is a
    subset of its references' genes, and step 8 already searched those references (they are REFDB genomes).
  - 4,884,825 of 4,888,589 genes carry DNA.
- Reading the MAGs' probabilistic genomes is a separate question, owned by the "prFBA MAG contamination pipeline"
  session (`analysis/probabilistic_genome_hits/README.md`). MAG and step-7 genomes carry no DNA, so they are not
  targets here.

## Rule

1. **Targets.** Every gene with DNA in the 2,234 `_c` genomes.
   - Sequences are deduplicated on the md5 of the upper-case DNA itself, computed here, not on the feature's `md5`
     field. One reference can sit in up to 26 `_c` genomes, so the same gene recurs.
   - Each unique sequence is one target, `u<N>`. A table maps it to every (genome_key, feature_id, probability) that
     carries it.
   - Genes without DNA (0.08%) cannot be hit.
2. **Queries.** Step 8's own query files, unchanged: `clusters/work/queries_reads.fa.gz` (the 2,000,000 sampled read
   pairs) and `clusters/work/queries_contigs.fa` (the 38,521 contigs).
3. **Mapping.** The minimap2 2.28 binary step 8 used, with step 8's presets and flags:
   - reads `-x sr -c -N 50 -p 0.5 --secondary=yes --frag=no`;
   - contigs `-x map-ont -c -N 50 -p 0.5`.
   - **The contig `-N` is settled on a smoke subset first.** A long contig crosses many gene targets, where step 8 had
     one alignment per genome. The smoke maps 500 contigs (the longest 100 and 400 at random) at `-N 50` and at
     `-N 1000`. If any contig's top set or best genome differs, contigs use `-N 1000`. Queries that reach the cap are
     counted in either case.
4. **Expansion and aggregation.**
   - Each PAF row to `u<N>` becomes one block per genome carrying `u<N>`, with target `<genome_key>|<feature_id>`.
   - Blocks are aggregated per genome by step 8's own functions, imported read-only: `cluster.genome_hits`
     (`fragsearch.aggregate_blocks`) per query and `cluster.merge_mates` per pair.
5. **Best hits.**
   - The top set is every genome scoring at least 0.9 × the best (step 8's `TOPHIT_RATIO`), ordered by score, identity
     and key, as in `cluster.decide_tophits`.
   - **No 50-genome cap.** Ties here are structural (genomes sharing a reference share its genes exactly), so the full
     top set is kept. `n_top > 50` is flagged, since step 8 would call that uninformative.
   - Per fragment: status (`hit` or `no_hit`), `n_top`, `unique_best` (`n_top` = 1), the best genome, its score,
     identity (matches / aligned columns) and matched bases, and the top set.
6. **What is reported.**
   - **By step-8 fate:** clustered, uninformative, no_hit.
   - **Clustered fragments, by where their cluster went:**
     - a `_c` genome (their own cluster's genome);
     - abstained (score below the floor, or tier below family);
     - folded onto a QC-passed MAG, or onto a failed-QC MAG;
     - pooled.
     - Sampled pairs that production step 6 now credits are reported apart, as in cluster_pgenome.
   - **For `_c` members, a retention measure, not a validation.** Hitting their own genome is expected by
     construction. The report gives:
     - the share whose top set contains their own genome;
     - the share whose unique best is their own genome;
     - the share whose best is another genome.
   - **Ceiling.** Per genome, its gene bp over its top reference's CDS bp (from the sequence store). This bounds how
     much of a member's sequence can find its gene.
   - **Negative control.** Step 8's no_hit fragments should stay near zero hits, since the targets are a subset of what
     step 8 searched.
   - **Per genome.** Fragments whose top set holds it, split 1 / `n_top`, as sampled pairs and × 9.531.
     - This is reported beside the cluster-based pairs. It is never added to them, to the taxfold folds or to MAG
       abundance.
7. **Outputs.**
   - `analysis/cpg_hits/pilot_R2A_B_H2O_v2/`:
     - `summary.json`;
     - `genome_hits.tsv`, per genome;
     - `fragment_hits.parquet`, per fragment with a hit.
   - Targets, PAFs and logs go to the git-ignored `runs/_cpg_hits/`.
8. **Compute.** FM, as a `systemd-run --user` unit with 8 threads at nice 10. The queries and targets are local, and
   TF is also above capacity.

**Not in scope:** the MAG and step-7 genomes (no DNA), REFDB genomes as competitors, and the full 19 M uncredited pool
(the pilot's queries are step 8's 2 M sample).

## Smoke outcome (9:52 AM CST): contigs map at `-N 1000`

- **Subset.** 20,000 sampled pairs, chosen at random with seed 1729, and the 500 contigs of rule 3. Three minimap2 runs,
  4 threads each, about 2 minutes each, mostly the index build. Peak RSS 24–29 GB.
- **Contigs.** 90 of the 500 have alignments.
  - At `-N 50`, 8 reach the cap. Two of the 100 longest (167 kb and 50 kb) change their top set, one of them its best
    genome.
  - At `-N 1000`, none reaches the cap.
  - So, by rule 3, contigs use `-N 1000`.
- **Reads** keep step 8's `-N 50`, as rule 3 fixed. 60 of the 1,477 pairs with alignments (4.1%) have a mate at the
  cap; the full run counts them.
