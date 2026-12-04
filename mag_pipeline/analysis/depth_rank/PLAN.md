# Depth versus rank: what drives the cluster and best-hit overcount (exploratory, 2026-12-04)

Asked by the user on 2026-12-04 (about 9:55 AM CST): test the third recommendation, i.e. evaluate depth versus
taxonomic rank in determining best hits and clusters. Written before any run of `depth_rank.py`.

Data: the FULL cluster_sim design (120 organisms, 2,000,000 read pairs, 20,000 contigs, 9,633 references, each
organism's own species removed), its validated top-hit arrays and its skani triangle (run of 2026-12-04, 7:20-8:02 AM
CST). Nothing is re-mapped: a read's top-hit set does not depend on the other reads, so a subsample of the pool rows is
a shallower sample of the same community against the same references. The neighbourhood nodes follow the subsample, as
in production.

Factors
* Depth: pool rows (contigs and read pairs) kept with probability f in {1, 1/2, 1/4, 1/8, 1/16, 1/32}; two
  replicate subsamples for each f < 1.
* Richness (control): 40 of the 120 organisms (two random draws) with all their rows, against 120 organisms subsampled
  to the same number of rows (two draws). This separates richness from depth at matched depth.
* Reference-set size is held fixed (all 9,633 references); varying it would need a re-parse of the PAF files and is
  not tested here.

Clustering variants (cluster.py's own functions, imported read-only; cluster.py and fragsearch.py are not edited)
* V0 baseline: production rule nbhd-pre-85, k0 = neighbourhoods holding the best hit of >= 10 informative fragments.
* V1 depth-relative k0: the same, with the threshold max(10, ceil(1e-4 x informative fragments)). 1e-4 is fixed in
  advance from the tuning designs, where 10 best hits per about 100,000 informative fragments gave close to the true
  counts; it is not tuned on FULL.
* V2 sensitivity: threshold max(10, ceil(1e-3 x informative fragments)).
* V3 merge after clustering: V0, then clusters whose lead consensus reference lies in one ANI-85 neighbourhood are
  merged.

Readouts, per run and variant: k0, k, clusters and genome-eligible clusters, eligible clusters per organism present,
organisms leading at least one eligible cluster, purity, completeness and ARI over clustered read pairs (the
validation's C2/C3 definitions), the share of read pairs clustered, clusters, neighbourhoods and best-hit genomes
needed to cover 90% of each organism's clustered read pairs (split by whether it has a relative at 80-95% ANI), and at
each rank from genus to phylum (named taxa only): groups from clusters (each eligible cluster labelled by its lead
reference, unnamed leads kept as their own groups) and groups from best hits (each read pair labelled by its best hit,
unnamed pooled), at no cut-off, at >= 10 read pairs and at >= 0.1% of the read pairs.

Harness check: V0 at f = 1 must reproduce the validated run (k0 2,629, k 4,132, 2,203 clusters, 1,913 eligible,
purity 0.873, ARI 0.723; genus 737 and family 416 groups for 85 and 74 named taxa).
