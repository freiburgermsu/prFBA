# `_c` probabilistic genomes for clusters that neither pool nor fold: pilot result

Pilot runs on R2A_B_H2O.v2 (the pre-V3 step-8 run, `clusters/`), Tue 2026-12-08 and Wed 2026-12-09. The rule is
RULE.md with amendments 1–4.

**What this pilot is:**
- a preview on a run that will be superseded;
- step 8 on `<S>.combined_031` (clusters_v3) is the production input, and running it is Andrew's call;
- every score is `uncalibrated`: cluster_sim tested step 9's support rule, not this score.

## Current pilot (amendments 1–3): `pilot_R2A_B_H2O_v2_nonpoolfold/`

- **Inputs.** The scope comes from the taxfold rerun with the production tier table excluded and the non-pool fold on
  (`analysis/taxfold/pilot_R2A_B_H2O_v2_nonpoolfold`). Clusters that match a failed-QC MAG are folded there, so they
  are not `_c`. References come from the two shared caches plus the 623 genomes fetched for this from BV-BRC (PATRIC
  only, 0 errors) into the git-ignored `mag_pipeline/runs/_cluster_pgenome/genome_cache/`.
- **Join check.** 141,745 of 141,745 members reproduce step 8's best hit and identity.
- **Scope.** 2,603 clusters, 1,315,322 pairs (4.86% of the sample). Members are 138,004 sampled read pairs and 3,741
  contigs.

  | taxfold reason | outcome | clusters | pairs | % of sample |
  |---|---|---:|---:|---:|
  | no_match | `_c` genome | 1,557 | 655,755 | 2.42 |
  | no_gtdb_lineage | `_c` genome | 996 | 392,688 | 1.45 |
  | no_gtdb_lineage | abstain: score below floor | 1 | 254,965 | 0.94 |
  | no_match | abstain: score below floor | 1 | 3,946 | 0.01 |
  | any | abstain: tier below family | 48 | 7,968 | 0.03 |

- **Genomes.** 2,234 `_c` genomes from 2,553 clusters, 1,048,444 pairs (3.87% of the sample).
  - 1,956 come from one cluster and 268 from two.
  - Tier by share of mass: species 39.6% (799 genomes), genus 55.1% (1,275), family 5.3% (160).
  - References per genome: 1 for 1,148; 2 for 439; 3 for 197; 4 for 115; 5 for 335.
  - S(top) by share of mass: below 0.1, 7.6% (241 genomes, `low_score`); 0.1–0.2, 15.3%; 0.2–0.5, 39.3%; 0.5 and
    above, 37.8%.
  - `mixed_phyla`: 353 genomes, 6.9% of mass.
  - No genome now selects exactly a MAG's reference set: those three were non-pool clusters, now folded.
  - The median genome rests on 24 sampled pairs. 431 rest on fewer than 10; 112 with at least 100 hold 50.0% of the
    mass.
  - 940 distinct iterativeID roots. The largest genomes:

    | genome_key | iterativeID | tier | refs | genus | S(top) | identity | pairs |
    |---|---|---|---:|---|---:|---:|---:|
    | cpg.0001 | Candidatus_Pelagibacterales.1_c | species | 2 | HIMB59 | 0.695 | 0.975 | 97,302 |
    | cpg.0002 | Candidatus_Pelagibacterales.2_c | genus | 1 | HIMB59 | 0.775 | 0.929 | 41,851 |
    | cpg.0003 | Candidatus_Pelagibacterales.3_c | genus | 1 | (NCBI only) | 0.491 | 0.898 | 38,639 |
    | cpg.0004 | Candidatus_Pelagibacterales.4_c | genus | 1 | Candidatus Pelagibacter | 0.604 | 0.918 | 29,470 |
    | cpg.0005 | Hyphomicrobiales.1_c | species | 1 | JAHEGN01 | 0.908 | 0.981 | 20,549 |
    | cpg.0006 | Desulfuromonadales.1_c | species | 1 | M0040 | 0.848 | 0.974 | 18,376 |
    | cpg.0007 | Burkholderiaceae.1_c | species | 1 | RS62 | 0.840 | 0.956 | 17,327 |
    | cpg.0008 | Marisalimonas.1_c | species | 1 | Marisalimonas | 0.919 | 0.983 | 15,355 |

- **Build.**
  - **Status.** All 2,234 genomes are `built` from their full reference sets: 0 partial, 0 failed, 0 references
    missing.
  - **Run.** The user unit `cluster-pgenome-pilot2` (one thread, nice 10, FM) ran 10:09–10:47 PM CST, using 37.5 min
    of CPU.
  - **Size.** Features per genome: median 1,909 (10th–90th percentile 1,112–3,666). 13 GB in the git-ignored
    `mag_pipeline/runs/_cluster_pgenome/pilot_R2A_B_H2O_v2_nonpoolfold/`.

## Gene DNA rebuild (amendment 4): `pilot_R2A_B_H2O_v2_nonpoolfold_dna/`

The same 2,234 `_c` genomes, rebuilt so that every probabilistic gene carries its DNA and protein sequence.

- **Sequence fetch.**
  - The user unit `cluster-pgenome-geneseqs` ran 11:24 PM–1:07 AM CST (1 h 49 min of CPU, 2.6 GB peak).
  - Pass 1 found BV-BRC unreachable and waited 10 minutes. Pass 2 stored all 2,934 genomes, and pass 3 found none
    left.
  - The store holds 13,065,473 PATRIC CDS rows, 13,063,707 of them with DNA. Every sequence hashed to its md5. Size:
    5.8 GB.
- **Rebuild.** The user unit `cluster-pgenome-dna-rebuild` waited for the fetch, confirmed that every reference was
  stored, and built 1:08–1:51 AM CST (43 min of CPU, exit 0).
- **Nothing but the sequences changed** (checked against the current pilot):
  - the join check again matched 141,745 of 141,745 members;
  - `selection.json` and `cluster_scores.tsv` are identical;
  - `genomes.tsv` is identical in every column, including keys, iterativeIDs and feature counts, and gains
    `dna_share`;
  - the manifest differs only in file paths, build times and the creation time;
  - all 2,234 genomes are `built`.
- **DNA coverage.**

  | | count | with DNA | with protein |
  |---|---:|---:|---:|
  | features (all CDS) | 4,888,589 | 4,884,825 (99.92%) | 4,866,299 (99.55%) |
  | genomes | 2,234 | 2,203 complete | |

  - 27 genomes carry DNA on fewer than 99% of their features (14,611 pairs, 1.4% of `_c` mass), and 4 on fewer than
    90%.
  - The lowest is cpg.0021 (`Candidatus_Brocadiales.1_c`, one reference) at 81.3%.
- **Why some genes lack DNA.**
  - Five references have CDS rows whose DNA md5 BV-BRC's `feature_sequence` does not return: 2268189.20 (860 of 5,113),
    1872443.4 (763 of 4,834), 2840847.4 (78), 2569850.20 (59) and 2487332.3 (6).
  - A direct query for `fig|2268189.20.peg.2`'s md5 returns nothing, so this is a gap in BV-BRC, not in the fetch.
  - The merge takes each function from the first-ranked reference that carries it, even when that copy has no DNA. So
    a later reference's copy is not used in its place.
- **What a genome now is.**
  - Gene DNA per genome: median 2.02 Mb (10th–90th percentile 1.14–3.72 Mb); 32,949 bp to 7.64 Mb. The mean gene is
    1,024 bp.
  - Each gene sits on a contig of its own, and `dna_size` is the summed gene length. There is no assembly object.
  - `gc_content` is still the references' value, not that of the attached genes (RULE amendment 4).
- **Size.** Objects take 19.8 GB (median 7.9 MB per genome, about 3 times the no-DNA objects). The whole git-ignored
  build directory takes 38 GB on FM.

## First pilot (amendment 1 only; superseded): `pilot_R2A_B_H2O_v2/`

Scored 9:14 PM and built 9:19–9:51 PM CST. Its scope still held the `nonpool_only` clusters, and missing references
were dropped, not fetched. The sections below, up to "For Andrew to decide", describe this first pilot. Its scope came
from `analysis/taxfold/pilot_R2A_B_H2O_v2_tierexcl` (pool fold 2.35% of the sample).

### Join check

The check passed: 198,618 of 198,618 members reproduce step 8's `best_gid` and `best_identity` (0 and 0 mismatches,
0 members without PAF rows). The scores are built from exactly the alignments step 8 used.

### Scope

- 2,711 clusters that taxfold left unfolded.
- 198,618 members: 193,235 sampled read pairs and 5,383 contigs.
- 24,727 sampled pairs were dropped because the production table now credits them (tier P or L).
- In-scope mass is 1,841,731 pairs, 6.80% of the sample's 27,080,937.
- "Pairs" means sampled read pairs × step 8's scale (9.531), as in taxfold. Contigs count toward the score by their
  length but add no pairs. taxfold also turns only sampled read pairs into mass, so the reads behind a pool contig are
  not counted in either table.

| taxfold reason | outcome | clusters | pairs | % of sample |
|---|---|---:|---:|---:|
| no_match | `_c` genome | 1,557 | 655,755 | 2.42 |
| nonpool_only | `_c` genome | 104 | 526,076 | 1.94 |
| no_gtdb_lineage | `_c` genome | 996 | 392,688 | 1.45 |
| no_gtdb_lineage | abstain: score below floor | 1 | 254,965 | 0.94 |
| no_match | abstain: score below floor | 1 | 3,946 | 0.01 |
| any | abstain: tier below family | 52 | 8,302 | 0.03 |

`nonpool_only` is listed apart, as the rule asks: its clusters share a taxon with a MAG that failed the pool QC.
- 82 of the genomes come only from nonpool_only clusters (524,884 pairs). Most are SAR11: Pelagibacter, HIMB114,
  IMCC9063 and SYDM01.
- 3 genomes select exactly a MAG's step-1 reference set:
  - cpg.0013 = metabat2.bin.023_sub (UBA10364);
  - cpg.0014 = maxbin2.Bin.055 (Marisalimonas);
  - cpg.0033 = maxbin2.Bin.030 (Aequoribacter).
  - All three are nonpool_only, so those MAGs failed the pool.

### Genomes

- **Count.** 2,657 clusters select references, giving 2,316 distinct reference sets and so 2,316 `_c` genomes.
  - 2,021 genomes come from one cluster and 282 from two. The most is 13 clusters.
  - Mass is 1,574,519 pairs, 5.81% of the sample.
- **Tier** (from the top genome's identity):

  | tier | genomes | share of mass |
  |---|---:|---:|
  | species | 822 | 45.2% |
  | genus | 1,315 | 50.7% |
  | family | 179 | 4.2% |

- **References per genome:** 1 for 1,179 genomes, 2 for 458, 3 for 211, 4 for 120, 5 for 348.
- **S(top)**, the share of the cluster's bases its best genome matches, as share of mass: below 0.1, 5.0% (242 genomes,
  flagged `low_score`); 0.1–0.2, 10.2%; 0.2–0.5, 35.7%; 0.5 and above, 49.1%.
  - Over clusters, the median S(top) is 0.23 and the median coverage of the top genome is 0.25. S(top) is the best
    single genome's share; it is not the share that aligns to some genome.
- **Mixed selections:**
  - 373 genomes (4.8% of mass) select references from more than one NCBI phylum (`mixed_phyla`).
  - 422 (4.6% of mass) span more than one named NCBI family. 685 genomes have at least one reference with no NCBI
    family.
    - The earlier count of 625 (14.1%) treated a blank family as a family of its own.
- **Size.**
  - The median genome rests on 24 sampled read pairs, about 230 pairs after scaling. 450 rest on fewer than 10, and 5
    on contigs alone.
  - 131 genomes with at least 100 sampled pairs hold 65.7% of the mass.
- **Missing references:**
  - 165 genomes (0.9% of mass) have no reference in either genome cache, so their build fails (`no_reference_in_caches`).
  - 47 more lose their top reference but keep others (`top_reference_missing`, 0.2% of mass). Their tier and root come
    from a genome the object does not contain.
  - Nothing was fetched.
- **Names.**
  - 953 distinct roots. The most genomes are under Flavobacteriales (55), Campylobacterales (45),
    Candidatus_Pelagibacterales (43), Pelagibacter (32) and Pseudomonadota (22).
  - Numbering is per run. Across the 39 samples the same iterativeID would repeat, so production needs a dataset-wide
    registry; that question is open.
  - The iterativeID is in `manifest.json` and `genomes.tsv`. The genome object itself is named by its key,
    `R2A_B_H2O__cpg.NNNN`.

Largest genomes:

| genome_key | iterativeID | tier | refs | genus | reason | S(top) | identity | pairs |
|---|---|---|---:|---|---|---:|---:|---:|
| cpg.0001 | Pelagibacter.1_c | species | 2 | Pelagibacter | nonpool_only | 0.656 | 0.963 | 121,731 |
| cpg.0002 | Pelagibacter.2_c | genus | 2 | Pelagibacter | nonpool_only | 0.409 | 0.909 | 105,718 |
| cpg.0003 | Candidatus_Pelagibacterales.1_c | species | 2 | HIMB59 | no_match | 0.695 | 0.975 | 97,302 |
| cpg.0004 | Pelagibacter.3_c | genus | 1 | Pelagibacter | nonpool_only | 0.756 | 0.945 | 51,687 |
| cpg.0005 | Pelagibacteraceae.1_c | species | 1 | SYDM01 | nonpool_only | 0.908 | 0.974 | 46,931 |
| cpg.0006 | Candidatus_Pelagibacterales.2_c | genus | 1 | HIMB59 | no_match | 0.775 | 0.929 | 41,851 |
| cpg.0007 | Candidatus_Pelagibacterales.3_c | genus | 1 | (NCBI only) | no_gtdb_lineage | 0.491 | 0.898 | 38,639 |
| cpg.0008 | Pelagibacteraceae.2_c | species | 1 | HIMB114 | nonpool_only | 0.871 | 0.966 | 36,113 |
| cpg.0009 | Pelagibacteraceae.3_c | species | 1 | IMCC9063 | nonpool_only | 0.858 | 0.964 | 35,236 |
| cpg.0010 | Candidatus_Pelagibacterales.4_c | genus | 1 | Candidatus Pelagibacter | no_gtdb_lineage | 0.604 | 0.918 | 29,470 |

### The abstained cluster that needed amendment 1

- Before the floor, cluster 2 was the largest `_c` genome: 255k pairs, 14% of `_c` mass, tier genus, named
  `Pseudomonadota.1_c`. It is a FAILED_QC cluster (27,311 members, 10.0 Mb).
- Its best genome matched 0.13% of its bases and was hit by 65 of its members. Its 5 references were a Pseudomonadota
  bacterium, Candidatus Saccharimonas, Zoogloea, Candidatus Thiodiazotropha and Simplicispira.
- The rule's only abstention, the tier, reads identity over the aligned columns alone, so it could not see this.
- The floor (S(top) ≥ 0.01, added after seeing these scores and before any build) abstains on it and on cluster 62
  (S 0.0069). Their 258,911 pairs (0.96% of the sample) remain unassigned.
- The lowest scores run without a gap (0.0013, 0.0069, 0.0123, 0.0179, …), so 0.01 is a round number, not a found
  threshold.

## For Andrew to decide

Settled on 12-08:
- non-pool clusters fold onto their failed-QC MAG (taxfold amendment 6; about 10:05 PM CST);
- missing references are fetched (amendment 3; about 10:05 PM CST);
- the genomes carry their genes' DNA (amendment 4; about 11 PM CST).

Settled on 12-09:
- the 0.01 floor stays (Andrew, about 10:10 AM CST: "generally, 1% sounds alright"). Item 2's gate and flag questions stay open.

Still open, with current-pilot numbers:
1. **Contig and read weighting** (see "The 9.531 scale factor"). In the pilot, scaling reads by 9.531 changes the
   reference set or tier of clusters holding 10.9% of `_c` mass. Production step 8 has factor 1, but there, by the pool's
   definition, a contig counts once beside its own reads' coverage-fold mass.
2. **The floor and the flags** (see "The 1% floor"). The 0.01 floor is settled (above). Open options:
   - add a member-agreement gate (M / S(top) > 10), which also abstains the mosaic cluster 34 (10,246 pairs);
   - raise the floor to 0.1, which abstains 244 more built clusters (78,278 pairs).
   Separately: should the `low_score` genomes (241, 7.6% of mass) and the `mixed_phyla` ones (353 genomes, 6.9%) be
   built at all?
3. **Size.** Do the 431 genomes resting on fewer than 10 sampled pairs need a minimum size? Step 9 uses at least 20
   members or 5 kb. This rule kept taxfold's whole scope, so too_small clusters are included.
4. **Naming.** iterativeID numbering across samples needs a dataset-wide registry. Should the `_c` ID also be written
   into the genome object?
5. **Gene DNA for the MAG and step-7 genomes.** The `_c` genomes now carry gene DNA (amendment 4). The same patch
   would apply to the step-1 and step-7 builders, which are the pipeline owner's code.
6. **The 0.08% of genes without DNA.** They come from five references with a BV-BRC sequence gap. They could be cut
   from each reference's own contigs by the CDS coordinates, checked against BV-BRC's md5. Alternatively, the merge
   could take each function from the first reference whose copy has DNA.

## The 9.531 scale factor

Measured on the current pilot, 12:24–12:29 AM CST on 12-09, with scratch scripts that read step 8's PAFs and write
nothing in the run. Their join check again matched 141,745 of 141,745 members.

**What it is.**
- After step 6, 19,062,088 of the sample's 27,080,937 read pairs were still uncredited.
- The pilot's step 8 aligned a uniform random 2,000,000 of them. So each sampled pair stands for 19,062,088 / 2,000,000
  = 9.531 pairs (`clusters/summary.json`: `pool.reads.n_pool_before_cap / n_pool`).
- Contigs were not sampled: all 38,521 that reached step 8 were aligned.
- Production step 8 aligns every uncredited pair (decided 12-06), so its factor is 1.

**Where it is applied: mass only.**
- The `pairs` columns here and in taxfold, and the step-8 columns of the read-routes Sankey, are sampled pairs × 9.531.
- Contigs add no pairs.

**What it costs: sampling error on each cluster's mass.**
- A mass built from n sampled pairs has a relative standard error of √((1 − 1/9.531) / n) = 0.946 / √n (binomial).

  | sampled pairs | pairs (× 9.531) | relative SE |
  |---:|---:|---:|
  | 1 | 9.5 | 95% |
  | 10 | 95 | 30% |
  | 24 (the median `_c` genome) | 229 | 19% |
  | 100 | 953 | 9.5% |
  | 1,000 | 9,531 | 3.0% |

- The 431 genomes that rest on fewer than 10 sampled pairs have rough masses. All 2,234 together rest on 110,003
  sampled pairs, so the total is good to about 0.3%.
- The sample also decides which clusters exist and which are `too_small`: step 9's size gate (at least 20 members or
  5 kb) counts sampled members and their bases. Twenty sampled pairs stand for about 190 pairs.

**Where it is not applied: the score S.**
- S sums matched bases over members, each at its own length. A contig enters whole. A sampled read pair stands for 9.531
  pairs but counts once.
- So, within a cluster holding both, a contig base weighs 9.531 times a read base, relative to the sequence each
  stands for.
- The check: scale the read pairs' matched bases and lengths by 9.531, keep contigs at 1, and select again.
  - The 1,719 clusters of read pairs alone cannot change.
  - Of the 884 clusters with contigs, 467 keep their references and tier, 258 change reference set and 159 change only
    the tier. 44 of the 258 abstain on tier now and would be built.
  - Over the 1,048,443 pairs of the built clusters: 89.1% the same, 5.7% a changed reference set and 5.2% a changed tier
    only, so 10.9% changed.
  - Over all 1,315,322 scoped pairs, which include the two clusters below the floor (they cannot change), 9.3% changed.
    The first pilot's 12.1% was on this scoped basis and included the non-pool clusters that now fold.
- The changes gather where the match is weak and where contigs hold much of a cluster's sequence:

  | clusters with contigs | n | changed |
  |---|---:|---:|
  | S(top) 0.01–0.1 | 98 | 65% |
  | S(top) 0.1–0.2 | 220 | 55% |
  | S(top) 0.2–0.5 | 477 | 42% |
  | S(top) ≥ 0.5 | 87 | 37% |
  | contigs < 25% of the cluster's bases | 393 | 27% |
  | contigs 25–50% | 278 | 56% |
  | contigs 50–75% | 131 | 69% |
  | contigs ≥ 75% | 82 | 76% |

- Example: cluster 34 (S(top) 0.012; 1,075 sampled pairs, 13 contigs) selects "Gammaproteobacteria bacterium" only
  through its contigs, which match 2,549 of 61,915 contig bases against 243 of 319,593 read bases. With reads scaled,
  that reference drops out and the tier moves from family to genus.

**In production the factor is 1.** Both problems go away: no sampling error and no 9.5-fold contig weight. One weighting
choice is left, the other way round. This is read from the pool's definition, not measured:
- the reads assembled into an unbinned contig are uncredited, so they are in step 8's read pool too;
- in production, then, a contig adds its length once while its own reads add it about coverage-fold, and contigs would
  count for little in S.

Whether a contig should count by its length or by its reads is still Andrew's call.

## The 1% floor and the weakly matched genomes

**What S(top) measures.**
- S(top) is the share of the cluster's bases that its single best genome matches: identical bases, over all the
  members' bases.
- The tier reads identity over the aligned columns only. A genome that aligns to 0.1% of a cluster at 88% identity
  still gives tier genus.
- So the floor is the only gate on how much of a cluster its references explain. Of the 241 built genomes below 0.1,
  136 have tier species.

**What a weakly matched cluster is.**
- Every member of a cluster has a best hit, because that is how step 8 clustered it. So a low S(top) can mean the
  members align poorly, or that they align to different genomes.
- The scratch pass measured two things per cluster:
  - M, the share of bases matched when each member is scored against its own best genome;
  - how many distinct genomes are some member's best.
  - Here a member's best genome is the one with the most matched bases, ties by PAF order. That is not step 8's
    `best_gid`, which ranks by alignment score.

  | cluster | S(top) | M | members | distinct best genomes | most common best genome is best for | outcome |
  |---:|---:|---:|---:|---:|---:|---|
  | 2 | 0.0013 | 0.17 | 27,311 | 7,841 | 0.1% of members | abstains (floor) |
  | 62 | 0.0069 | 0.20 | 416 | 345 | 1.0% | abstains (floor) |
  | 34 | 0.0123 | 0.21 | 1,088 | 281 | 2.6% | `Gemmobacter.1_c`, family, `low_score` |
  | 152 | 0.050 | 0.21 | 138 | 24 | 12% | `Mesorhizobium.1_c`, genus, `low_score` |
  | 74 | 0.055 | 0.22 | 313 | 31 | 14% | `Aliarcobacter.1_c`, genus, `low_score` |
  | 4, for contrast | 0.69 | 0.91 | 10,287 | 5 | 71% | `Candidatus_Pelagibacterales.1_c`, species |

- **Mosaics (clusters 2, 62 and 34).**
  - Their members align about as much as those of other weak clusters (M about 0.2), but each picks a different
    reference: hundreds to thousands of distinct best genomes, across phyla.
  - No set of five references stands for such a cluster.
  - All three failed the pool QC and two have no GTDB lineage.
- **Distant relatives (clusters 152 and 74).**
  - Their members agree on one genus (five Mesorhizobium references; five Aliarcobacter), but align over only about a
    fifth of their bases.
  - They look like species of a known genus that the reference database lacks.
  - Their `_c` genome carries that genus's genes, with k/n over five relatives, not the cluster's own genes.
- **By S(top) band.** M / S(top) is 1 when the best genome is every member's best, and large when members scatter.

  | S(top) | clusters | pairs | M (bp-weighted) | M / S(top), median | distinct best genomes, median |
  |---|---:|---:|---:|---:|---:|
  | < 0.01 | 2 | 258,911 | 0.17 | 81 | 345 and 7,841 |
  | 0.01–0.02 | 3 | 10,904 | 0.17 | 3.1 | 16 |
  | 0.02–0.05 | 41 | 15,517 | 0.09 | 3.2 | 13 |
  | 0.05–0.1 | 210 | 55,337 | 0.16 | 2.0 | 8 |
  | 0.1–0.2 | 846 | 165,659 | 0.20 | 1.1 | 6 |
  | 0.2–0.5 | 1,262 | 410,092 | 0.38 | 1.04 | 5 |
  | ≥ 0.5 | 239 | 398,903 | 0.78 | 1.00 | 3 |

**Where 0.01 sits.**
- The S(top) values run without a gap: 0.0013, 0.0069, 0.0123, 0.0179, 0.0198, 0.0215, …. So 0.01 is a round number.
- Moving it changes little mass, because cluster 2 alone holds 254,965 pairs:

  | floor | clusters below | pairs below | % of sample |
  |---|---:|---:|---:|
  | 0.002 | 1 | 254,965 | 0.94 |
  | 0.01 (the rule) | 2 | 258,911 | 0.96 |
  | 0.02 | 5 | 269,814 | 1.00 |
  | 0.05 | 46 | 285,331 | 1.05 |
  | 0.1 | 256 | 340,668 | 1.26 |

  ("Clusters below" includes some that already abstain on tier.)
- The floor separates mosaics from relatives imperfectly. Cluster 34 is a mosaic but sits just above it at 0.0123, so it
  is built as `Gemmobacter.1_c` (10,246 pairs, 1.0% of `_c` mass).
- A direct test of member agreement would catch exactly the three mosaics. M / S(top) > 10 marks clusters 2, 62 and 34
  and no other; the next is 6.7 (cluster 92). This is an option for Andrew, not part of the rule, and it was found
  after seeing the data.

**The weakly matched genomes that are built** (0.01 ≤ S(top) < 0.1, flagged `low_score`).
- 241 genomes, 79,260 pairs: 7.6% of `_c` mass and 0.29% of the sample.
- Tier: 136 species, 89 genus, 16 family. 50 are also `mixed_phyla` (13,420 pairs).
- The median rests on 24 sampled pairs; 47 rest on fewer than 10.

## How step 8 puts fragments into clusters (Andrew's question, 12-09)

Andrew asked (12-09, about 10:10 AM CST) how step 8 assigns reads to clusters. He stated the goal: assign reads so that the aggregate
similarity of all reads to their assigned clusters is as large as possible. The method below is read from `cluster.py`, which this
analysis does not edit. The measurements are from `step8_objective/kmeans_objective.py` on the pilot run R2A_B_H2O.v2, which rebuilds
step 8's own feature matrix with cluster.py's functions.

**The method.**
1. **Hits.** Each fragment (a read pair, or a contig) is scored against the 12,424 REFDB genomes. The score is the sum of
   alignment scores over its overlap-filtered blocks (`fragsearch.aggregate_blocks`), with mates summed.
2. **Top-hit set.** It holds the genomes scoring at least 0.9 × the fragment's best.
   - More than 50 genomes in the set: the fragment is uninformative and not clustered.
   - No genome: no hit.
3. **Features.** A fragment's vector gives each top-hit genome its score / best. Genomes are pooled into ANI
   neighbourhoods (skani ANI ≥ 85 and AF ≥ 15, single linkage: 11,739 genomes → 8,027 neighbourhoods). Each
   neighbourhood takes the maximum over its genomes. The vector is then tf-idf weighted and L2-normalized.
4. **Clustering.** Spherical k-means (scikit-learn MiniBatchKMeans: seed 1729, n_init 3, batch 4,096). For a fixed k,
   its objective is the sum over fragments of the cosine similarity to their cluster's centroid. That is Andrew's
   objective, with similarity measured between top-hit profiles.
5. **k.** Chosen by cosine silhouette on a 20,000-fragment subsample, over at most 24 values in [k0/2, 2·k0]. k0 = 2,746
   is the number of neighbourhoods that are the best hit of at least 10 fragments. The choice was k = 5,171
   (silhouette 0.803), which gave 3,307 non-empty clusters.

So step 8 does aim at the stated objective, with three qualifications:
- the similarity is between top-hit profiles, not sequences;
- each fragment counts once, whatever its length;
- the fit stops before the optimum (below).

**Measured on the pilot** (327,841 clustered fragments).

| | step 8 as run (mini-batch) | Lloyd iterations to convergence |
|---|---:|---:|
| total similarity Σ cos(fragment, own centroid) (maximum 327,841) | 291,177 (mean 0.888) | 302,132 (+3.76%) |
| fragments closer to another cluster's centroid than to their own | 28,305 (8.6%) | 0 |
| fragments that change cluster | — | 41,026 (16 iterations) |
| non-empty clusters | 3,307 | 3,306 |
| fragments with cos < 0.1 / < 0.3 / < 0.5 | — | 2,615 / 9,426 / 19,819 |

Per-cluster mean cosine (clusters with at least 20 members), as run, at the 1st, 5th, 10th and 50th percentiles: 0.545,
0.630, 0.676 and 0.944.

**Cluster 2 is left over from the mini-batch fit.**
- As run, cluster 2 has 27,317 members with mean cosine 0.0195. All of them are below 0.1, and 82.7% are closer to another
  centroid.
- Run to convergence, its members spread over 2,042 clusters. No cluster takes more than 7.5% of them, and their mean
  cosine rises to 0.446.
- Cluster 2 is also the 1% floor's main case (S(top) 0.0013, 254,965 pairs). Part of what the floor removes is
  therefore an artefact of the fit, not a biological mosaic.
- But converging the fit does not give these fragments a genome. In sequence space, 61% of the floor-abstained
  pairs still match no target (`analysis/cpg_assign/RESULT.md`).
- Cluster 62 (mean cosine 0.35), another of the three clusters the M / S(top) > 10 gate marks, spreads over 191 clusters.
- Cluster 34, the third, has cosine 1.0: its members' neighbourhood profiles are identical. It is a mosaic only in
  sequence space, which these features cannot see.

**What would make step 8 maximize the stated objective** (cluster.py is the pipeline owner's code, so these are
relayed to that session, not applied here):
1. **Converge.** Run full Lloyd iterations after the mini-batch fit, until no fragment moves. On the pilot this took 16
   iterations and broke up cluster 2.
2. **Allow "unassigned".** A fragment similar to no centroid (cosine below a threshold set in advance) would stay
   unclustered, instead of being forced into a residue cluster.
3. **Weight by length, optionally.** If the objective is aggregate similarity per base, weight each fragment by its
   length. Contigs then count by their size.
4. **Measure similarity in the same space as the genomes.** The `_c` genomes and the read-to-genome best hits work in
   sequence space (matched bases), while the clustering works in profile space. `analysis/cpg_assign/` (12-09) tests
   an assignment that iterates in sequence space.

## Build (first pilot)

- **Run.** The user unit `cluster-pgenome-pilot` (one thread, nice 10, FM) ran 9:19–9:51 PM CST: 31 min of CPU,
  7.1 GB memory peak (mostly page cache; the process stayed near 1 GB).
- **Status.** 1,857 genomes are complete and 294 partial; the tables label both `built` (99.1% of `_c` mass). 165
  `failed`, all because no reference is in either genome cache (`no_reference_in_caches`).
- **Partial builds.** The 294 partial genomes each lack at least one of their references (step 9 would call these
  `partial`). Their k/n runs over the references that loaded. The missing ids are in each manifest entry's
  `missing_from_cache`.
- **Size.** Features per built genome: median 1,867 (10th–90th percentile 1,090–3,511). Build time: up to 5.5 s per
  genome, 31 min in all.
- **Location.** 12 GB in the git-ignored `mag_pipeline/runs/_cluster_pgenome/pilot_R2A_B_H2O_v2/`, inside the
  prFBA-taxfold worktree. Step 9's own 2,323 genomes in that run take 12 GB too.

Like every genome mag_pipeline built until amendment 4, the first pilot's objects carry no gene DNA, checked in the
files:

| object | dna_size | features with DNA | features with protein |
|---|---:|---:|---:|
| `_c` cpg.0001 | 0 | 0 / 996 | 0 |
| MAG maxbin2.Bin.055 (iter4/synth) | 0 | 0 / 1,145 | 0 |
| step-9 cluster.0000 | 0 | 0 / 1,637 | 0 |

The empty md5 (`d41d8cd9…`) is the md5 of an empty string.
- The fast builder (`build_synthetic_genomes.fast_build_genome`) fetches only functions and aliases and writes
  `"dna_sequence": ""`.
- Both source caches hold fast-built genomes: 0 of 40 sampled files in each have feature DNA.
- The merge (`codiffusion_bioreactor/bvbrc_to_kbase_genome.py`, lines 1123–1158) does copy each source feature's
  `dna_sequence` and sums `dna_size`.
- So the full builder (`BVBRCToKBaseConverter`, which fills `dna_sequence` and `protein_translation` from BV-BRC's
  sequence records) would give every probabilistic gene its DNA. That means re-fetching the source genomes. This is read
  from the code; no object has been built with the full builder.
- **The reference DNA itself exists.** Reads and contigs are scored against it:
  - step 6 against the MAG contigs and the references' contigs in `cache/ref_contigs/<gid>.fna`;
  - step 8 against the 12,424 REFDB genomes' FASTAs listed in `cache/refdb/manifest.tsv`.
- **What the genome object stores.** Only the probabilistic genes' functions, aliases and probabilities, not their
  sequences.

## Files

- `pilot_R2A_B_H2O_v2_nonpoolfold/` (current) and `pilot_R2A_B_H2O_v2/` (first pilot) each hold:
  - `summary.json`: join check, counts, flags, source caches, inputs, code provenance;
  - `cluster_scores.tsv`: per scoped cluster, top 10 genomes as gid:S:identity:coverage:n_members, S_top, tier,
    abstention, genome_key;
  - `genomes.tsv`: per genome, iterativeID, status, tier, references, S_top, identity_top, coverage_top, flags,
    pairs;
  - `selection.json` and `manifest.json`.
- `pilot_R2A_B_H2O_v2_nonpoolfold_dna/`: the same tables for the gene-DNA rebuild, with `dna_share` in `genomes.tsv`,
  `gene_dna` per genome in `manifest.json`, and `gene_dna` in `summary.json`.
- Git-ignored, in the prFBA-taxfold worktree's `mag_pipeline/runs/_cluster_pgenome/`:
  - `pilot_R2A_B_H2O_v2_nonpoolfold_dna/`, `pilot_R2A_B_H2O_v2_nonpoolfold/` and `pilot_R2A_B_H2O_v2/`: the genome
    objects;
  - `gene_seqs/`: the sequence store; `gene_seq_gids.txt`, `run_gene_seqs.sh`, `gene_seqs.out`, `run_dna_rebuild.sh`,
    `dna_rebuild.log`;
  - `genome_cache/`: the 623 fetched source genomes;
  - `fetch_missing.py`, `fetch_log.jsonl`, `missing_gids.txt`.
- Code: `mag_pipeline/cluster_pgenome.py`, `mag_pipeline/gene_seqs.py` and `mag_pipeline/taxfold.py`. Tests:
  `mag_pipeline/tests/test_cluster_pgenome.py`, `test_gene_seqs.py` and `test_taxfold.py`.
- Commands, from the prFBA-taxfold worktree, with `MAGP_CACHE=~/Documents/prFBA/mag_pipeline/cache` and
  `T=~/Documents/prFBA/mag_pipeline/runs/salterns_all/R2A_B_H2O.combined_031/recruit/read_assignments.parquet`:

  ```
  python -m mag_pipeline.taxfold --run-dir ~/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2 --clusters-subdir clusters \
    --lineages ~/Documents/prFBA/mag_pipeline/cache/refdb/lineages.tsv --exclude-credited-from $T \
    --out-dir mag_pipeline/analysis/taxfold/pilot_R2A_B_H2O_v2_nonpoolfold
  python -m mag_pipeline.cluster_pgenome --run-dir ~/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2 \
    --clusters-subdir clusters --taxfold-dir mag_pipeline/analysis/taxfold/pilot_R2A_B_H2O_v2_nonpoolfold \
    --out-dir mag_pipeline/analysis/cluster_pgenome/pilot_R2A_B_H2O_v2_nonpoolfold --exclude-credited-from $T \
    --extra-cache-dir mag_pipeline/runs/_cluster_pgenome/genome_cache \
    --build-dir mag_pipeline/runs/_cluster_pgenome/pilot_R2A_B_H2O_v2_nonpoolfold
  ```

  The gene-DNA rebuild is the second command with `_dna` appended to `--out-dir` and `--build-dir`, plus
  `--gene-seqs-store mag_pipeline/runs/_cluster_pgenome/gene_seqs` (`runs/_cluster_pgenome/run_dna_rebuild.sh`). The
  store is filled by `python -m mag_pipeline.gene_seqs fetch --gids-file runs/_cluster_pgenome/gene_seq_gids.txt --store
  runs/_cluster_pgenome/gene_seqs --workers 6`.
