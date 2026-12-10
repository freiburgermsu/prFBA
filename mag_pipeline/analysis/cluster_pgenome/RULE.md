# Probabilistic genomes for clusters that neither pool nor fold (`_c`): the rule

Written at 8:55 PM CST on Tue 2026-12-08, before any cluster score or selection was computed. RESULT.md will report what
the rule gives.

## Request

Andrew, 2026-12-08, about 8:40 PM CST: "for the clusters that both fail to be their own MAG and fail to fold into an
existing MAG, make them their probabilistic genome using all of their genomic content as the fodder for hitting database
genomes, basically as the length-weighted alignment score of all reads/contigs in the respective cluster hitting each
genome. flag these probabilistic genomes as deriving from a non-MAG cluster with a "_c" in the iterativeID name, as
compared to the "_m" or "_a" flags for MAG or ASV derived probabilistic genomes, respectively"

## What exists already

- Step 9 (cluster.py) already built a consensus genome for each of the pilot's 2,323 built clusters, in
  `clusters/synth/`. It picks references by support: the share of members that have a genome among their top hits.
- Nothing in prFBA assigns iterativeIDs to mag_pipeline genomes. The mag_pipeline session confirmed this on 12-08.
- These `_c` genomes are separate objects in their own directory. They do not replace step 9's genomes, and step 9's
  files are not touched.

## Rule

1. **Scope.**
   - **Which clusters:** every cluster taxfold left unfolded: reasons `no_gtdb_lineage`, `no_match`, `nonpool_only` and
     `tier_below`, from the taxfold run's `clusters.tsv`, whatever the pool outcome (too_small, FAILED_QC,
     NOT_ASSESSABLE).
   - **`nonpool_only` is reported apart.** Its clusters share a taxon with a MAG that failed the pool QC.
2. **Members:** all of a cluster's fragments with status `clustered` in `fragment_clusters.parquet`, read pairs and
   contigs alike. Taxfold's guard removes sampled pairs that step 6 now credits.
   - With `--exclude-credited-from <read_assignments.parquet>`, pairs credited there (P or L) are removed as well.
   - The pilot uses this option to preview the post-tier pool: R2A_B_H2O.v2's clusters, minus the pairs that the
     rewritten production table `runs/salterns_all/R2A_B_H2O.combined_031/recruit/read_assignments.parquet` credits.
   - Read ordinals are raw pair ordinals of the same reads, so the two runs join.
3. **Hits.**
   - Every member's hits are read from step 8's PAFs (`clusters/work/contigs.paf.gz`, `reads.paf.gz`).
   - They are aggregated per genome by step 8's own functions, imported read only: `cluster.iter_paf_runs`,
     `cluster.genome_hits` and `cluster.merge_mates`.
   - Each member–genome pair gives (score, matches, aligned_columns). Every genome a member hit counts, not only its top
     hits, within minimap2's stored `-N 50 -p 0.5` alignments.
4. **Join check before any scoring.**
   - `cluster.decide_tophits` on the same per-member hits must reproduce `best_gid` and `best_identity` of
     `fragment_clusters.parquet` for every member, with identity to within 1e-5.
   - Any mismatch stops the run.
5. **Score** (the "length-weighted alignment score"):
   - S(g) = Σ over members of the bases matched to genome g, divided by Σ over members of member length.
   - A member that does not hit g contributes 0, so S(g) is the share of the cluster's sequence that g matches. Long
     members weigh by their length.
   - Raw alignment scores are not summed: contigs were mapped with `map-ont` and reads with `sr`, whose scores are not on
     one scale.
   - Also recorded per genome: identity(g) = Σ matches / Σ aligned columns, coverage(g) = Σ aligned columns / cluster bp,
     and the number of members hitting g.
6. **Selection.**
   - Genomes are ranked by S descending, then identity descending, then genome id.
   - Selected: those with S ≥ 0.5 × S(top), at most 5. This is step 9's window, applied to the new score.
   - The tier comes from identity(top) (cluster.tier_of: species ≥ 0.95, genus ≥ 0.85, family ≥ 0.80). Tier `below`
     abstains, and no genome is built.
   - Flags `cluster_lw_score` and `uncalibrated`: cluster_sim scored step 9's support rule, not this one.
7. **One genome per distinct reference set.**
   - Clusters that select the same set (sorted genome ids) share one `_c` genome. This follows step 7's rule for
     fragments.
   - The genome's pairs are the sum of its clusters' pairs: sampled pairs × step 8's scale factor.
   - A genome whose set equals a MAG's step-1 reference set is flagged `same_references_as:<MAG>`.
8. **Build.**
   - `build_synthetic_genomes.build_for_asv(builder="fast", pfunc=None)`, the same builder and k/n probabilities as the
     MAG genomes, run in the output directory.
   - Source genomes come from `cache/genomes` through a private directory of symlinks, so nothing is fetched or written
     into a shared cache.
   - A reference missing from the cache is dropped and recorded. With none left, the genome is `failed`.
   - Like every genome mag_pipeline builds today, these carry no feature DNA (dna_size 0). Whether they should is
     Andrew's open question.
9. **Names.**
   - `genome_key` = `<sample>__cpg.<NNNN>`, numbered by pairs descending (ties by reference set). This is new and never
     reuses step 9's `cluster.NNNN`.
   - `iterativeID` = `{root}.{N}_c`.
     - root is the top reference's deepest label that contains no digit: GTDB genus, then GTDB family, then NCBI order,
       class, phylum and kingdom. This is EmilyKin's rule (MANUSCRIPT §2.7) applied to the reference's lineage; the
       fallback is `Unclassified`.
     - N runs per root over this run's `_c` genomes in genome_key order.
   - Numbering per run is a pilot choice. Across the 39 samples the IDs would repeat, so production numbering needs a
     dataset-wide registry. That is open.
10. **Outputs** (`--out-dir`):
    - `manifest.json`: per genome, the build entry plus iterativeID, member clusters, pairs and flags;
    - `selection.json`: per genome, the select_representatives-shaped record;
    - `cluster_scores.tsv`: per scoped cluster, the top 10 genomes with S, identity, coverage and n_members_hit, plus its
      tier, selection and genome_key or the abstention;
    - `genomes.tsv` and `summary.json`: the join check, counts and code provenance;
    - `genome_objects/` etc.: the build's own files.

## Amendment 1 (9:14 PM CST, Tue 2026-12-08): a score floor, flags, and the build location

**Added after seeing the first `--no-build` scores (9:09 PM), before the second scoring pass (9:14 PM) and before any
genome was built (the smoke build ran at 9:16 PM and the full build at 9:19 PM).**

- **What the first `--no-build` pass showed.** The join check passed for all 198,618 members, so the scores are
  sound. But the rule's only abstention is the tier, and identity counts only the columns that aligned.
  - Cluster 2 (FAILED_QC, `no_gtdb_lineage`, 27,311 members, 10.0 Mb, 255k pairs) has S(top) = 0.0013. Its best genome
    is hit by 65 members and matches 0.13% of the cluster's bases.
  - Its 5 selected references span two phyla, yet it got tier `genus` and the name `Pseudomonadota.1_c`. It held 14% of
    all `_c` mass.
  - Step 9 has no absolute floor either: cluster.py's consensus is relative only (support ≥ 0.5 × max). So no existing
    quantity could be reused.
  - The lowest scores run without a gap: 0.0013, 0.0069, 0.0123, 0.0179, …
- **Floor.** A cluster whose best genome matches less than 1% of its bases (S(top) < 0.01) abstains with
  `score_below_floor`. No genome is built, and its pairs are reported as unassigned.
  - In the pilot this removes clusters 2 and 62. The 0.01 is a round number, not a tuned one.
- **Flags, not gates.**
  - `low_score`: S(top) < 0.1. In the pilot, 241 genomes and 4.3% of mass sit between 0.01 and 0.1.
  - `mixed_phyla`: the selected references span more than one NCBI phylum.
  - `top_reference_missing`: the top reference is absent from both genome caches but others remain. Tier and root still
    come from the top reference, which the built object will not contain.
  - `no_reference_in_caches`: no reference is cached, and the build is `failed`.
- **Columns.** `genomes.tsv` adds S_top, identity_top, coverage_top, n_phyla and n_families_ncbi, so a tier is never
  read without the share of the cluster it rests on.
- **Source caches.** Rule 8 named only `cache/genomes`. Source genomes are looked up there first, then in the shared
  BV-BRC cache `prFBA/bvbrc_cache/kbase_genome_cache` (refs.ensure_genome's order). Both are read-only, and nothing is
  fetched.
- **Build location.**
  - Genome objects go to `--build-dir`, outside the tracked tree: the objects are large and the source links are
    absolute paths.
  - Only tables are kept under `analysis/`.
  - A smoke build of 3 genomes comes before the full build.

## Amendment 2 (10:05 PM CST, Tue 2026-12-08): disclosure of the member weighting (no change to the rule)

- **What the rule does.** Rule 5 weighs every member by its own length. Contigs are all of step 8's clustered contigs,
  but read pairs are its uniform 1-in-9.531 sample.
- **What that means.** In a cluster holding both kinds, contigs count about 9.5 times more than the read mass beside
  them. The pilot keeps this: it is the literal score over the members step 8 clustered.
- **The sensitivity.** With read pairs scaled by 9.531, the pilot's reference sets change for 282 clusters (3.9% of
  mass) and tiers for 170 more (8.3%). RESULT.md reports this as a choice for Andrew.

## Amendment 3 (10:30 PM CST, Tue 2026-12-08): fetch missing references; non-pool clusters leave the scope

- **Missing references.** Andrew, about 10:05 PM CST: "if 165 failed because the involved genomes were not cached then
  just pull those genomes and complete the mapping".
  - The 623 references missing from both caches are fetched from BV-BRC with
    `build_synthetic_genomes.fetch_source_genome(gid, "fast")`: PATRIC annotation only, through `bvbrc_only`.
  - They go into a private cache, `mag_pipeline/runs/_cluster_pgenome/genome_cache/` (git-ignored), with
    `runs/_cluster_pgenome/fetch_missing.py`; each result is logged to `fetch_log.jsonl`.
  - `--extra-cache-dir` adds that cache to the read-only search, after the two shared caches. The shared caches are
    still not written.
  - Rule 8's "dropped, never fetched" is replaced by this. A reference the fetch cannot get is still dropped and
    recorded.
  - A build missing some references is now stored as `partial`, step 9's word, instead of `built`.
- **Scope.** taxfold amendment 6 folds `nonpool_only` clusters onto their non-pool MAG. They are no longer unfolded,
  so they produce no `_c` genome. Rule 1's scope is otherwise unchanged.
- **Nothing else changes.** No score, window, floor, flag or name rule changes.

## Amendment 4 (12:28 AM CST, Wed 2026-12-09): the genomes carry their genes' DNA

**Written after a 3-genome smoke build (12:06 AM) and after the full rebuild was queued (unit
`cluster-pgenome-dna-rebuild`, 12:07 AM, waiting on the sequence fetch); before any of the 2,234 genomes was rebuilt.**

- **Request.** Andrew, about 11 PM CST on 12-08: "yes, have the genomes carry their gene DNA, so that the probabilistic
  genomes are actual genomes too".
- **Rule 8 changes.** Its last bullet ("these carry no feature DNA") is replaced by this amendment.
  - The build takes `--gene-seqs-store DIR`. Before the merge, each source genome's features get `dna_sequence` and
    `protein_translation` from the store, matched by their `PATRIC_id` alias (`mag_pipeline/gene_seqs.py`, `patch`).
  - The builder, feature lists, functions, aliases and k/n probabilities are unchanged. So are the scores, selections,
    tiers, flags and names. The rebuild must reproduce the current pilot's `selection.json`, keys, iterativeIDs and
    feature counts exactly; RESULT.md reports the check.
- **The store.**
  - `python -m mag_pipeline.gene_seqs fetch`: per source genome, every PATRIC CDS row from BV-BRC (PATRIC annotation
    only) with its DNA and protein md5s, then the sequences from BV-BRC's `feature_sequence` by md5.
  - Every sequence must hash to the md5 it was asked for. A genome is stored whole or not at all.
  - The store is `mag_pipeline/runs/_cluster_pgenome/gene_seqs/` (git-ignored). The fetch list has 2,934 genomes: the
    2,922 references of the pilot's `_c` genomes, plus 12 step-1 references of R2A_B_H2O.v2's MAGs that are not among
    them, for a later MAG rebuild. The shared caches are not written.
  - The rebuild starts only when every reference is in the store (`run_dna_rebuild.sh` exits 3 otherwise).
- **What a built genome then holds.**
  - One feature per function (probabilistic gene) with probability k/n, as before.
  - Its DNA and protein are those of the first selected reference, in rank order, that carries the function. The genome
    is a composite: each gene is a real gene of one reference, but neighbouring genes can come from different
    references.
  - Each gene sits on a contig of its own (`num_contigs` = number of features), and `dna_size` = the summed gene
    lengths. There is no assembly object; the gene DNA is in the features.
  - A feature whose sequence is not in the store keeps empty DNA and is counted (`dna_share` in `genomes.tsv`).
  - `gc_content` is not recomputed. It stays the value the merge takes from the references' metadata. For cpg.0009 that
    is 54.4%, while its attached gene DNA is 56.2% GC (coding DNA, not a whole genome).
- **Outputs.** Tables go to `pilot_R2A_B_H2O_v2_nonpoolfold_dna/` and objects to the git-ignored build directory of the
  same name. The current pilot's files are kept.
- **Smoke build (cpg.0009, 0019, 0367).** Only the sequence fields, their lengths and md5s, contig lengths, `dna_size`
  and the genome md5 differ from the current objects. Every feature carries DNA. Objects are about 3 times larger
  (1.6 MB to 5.2 MB for cpg.0009).
- **Not in scope.** The step-1 MAG genomes and the step-7 genomes are built by `synth.py` and `fragments.py`, the
  pipeline owner's code. The same `gene_seqs.patch` would apply to them.
