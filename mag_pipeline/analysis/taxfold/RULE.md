# Taxonomic fold of the clusters that do not become pool genomes: the rule

Written at 11:15 PM CST on Mon 2026-12-07, before any fold outcome was computed. RESULT.md reports what the rule gives.

## Question

Andrew, 2026-12-07: "for the read/contig clusters that fail to form MAGs, can they still be taxonomically identified? if
so, fold the abundances to MAGs of that taxonomy."

## What was looked at before this rule was written

No fold, match or per-MAG count was computed. Only the inputs were inspected, on the pilot run `runs/R2A_B_H2O.v2`:

- **Step 8's sampled read pairs, by the outcome of their cluster** (`clusters/fragment_clusters.parquet` × `clusters/clusters.tsv` × `pool/cluster_qc.tsv`):

  | cluster outcome | clusters | sampled read pairs |
  |---|---|---|
  | FAILED_QC | 1,141 | 262,743 |
  | NOT_ASSESSABLE | 1,181 | 47,508 |
  | too_small | 984 | 6,878 |
  | POOLED_MQ (cluster.0027) | 1 | 1,160 |
  | not clustered: no_hit / uninformative | - | 1,673,084 / 8,627 |

- **One outcome-adjacent measurement came before the rule (disclosed 12-08).** On 12-07, before RULE.md, I measured
  that 61,466 of the 73,506 pairs in `same_references_as` clusters are step-6 LOW_IDENTITY calls to that same MAG
  (median identity 0.98). I sent that to the mag_pipeline session. It bears on the species rank of the fold.
- **Lineage coverage in `cache/refdb/lineages.tsv`:**
  - All 22 step-1 references of the MAGs have a GTDB r226 lineage (`gtdb_*` columns). Only 5 of the 22 have an NCBI genus.
  - The cluster's first consensus reference has a GTDB lineage for 78.4% of the in-scope sampled pairs. It has an NCBI
    genus for only 31.4%.
  - So the fold uses the GTDB namespace only. This replaces the NCBI namespace announced to the mag_pipeline session
    earlier on 12-07.

## Rule

1. **Unit: read pairs.**
   - Step 8 draws its read-pair fragments uniformly at random from the read pool (`rng.choice` without replacement, seed
     1729, cluster.py).
   - So each sampled pair stands for `n_pool_before_cap / n_pool` pool pairs: 19,062,088 / 2,000,000 = 9.531 on the pilot.
   - Contig fragments carry no pair count and are not folded. Their pairs are already in the read pool (an assembled pair
     on unbinned contigs only is a pool pair), so folding contigs too would count those pairs twice. Contigs are reported
     in bp only.
2. **Scope.**
   - Folded: sampled pairs with fragment status `clustered` whose cluster is `too_small` (clusters.tsv), or whose pool
     outcome is `FAILED_QC` or `NOT_ASSESSABLE` (cluster_qc.tsv).
   - A POOLED cluster's pairs are that cluster genome's own pairs.
   - `no_hit` and `uninformative` pairs are reported, never folded.
3. **A cluster's taxonomy** is the GTDB lineage (`gtdb_Family`, `gtdb_Genus`, `gtdb_Species`) of its first consensus
   reference (`top_gids[0]`, "TOP").
   - GTDB names are used as written; placeholder taxa such as `UBA10364` are valid names.
   - An empty name never matches.
   - Simulation label accuracy of TOP over read pairs, with no abundance filter (coarse_tax D, held-out FULL, panel
     lineages): genus 0.756, family 0.836. The per-pair best hit scored about the same (genus 0.757, family 0.848).
4. **The cluster tier caps the rank** (tier = the members' mean identity to TOP: species ≥ 0.95, genus ≥ 0.85, family ≥ 0.80).

   | tier | ranks allowed |
   |---|---|
   | species | species, genus, family |
   | genus | genus, family |
   | family | family |
   | below | none |

   cluster_sim has not certified the tiers, and the fold inherits that.
5. **Targets are the pool members** (`pool/manifest.json`):
   - a pool MAG's references are its step-1 references (`final/selection.json`, decisions with disposition `selected`);
   - a pooled cluster genome's references are its `built_refs` (cluster_qc.tsv);
   - a target matches at a rank when any of its references has TOP's GTDB name at that rank.

   Never targets:
   - pool MAGs without a step-1 reference (step-1 abstained); their number is reported;
   - MAGs outside the pool. Mass that would match only a non-pool MAG is reported in its own diagnostic column.
6. **Assignment.**
   - For each in-scope cluster, take the finest allowed rank (species, then genus, then family) at which at least one
     target matches.
   - The cluster's scaled pairs go to the targets that match at that rank, split in proportion to their own pairs.
   - If no target matches at an allowed rank, or TOP has no GTDB lineage, the mass is not folded. It stays as clade mass,
     keyed by TOP's GTDB family and genus, or by `no_gtdb_lineage`.
7. **A target's own pairs.**
   - For a MAG: binned pairs plus credited step-6 pairs.
     - Binned pairs are raw pairs outside the campaign's unassembled mask with at least one `assembly.mappings.parquet` row
       on a contig of `final/membership.tsv` (`original_contig`). This is the complement that `recruit.unbinned_pair_mask`
       uses.
     - Each binned pair goes to the MAG of its highest-scoring row on binned contigs. Ties between MAGs are split equally.
     - Credited pairs are `recruit/read_assignments.parquet` rows with status in `CREDITED` (`RECRUITED`,
       `CLUSTER_CREDIT`), counted to their `mag`.
   - For a pooled cluster genome: its sampled pairs × the scale factor.
8. **Output.**
   - Per target: own, fold_species, fold_genus, fold_family and total, in pairs and as shares of the sample's raw pairs
     (`unassembled.json` `pairs`). The base abundance is never overwritten.
   - The unfolded remainder by reason, in this order:
     1. out of scope (no_hit, uninformative);
     2. no GTDB lineage;
     3. tier below;
     4. matches only a non-pool MAG;
     5. no match.
   - Diagnostic: the share of folded pairs that step 6 called `LOW_IDENTITY` to the very target they were folded to
     (`read_assignments.mag`). These are relatives of the MAG's organism below step 6's identity cut-off.
9. **Recorded with the result:**
   - the clusters subdirectory used. The pilot's pool (12-05 11:23 PM CST) was built on the pre-V3 `clusters/`, so its
     outcomes belong to those clusters. Production pools `clusters_v3/`, where merging absorbs some small clusters;
     `--clusters-subdir` selects which;
   - the step-6 read backend. The pilot's is CPU (1,438,571 LOW_IDENTITY pairs). All 39 production salterns runs carry
     GPU calls, which add about 255k–550k LOW_IDENTITY pairs per sample (analysis/decision2/RESULT.md);
   - the code and input hashes.

## Expected error, stated in advance

- Folding at the species rank credits relatives as the MAG.
- On the CAN Illumina leave-one-out, nucleotide credit at a 0.95 cut-off gave 19.4% false species-leaf credit, against
  3.2% at 0.995 (kaiju_read_recruitment/NUCLEOTIDE_LCA.md).
- At the genus and family ranks, the folded mass belongs to the MAG's clade, not to its organism.
- RESULT.md reports per-target fold columns by rank so these can be read apart.

## Amendments after the first result (2026-12-08)

Each amendment is labelled post hoc. RESULT.md says which run includes which.

1. **A target's lineage is cut to its step-1 tier,** as recruit.py does for MAG lineages:
   - a genus-tier reference is another species, so its species name never matches;
   - a family-tier reference keeps only its family.

   This was missing from rule 5. It moved 4 of 99,167 folded sampled pairs: cluster.0027 is genus tier. Rerun at 7:55 AM
   CST.
2. **No double credit with a steps 6–9 change.** This was asked by the mag_pipeline session; Andrew's 12-08 request is
   in `analysis/probabilistic_genome_hits/README.md`. A step-6 reference-level read credit (option B) or a steps 8–9
   credit (option C) would credit the same pairs as this fold's species rank. Only one of them may run. If B runs, its
   pairs leave step 8's pool before taxfold.
   **Decided:** Andrew chose B with two tiers at about 10:20 AM CST on 12-08; the mag_pipeline session relayed it, and
   the design is in `analysis/read_credit_tiers/README.md`.
   - P: identity ≥ t_P in MAG m's group.
   - L: t_L ≤ identity < t_P.
   - Both are counted separately, and both leave step 8's pool.
   - taxfold therefore folds only pairs in neither tier.
   - The pilot pool predates the tiers, so its species fold (93.7% step-6 LOW_IDENTITY to the same MAG) largely
     overlaps tier L and is superseded by it.
   - Rerun taxfold on a pool built after the tiers. Until then, do not use the pilot's fold columns as abundance.
3. **Measured after the result, not part of the rule:** how often a finer match to a non-pool MAG competes with a
   genus or family fold. It did so for 4.0% of the genus- and family-folded pairs (RESULT.md). The rule is unchanged.
4. **The tiers' cut-offs and the guard in code.**
   - Andrew adopted t_P = 0.98 and t_L = 0.96 at about 7:35 PM CST on 12-08 (`analysis/read_credit_tiers/README.md`
     §10).
   - The rewritten step-6 tables give a tiered pair status RECRUITED with column credit_tier (P or L).
   - taxfold reads the current read_assignments and drops every sampled step-8 pair whose status is now credited
     (RECRUITED or CLUSTER_CREDIT) before counting cluster pairs. Those pairs count only as the MAG's own credited
     pairs.
   - summary.json records the number dropped (`sampled_pairs_now_credited_not_folded`) and the credit_tier counts.
   - On a step-8 pool built after the rewrite the number is 0.
   - Correction, same evening: the rewrite covers the 39 production runs (`runs/salterns_all/<S>.combined_031`), not
     R2A_B_H2O.v2. The pilot's table keeps its pre-tier statuses, so the guard drops nothing there.
   - The fold under the tiers therefore needs production step 8 (`clusters_v3`) on a rewritten run. That step is held
     until the tiers are in.


## Amendment 5 (option coded about 9:05 PM, before the 9:08 PM rerun; this note written 9:32 PM CST, Tue 2026-12-08): excluding another table's credited pairs

- **Purpose.** This previews the post-tier fold on a run whose own step-6 table was not rewritten.
- **The option.** `--exclude-credited-from <read_assignments.parquet>` also drops the sampled pairs credited in that
  table, in either tier.
- **Why it is safe.** The ordinals must be the same reads' raw pair ordinals. R2A_B_H2O.v2 and
  R2A_B_H2O.combined_031 both index the sample's 27,080,937 pairs.
- **What it changes.** Only which pairs are folded. `targets_own` still reads the run's own table.

## Amendment 6 (10:25 PM CST, Tue 2026-12-08): fold non-pool-only clusters onto the non-pool MAG

- **Decision.** Andrew, about 10:05 PM CST: "yes, better to fold into the next best MAG if not QC passed then to be
  separate". He was answering whether `nonpool_only` clusters should fold onto the non-pool MAGs or stay separate `_c`
  genomes.
- **Rule.**
  - A cluster that matches no pool target at an allowed rank, but matches a non-pool MAG (a final MAG that failed the
    pool QC, with a step-1 reference), folds onto that MAG, at the finest matching rank, with `fold_kind` `nonpool`.
  - Mass is split as before: by the matched MAGs' own pairs (binned plus credited).
  - Pool targets always come first. A cluster matching a pool target never folds onto a non-pool MAG.
  - The same tier caps apply as for pool targets.
- **Outputs.**
  - Non-pool MAGs get rows in `targets.tsv` (kind `mag:nonpool (failed pool QC)`).
  - `summary.json` gives the pool and non-pool folds separately: `folded_sampled_by_kind_and_rank`,
    `pairs.folded_onto_nonpool_mags`.
  - `targets_own`, `folded` and the target shares still count pool targets only.
  - `--no-nonpool-fold` reproduces the earlier behaviour.
- **Why the non-pool MAG and not a QC-passed one.** Checked before this amendment on the tier-excluded pilot (read only):
  - For 94.7% of the non-pool-only mass, no QC-passed target's reference is hit by a single member, so the
    length-weighted score is 0.
  - The taxonomically nearest QC-passed target shares at most a class (66% of the mass), an order (4%), a phylum (7%)
    or nothing (23%). For example, the SAR11 clusters' nearest QC-passed MAG is a Rhodobacteraceae at class level.
  - The non-pool MAG is the same species, genus or family. So "next best MAG" is read as the best-matching MAG
    regardless of QC, after the QC-passed ones.
- **Note for use downstream.** Mass folded onto a non-pool MAG belongs to a MAG outside the community pool. Whether
  non-pool MAGs enter the community models is a separate question.
