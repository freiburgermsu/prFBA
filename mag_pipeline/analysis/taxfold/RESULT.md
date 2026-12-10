# Taxonomic fold: result on the R2A_B_H2O.v2 pilot

First run at 7:47 AM CST on Tue 2026-12-08 under RULE.md (declared at 11:15 PM CST on 12-07, before any outcome was computed). It took 30 s and peaked at 2.3 GB of memory on FM.

The numbers below are from the 7:55 AM CST rerun, which adds RULE.md amendment 1 (each target's lineage is cut to its step-1 tier). The amendment moved 4 sampled pairs: cluster.0027 is genus tier, so its share of one species-folded cluster now goes in at genus.

Command:
```bash
~/Documents/py_venv/bin/python -m mag_pipeline.taxfold --run-dir ~/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2 \
  --clusters-subdir clusters --lineages ~/Documents/prFBA/mag_pipeline/cache/refdb/lineages.tsv \
  --out-dir mag_pipeline/analysis/taxfold/pilot_R2A_B_H2O_v2
```

**Conditions of this run:**
- pre-V3 `clusters/`, because the pilot's pool was built on them; production pools `clusters_v3/`;
- step-6 reads from the CPU backend (1,438,571 LOW_IDENTITY pairs). Production carries GPU calls, with about 255k–550k
  more LOW_IDENTITY pairs per sample;
- step 8's 2,000,000-pair uniform draw from the 19,062,088-pair read pool, so every sampled pair counts 9.531.

## Checks

- **The pair partition closes.** Binned pairs (7,827,056) plus step 6's read rows (19,253,881) plus assembled pairs
  without rows (0) equal the sample's 27,080,937 raw pairs.
- **Binned pairs and step 6's read pool do not overlap.** The binned pairs share no pair with step 6's saved
  `recruit/reads/unbinned.mask.npy`, whose popcount equals the read rows.
- **The tests pass:** 12 in `tests/test_taxfold.py`.

## Answer 1: can the failed clusters be named? Mostly, at genus or family

Sampled read pairs of the in-scope clusters (too_small, FAILED_QC, NOT_ASSESSABLE): 317,129. Scaled up, they are about
3.02 M pairs, or 11.2% of the sample.

| what happened | sampled pairs | % of in-scope |
|---|---|---|
| folded at species | 38,934 | 12.3% |
| folded at genus | 20,400 | 6.4% |
| folded at family | 39,833 | 12.6% |
| **folded, total** | **99,167** | **31.3%** |
| named, but the taxon matches only MAGs outside the pool | 79,659 | 25.1% |
| named, but no MAG of the sample shares the taxon | 69,771 | 22.0% |
| TOP reference has no GTDB lineage in REFDB | 68,532 | 21.6% |
| cluster tier below family | 0 | 0% |

- **Outside the pool:** 54,161 of the 79,659 pairs are *Pelagibacter*. Its MAGs, Bin.025 and Bin.049, failed the pool QC.
- **No MAG of that taxon:** the largest unmatched groups are HIMB59 (14,835 pairs), RS24/JAHEGN01, BM103, RS62
  (Burkholderiaceae), *Marinisoma* and *Poseidonia*. These are organisms the sample has no MAG for.
- **Never in scope:** pairs without a usable REFDB hit. no_hit is 58.9% of the sample and uninformative 0.3%.
- **Pool MAGs that cannot receive any fold:** concoct.bin.090, metabat2.bin.045 and metabat2.bin.050 have no step-1
  reference, so they have no taxonomy to match. Their own pairs are 3.7% of the sample.

## Answer 2: what the fold does to the pool MAGs

Pairs, with shares of the sample's 27.08 M raw pairs:

| target | GTDB genus | own pairs | + species | + genus | + family | fold / own | own share → total share |
|---|---|---|---|---|---|---|---|
| maxbin2.Bin.015 | Marinobacterium_E | 3,522,497 | 364,524 | 15,905 | 1,150 | 0.108 | 13.01% → 14.42% |
| maxbin2.Bin.036 | HIMB11 | 304,877 | 0 | 5,890 | 246,177 | 0.827 | 1.13% → 2.06% |
| metabat2.bin.043 | MAG-120531 | 43,447 | 0 | 31,052 | 80,957 | 2.578 | 0.16% → 0.57% |
| maxbin2.Bin.017 | Actinomarina | 231,005 | 276 | 70,940 | 0 | 0.308 | 0.85% → 1.12% |
| metabat2.bin.016 | D2472 | 133,134 | 0 | 11,571 | 39,487 | 0.384 | 0.49% → 0.68% |
| maxbin2.Bin.054_sub | BACL14 | 97,257 | 6,281 | 29,461 | 133 | 0.369 | 0.36% → 0.49% |
| metabat2.bin.004 | UBA3439 | 81,956 | 0 | 16,718 | 1,592 | 0.223 | 0.30% → 0.37% |
| maxbin2.Bin.027 | JALRJW01 | 315,066 | 0 | 5,928 | 10,151 | 0.051 | 1.16% → 1.22% |
| metabat2.bin.028 | HIMB30 | 156,594 | 0 | 6,920 | 0 | 0.044 | 0.58% → 0.60% |
| cluster.0027 (pooled, genus tier) | Marinobacterium_E | 11,056 | 0 | 50 | 4 | 0.005 | 0.04% → 0.04% |
| **10 targets** | | **4,896,889** | | | | | **18.08% → 21.57%** |

The fold moves 945,165 pairs, 3.49% of the sample.

## What the folded pairs are

Step 6's verdict on the same pairs, and step 8's identity to the cluster's best reference:

| fold rank | sampled pairs | step-6 MAG: the same target / a non-pool MAG / none named | step-6 status (LOW_IDENTITY / UNCLASSIFIED / DECOY) | median best identity (step 8) |
|---|---|---|---|---|
| species | 38,934 | 93.7 / 0.0 / 6.2% | 93.9 / 6.0 / 0.1% | 0.976 |
| genus | 20,400 | 7.4 / 2.2 / 90.3% | 78.0 / 10.5 / 11.1% | 0.963 |
| family | 39,833 | 0.1 / 3.3 / 96.6% | 22.9 / 70.3 / 6.6% | 0.956 |

No folded pair was called by step 6 to another pool MAG. "None named" means step 6 named no MAG: a call capped above species, an unclassified pair, or a decoy reference.

- **The species fold re-credits the pairs step 6 turned down.**
  - 93.7% of the species-folded pairs were step-6 LOW_IDENTITY calls to the very MAG they are folded to. Their step-6
    identities are 0.945 / 0.980 / 0.993 (10th / 50th / 90th percentile), below step 6's 0.995 cut-off for crediting a
    read to a MAG's species leaf.
  - Almost all of it (364,524 pairs) goes to Bin.015.
  - It is the same question as crediting step-8 hits on a MAG's probabilistic-genome reference. Andrew asked for that on
    12-08 for steps 6–9, and it has been handed to the mag_pipeline session.
  - The expected cost is false credit. On the CAN Illumina leave-one-out, nucleotide credit at a 0.95 cut-off gave 19.4%
    false species-leaf credit, against 3.2% at 0.995.
- **The genus fold is mostly congeners that step 6 placed only above species.** 78% of these pairs were LOW_IDENTITY
  in step 6, but 90.3% carry no MAG name, only 7.4% name the target and 2.2% name a non-pool MAG.
- **The family fold is mostly sequence step 6 could not place at all** (70% UNCLASSIFIED). It is family-level clade mass,
  not the MAG's organism. Two MAGs take most of it, relative to their own pairs:
  - metabat2.bin.043 (Flavobacteriaceae) grows 2.9-fold from the family fold alone, and 3.6-fold with the genus fold;
  - Bin.036 (Rhodobacteraceae) grows 1.8-fold; its own reference is genus tier, at ANI 0.864.
- **A finer match to a MAG outside the pool rarely competes.** The rule lets a pool target take a cluster at genus or
  family even when a non-pool MAG matches it more finely. That happened to 2,413 of the 60,233 genus- and
  family-folded sampled pairs (4.0%):
  - 1,412 went to Bin.036 at family, while Bin.060 (*Planktomarina*, not in the pool) matches at species or genus;
  - 1,001 went to metabat2.bin.043 at family, while Bin.066_sub matches at genus.
  Blocking those would lower the two MAGs' family folds by about 13k and 10k pairs. It does not change the reading.

## Superseded in part (12-08, about 10:20 AM CST)

Andrew chose two-tier step-6 read credit to the MAGs' probabilistic genomes: P at t_P and L at t_L ≤ identity < t_P,
counted separately; the design is in `analysis/read_credit_tiers/README.md`. Pairs in either tier leave step 8's pool.

- **The species fold below is largely what tier L will credit.** Do not use it.
- **taxfold's remaining role** is to fold only the pairs in neither tier, rerun on a pool built after the tiers
  (RULE.md amendment 2).
- **The genus and family findings stand:** clade mass, mostly pairs step 6 named no MAG for.
- **Pending rerun.**
  - t_P = 0.98 and t_L = 0.96 were adopted at about 7:35 PM CST.
  - taxfold now drops sampled pairs that the rewritten step-6 tables credit (RULE.md amendment 4; 14 tests).
  - R2A_B_H2O.v2 is not in the rewrite set. The real rerun is on a production run (`<S>.combined_031`) once its step 8
    exists.
  - The numbers above are from the pre-tier tables.
- **Preview: an emulation of the tiers, approximate and post hoc.**
  - A pilot pair counts as promoted if step 6 called it LOW_IDENTITY to one of its target MAGs (`mag` set, `plan.json`
    targets) at identity ≥ 0.96. Of those, the pairs at ≥ 0.98 would be P.
  - The mag_pipeline rule also checks tied genomes in the raw calls, so its counts will differ a little.

  | fold rank | sampled pairs | would be P or L (P) | still folded |
  |---|---|---|---|
  | species | 38,934 | 30,367 (21,756) | 8,567 (22%) |
  | genus | 20,400 | 1,406 (1,079) | 18,994 (93%) |
  | family | 39,833 | 942 (737) | 38,891 (98%) |
  | not folded: matches only a non-pool MAG | 79,659 | 28,395 (17,901) | 51,264 |

  - **Total:** the fold would fall from 3.49% to about 2.34% of the sample (66,452 sampled pairs).
  - **What remains is mostly clade mass.** In sampled pairs:
    - Bin.036 family 25,083;
    - bin.043 family 8,300;
    - Bin.015 species 8,261;
    - Bin.017 genus 7,333.

## Pilot rerun with the production tier table excluded (12-08, 9:08 PM CST)

The emulation above was checked with the real rewritten table.
- `--exclude-credited-from runs/salterns_all/R2A_B_H2O.combined_031/recruit/read_assignments.parquet` drops every
  sampled pair that the production table credits (P, L or RECRUITED). The two runs share raw pair ordinals: both have
  27,080,937 pairs.
- 57,078 sampled pairs left the fold this way.
- Output: `pilot_R2A_B_H2O_v2_tierexcl/`. It is still R2A_B_H2O.v2's pre-V3 pool, so it is a preview, not the rerun.

| fold rank | sampled pairs, pre-tier | with the tier table excluded |
|---|---:|---:|
| species | 38,934 | 8,755 |
| genus | 20,400 | 19,045 |
| family | 39,833 | 39,018 |
| not folded: nonpool_only | 79,659 | 55,231 |
| not folded: no_match | 69,771 | 69,720 |
| not folded: no_gtdb_lineage | 68,532 | 68,284 |

- **The fold falls to 2.35% of the sample.** The emulation predicted about 2.34%.
- **Caveat:** `targets_own` (18.08%) still counts the v2 table's own RECRUITED pairs. The production table credits
  more, so the targets' own share there is larger.
- **What happens to the unfolded clusters.** They are the scope of the `_c` cluster genomes
  (`analysis/cluster_pgenome/`, Andrew's 12-08 request).

## Non-pool fold (amendment 6, 10:08 PM CST 12-08)

Andrew chose to fold `nonpool_only` clusters onto their MAG rather than keep them separate. The MAG is one that failed
the pool QC. Pilot rerun: `pilot_R2A_B_H2O_v2_nonpoolfold/`, with the production tier table excluded as in the section
above.

- **Pool fold.** Unchanged: 2.35% of the sample (8,755 / 19,045 / 39,018 sampled pairs at species, genus and family).
  Pool targets always come first.
- **Non-pool fold.** 526,409 pairs (1.94% of the sample) go onto 10 of the 13 non-pool MAGs: 28,082 / 13,513 / 13,636
  sampled pairs at species, genus and family.
- **Non-pool MAGs.**
  - Their own pairs are 1.73M (6.4% of the sample). With the fold they reach 8.3%.
  - The two SAR11 MAGs gain the most:

    | MAG | genus | own pairs | folded | fold / own |
    |---|---|---:|---:|---:|
    | maxbin2.Bin.049 | Pelagibacter | 470,299 | 206,793 | 0.44 |
    | maxbin2.Bin.025 | Pelagibacter | 550,353 | 205,015 | 0.37 |
    | metabat2.bin.023_sub | UBA10364 | 98,683 | 28,286 | 0.29 |
    | maxbin2.Bin.028 | Casp-actino5 | 16,483 | 26,430 | 1.60 |
    | maxbin2.Bin.055 | Marisalimonas | 48,585 | 24,504 | 0.50 |

  - Bin.028 more than doubles, almost all at genus level.
- **Still unfolded.** `no_gtdb_lineage` 68,284 and `no_match` 69,720 sampled pairs. These are the `_c` scope.
- **Why "next best MAG" was read as the non-pool MAG.**
  - For 94.7% of this mass no QC-passed MAG's reference is hit by any member.
  - The nearest QC-passed MAG shares only a class, order or phylum, or nothing (RULE.md amendment 6).
- **Open.** This mass belongs to MAGs outside the community pool. Whether non-pool MAGs enter the community models is
  separate.

## Recommendation (as written before the decision)

- **Keep the fold as separate columns, as targets.tsv does.** Do not replace the MAG abundance with the total.
- **Species fold:** use it only if Andrew accepts crediting relatives at 0.95–0.995 identity. Doing so reverses step 6's
  0.995 rule for these pairs.
- **Genus and family folds:** report them as clade mass that the pool represents through one MAG. Adding them to a MAG's
  abundance inflates small MAGs by up to 3.6-fold with organisms that are not the MAG's.
- **Do not credit the same pairs twice.** Under the steps 6–9 request (mag_pipeline
  `analysis/probabilistic_genome_hits/README.md`), a step-6 reference-level credit (option B) or a steps 8–9 credit
  (option C) would credit the same pairs as this species fold. Choose one. If B is chosen, its pairs leave step 8's pool
  before taxfold runs.
- **Before wiring this as a stage:**
  - rerun on a `clusters_v3` pool once production step 8 exists;
  - rerun with GPU step-6 calls, which will enlarge the species fold. `summary.json` `step6_reads` records the read
    settings; recruit/summary.json does not name the backend, and the pilot's reads are CPU (recruit.py);
  - decide whether the 13 non-pool MAGs should be targets. *Pelagibacter* alone is 54,161 sampled pairs.

## Files

| file | what |
|---|---|
| `../../taxfold.py` | the fold (read only on the run, campaign and cache) |
| `../../tests/test_taxfold.py` | 15 tests |
| `RULE.md` | the rule, declared before this result |
| `pilot_R2A_B_H2O_v2/targets.tsv` | per target: own (binned, credited), fold by rank, totals, shares, same-MAG LOW_IDENTITY |
| `pilot_R2A_B_H2O_v2/clusters.tsv` | per in-scope cluster: TOP, GTDB lineage, tier, pairs, fold rank, targets or reason |
| `pilot_R2A_B_H2O_v2/clade_mass.tsv` | unfolded mass by reason and GTDB family/genus |
| `pilot_R2A_B_H2O_v2/summary.json` | totals, checks, scale, inputs (sha256) and code provenance |
| `pilot_R2A_B_H2O_v2_tierexcl/` | the same tables, with the production tier table's credited pairs excluded (amendment 5) |
| `pilot_R2A_B_H2O_v2_nonpoolfold/` | as `_tierexcl`, plus the non-pool fold (amendment 6; current); `clusters.tsv` adds `fold_kind` |
