# Hitting reads and contigs against the MAGs' probabilistic genomes (steps 6–9): what is true now, and the options

Written 2026-12-08, ~7:50 AM CST.
Nothing is implemented yet: the choice below is Andrew's.

**The request.** Andrew, 2026-12-08 ~12:10 AM CST, relayed by the prFBA Kaiju session: "also, ensure that the reads/contigs are hit against the probabilistic genomes of MAGs instead of just the MAG contigs themselves in steps 6-9".

## What is true now

* **No DNA in the probabilistic genome.** A MAG's probabilistic genome holds no sequence. Its nucleotide stand-in is its selected references' contigs (DESIGN §3 item 7). With n = 1 reference per MAG, that is one genome.
* **Step 6 already searches the references.** The DB holds the MAG contigs plus each MAG's reference, grouped with that MAG, so a hit on either lands in the MAG's group (DESIGN §7).
  * A reference credits its MAG only if it passes the grouping rule: skani ANI ≥ 95 and AF_query ≥ 50, and it is not another MAG's reference. On the pilot (R2A_B_H2O.v2), 17 of 22 references pass. The other 5 are decoys: two genus-tier, one with AF 46.7, one IDENTITY_CONFLICT, one MINORITY_ANCHOR.
  * **Contigs** are credited through the MAG's group at identity ≥ 0.95 and aligned fraction ≥ 0.50. So contigs are already hit against the probabilistic genome's DNA.
  * **Reads** are credited only on a species-leaf call, t_species **0.995**. That identity cut, not the target set, is what keeps reads off the probabilistic genome.
* **Step 7** gives long leftover fragments genomes of their own. No MAG target is involved.
* **Steps 8–9** map the pool against REFDB, which holds every MAG reference but no MAG contigs.
  * A cluster whose top hits are a MAG's reference is flagged `on_mag_reference` / `same_references_as` (DESIGN §9.1). It is never credited to the MAG.
  * Pilot: 61,466 of the 73,506 pairs in `same_references_as` clusters are step 6's LOW_IDENTITY calls to that same MAG (Kaiju session's measurement).
* **MAGs with no reference.** Step 1 abstained for 491 of the 1,394 iteration-0 salterns MAGs. They have no reference and so no probabilistic-genome DNA. The request cannot apply to them.

## How much it would move (37 of 39 salterns runs, GPU read calls, 2026-12-08)

LOW_IDENTITY pairs that step 6 called to a MAG, split by the raw call's best genome (`split_lowid_all.py`, `lowid_split_by_best_genome.tsv`). The two sources were `read_assignments.parquet` and the classifier's `reads_all.reads.tsv.gz`.

| | ≥ 0.95 | ≥ 0.98 |
|---|---|---|
| RECRUITED now (species leaf, ≥ 0.995) | 3,845,654 | |
| best hit = the MAG's own reference (the probabilistic genome's DNA) | **7,398,555** | 5,002,389 |
| best hit = the MAG's own contigs (rejected on identity alone) | 776,096 | 114,211 |
| best hit = any other genome | 0 | 0 |

* **Reach of the request:** crediting the MAG's own reference at ≥ 0.95 would nearly triple MAG read credit (3.85 M → 11.24 M pairs). At ≥ 0.98 it would roughly double it (→ 8.85 M).
* **It varies by sample.**
  * R2A_A_H2O: 884k credited now; 2.71 M more at ≥ 0.95, nearly all on the reference.
  * R1_A_H2O: 29.6k now; 81k more on the reference, while 530k best-hit the MAG's own contigs below 0.995 and are not touched by the request.
* **Why not a flat floor.** R1_A_H2O has 611k pairs at ≥ 0.95 and 57k at ≥ 0.98. R2A_A_H2O has 2.72 M at ≥ 0.95 and 2.03 M at ≥ 0.98.

## What lowering the read cut costs (existing evidence)

Illumina leave-one-MAG-out on CAN_2 (`kaiju_read_recruitment/UNASSEMBLED_READS.md` §4). The 136,351 reads of the removed MAGs (150 bp; `classify --preset sr --min-block 50 --cov-min 0.8`) are classified, and the share credited to another MAG's leaf is the false credit:

| t_species | false credit, pooled | own reads at the right leaf |
|---|---|---|
| 0.95 | 19.4% (6.3% without one near-conspecific MAG) | 84.3% |
| 0.985 | 8.9% | 68.5% |
| 0.995 (in force) | 3.2% (set A 4.8%, set B 0.2%) | 49.3% |

* **Only the false-credit column tests anything.** The recall column is circular: its truth labels are the MAG-only nucleotide calls.
* **The Phred-aware gate** (t_deficit 0.005) gives 3.6% false credit at 52.1% recall.
* **Concentration.** One *Competibacter* trio at 97.5% ANI (CAN_2_bin.85) holds 44,387 of the reads.
* **Grouped catalogue.** A rerun with that trio merged into one species group (branch species-groups) exists for nanopore only. There, the 5% rule picks 0.96. Illumina has not been rerun on the grouped DB.

* **0.995 is costly.** It keeps false credit under 5% at the cost of about half of a MAG's own reads.
* **A lower floor costs precision.** It recovers own reads but also credits relatives the MAG does not contain: a strain or congener in the community, absent from the DB, that lands on the MAG's reference.
* **The evidence is not from this habitat.** CAN_2 is one of EmilyKin's CAN samples (sludge lineages such as *Competibacter*), not salterns.

## Options

* **(A) Keep the current rule.** Report the reference-level pairs beside RECRUITED, uncredited.
* **(B) Recommended: a separate reference-level read credit in step 6.**
  * **Which pairs:** those whose call lands in MAG m's group (m's own reference, or m's contigs) with identity in [floor, 0.995).
  * **Separate:** credited in their own column. RECRUITED and the 0.995 species credit are unchanged.
  * **Floor:** pre-declared. 0.985 is the measured middle point: 8.9% false credit, 68.5% own recall.
  * **Cost:** computed from the stored parquet and raw calls, with no reclassification. Nothing in `cluster.py` or `fragsearch.py` changes, so the step-8 calibration stays bound.
  * **Pool:** these pairs leave step 8's pool.
  * **Check first:** a salterns-specific check of the floor, before production.
* **(C) Credit in steps 8–9.** Treat a `same_references_as` / `on_mag_reference` cluster as credit to the MAG, after clustering, without editing cluster.py.
  * Most of those pairs are the same LOW_IDENTITY pairs as in (B).
  * The Kaiju session's taxfold species rank does the same thing.
  * Choose (B) or (C) or taxfold's species fold, not two of them, or the same pairs are credited twice.
* **Not recommended:**
  * Letting the 5 decoy references credit their MAG. They are other species or genera, or conflicts.
  * A wider probabilistic genome (n > 1 references). That is a step-1 change for every sample, and a separate decision.

## Couplings

* **Step 8's pool.** Andrew's "all uncredited reads" (12-06) depends on this answer. Step 8 production on the salterns runs waits until he decides; nothing running now is affected.
* **taxfold** (Kaiju session, branch `taxfold`; its RULE.md now says: B, C or its species fold, only one; if B runs, B's pairs leave step 8's pool before taxfold). It must fold only what step 6 left uncredited under the rule chosen here.
  * Its pilot on R2A_B_H2O (as of 12-08 ~7:55 AM CST; that session's RESULT.md, not yet committed) moves 3.49% of the sample's pairs: its 10 targets go from 18.1% to 21.6% of the sample.
  * 93.7% of the species-folded pairs are step 6's LOW_IDENTITY calls to the same MAG, the pairs (B) would credit.
  * The genus and family folds are clade mass: 90–97% of those pairs had no MAG named in step 6. They inflate bin.043 3.6-fold and Bin.036 1.8-fold.
