# Step 7 at minimap2 -N 1000: pilot (written 2026-12-10 ~12:55 AM CST, before any comparison output)

**Request.** Andrew, 2026-12-10 ~12:30 AM CST: "i think the 1000 cap should go to step 7 alignments as well, but
perform a pilot test there to be certain". Step 8 moved to -N 1000 the same night (cluster.STEP8_N_CAP).

**What changes.** Step 7's E1 engine maps fragments of the E1 length band with minimap2 -x map-ont -c -N 50 -p 0.5
(fragsearch.PRODUCTION_MM_EXTRA) against REFDB. A fragment with at least 50 secondary rows (cluster.py's cap
definition) may have lost hits, so its selection (fragsearch.select_fragment) can change at -N 1000. E2 (skani) is
not affected.

**Pilot.**
* **Data.** R2A_B_H2O.v2, read-only. Its fragments/e1/hits.paf.gz (-N 50) is the reference. The same 34,368 E1
  queries (fragments/queries_e1.fa) are mapped against the same 12,424 targets (fragments/e1/targets.tsv) at
  -N 1000, all else equal (pilot.py map, into /mnt/hot/step7_ncap_pilot).
* **Comparison.** fragments.select_e1 with FRAGMENT_KNOBS on both PAFs, refdb.lineage read-only (pilot.py
  compare). Per fragment: resolved or not, tier, selected reference set (the genome key).

**Strata.** Every result is reported separately for:
* **capped:** at least 50 secondary rows in the -N 50 PAF;
* **uncapped:** the control.

Hit genomes whose lineage is missing from the lineage table are counted per PAF. So are the changes that involve
them.

**Adoption criterion (declared before the output).** Adopt -N 1000 for step 7 only when all three hold:
1. **Control.** At least 99.5% of uncapped fragments keep the same outcome: resolution, tier and reference set.
   If not, the comparison is confounded and goes back to Andrew.
2. **Lineages.** Missing-lineage genomes are involved in at most 5% of the changed fragments.
3. **Resolution.** Fragments losing resolution do not outnumber those gaining it by more than 1% of E1 fragments.

A pass is adopted and reported. Any failure, or a result within 20% of a bound, goes back to Andrew.

**What the pilot cannot show.** It measures change, not correctness: there is no truth label. The length study's
floor L* was measured at -N 50 (its production emulation, emulate_mm_filter with best_n 50). Whether the stored
permissive study hits can be re-scored with best_n 1000, giving truth-labelled accuracy, is checked separately.

## Result (2026-12-10, 1:02 AM CST): PASS, adopted

`results/pilot_compare.json`. Of the 34,368 E1 fragments:
* **368 reached the -N 50 cap.** These are the capped stratum: at least 50 secondary rows.
* **Control.** Every one of the 34,000 uncapped fragments kept its outcome (7,701 same, 26,299 unresolved both).
* **Capped.** 366 of the 368 kept their outcome (176 same, 190 unresolved both). Two changed:
  * NODE_23427 (1,835 bp) went from unresolved to the family tier;
  * NODE_34610 (1,404 bp) stayed at the genus tier but changed its reference set from 1 genome to 2.
* **Lineages.** No hit genome in either PAF lacks a lineage, so no change involves one.
* **Resolution.** Lost minus gained is -1.

| | -N 50 | -N 1000 |
|---|---:|---:|
| resolved fragments | 7,878 | 7,879 |
| genome keys | 485 | 485 |
| hit genomes | 6,170 | 8,089 |
| wall time | 1,203 s | 1,245 s |
| CPU | 2,590 s | 2,638 s |
| peak RSS | 33.3 GB | 28.9 GB |

The two runs were made on different days (2026-12-04 and 2026-12-10) on a loaded FM, so the cost figures are
comparable only roughly.

**Criterion.** All three bounds hold, none within 20% of its bound:
* control 1.000 against at least 0.995;
* 0 of 2 changed fragments involve a missing lineage, against at most 5%;
* lost minus gained is -1, against at most +344.

**Adopted.** `fragments.E1_MM_EXTRA` is -N 1000 and is passed to refdb.map. It is in the E1 stage key, so an existing
-N 50 E1 marker no longer matches and E1 reruns. fragsearch.py, refdb's map-ont default and the length study keep
-N 50.

**Length-study re-score (not run).** The study mapped permissively (`-N 1000 -p 0.01`) and emulated production
with `emulate_mm_filter(best_n=50)` (DESIGN 8.2). Re-scoring its stored hits with best_n 1000 is therefore possible
and would give truth-labelled accuracy at -N 1000. It is approximate for windows whose permissive run itself
reached 1,000 rows. With 2 of 34,368 fragments changing here, no change in L* is expected; the re-score is
offered, not run.
