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
