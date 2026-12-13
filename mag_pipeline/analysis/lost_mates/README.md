# Lost mates in the step-8 read map (taxfold C0, 97.28% against 99%)

Written 2026-12-10, about 10:00 PM CST, before any output of `lost_mates.py`.
Andrew's condition for queueing the other 38 runs: "the potential lost read question is resolved".

## The question

Taxfold's check C0 compares two maps of SF2_A_H2O's step-8 pool (sizing run, snapshot s78_n1000_2026-12-10).
- **Big map:** step 8's own map, `clusters/work/reads.paf.gz`, against all 12,844 REFDB genomes.
  - Flags: `-x sr -c -N 1000 -p 0.5 --secondary=yes --frag=no -I 4G`.
  - The index is split into 12 parts of about 4 Gbp.
- **Small map:** taxfold's `_cpg_prod/SF2_A_H2O/mags_reads.paf.gz`, with the same flags, against the run's MAG contigs
  plus its 25 step-1 references (15,060 sequences, 98.5 Mbp, one part).

For (fragment, step-1 reference) pairs present in both maps, matched bases agree for 97.28% of 255,080 pairs.
6,838 of the 6,929 unequal pairs are higher in the small map, by a median of 137 bases, about one mate.

The question: *why does the big map miss one mate's alignment to a reference that the small map reports, and does it
change step 8's top hits?*

## Candidate mechanisms (declared before output)

For each read pair whose matched bases on reference R are higher in the small map, take each mate that has a row to R
in the small map but none in the big map (a "lost mate").

Each lost mate is classified by the first rule that applies:
1. **unmapped:** the mate has no row at all in the big map.
   - Its R chain in the small map passed every threshold, and `-p` cannot drop a primary.
   - So the big map lost the seeds or chain: the per-part occurrence filter (`mid_occ` = 1000 in every part).
2. **capped:** the mate has at least 1,000 secondary rows in the big map (`-N 1000`).
3. **p_ratio:** the mate's chaining score to R in the small map (`s1`) is below 0.5 × its best `s1` in the big map.
   This is `-p 0.5`, which applies relative to each database's own best chain.
4. **other:** none of these. The candidates are seed filtering that lowered R's chain without removing the mate, and
   chain-level thresholds.

Pairs whose difference is not a whole lost mate (both mates have R rows in both maps, but with different matched
bases) are counted separately as **partial**.

## Effect on decisions (declared before output)

For every affected pair:
- Restore each lost mate's R score (its small-map AS and matched bases) into the big map's merged hits.
- Rerun `cluster.decide_tophits` (ratio 0.9, at most 50 genomes).

The pair's decision is **changed** if its status or its top-hit set differs.

**Reading:** the share of affected pairs with a changed decision, and that count as a share of SF2_A_H2O's 4,064,083
informative pairs.
- The step-1 references are a probe: about 25 of 12,844 genomes.
- The loss mechanism applies to every genome, so the rate is the estimate. The count is not a total.

**Resolution criterion:**
- **Benign (no change before the fan-out):** changed decisions are at most 0.5% of the affected pairs, or at most 0.1%
  of informative pairs when scaled.
- **Otherwise:** the dominant mechanism names the fix. A fix that changes step 8's minimap2 flags or adds a
  mate-rescue pass edits `cluster.py`, so it is proposed to Andrew with a pilot and not adopted here.

## Result 1, the probe (2026-12-10, about 10:00 PM CST; `results/lost_mates.json`)

**C0 reproduced exactly:** 255,080 shared pairs, 248,151 equal (97.28%), 6,838 higher in the small map. 6,775 of those
are read pairs.

**Lost mates.** 6,613 pairs lost exactly one mate; none lost both. The other 162 are partial.

| class | lost mates |
|---|---:|
| p_ratio | 6,437 (97.3%) |
| capped | 147 (2.2%) |
| other | 29 (0.4%) |
| unmapped | 0 |

- **Mechanism:** `-p 0.5` acting on chaining scores.
- The lost mate's chain to R scores a median 0.39 (5–95%: 0.24–0.49) of its best chain in the big map.
- Its alignment score (`AS`) is a median 0.69 (5–95%: 0.35–0.89) of the best.
- So the chain-score filter drops alignments whose `AS` is well inside the range the 0.9 pair rule can use, once the
  two mates are summed.

**Decisions.**
- Restoring the lost mate changes 1,265 of 6,613 affected pairs (19.1%):
  - 1,126: R joins the top-hit set;
  - 138: another set change;
  - 1: uninformative → clustered.
- Recomputed decisions match `tophits.npz` for all 6,613 pairs.
- 1,265 is 0.031% of SF2_A_H2O's 4,064,083 informative pairs.

**Against the criterion.**
- The first clause fails: 19.1% of affected pairs change, against at most 0.5%.
- The second clause (at most 0.1% of informative pairs "when scaled") cannot be evaluated from this probe.
  - The 1,265 cover only the 25 step-1 references, so 0.031% is a lower bound, not a scaled total.
- So the question is **not** resolved as benign. Amendment 1 measures the total directly.

## Amendment 1 (declared 2026-12-10, about 10:08 PM CST, before its output): the direct, all-genome measurement

**Sample.** 200,000 read pairs drawn uniformly from SF2_A_H2O's 28,067,444 pool pairs (numpy seed 20261210), from
`clusters/work/queries_reads.fa.gz`.

**One permissive map** against the same 12,844 REFDB files:
- the targets come from `clusters/work/targets.tsv`, read-only, never `refdb.manifest()`;
- the call is `fragsearch.map_fragments`, preset `sr`, `-c -N 1000 -p 0.01 --secondary=yes --frag=no`, `-I 4G`.

**Arms.** minimap2's selection is re-applied per mate with `fragsearch.emulate_mm_filter` (best_n 1000, min_diff 42, as
in `read_arm.READ_FILTER`) at pri_ratio 0.5, 0.2 and 0.1. The permissive rows stand as arm 0.01.

**Control.**
- Production's own rows for the sampled mates are extracted from step 8's `reads.paf.gz`.
- The 0.5 arm must reproduce them: the same genome set and the same per-genome `AS` for at least 99% of mates whose
  permissive run did not reach 1,000 rows.
- Otherwise the emulation is not trusted and nothing below is read.

**Decisions.**
- `cluster.decide_tophits` with the cap rule, per arm; a mate is capped at ≥ 1,000 secondaries after emulation.
- Pairs whose permissive run reached 1,000 rows on a mate are counted separately: the emulation is approximate there.

**Reading and criterion:**
- the share of the sample's informative pairs (0.5 arm) whose decision differs at 0.01;
- **Benign** if that share is ≤ 0.1%: step 8 keeps `-p 0.5` and the fan-out may proceed.
- **Otherwise,** recommend the largest pri_ratio whose decisions differ from the 0.01 arm on ≤ 0.1% of informative
  pairs, with its cost.
  - The cost is PAF rows per arm, relative to 0.5, and the permissive map's time and peak memory.
  - That is a `cluster.py` flag change, so it goes to Andrew and SF2_A_H2O's step 8 reruns under it.

## Result 2, the all-genome measurement (2026-12-10, 10:26 PM CST; `results/p_sweep.json`)

**Run.** 200,000 sampled pairs, one permissive map: 1,168 s wall, 16 threads, peak 43.8 GB.

**Control passed.** The 0.5 arm reproduces production's rows for 399,050 of 399,231 mates (99.95%, against ≥ 99%).
- 769 mates whose permissive run reached 1,000 rows were set aside, as declared.
- Of the 181 differing mates:
  - 171: production holds genomes the emulation lacks;
  - 6: the reverse;
  - 6: the same genomes with other scores.
  - Counted in `results/p_sweep_check.json`.

**Decisions.**

| arm (pri_ratio) | clustered | uninformative | no hit | alignment rows vs 0.5 |
|---|---:|---:|---:|---:|
| 0.5 (production) | 28,977 | 86 | 170,937 | 1.000 |
| 0.2 | 28,967 | 96 | 170,937 | 1.262 |
| 0.1 | 28,967 | 96 | 170,937 | 1.274 |
| 0.01 (as mapped) | 28,967 | 96 | 170,937 | 1.274 |

- **At 0.01, against 0.5:** 209 pairs change decision in the main stratum, 0.72% of the 28,977 informative pairs.
  - 170 sets grow;
  - 33 sets differ;
  - 6 sets shrink.
- Another 124 change in the 521 pairs whose permissive run was capped. 10 of those turn uninformative.

**Convergence.**

| arm | differs from the 0.01 arm (main stratum) | differs (capped stratum) |
|---|---:|---:|
| 0.5 | 209 | 124 |
| 0.2 | 0 | 2 |
| 0.1 | 0 | 1 |

**Against the criterion.**
- **Not benign:** 0.72% exceeds the 0.1% bound.
- Following the declared rule, the largest pri_ratio within 0.1% of the 0.01 arm is **0.2**: identical decisions in the
  main stratum.
- Its cost is 26% more alignment rows. The 0.01 arm costs 27% more.

**Answer to the question.**
- Step 8's `-p 0.5` acts on minimap2's chain scores. It drops secondary alignments whose alignment score is still within
  the range that the pair rule (0.9 × best, summed over both mates) can use.
- In about 0.7% of informative read pairs, over all genomes, the top-hit set is therefore incomplete, usually missing
  genomes that belong in it.
- The taxfold C0 gap is this effect seen on 25 references.
- `-p 0.2` removes it.

**Not decided here.** Adopting `-p 0.2` changes `cluster.py`'s read flags (`READ_MM_EXTRA`), so it goes to Andrew.
- Step 8's contig map and step 7's E1 also run at `-p 0.5`, with `map-ont` on contigs. This measurement does not cover
  them.

## Check (advisor, 2026-12-10, about 10:35 PM CST; `results/p_sweep_check.json`)

**1. Re-based on production's own rows** (prod.paf), instead of the emulated 0.5 arm.
- At 0.01, 192 pairs change in the main stratum: 0.66% of informative pairs, still over the 0.1% bound.
  - Another 116 change in the capped stratum.
- Production against 0.2 gives the same 192 as production against 0.01.
- Only 31 of the 181 control mismatches lie in changed pairs.
- The emulated 0.5 arm and production differ in 26 main-stratum pairs (0.09%).
- So the effect is not an emulation artefact.

**2. Taxfold's C0 on the sample.** Per (pair, step-1 reference) matched bases against the small MAG-target map, over the
pairs present in both maps:

| big-map rows | pairs in both | equal | C0 |
|---|---:|---:|---:|
| production (-p 0.5) | 1,765 | 1,736 | 98.36% |
| emulated 0.5 | 1,759 | 1,729 | 98.29% |
| emulated 0.2 | 1,951 | 1,941 | **99.49%** |
| 0.01 | 1,959 | 1,952 | 99.64% |

- `-p 0.2` lifts C0 above taxfold's 99% bound.
- The remainder is the small map's own `-p 0.5` (relative to the MAG contigs) and the cap.

## Amendment 2 (declared 2026-12-11, about 8:25 AM CST, before its output): contigs and step 7's E1

Andrew, 2026-12-10 about 11:10 PM CST: "Adopt -p 0.2, test contigs too". Step 8's reads go to `-p 0.2`. The same
remap-and-replay test now runs, before the fan-out, on the two `map-ont` maps that also use `-p 0.5`.

**Queries** (all of them, no sample; SF2_A_H2O, read-only):
- **C**, step 8's contigs: `clusters/work/queries_contigs.fa` (52,947 pool contigs);
- **E**, step 7's E1 fragments: `fragments/queries_e1.fa` (the `pool.tsv` rows with sampled 1 and band e1).

**One permissive map per set** against that set's own production targets:
- C against `clusters/work/targets.tsv` (12,844 files);
- E against `fragments/e1/targets.tsv`;
- the call is `fragsearch.map_fragments`, preset `map-ont`, `-c -N 1000 -p 0.01`, `-I 4G`;
- targets are read from the listings, never from `refdb.manifest()`.

**Arms.** `fragsearch.emulate_mm_filter` per query with `PRODUCTION_FILTER` (min_diff 30 = 2k for map-ont), best_n
1000, at pri_ratio 0.5, 0.2 and 0.1. The permissive rows stand as arm 0.01.

**Controls** (the emulation is trusted only if they pass; otherwise nothing below is read):
- C: the 0.5 arm reproduces production's `clusters/work/contigs.paf.gz`, the same genome set and per-genome `AS`
  (`cluster.genome_hits`), for at least 99% of contigs whose permissive run stayed under 1,000 rows;
- E: the 0.5 arm reproduces production's `fragments/e1/hits.paf.gz`, the same genome set and per-genome score
  (`fragsearch.parse_paf`), for at least 99% of such fragments.

**Decisions.**
- C: step 8's contig rule, as in `cluster.tophits_from_pafs` (`_query_info`, `_TopHitBuilder` with TOPHIT_RATIO,
  MAX_TOPHITS and the cap rule, cap 1,000).
- E: `fragments.select_e1` with `settings_knobs()` and `refdb.lineage` (read-only). It runs on each arm by handing its
  `parse_paf` the arm's `emulate` argument; nothing else in the function changes.
  - An E1 outcome changes when its resolution, its selected reference set or its tier changes, as in
    `analysis/step7_ncap/pilot.py`.
  - Changed outcomes involving a genome without a lineage are counted apart.
- As in the Check of Amendment 1, the decisions are compared against **production's own rows**, and queries whose
  permissive run reached 1,000 rows are a separate stratum.

**Reading and criterion, per set:**
- the share of informative queries (C: clustered in production or at 0.01; E: resolved in either) whose decision differs
  between production and 0.01, main stratum;
- **benign** if that share is ≤ 0.1%: that map keeps `-p 0.5`;
- **otherwise** the largest pri_ratio among 0.5, 0.2 and 0.1 whose decisions differ from 0.01 on ≤ 0.1% of
  informative queries is **recommended to Andrew** for that map (step 8's contigs: `cluster.CONTIG_MM_EXTRA`; E1:
  `fragments.E1_MM_EXTRA`), with its cost: PAF rows relative to production, and each map's time and peak memory.
  "Test contigs too" approved the test, not a flag change, so nothing is edited and the snapshot and the lane wait
  for his answer (E1 feeds step 7's routing, the pool and step 8's read map, so it cannot be patched afterwards).
- If no arm meets 0.1%, the result goes to Andrew as well.

**Addendum to Amendment 2** (declared 2026-12-11, about 8:25 AM CST, before any output of the maps above).
- A smoke test of the scoring code used production's own PAFs as the "permissive" input. Re-applying the 0.5
  emulation to rows minimap2 had already selected at `-p 0.5` dropped 11% of the contig rows and 19% of the E1 rows.
  - So on map-ont queries `emulate_mm_filter` may not reproduce minimap2's selection, and the declared control may
    fail. (For the reads the control passed.)
- So each set is also mapped **directly at `-p 0.2`**: production's flags with only `-p` changed, giving
  `direct02_C.paf.gz` and `direct02_E.paf.gz`. Same targets, `-I 4G`, threads 12.
- **The decision uses the real maps**, whatever the control gives:
  - production (`-p 0.5`) against the permissive map (`-p 0.01`);
  - the direct `-p 0.2` map against the permissive map;
  - same deciders, same strata and same 0.1% criterion as above.
- If production meets 0.1%, the map keeps `-p 0.5`.
- Otherwise `-p 0.2` is recommended to Andrew for that map if the direct `-p 0.2` map meets it (0.1 is read only from
  the emulation, if its control passed); either way the lane waits for his answer.
- The emulated arms are reported beside the real ones, as a check of the emulation on map-ont.
- **Wording corrected** (about 8:40 AM CST, still before any output, on advice): "adopted" became "recommended to
  Andrew" above. Two checks were added to the reading: (a) nesting: for queries under the cap, production's rows should
  be a subset of the direct `-p 0.2` rows, and those of the permissive rows (same target, coordinates and AS); if not,
  something besides `-p` differs between the maps; (b) the all-query status counts of production against direct 0.2,
  capped stratum included, are read before any recommendation. The cost is quoted as direct-0.2 rows over production
  rows.

## Result 3, contigs and E1 (2026-12-11, 9:48 AM CST; `results/contig_sweep.json`)

Four maps on FM's CPU (minimap2 map-ont, 12 threads, the same 12,844 targets for both sets). They ran in 19 to 22 min
each, with peaks of 29.5 to 33.0 GB.

**The emulation controls failed:** 93.8% of contigs and 97.9% of E1 fragments agree, against the 99% bound. So the
emulated arms are not read. As declared in the addendum, the decision rests on the real maps.

**Nesting holds, up to small exceptions.** Under the cap:
- every direct-0.2 row is in the permissive map, for both sets;
- production's rows are in the direct-0.2 rows for 13,059 of 13,075 contigs and 30,504 of 30,511 E1 fragments.
  Each exception is 1 to 3 rows.

**Decisions against the permissive (`-p 0.01`) map, main stratum:**

| set | informative | production (`-p 0.5`) | direct `-p 0.2` | criterion |
|---|---:|---:|---:|---|
| C, step 8 contigs | 12,983 | 412 (3.17%) | 87 (0.67%) | ≤ 0.1%: **neither meets it** |
| E, step 7 E1 | 24,268 | 147 (0.61%) | 17 (0.070%) | ≤ 0.1%: **`-p 0.2` meets it** |

- **Contigs.** Of production's 412 changed contigs:
  - 306 gain genomes at 0.01, about 1.2 each;
  - for 161 the best genome itself differs. A contig's per-genome score sums its blocks, so the secondary blocks
    `-p 0.5` drops can reorder the genomes.
  - At `-p 0.2`, 87 change and 30 have another best genome.
  - Emulated 0.1 would give 0.25%, but it is not trusted.
- **E1.** Production against 0.01: 113 fragments get another reference set, 29 gain resolution, 3 lose it and 2 change
  tier. At `-p 0.2`: 12 other sets and 5 gained.
- **Cost against production.** These maps are index-bound, so wall time and peak memory barely move.
  - Contigs: production 93,189 rows in 1,183 s (16 threads), peak 31.2 GB; `-p 0.2` 149,475 rows (1.60x) in
    1,285 s (12 threads), 31.2 GB; `-p 0.01` 265,651 rows (2.85x) in 1,200 s, 33.0 GB.
  - E1: production 164,188 rows in 1,239 s (8 threads), 32.6 GB; `-p 0.2` 332,616 rows (2.03x) in 1,155 s,
    29.5 GB; `-p 0.01` 668,049 rows (4.07x) in 1,294 s, 31.3 GB.

**Reading, as declared.** Both sets are non-benign, so both go to Andrew. Nothing is edited, and the snapshot and the
lane wait for his answer.
- E1: `-p 0.2` is recommended (`fragments.E1_MM_EXTRA`).
- Contigs: no tested pri_ratio meets the bound. The reference `-p 0.01` itself is the candidate, since it costs the
  same time and memory (`cluster.CONTIG_MM_EXTRA`, a frozen-file edit).

**Decision** (Andrew, 2026-12-11, about 10:20 AM CST): step 8's contigs at `-p 0.2` (offered `-p 0.01`, recommended,
or keep `-p 0.5`) and step 7's E1 at `-p 0.2` (recommended). `cluster.STEP8_P` now covers both of step 8's maps and
`fragments.E1_P` covers E1. SF2_A_H2O's E1 and step 8 are redone in the lane.

## Amendment 3 (declared 2026-12-11, 2:50 PM CST, before its output): production at `-p 0.2`, checked on the real maps

**Why.**
- Reads moved to `-p 0.2` on Result 2's emulated 0.2 arm: 0 main-stratum pairs differ from `-p 0.01`.
- Result 3 showed that the emulation can fail on map-ont. The `sr` control passed (99.95%), but the 0.2 arm itself was
  never mapped.
- SF2_A_H2O's redo maps all its reads at `-p 0.2` in production, in step 8 of the lane. That map is the test.

**Inputs.**
- Read-only:
  - the new `clusters/work/` (`reads.paf.gz`, `queries_reads.fa.gz`, `targets.tsv`, `map.json`, `contigs.paf.gz`,
    `queries_contigs.fa`);
  - the new `fragments/e1/hits.paf.gz`.
- References:
  - Result 2's sample, permissive map and `-p 0.5` production rows (`p_sweep/`);
  - Result 3's direct maps (`contig_sweep/`);
  - the `-p 0.5` step-8 work, moved to `clusters/work_p05_2026-12-10/`.
- Script: `real_p02.py` (`extract`, then `score`), writing `results/real_p02.json`.

**Identity checks come first. If one fails, the decision comparison below is not read.**
- The new `targets.tsv` lists the same 12,844 gids with the same sizes as the `-p 0.5` one.
- The new read pool has the same pair count. Each of the 400,000 sampled mates has the same sequence as in
  `p_sweep/sample.fa`.
- The new map's command carries `-p 0.2` for reads.

**Measures.**
- **Nesting**, for mates under the cap in the permissive map, rows keyed on (target, coordinates, strand, AS):
  - real `-p 0.2` rows within the permissive rows;
  - the `-p 0.5` production rows within the real `-p 0.2` rows.
- **Decisions.** `p_sweep.decide` compares the real `-p 0.2` map with:
  - the permissive map, in the main stratum and the permissive-capped stratum separately. The share uses Result 2's
    denominator, the permissive arm's informative pairs.
  - the emulated 0.2 arm;
  - the `-p 0.5` production.
- **Cost.**
  - Sample rows, real `-p 0.2` over `-p 0.5` production, against emulated 0.2 over the same production rows.
    - That ratio is 1.170: 1,126,772 over 963,330 rows. It was corrected at 2:52 PM CST, before any real output, after
      a smoke test of `real_p02.py` on the old data.
    - Result 2's 1.262 is over the emulated 0.5 arm, which keeps fewer rows than production.
    - So the whole-map prediction is about 160 M lines, +17%, not the +26% quoted on 12-11.
  - The whole map's PAF lines, time and peak against the `-p 0.5` map's 137,067,156 lines, 4,724 s and 42.7 GB.
- **Side checks, reported without a criterion:**
  - E1: the production rows against `contig_sweep/direct02_E.paf.gz`. Same queries and targets, so equal sets are
    expected.
  - Contigs: the same against `direct02_C.paf.gz`, only if the new `queries_contigs.fa` equals the old one byte for
    byte. Step 7's new E1 can change which contigs reach step 8.

**Criterion.**
- **Confirmed** if the real `-p 0.2` map's decisions differ from the permissive map's on ≤ 0.1% of informative pairs
  in the main stratum. This is the bound of Results 2 and 3.
- **Otherwise** the result goes to Andrew with `-p 0.01` as the next candidate, as for contigs. Nothing in the lane
  is changed by this analysis.

## Result 4, production at `-p 0.2` (2026-12-12, 6:02 PM CST; `results/real_p02.json`)

**Confirmed.** On SF2_A_H2O's production read map at `-p 0.2` (the lane's step 8, finished 12-11 at 7:21 PM CST),
the decisions of 0 of the 28,967 informative pairs in the main stratum differ from the permissive map's (0.0%; the
bound is 0.1%).

**Identity checks passed first.**
- `targets.tsv`: the same 12,844 gids and sizes as the `-p 0.5` map.
- The read pool has the same 28,067,444 pairs. All 400,000 sampled mates have the same sequence as in
  `p_sweep/sample.fa`.
- The map's command carries `-p 0.2` for reads.

**Nesting.** All 399,231 mates under the cap nest both ways: the real `-p 0.2` rows lie within the permissive rows,
and the `-p 0.5` production rows lie within the real `-p 0.2` rows. The 769 permissive-capped mates are skipped, as
declared.

**Decisions** (200,000 sampled pairs: 170,937 no hit, 28,967 clustered, 96 uninformative):

| real `-p 0.2` against | main stratum, changed | permissive-capped stratum, changed |
|---|---:|---:|
| the permissive map | 0 | 3 (2 sets grow, 1 differs) |
| the emulated 0.2 arm | 0 | 3 (sets grow) |
| the `-p 0.5` production | 192 (155 grow, 32 differ, 5 shrink) | 116 |

- Its status counts equal the permissive map's and the emulated arm's exactly.
- The `-p 0.5` production kept 3 more pairs clustered and 3 fewer uninformative.
- So the move to `-p 0.2` recovered what `-p 0.5` lost (Result 2), now on the real map, not an emulation.

**Cost.**
- Sample rows over `-p 0.5`: 1.172 (1,128,866 over 963,330), against the predicted 1.170.
- Whole map:
  - 159,062,909 PAF lines, +16.0% over `-p 0.5`'s 137,067,156 (predicted about 160 M, +17%);
  - 6,639 s against 4,724 s (+41%);
  - peak 41.3 GB against 42.7 GB.

**Side checks.**
- E1: the production rows equal `direct02_E.paf.gz` on all 30,629 queries (332,615 rows each).
- Contigs: not compared. The new `queries_contigs.fa` differs from the old one (step 7's new E1 changed which contigs
  reach step 8), so the declared condition for the comparison did not hold. The contig map ran at `-p 0.2`: 148,663
  lines, 1,592 s, peak 37.7 GB.

Nothing in the lane changes. `-p 0.2` stays the production setting for reads, contigs and E1.
