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
