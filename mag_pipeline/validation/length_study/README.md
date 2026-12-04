# Step-7 fragment-length study (DESIGN.md 8.1-8.2)

Finds **L\***, the shortest single-fragment length whose synthetic genome is non-inferior to
V4 `exclude_0.987` (d100, union selection): paired conditional gene-capture F1
(fragment - V4), macro over the source genomes where both arms answered, with a 95% bootstrap
CI whose lower bound is above -0.02, from at least 20 paired genomes, holding at L and at every
longer ladder length. Resolve rates and the population view (abstention = F1 0) are reported at
every L, one curve per engine.

Code: the engine is `mag_pipeline/fragsearch.py`; this directory holds the driver (`study.py`),
scoring and statistics (`scorer.py`), the report (`report.py`), the V4 fidelity fixture and the
run scripts. Tests: `mag_pipeline/tests/test_fragsearch.py`, `test_length_study.py`. Interpreter:
`~/Documents/py_venv/bin/python` only; run everything from `prFBA/`.

## Design

* **Sources.** 1,000 genomes, phylum-stratified (proportional, largest remainder, CRC32 order
  within a phylum) among the 9,567 panel genomes whose V4 `exclude_0.987` cell is scorable
  (ok / abstained / pred_empty), that have a panel FASTA and a `pgfam_panel.json` entry.
* **Windows.** 3 per genome per length on the ladder 150, 300, 500, 1k, 2k, 3k, 5k, 10k, 20k,
  50k bp (`fragsearch.sample_windows`): window i starts at floor(u_i x S) of the concatenated
  start space S of the contigs >= L, with u_i = (i + CRC32(seed|i)/2^32)/n. The same seed and
  u_i at every L, so a genome's windows sit at the same relative positions; a genome without a
  contig >= L gets no window and a `shortfall.tsv` row (never silent). Realized length is L
  exactly; ACGT bp are recorded (the report counts windows with < 90% ACGT).
* **Targets.** The whole panel (9,997 genomes), sources included; self-exclusion is applied to
  the stored hits, per source, identically at every L and for both engines.
* **Self-exclusion (genome level, `exclusion.tsv`).** Primary (literal) rule, DESIGN 8.2's
  table: the source; panel genomes at whole-genome ANI >= 95 in the source's c100 rows of
  `mag_validation/hits_n500`, at any aligned fraction; panel genomes of the same NCBI species
  (benchmark_truth lineage); and panel genomes with the source's taxon id. Secondary rules, each
  a variant scored from the same hits:
  * `excl_af15`: an ANI-only exclusion counts only at max(AF) >= 15 (most ANI >= 95 pairs cover
    < 3% of the genome: shared rRNA operons, mobile elements);
  * `excl_genus`: literal + every panel genome of the source's NCBI genus (a source without a
    genus keeps the literal set; `genomes.tsv` `genus` is then empty);
  * `excl_v4`: literal + every panel genome that the source's own V4 `exclude_0.987` cell
    removed, i.e. the genomes at V4-amplicon identity >= 0.987 in its d100 hit record
    (`region_validation_d100/data/hits/asv_top20_alignment_hits.json`, read by mmap; `v4`
    rows carry `v4_identity`). A record whose 100 hits are all >= 0.987 is saturated
    (`genomes.tsv` `v4_saturated`): V4 may have removed more, so the rule is a lower bound.

  Why the matched rules: the V4 arm drops everything at >= 98.7% amplicon identity, which
  reaches well into a source's genus, while the literal rule drops the species only (pilot,
  excluded panel genomes per source, median: literal 1, genus 3, V4 5). In the first pilot
  every E1 primary selection was an 85-95% ANI relative, 152 of 212 in the source's genus, so
  under the literal rule the fragment arm searches a less novel panel than the V4 arm and the
  paired difference leans towards the fragment arm. REPORT.md gives L\* under each rule side by
  side; which rule decides L\* is DESIGN 8.1's call (open item for the DESIGN owner).
* **E1, minimap2** (all lengths, the primary curve). Two minimap2 behaviours make the obvious
  "map with the frozen flags, then drop the excluded genomes" wrong:
  1. *Self-hit shadow*: `-p 0.5 -N 50` act relative to the best chain, i.e. the source's own
     perfect hit, so relatives below half its score are never written. The study maps once
     with `-c -N 1000 -p 0.01`, drops the excluded genomes, then re-applies minimap2's own
     selection to the survivors (`fragsearch.emulate_mm_filter`, -p 0.5 / -N 50 / mask level
     0.5 / min_diff 30). Pilot check: this equals mapping with the frozen flags against the
     targets minus the excluded genomes for 293 / 295 windows (selections; 268 / 295 with
     identical hits), whereas the naive path agrees for 150 / 295 and resolves fewer than half
     as many windows (102 vs 246).
  2. *Rank filter*: without `--split-prefix`, minimap2 2.28 re-scores alignments of queries
     >= 500 bp when the top two are near-equal and drops the weaker ones; it cannot be
     re-applied after exclusion. `map_fragments` therefore always passes `--split-prefix`
     (production on FM does too: its 4 Gbp parts need it), which disables that filter.
  E1 output still depends weakly on the index partition (minimap2 fixes mid_occ on the first
  part and counts minimizer occurrences per part): pilot one-part vs three-part index, 283 / 295
  windows block-identical and 295 / 295 selections identical. The full study uses production's
  `-I 4G`. Windows that reach -N 1000 secondaries are flagged `capped` (none in the pilot).
* **E2, skani** (windows >= 1 kb): `skani search --qi` against `mag_validation/skani_db_panel`
  (default sketch, `--min-af 0`); identity = ANI/100, aligned length = AF_query x L. skani skips
  sequences < 500 bp; the pilot found no row (not even the source itself) for 30 windows each
  at 400, 520, 550, 600 bp and 4 / 3 of 30 at 700 / 800 bp (the `floorprobe__` queries).
* **Records and selection.** One hit per (window, genome): blocks taken best-first by AS,
  a block overlapping the kept ones by > 10% of its span is dropped (paralog / repeat). Gaps
  are excluded from both identity and coverage: per block the aligned columns are
  M = qspan + tspan - blen (PAF column 11 counts M + I + D), identity = sum matches / sum M
  (a local ANI), aligned length = min(union of query intervals, sum M), score = sum AS. PAF
  columns 10/11 alone would count a 3-kb indel inside a 50-kb window as 3,000 mismatches
  (0.69 instead of 0.94 on a 94% ANI relative). `fragsearch.select_fragment(record,
  FRAGMENT_KNOBS)` selects with `select_representatives`: coverage >= 0.5, tiers 0.95 / 0.85 /
  0.80, family floor 0.80, and DESIGN 8.2's exact-score ties: the hits covering >= 0.5 that tie
  on the best alignment score (`score_tie_set`) are all unioned, one representative per BV-BRC
  species, after the family floor. An identity-tie union would let a short perfect partial hit
  displace a full-length relative and union unrelated genomes that merely share an identity
  value; it is kept as the `identity_ties` variant. The record's best identity (the tier) is
  taken over the hits that remain. Selection always runs from the stored hits, so variants cost
  no remapping.
* **Scoring.** The predicted gene set is the union of the selected genomes' PGFams, the truth
  the source's, both from `mag_validation/pgfam_panel.json`, scored by region_validation's own
  `score_genecap.score_one` (imported, not re-implemented): same F1, outcome classes and
  abstention handling as the V4 cells. A window without hits is an abstention. `score` refuses
  to run when a source's panel PGFam set size differs from its V4 cell's `truth_size`.
  Fidelity: `fixtures/v4_fidelity.json.gz` holds 13 real V4 `exclude_0.987` cells (every
  outcome class), their hit records and int-encoded PGFam sets (built by
  `build_fidelity_fixture.py`); the test re-selects and scores them through the study's scorer
  and gets every published field back exactly.
* **Statistics** (`scorer.py`). Per (engine, variant, L, genome): conditional F1 = mean over
  the genome's `ok` windows (it answers when one is `ok`), population F1 = mean over its
  scorable windows. Conditional pairs: genome answered and V4 `ok`; population pairs: a
  scorable window and V4 ok / abstained / pred_empty (V4 F1 0 unless ok). Mean difference,
  95% percentile bootstrap CI (B = 2000, genomes resampled, numpy `default_rng(1729)`). A cell
  holds when it has n >= 20 paired genomes (`scorer.MIN_PAIRS`, pre-declared 2026-12-03) and the
  CI lower bound is > -0.02; L\* by `l_star` (a smaller cell is shown, marked `n<20`, and breaks
  L\*). With n <= 3 the percentile CI's lower bound is the smallest difference itself (all n
  draws hit it with probability n^-n >= 1/27 > 2.5%), so one genome losing 0.019 passed.
* **Genome sets.** The primary view uses, at each L, every genome with a window there; genomes
  without a contig >= L drop out (in the full 1,000-genome sample, 3 at 10 kb, 21 at 20 kb and
  80 at 50 kb; 920 genomes have windows at every L). The common-set view repeats every number on the genomes with windows at
  every L (DESIGN 8.2's "the same genomes at every L"); REPORT.md gives both L\*.
* **Resolve rates.** `window resolve` = resolved / scorable windows; `single-window resolve` =
  per genome n_ok / n_scorable, averaged over genomes, the chance that one fragment resolves and
  the quantity comparable with V4's answer rate (curves.png's right panel); `genome answer` =
  any of the genome's 3 windows resolved, higher by construction (table only).
* **Variants** (secondary, from the stored hits; `study.VARIANTS`): `excl_genus`, `excl_v4`,
  `excl_af15`, `identity_ties`, `cov0.3`, `cov0.8`, `no_emulation` (E1 only: hits as mapped
  with the permissive flags).

## Files (all under the study directory `--work`)

`config.json`, `genomes.tsv` (sample, phylum strata, V4 outcome / F1 / truth size, genus, V4
record hits and saturation), `exclusion.tsv` (`src gid reasons ani af_query af_ref v4_identity`;
reasons self / ani95 / species / taxid are literal, genus / v4 only widen their variants),
`lineages.json`, `windows.tsv`, `shortfall.tsv`,
`queries_e1.fa`, `queries_e2.fa`, `targets.txt`, `e1/hits.paf.gz` + `map.json` (PAF without
CIGAR/cs/MD), `e2/hits.tsv.gz` + `search.json`, `cells.tsv.gz` (one row per engine x variant x
window: `engine variant fragment src L window n_hits_raw n_hits_excluded n_hits capped
best_identity best_coverage tier n_selected selected truth_size pred_size intersection recall
precision f1 jaccard outcome`), `score.json`, `report.json`, `REPORT.md`, `curves.png`.
`work/` is gitignored.

## Running

Pilot (correctness only; rerun 2026-12-03, 7 min 42 s, 4 threads; see below for memory):
`bash mag_pipeline/validation/length_study/run_pilot.sh` -> `work/pilot/REPORT.md`.

Full study, FM (preferred; the orchestrator launches it, nothing here starts it):

    bash mag_pipeline/validation/length_study/run_full_fm.sh
    journalctl --user -u lenstudy-full -f        # or: tail -f work/full/run.log

A transient systemd user unit (`LimitNOFILE=1048576`, niceness 19: `-p Nice=10` plus the
`nice -n 10` it runs under; `MemoryMax=${MEM_CAP_GB}G`, `MemorySwapMax=0`) runs `run_stages.sh`: prepare -> map-e1 (16 threads, `-I 4G`) -> search-e2
-> score -> report; a stage whose output exists is skipped, so a re-launch resumes. One number,
`MEM_CAP_GB` (default 60), is both the unit's cap and the reservation: the launcher and map-e1
refuse to start unless MemAvailable >= `MEM_CAP_GB` + 40 GB, so even at its cap the unit leaves
FM its 40 GB. `SPLIT` above 4G (K/M/G as minimap2 parses them) and `THREADS` above 16 are
refused; `fragsearch.map_fragments` itself refuses an index part above 4 Gbp, an explicit part
size included. Expected: ~3.5-7 h wall on a loaded FM (the score stage now runs 8 variants),
peak ~30 GB (minimap2: 0.4 GB + 7.2 GB per Gbp of index part, fitted on 0.1 / 0.25 Gbp parts),
< 10 GB disk.

Full study, poplar (only if FM lacks headroom; copies the 32 GB panel to /scratch1):
`run_full_poplar.sh check` (the default; read-only) says whether a launch would go ahead;
`run_full_poplar.sh launch` (tmux session `lenstudy`, nice, 32 threads, same `-I 4G`), then
`run_full_poplar.sh status` / `fetch` (copies `e1/` back and runs search-e2, score and report on
FM in a 20 GB unit). Its first line checks `ssh -O check poplar`. The guard (check, and launch
before staging and again right before tmux) samples our processes' CPU time in /proc on
poplar twice, 5 s apart (`ps` %CPU is a lifetime average), and refuses when our busy threads +
32 > 160, when 5 jobs of ours (sessions with >= 1.5 busy threads) already run, when poplar has
< 100 GB available, when the tmux session exists, or (if `MAX_LOAD` is set) above that load.
At 3:58 PM CST on 2026-12-03 it refused: our diamond and megahit jobs held ~156 busy threads. `remote_map.py` needs only the standard
library: staged as the script stages it and run with a bare interpreter (`python -I -S`) on
the pilot inputs, it wrote a PAF byte-identical to the pilot's `e1/hits.paf.gz`.

Single stages: `$PY -m mag_pipeline.validation.length_study.study {prepare,map-e1,search-e2,
score,report,check-split,check-exclusion} --work DIR ...` (`--help` on each).

## Pilot (2026-12-03, sanity numbers only)

30 sources (quotas: ANI >= 95 neighbours, sources without a 50-kb contig), 1 window per length,
87 targets (the sources and their nearest panel neighbours, 0.25 Gbp), so resolve rates and F1
are not estimates of the full study.

Rerun 4:06-4:14 PM CST after the review fixes (gap-excluded identity and coverage, exact-score
ties, matched exclusion variants, the 20-pair minimum): 7 min 42 s wall at 4 threads; peak RSS
4.0 GB, nearly all of it the read-only mapping of the 4 GB V4 hit file during prepare (page
cache; anonymous memory < 0.2 GB); minimap2 peaked at 2.25 GB (check-split's one-part index).
All checks passed: truth sizes 30 / 30, no excluded genome ever selected, no capped window, E1
study path = physical exclusion for 293 / 295 selections (268 / 295 identical hits), split vs
one-part index 283 / 295 block-identical and 295 / 295 selections.

* E1 resolved 63-97% of windows per length (244 of 295; the first pilot, with PAF col10/col11
  identity, 209): 35 windows went from abstained to resolved, all with a best col10/col11
  identity under the 0.80 floor and 16 of them at 20-50 kb, where indels are common; 17 others
  changed reference (mean F1 +0.03). Conditional F1 0.80-0.83 against V4's 0.63-0.65 on the same
  genomes. E2 resolved 3% of 1-kb and 13% of 2-kb windows, rising to 72-73% at 20-50 kb; the
  naive (shadowed) E1 run resolved 8-47%.
* Score ties vs identity ties: 18 of 295 E1 and 12 of 205 E2 primary selections differ.
* L\* is "not reached" for every engine, variant and genome set: at most 22 of the 30 genomes
  pair at any L, and a cell under 20 pairs never holds (E1 has 5 estimable lengths, 1, 3, 5, 10
  and 20 kb, all with CI lower bounds above +0.07). The first pilot reported L\* = 150 bp (E1) and 2 kb (E2)
  from cells of 7-20 and 2-17 pairs (E2's 2-kb cell held with n = 2).
* Matched exclusion, plumbing only (the pilot's targets are the sources' nearest neighbours, so
  removing a genus leaves little): median / max excluded genomes per source literal 1 / 6, genus
  3 / 7, V4 5 / 15 (7 of 30 V4 records saturated, 5 sources without a genus). E1 resolved 72
  (excl_genus) and 117 (excl_v4) of 295 windows, and its paired difference went from +0.16 to
  +0.19 per length (literal) to +0.05 to +0.20 (genus) and -0.035 to +0.10 (V4): the exclusion
  rule moves the result more than any other variant of the pilot.

## Read arm (`read_arm.py`; queued by DESIGN 8.3's decision of 2026-12-03)

Step 7 keeps reads out on the engine ground (reads are mapped with `-x sr`, the study's
windows with `-x map-ont`), so the read arm asks the read question directly: does a 2 x 150
read pair, mapped as production maps reads (`cluster.READ_PRESET` sr with
`cluster.READ_MM_EXTRA`: `-c -N 50 -p 0.5 --secondary=yes --frag=no`, each mate aggregated per
genome and the mates joined by `cluster.merge_mates`), resolve to references whose gene capture
is non-inferior to V4 `exclude_0.987` by DESIGN 8.1's rule (paired conditional F1, bootstrap
B 2000, rng 1729, n >= 20, CI lower bound > -0.02)? It mirrors the study and imports its
functions (`study`, `scorer`, `report`, `fragsearch`, `cluster`, `cluster_sim/simulate`).

* **Genomes**: the full study's common set (`work/full`: genomes with windows at every ladder
  length, report.compute's rule; prepare checks it against `report.json` `meta.n_common`, 920,
  and refuses a pilot study), with its V4 cells (`genomes.tsv`), exclusion table, lineages and
  targets (the whole panel).
* **Variants**: `excl_v4` (the deciding exclusion, `report.DECIDING`) first; `primary`
  (literal), `excl_genus` and `excl_af15` beside it.
* **Pairs**: 10 per genome. Pair i is `simulate.simulate_pairs(contigs, 1, rng)` with numpy
  `default_rng(CRC32('lenstudy-readarm|<gid>|<i>'))`, so it does not depend on the number of
  pairs: insert N(300, 30) clipped to [160, contig], mate 1 = the fragment's first 150 bp, mate
  2 = the reverse complement of its last 150 bp, 0.5% substitutions. `pairs.fa` names the mates
  `<gid>__p<i>/1` and `/2`; `pairs.tsv` holds the truth.
* **Mapping** (like map-e1): once, permissive (`-x sr -c -N 1000 -p 0.01 --secondary=yes
  --frag=no`, `-I 4G --split-prefix`) against the targets, so one PAF serves every variant.
* **Per pair and variant**: drop the source's excluded genomes from each mate's blocks;
  re-apply production's minimap2 selection per mate (`fragsearch.emulate_mm_filter` with
  `READ_FILTER`: -p 0.5 and -N 50 from `cluster.READ_MM_EXTRA`, mask level 0.5, and
  min_diff = 2k = 42, minimap2's `mm_select_sub` argument for sr's k 21; map-ont's
  `PRODUCTION_FILTER` has 30); aggregate each mate per genome (`cluster.genome_hits`); merge
  per genome (`cluster.merge_mates`: score summed, identity = (m1 + m2) / (aligned columns 1 +
  2)) into one fragment of length len1 + len2 whose aligned length is the mates' summed and
  capped at that length; `fragsearch.to_record` -> `select_fragment(FRAGMENT_KNOBS)` ->
  `scorer.score_selection`.
* **Genome level**: a genome's 10 pairs are aggregated as the study aggregates its 3 windows at
  one L (`scorer.genome_table`, `report.ladder_rows`), paired with its V4 cell. A second row
  uses each genome's first 3 pairs, like for like with the study's 3 windows.
* **Report**: the row `pair 2x150 (sr)` (and its first-3-pairs row) beside E1's 150 and 300 bp
  rows, from the study's `report.json` (common view) and recomputed from its `cells.tsv.gz` on
  the arm's genomes (REPORT.md states that the two agree).
* **Verdict**: read from the all-pairs row `pair 2x150 (sr)` under excl_v4 (`VERDICT_ROW`;
  `report.json` `verdict`, REPORT.md's Answer line). The first-3-pairs row, the study's
  estimand (3 fragments per genome), is reported beside it (`report.json` `like_for_like`, the
  line under the Answer) and does not enter the verdict; REPORT.md says whether the two agree.
* **Caveats**: a genome hit by one mate covers at most 150 of 300 bp, so with cov_min 0.5 it
  counts only when that mate aligns end to end (`cells.tsv.gz` `n_mates_anchor`); a genome
  answers when any of its pairs resolves, so 10 pairs raise genome answer and n against 3
  windows; sr pairs against map-ont windows, and the pairs carry the simulator's 0.5%
  substitutions while E1's windows are exact substrings of the source
  (`fragsearch.sample_windows`), so the rows side by side differ in error model as well as in
  engine; where more than 50 secondaries of a mate tie, minimap2's hash order and the
  emulation's order can keep different genomes (`prod_capped` counts the pairs whose emulated
  -N 50 cut anything).
* **Limit of the post-hoc path**: it stands for physical exclusion only while no mate reaches
  the permissive -N 1000 cap (`capped`, counted) and the excluded genomes lift none of a mate's
  minimizers above sr's fixed occurrence cutoff (minimap2 2.28 `-x sr`: mid_occ 1000, counted
  per `-I` index part; a 4G part holds about 1,100 panel genomes). A seed that crosses the
  cutoff only because of the excluded genomes is dropped by the permissive map but kept by
  production's; minimap2 re-chains with max_occ 5000 only when a mate has no chain left, so a
  kept genome's hit that needs those seeds is lost while the source and its excluded relatives
  are still found, and nothing flags it (`capped` stays false, the PAF's `rl` tag 0). Toy in
  `test_read_arm.py`: a kept relative shares a 300 bp region with the source (two
  substitutions per mate), an excluded genome holds n copies of it. n = 998: post hoc equals
  physical; n = 999: the post-hoc path loses the relative that production finds; n = 1001: the
  -N 1000 cap binds as well (flagged). The pilot (88 targets; 1.14-1.25 occurrences per
  minimizer in its two index parts) is far below this regime; at panel scale the effect
  (multi-copy conserved regions: rRNA operons, IS elements) is unmeasured.

Files under `--work` (default `work/read_arm`): `config.json`, `genomes.tsv`, `exclusion.tsv`,
`lineages.json`, `targets.txt`, `pairs.fa`, `pairs.tsv`, `hits.paf.gz` + `map.json`,
`cells.tsv.gz` (the study's cell columns + `n_mates_hit n_mates_anchor prod_capped`; `L` is the
pair's length, `window` the pair index), `score.json`, `report.json`, `REPORT.md`; the pilot adds
`check_exclusion.json` and `check_exclusion/`.

Running (FM; the orchestrator launches it, nothing here starts it):

    bash mag_pipeline/validation/length_study/run_read_arm_fm.sh          # DRY_RUN=1: print only
    journalctl --user -u lenstudy-readarm -f       # or: tail -f work/read_arm/run.log

A transient systemd user unit (`LimitNOFILE=1048576`, niceness 19: `-p Nice=10` plus the
`nice -n 10` it runs under, as `run_full_fm.sh`'s units; `MemoryMax=44G`, `MemorySwapMax=0`, 12
threads, `-I 4G`) runs the same script with `--stages`: prepare -> map -> score -> report,
skipping a stage whose output exists; `run.log` names each stage's start and its end or failure
(a failed stage stops the unit). 44 GB = ceil(1.5 x
`refdb.part_rss_gb('4G')`), the -I part model's 29.2 GB with headroom over E1's measured 35.0 GB
(minimap2) / 36.7 GB (max RSS). The launcher and the map stage refuse to start unless
MemAvailable >= 44 + 40 = 84 GB; THREADS outside 1-16, SPLIT above 4G, KEEP_FREE_GB below 40,
a THREADS, KEEP_FREE_GB or MEM_CAP_GB that is not a whole number, and an already active unit are
refused. Expected ~0.6-1.3 h wall: E1's map took 4,592 s at 12
threads, ~1,500 s of it building the 9 index parts, the rest mapping 276 Mbp of windows; the
arm maps 2.76 Mbp (18,400 mates), so its map stage is mostly index building (~0.5-1 h).
Single stages: `$PY -m mag_pipeline.validation.length_study.read_arm {prepare,map,score,report,
check-exclusion,explain} --work DIR ...`. `map` refuses unless MemAvailable >= `--expect-gb`
(default 44) + `--min-free-gb` (default 40 for a full arm; off for a pilot, whose <= 0.4 Gbp
map needs ~2 GB; 0 switches it off). Tests: `mag_pipeline/tests/test_read_arm.py`.

Read-arm pilot (2026-12-03, 7:03-7:12 PM CST, `work/read_arm_pilot`, 4 threads, nice 10;
plumbing only: the targets are a subset, so the F1 numbers are not estimates). 20 sources,
phylum-stratified among the 154 common-set genomes <= 6 Mbp with a relative that excl_v4 keeps
(ANI 80-95, AF_query >= 15); 200 pairs; 88 targets (0.267 GB: the sources, up to 3 kept
relatives and 2 excluded genomes each). prepare 4.9 s; map 14.1 s at `-I 200M` (2 parts), 1,204
PAF lines, minimap2 peak RSS 1.71 GB (part model: 1.84 GB); score 2.4 s (800 cells, truth sizes
20 / 20, no pair at the permissive -N 1000 cap or at the emulated -N 50 cap); report 1.9 s
(regenerated at 8:07 PM CST with the verdict-row line and the new caveats; every row, E1 row
and exclusion count unchanged).
* Exclusion check (`check-exclusion`: 40 minimap2 runs, 428 s, max RSS 1.9 GB): for both the v4
  and literal rules, the post-hoc path equals physical exclusion (production read flags against
  the targets minus the source's excluded genomes) in per-genome hits (score, matches, aligned
  length) on 200 / 200 pairs. That tests the READ_FILTER emulation: it removed a genome from a
  mate's blocks in 12 (v4) / 21 (literal) pairs and from the merged hit set in 10 / 16. The
  selections are equal on 200 / 200 as well (resolved 73 / 90 both ways), but on this pilot
  that says nothing about the emulation: it changed no selection (post hoc with and without
  it select the same references in 200 / 200 pairs under both rules), and neither did
  map-ont's min_diff 30 instead of sr's 42, which changes the hits on 1 (v4) / 4 (literal)
  pairs and the genome sets on 1 / 3. (Emulation counts recounted from the stored PAF,
  2026-12-03 7:50 PM CST.) All of it is at 88 targets (0.27 GB); panel scale is unverified (the
  post-hoc limit above).
* Hand check of one pair end to end (`explain --pair 1765055.3__p1`, excl_v4): mates equal the
  truth fragment up to their 2 substitutions; the PAF rows, the 14-genome excl_v4 set (self + 13
  genus;v4 rows), the emulation (a 36-point chain dropped against the new primary's 92: below
  0.5 x 92 and 36 + 42 < 92), the merge (score 222 + 250, identity (139 + 145) / (146 + 150) =
  0.9595, coverage 296 / 300), the species-tier selection and F1 2 x 2588 / (3486 + 2904) = 0.8100
  all agree with a recomputation by hand.
* excl_v4: 73 of 200 pairs resolve (anchor hit by both mates in 49, by one mate in 24); 14
  paired genomes (< 20: not estimable), fragment F1 0.779 vs V4 0.687.
