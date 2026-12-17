# Clearinghouse capture: do its representatives explain what no salterns MAG does?

Asked on 2026-12-04: check the clearinghouse (about 5.8 M genomes; BERDL
`kbaseincubator.genome_clearhouse`, files through KBDL on poplar) against the reads and contigs that
hit no MAG in the salterns system. Use representative genomes rather than all 5.8 M.

Pilot run on one sample, R2A_B_H2O, on 2026-12-04 from 1:18 to 1:28 PM CST on poplar
(`/scratch1/afreiburger/clearinghouse_capture/`, nice 10, 8 threads per job, read-only on the
databases). Only this sample has run steps 6–7, which define the contigs tested here. This is a
one-sample pilot, not a verdict for the salterns system.

## Representatives

* GTDB r232 species representatives: 199,923 genomes, as the prebuilt skani database
  (`/scratch1/afreiburger/kbdl_refs/gtdb_r232_skani`) and as sylph's prebuilt
  `gtdb-r232-c200-dbv2.syl2db`.
* The clearinghouse's `novel_all_representatives`: 78,132 genomes outside GTDB r220 species
  (SPIRE 64,161, MGnify 9,844, AllTheBacteria 4,116, BV-BRC 11; the clearinghouse built the set on
  2026-10-04 against r220, and about 29% of them now fall inside a GTDB r232 species), as a skani database
  (`/scratch1/chenry/kbdl/skani_dbs/ad1c32979e1b4cc897c5f32631e2cc9e`).

A representative stands for its species (95% ANI). A query that misses every representative
therefore misses the species of all 5.8 M genomes, provided the clearinghouse's representatives
cover its genomes the way GTDB's cover theirs. That premise was not checked here.

## Contigs

The queries are the pilot's 15,811 step-7 E2 contigs, 83.7 Mbp in all. Each one is:

* unbinned;
* at least 2 kb long;
* not recruited by step 6 to one of the pilot's own 28 MAGs.

The set includes contigs that step 6 placed at species level outside the MAGs (DECOY 1,960) or
only at genus or family level (LOW_IDENTITY 2,862). It also includes 527 contigs that matched a MAG but were refused:
composition or coverage outliers, gate reverts and one blocked return. Unlike the
U reads, these contigs were not tested against the 1,455-MAG salterns dataset tier. So they are
"what no pilot MAG takes", not "what no salterns MAG explains".

The search is skani 0.3.2 with step 7's own command (`search --qi
--short-header -t 8 --min-af 0`). Outcomes use step 7's knobs:

* the query must be covered: AF_query ≥ 50;
* tiers are set by ANI: species ≥ 95, genus ≥ 85, family ≥ 80;
* the tier is that of the best ANI among the hits passing the AF test.

The r226 row reproduces step 7's own counts exactly: 3,780 resolved, 241 with low coverage and
11,790 with no hit. Its species count is 58 above step 7's 3,450, because step 7 picks its hit by
score, not by ANI. Every row uses the same rule.

| Reference set | Species | Genus | Family | Resolved | Low coverage | No hit | Species-tier share of bp |
|---|---|---|---|---|---|---|---|
| GTDB r226 representatives (step 7's search) | 3,508 | 270 | 2 | 3,780 | 241 | 11,790 | 29.0% |
| GTDB r232 representatives | 3,822 | 262 | 1 | 4,085 | 250 | 11,476 | 31.1% |
| clearinghouse novel representatives | 566 | 222 | 3 | 791 | 207 | 14,813 | 3.6% |
| **r232 + novel: all clearinghouse representatives** | **4,129** | 262 | 1 | **4,392** | 285 | **11,134** | **32.8%** |
| all three | 4,185 | 246 | 1 | 4,432 | 278 | 11,101 | 33.1% |

* The clearinghouse representatives give 677 contigs a species call that r226 did not (and miss
  56 that r226 had), and turn 621 no-hit contigs into hits.
* Of the species calls beyond r232, 307 come from the novel representatives: 299 SPIRE MAGs and 8
  AllTheBacteria genomes.
* 11,134 contigs (70.4%; 61.0% of the bp) still have no hit at all.

No hit does not mean no relative, because skani loses sensitivity on short contigs. No hit falls
steadily with length (`strata_contigs.py`, `contigs/strata.txt`):

| Contig length | Contigs | Mbp | r226: species | r226: no hit | Clearinghouse: species | Clearinghouse: no hit | Clearinghouse: no hit, bp |
|---|---|---|---|---|---|---|---|
| 2–3 kb | 7,213 | 17.4 | 15.6% | 83.3% | 19.1% | 79.6% | 79.4% |
| 3–5 kb | 4,380 | 16.6 | 23.1% | 74.5% | 27.3% | 69.8% | 69.3% |
| 5–10 kb | 2,665 | 18.3 | 29.8% | 63.7% | 34.9% | 58.5% | 58.1% |
| 10–20 kb | 1,097 | 14.8 | 34.9% | 55.3% | 38.0% | 51.5% | 51.1% |
| ≥ 20 kb | 456 | 16.5 | 43.0% | 47.1% | 45.6% | 45.2% | 45.6% |

Even at 20 kb or more, where skani is most sensitive, 45% of the contigs have no hit and 46% get a
species call. By step-6 status, the gain is concentrated in the contigs step 6 placed only at genus
or family level: their species calls go from 16.8% (r226) to 31.8%. The contigs with no reliable
hit in step 6 (10,169) go from 12.2% to 14.1%, and 84.5% of them still have no hit. Contigs step 6
already placed at species level outside the MAGs (DECOY) stay at 71–72%.

Run cost: r232 took 7.9 min at 42 GB RSS, and the novel representatives took 2.0 min at 17 GB.

## Reads

The U pairs are the GPU campaign's unassembled pairs with no call at any rank against the
sample's own MAGs or the 1,455-MAG salterns dataset tier: 12,683,419 of the 13,801,977
unassembled pairs (`reads/R2A_B_H2O.U.json`). They were extracted on poplar from the raw FASTQs
(`extract_U.py`) and profiled with sylph 1.0.0 (`profile -u`) against the GTDB r232 database.

| Reads profiled | Share of reads from a detected GTDB r232 species | Species detected | Notes |
|---|---|---|---|
| U pairs (12.68 M) | **9.89%** | 407 | median ANI 97.6; thin: the top 10 species hold 11% of the detected reads, the top 50 hold 36%, at 1–2× coverage each |
| all pairs (27.08 M) | 29.52% | 537 | one Oceanospirillaceae genome (99.67% ANI, 237×) alone is 10.4% |

* sylph counts a species only at 95% ANI or more, and only above its detection limit. Species
  present at very low coverage, which is where the U reads come from, can be missed. So 9.89% is
  the share explained at species level at this depth, not a ceiling.
* The novel representatives are not in a sylph database. Profiling the reads against them means
  sketching the 78,132 genomes first, from 1,479 xz archives. That was not done. On the contigs,
  they added 307 species calls to r232's 3,822 (8%).
* Run cost per sample: extraction about 5 min; sketching 27 s (U) and 43 s (all); each profile
  about 30 s at 4 GB. The 20 GB database downloads once.

## What the pilot shows

On this one sample, the clearinghouse representatives add modest capture, and most of the material
stays unexplained at species level:

* Contigs: species calls for 26.1% of the contigs no pilot MAG takes (32.8% of their bp), against
  22.2% (29.0%) with step 7's r226 search. Most of the gain is in contigs step 6 had placed at genus
  or family level.
* No hit falls from 80% at 2–3 kb to 45% at 20 kb or more, so the short-contig figures understate
  what a more sensitive search would find. The long contigs bound it: 45% of them have no relative in
  skani's range (about 80% ANI or more).
* Reads: GTDB r232 places 9.9% of the no-MAG unassembled read pairs at species level, spread over
  hundreds of species at 1–2× coverage each. The novel representatives were not tested on reads.

Adequate capture is not reached for this sample. Whether that holds across the system, and what
it means for step 8's "no hit" share, are options 1 and 2 below.

## Not done (options)

1. **All 39 samples.** The GPU campaign's results exist for every sample (its cascade is
   complete), so the U pairs can be defined the same way. The read part costs about 8 min per
   sample on poplar. The contig part needs each sample's no-MAG contigs. Only the pilot has run steps 6–7; for the others, all unbinned
   contigs of at least 2 kb would be an approximation.
2. **Step 8 in its own terms.** Add the representatives hit here (the 407–537 GTDB species, plus
   the novel representatives' hits) to step 8's REFDB and rerun step 8 on the pilot. This
   measures the change in the "no hit" share (58.9% of all read pairs).
3. **sylph database of the novel representatives**, for the reads.

## In the pipeline (2026-12-05)

Andrew asked that the clearinghouse be referenced for the reads and contigs that hit nothing else. That
is now the pipeline stage `clearinghouse` (`mag_pipeline/clearinghouse.py`). It searches step 8's
`no_hit` contigs and read pairs (not the step-7 set above) with the same databases and call rule, and
writes `<run>/clearinghouse/`. On the pilot, reads: 6.87% of the 1,673,084 no-hit pairs in step 8's
2 M subsample come from 108 GTDB r232 species. Contigs: queued on poplar behind the wetland Bakta run.

## Files

* `analyze_contigs.py`: per-query outcomes, unions and transitions against r226. Run it as
  `analyze_contigs.py r226=<step-7 e2/hits.tsv.gz> gtdb_r232=<tsv> novel_reps=<tsv>`.
* `strata_contigs.py`: the same outcomes split by contig length and by step-6 status
  (`contigs/strata.txt`, `contigs/strata.json`).
* `pilot_R2A_B_H2O/contigs/`:
  * `run_skani.sh` and the two hit tables (gz);
  * the `/usr/bin/time -v` logs;
  * `summary.txt` and `summary.json`.
* `pilot_R2A_B_H2O/reads/`:
  * `run_reads.sh`, `extract_U.py` and `R2A_B_H2O.U.json`;
  * sylph's `profile_U.tsv` and `profile_all.tsv`, and its logs.

The U mask itself (`R2A_B_H2O.U.mask.npy`, 3.4 MB) is on poplar beside the run, and in this
session's scratchpad.
