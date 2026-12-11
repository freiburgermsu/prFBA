# Aligning the GPU score scale with minimap2's AS: study design

Written 2026-12-10, about 10:05 PM CST, at Andrew's request ("try to design a study that can align the gpu scoring scale
to minimap's alignment scores").
Status: **design**. Only stage S0 (a probe of seconds) has been run. S1–S4 are not started.

## Why it matters

Several pipeline rules are defined on minimap2's `AS`:
- step 8's top-hit rule (a genome joins a pair's set at ≥ 0.9 × the best merged score over both mates);
- the `-N` cap bound;
- step 7's score ties.

The step-8 read map is the largest CPU cost left.
- On SF2_A_H2O, the largest of the 39 runs, it took 79 min and 28,664 CPU-s.
- The other 38 runs together need about 25 times SF2_A_H2O's pool.

A GPU path (`gpusw.seedmap`) can replace it only if two things hold:
1. Its scores mean the same thing as `AS`.
2. Its candidate genomes are as complete.

The 2026-12-09 concordance found read→contig counts within 4% in total but 10–20% apart per contig (median).
So the two scales are not interchangeable today.

## S0. Scoring schemes (done, `probe_scoring.py`, `results/probe_scoring.json`)

The probe uses synthetic 150 bp reads (the `sr` preset) and 1,500 bp reads (`map-ont`). Each read carries a known
number of mismatches, of end mismatches, or a single gap of 1–40 bp. Every read is scored by minimap2 2.28, with
production flags, and by gpusw's warp kernel on the same window.

**minimap2's effective scoring.** Every probe fits these exactly.

| preset (used for) | match | mismatch | gap of length L | ends |
|---|---:|---:|---|---|
| `sr` (step-8 read pairs) | +2 | −8 | min(12 + 2L, 24 + L) | local (clipped) |
| `map-ont` (step-7 E1, step-8 contigs) | +2 | −4 | min(4 + 2L, 24 + L) | local (clipped) |

**gpusw's default** (2 / −4 / −6 / −2, gap = open + (L−1) × extend) is also production's `mag_read_lca.GPU_SCHEME`.
- It equals `map-ont` for gaps shorter than 20 bp.
- It does **not** equal `sr`:
  - a mismatch costs 6 points against `sr`'s 10;
  - a 1 bp gap costs 6 against `sr`'s 14.
  - On a read with 8 mismatches the GPU scores 252 where minimap2 gives `AS` 220.

**An `sr`-matched scheme** (2 / −8 / −14 / −2) reproduces `AS` exactly on all 19 short-read probes with gaps of at most
10 bp.
- The only remaining difference is minimap2's second gap piece: 24 + L, which is cheaper from 13 bp up. At 15–40 bp
  the GPU scores 3–28 points lower.
- With 150 bp reads such gaps are rare, and S1 measures how rare.

**Consequence for the design.** The scales are aligned by construction, by giving the GPU minimap2's scheme. A fitted
transform from one scheme's score to the other's is not well defined: a 6-point difference is one mismatch under one
scheme and part of a gap under the other, so no single curve maps one onto the other.

**Optional kernel change.** Adding the second gap piece (two-piece affine, two more DP states) to the warp kernel would
remove the last structural difference. That is a gpusw change, proposed but not made.

## S1. Score level on real reads (same pairs, same windows)

**Sample.** 20,000 read pairs from SF2_A_H2O's step-8 pool, seed 20261210, stratified by:
- status in `tophits.npz` (informative / no_hit / uninformative / capped);
- best-identity decile.

**Procedure.** For every row of step 8's PAF for those mates, score the mate on the GPU (`gpusw.warp.score_pairs`,
unbanded, `sr`-matched scheme) against the reference window from minimap2's target span, ±30 bp.

**Measures** (all pre-declared):
- the share with GPU score = `AS`;
- the distribution of Δ = GPU − `AS`;
- Δ by stratum: number of indels and longest gap (from `cg`), divergence `de`, N content, read length, and soft-clip
  (end) state;
- the same for matched bases.
  - gpusw counts gap-compressed columns.
  - fragsearch's identity is matches over aligned columns, gaps excluded.
  - The two identity definitions are compared explicitly.

**Expectation, declared:**
- Δ ≥ 0 almost everywhere: exhaustive local alignment is optimal within the window, while minimap2's extension is a
  heuristic (z-drop 100, band 100).
- Δ < 0 only where a gap is 13 bp or longer.

**Pass:**
- Δ = 0 for at least 99% of rows;
- |Δ| ≤ 2% of `AS` for at least 99.9% of rows.

If the long-gap stratum fails alone, the remedy is the optional kernel change, not a transform.

**Cost:** about 10^6 window alignments, a few GPU-minutes, < 1 GB of GPU memory. It runs on TF's RTX 4060 Ti (idle
tonight) or on FM's card beside the wetland workers.

## S2. Candidate recall (seeding, the same targets)

Map the S1 sample with `gpusw.seedmap` (the `sr`-matched scheme) against **all of REFDB**, the same 12,844 genomes.
- A subset of targets would recreate the target-set artefact behind taxfold's C0 gap (see `../lost_mates/`).
- Per mate and genome, compare the best GPU score with minimap2's per-genome hits.

**Measures:**
- genomes minimap2 reports that the GPU misses, and the reverse;
- recall within 0.9 × best.

**Knobs to set before the run:**
- `max_cand`: default 8 candidates per mate, far below `-N 1000`;
- `max_occ` (200, against minimap2's `mid_occ` 1000 per index part);
- k / w (19 / 10, against `sr`'s 21 / 11).

**Index cost.** REFDB is 43.5 Gbp, so its seed index is roughly 80–100 GB.
- FM cannot pin that copy while the 65 GB wetland index is pinned and the 40 GB floor holds. It would stream from the
  page cache: slower, but workable.
- One of poplar's H100s (94 GB) could hold most of it on the card.
- Where it runs is Andrew's call.

## S3. Decision level (what the pipeline consumes)

Apply `cluster.decide_tophits` (0.9 ratio, at most 50 genomes, the cap rule) to the GPU hits and to minimap2's hits for
the same sample.

**Pre-declared adoption criteria for step 8's read top hits:**
1. Status agreement of at least 99.5%.
2. Top-hit set equality of at least 99% among pairs informative in both.
3. No genome bias: for genomes that are the best hit of at least 100 pairs, the best-hit count differs by at most 5%.

**Secondary outcome:** whether scoring both mates against the union of either mate's candidate genomes (a GPU mate
rescue) recovers the lost mates of `../lost_mates/`.

## S4. Cost

GPU-seconds per million pairs on FM's RTX 5070 Ti and on a poplar H100, against minimap2's CPU-s, including index
streaming.

## Adoption rule

The GPU replaces minimap2 for step 8's read top hits only if S1 and S3 pass. Otherwise step 8 stays on CPU minimap2, and
the GPU scheme and per-stratum Δ are recorded for any later attempt. Step 6's GPU path (`mag_read_lca`, identity tiers
0.98 / 0.96) is not touched by this study. Its scheme stays as adopted.
