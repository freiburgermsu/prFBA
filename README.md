# prFBA — 16S rRNA embedding space

A dense vector representation of every unique 16S rRNA gene in BV-BRC, built with
Nucleotide-Transformer-v2-500m on an RTX 5070 Ti. **Read `METHODS.md` for the full write-up**
(model, parameters, density/sparsity geometry, and how to reference new sequences).

## Contents

| | |
|---|---|
| `embeddings.f16.npy` | (460,116 × 1024) L2-normalized float16 — the embedding space (cosine = dot) |
| `index.parquet` | per-unique-sequence metadata (row-aligned to the matrix) |
| `members.parquet` | every input sequence → its row (reverse lookup) |
| `manifest.json` | provenance: model, params, counts, dedup, timings, environment |
| `density_stats.json` | geometry metrics (kNN density, PCA, intrinsic dim, strata, …) |
| `fig_*.png` | density / PCA / length-strata / UMAP figures |
| `nt_embed.py` | shared encoder (used by both scripts below) |
| `embed_16s.py` | build the store (resumable, GPU) |
| `analyze_space.py` | density/sparsity analysis (+ `--min-len/--max-len/--exclude-atypical`, `--tag`) |
| `query.py` | reference new sequences by cosine similarity (+ same length filters) |
| `watch_and_run.sh` | waits for the dataset, then runs embed → analyze |
| `tests/` | correctness validators (analysis + query), all passing |
| **`REPORT_amplicon_hits.md`** | **findings: experimental V4–V5 ASVs vs the embedding space** |
| `insilico_pcr.py` | excise a 16S sub-region (V4–V5, 515F/926R) from references for region-matching |
| `hit_amplicons.py` | embed ASVs → top-20 cosine hits + BV-BRC metadata (+ naive comparison) |
| `concordance.py` | multi-rank taxonomic concordance vs MiDAS (uses NCBI taxdump via taxopy) |
| `align_hits.py` | **hardware-aware alignment dispatch** (GPU `gpusw` / edlib→Biopython / full Biopython) — see below |
| `edlib_biopython_hits.py` | two-stage CPU pipeline (edlib prefilter → Biopython local SW); reusable stages + enrichment |
| `gpu_align.py` | original inline-CUDA-kernel GPU Smith-Waterman (superseded as a tier by the `gpusw` package) |
| `asv_top20_hits.json` | **per-ASV top-20 BV-BRC hits**: cosine + organism/genome_name/taxon_id/genome_id/feature_id/n_genomes |
| `asv_summary.csv` / `asv_concordance.csv` / `concordance_by_rank.json` / `findings_stats.json` | per-ASV + aggregate results |

> **Data files are git-ignored.** `embeddings.f16.npy` (≈0.9 GB), `*.parquet`, `v4v5_refs.json`, the
> NCBI taxdump (`*.dmp`), and `umap_*.npy` exceed GitHub's file limits, so they are not committed.
> They are fully regenerable — `python embed_16s.py` rebuilds the store, `python analyze_space.py` the
> analysis. The committed `manifest.json`, `density_stats.json`, `fig_*.png`, the `asv_*` result files,
> and `REPORT_amplicon_hits.md` capture the results.

## Experimental ASV analysis (V4–V5)

Matching the study's 3,276 experimental 16S ASVs against this space — **region-aware**, since the
amplicons are ~373 bp V4–V5 (515F/926R), not full genes. See **`REPORT_amplicon_hits.md`** for the
full findings (median best cosine 0.9985; the dominant *Methanobacterium* methanogenic core matched at
cosine 1.0; abundance-weighted genus concordance with MiDAS ≈ 0.89).

```bash
# 1. excise the V4–V5 region from every reference (in-silico PCR)
python insilico_pcr.py --fasta .../model_inputs/BV_BRC_16S.json --out v4v5_refs.json
# 2. embed the region-matched references
python embed_16s.py --fasta v4v5_refs.json --metadata .../model_inputs/16S_metadata.json --outdir v4v5_store
# 3. match the ASVs (region-matched + naive comparison) -> asv_top20_hits.json, asv_summary.csv
python hit_amplicons.py --amplicons .../new_data/dna-sequences_codif_all.fasta \
    --store v4v5_store --naive-store . --asv-ids .../asv_IDs.csv --taxonomy .../taxonomy.csv --topk 20 --outdir .
# 4. taxonomic concordance vs MiDAS
python concordance.py
```

## Alignment-based hits (edlib top-500 prefilter → hardware-accelerated scoring)

For exact Smith-Waterman hits of the ASVs against the BV-BRC references (rather than
embedding cosine), `align_hits.py` uses a fixed, hardware-**independent** prefilter and a
hardware-**dependent** scoring backend — same local-SW scheme (match +2 / mismatch −3 /
gap_open −5 / gap_extend −2) everywhere, so the outputs are directly comparable:

1. **edlib top-500 prefilter (always, every machine).** An edlib HW edit-distance scan over
   every unique reference keeps the 500 lowest-distance candidates per ASV — discarding the
   ~99.9% of obviously-irrelevant references before any Smith-Waterman work.
2. **Smith-Waterman scoring of just those 500 candidates**, on:

| probe | scoring backend |
|---|---|
| CUDA present | GPU SW kernel (`gpu_align.py`, CuPy/NVRTC) scoring only each ASV's 500 candidates |
| Apple Metal/MPS present | detected; no Metal SW kernel yet → falls back to CPU (framework in place) |
| otherwise | Biopython CPU local SW on the 500 |

3. **Biopython alignment of the top 100** for exact % identity / aligned length / reference
   coordinates (`--k2 100`, the standard record depth since the depth-100 rerun,
   `region_validation_d100/RUNBOOK_d100.md`). On the GPU path the GPU score, bit-exact to
   Biopython's, ranks the shortlist under the rescore's own tie-break and only its top 100
   are aligned; each alignment's score is checked against the GPU's, and an ASV whose
   scores disagree falls back to a Biopython re-score of the GPU's best 200 (`--gpu-cand
   200`). The record is the one a re-score of all 500 gives
   (`region_validation_d100/GPU_CAND_200.md`). On the CPU path Biopython scores all 500.
   The output file keeps its historical name `asv_top20_alignment_hits.json`.

Why top-500 (not exhaustive): a deep prefilter captures the best representative(s) per ASV —
including the large equal-SW-score tie clusters (empirically up to ~200 genomes tie at the top
score) that decide which near-identical genome is named the representative — **without** paying
to Smith-Waterman the whole 459k-reference DB. Validated: edlib-500 → GPU/CPU reproduces the
GPU-exhaustive best score exactly, and the exhaustive top-20 up to equal-score tie arbitration.

```bash
python align_hits.py --explain               # print the hardware probe + chosen backend, run nothing
python align_hits.py                          # auto-detect backend, run on all ASVs
python align_hits.py --fasta X.fasta --taxonomy-csv X.csv --outdir DIR
python align_hits.py --force-backend cpu      # override the scoring backend (cuda|metal|cpu)
python align_hits.py --prefilter-k 500        # edlib shortlist depth (default 500)
python align_hits.py --k2 20 --gpu-cand 100   # the earlier depth-20 record
```

Every path emits `asv_top20_alignment_hits.json` + `asv_alignment_summary.csv` (identical
schema) plus `method_selection.json` (the probe, decision, and run stats). `gpu_align.py` holds
the CUDA SW kernel (also runnable standalone for an exhaustive all-reference mapping). The
backend decision is unit-tested in `tests/test_select_method.py`.

## MAG whole-genome hits — skani ANI vs reference databases (GTDB)

`mag_skani_hits.py` extends prFBA from 16S amplicons to **whole MAGs**: instead of referencing a
373 bp amplicon into BV-BRC by 16S identity, it references a genome into a sketched database by
**skani average nucleotide identity** (skani v0.3.2 static binary in `bin/skani`, git-ignored).
Assessed on the 291 EmilyKin dereplicated MAGs against two databases:

| DB | contents | taxonomy join |
|---|---|---|
| `skani_db/skani_gtdb_r226-v0.3` | GTDB **R226** pre-sketched skani DB (skani authors, 38.7 GB tarball) | `skani_db/gtdb_r226/bac120+ar53_taxonomy_r226.tsv.gz` (accession → lineage) |
| `skani_db/bvbrc_sludge` | 2,160 BV-BRC `sludge_genomes` sketched locally | `~/Documents/sludge/gtdb_taxonomy.json` (genome_id → ranks) |

```bash
./run_emilykin_mag_skani.sh          # sketch (if needed) + both searches + concordance
# or the stages individually:
python mag_skani_hits.py sketch --fasta-dir DIR --out skani_db/NAME
python mag_skani_hits.py search --mags DIR --db skani_db/NAME --db-name NAME --db-kind gtdb|bvbrc \
    --taxonomy TSV_OR_JSON --gtdbtk gtdbtk.bac120.summary.tsv --outdir OUT --topk 20
python mag_skani_hits.py concordance --hits OUT/mag_top20_skani_hits.NAME.json --gtdbtk TSV --outdir OUT
```

Outputs per DB (in `~/Documents/EmilyKin/mag_skani_hits/`): `mag_top20_skani_hits.<db>.json`
(**schema-compatible with `asv_top20_alignment_hits.json`** — `identity` = ANI/100, `align_score`
= ANI, `aligned_len` = AF_query·genome_len — so `select_references.py` consumes it unchanged with
the ANI-recalibrated `ANI_KNOBS`), `mag_skani_summary.<db>.csv` (AF-aware best hit + ANI novelty
class per MAG), `mag_skani_concordance.<db>.csv` + `concordance_by_rank.<db>.json` (per-rank
best-hit lineage vs the GTDB-Tk call), `run_stats.<db>.json`.

The **best hit is AF-aware** (highest ANI with `AF_query ≥ 15%`, else `low_AF_unresolved`) — the
guard from the EmilyKin server handoff, where one spurious high-ANI/near-zero-AF reference
outranked the true match for ~24 MAGs. ANI classes follow Table S6: `>=95` same species,
`85-95` putatively species-distinct, `<85` divergent, `low_AF_unresolved`, `no_hit`.
BV-BRC hits carry real BV-BRC genome_ids, so the synthetic-genome merge
(`select_references.py` → `build_synthetic_genomes.py`, PGFam gene provider) works end-to-end.

## Metagenome reads → MAGs — Kaiju-style LCA against genomes (`mag_read_lca.py`)

`mag_read_lca.py` classifies **reads** the way Kaiju does (all best-scoring database hits → their
lowest common ancestor), but against **genomic DNA instead of proteins**, and with the MAG logic
above: a synthetic GTDB tree whose leaves are the MAGs, same-species reference genomes credited
to the MAG they belong to (`genome_groups`, from the skani search), one alignment per genome, and
identity **tiers** that cap how deep a read may go (species leaf ≥ `t_species`, else family; below
the floor, unclassified). minimap2 (`-c`, secondaries kept so ties survive) is the seed-and-extend
engine; ties are decided on alignment score, tiers on read identity. Leaf credit and clade mass
are reported in separate columns, as read counts.

```bash
python mag_read_lca.py build --genomes MAG_DIR [--genomes REF_DIR ...] --taxonomy mag_taxonomy.json \
    [--taxonomy refs_manifest.tsv] [--genome-groups genome_groups.json] [--exclude @loo.txt] --out DB
python mag_read_lca.py classify --db DB --reads R.fastq --out OUT/sample [--preset sr] [--knobs-json K]
python mag_read_lca.py calibrate --db DB --split reads_split.tsv --full OUT/sample \
    --loo A:OUT/looA:@loo_A.txt --out calibration.json
```

`classify` writes `.reads.tsv` (columns 1–3 are Kaiju's `C/U`, read, taxid, so `kaiju2table` and
`kaiju2krona` read it with the DB's `nodes.dmp`/`names.dmp`), `.mags.tsv` (per-MAG leaf reads,
split into own-contig and reference-only), `.nodes.tsv`, `.rank_{genus,family}.tsv`,
`.summary.json` and a slim `.paf.gz` that `calibrate` and `--paf` reruns reuse. Thresholds are
per platform: the defaults and the leave-one-MAG-out calibration on CAN_2 nanopore reads are in
`kaiju_read_recruitment/NUCLEOTIDE_LCA.md`. Tests: `tests/test_mag_read_lca.py`.

`build` also writes the minimap2 index (`--no-index` skips it), and `classify` reuses it.
`--backend auto` (default) runs the alignment scoring on the GPU when `gpusw.warp` (gpuSW branch
`warp-cooperative-kernel`) and a CUDA device are present: minimap2 chains on the CPU, a
warp-cooperative banded kernel scores each read/genome window and returns minimap2-style
identity. Per 100k nanopore reads: 42.5 s (GPU) vs 61 s (`--backend cpu`, cached index) vs
102 s (index rebuilt), with 98.6% identical calls (`NUCLEOTIDE_LCA.md` §9).

## Source annotation of the synthetic genomes: BV-BRC (PATRIC) only (since 2026-11-13)

BV-BRC's `genome_feature` API returns two annotations per genome:
- `annotation=PATRIC`: BV-BRC's own RASTtk annotation. Every CDS has a `patric_id` (`fig|...`), and
  about 90% carry a `pgfam_id`.
- `annotation=RefSeq`: the NCBI PGAP annotation that BV-BRC imports. Its CDSs have no `pgfam_id`
  and an empty `patric_id`, except in some genomes, where BV-BRC sets it to the id of ANOTHER
  genome's PATRIC feature (below).

Up to git `3ce12d0`, `fast_build_genome` queried the CDSs with no annotation filter. About half of
the cached genomes therefore held both vocabularies, e.g. genome 670.2923: 6,120 PATRIC CDSs and
5,735 RefSeq CDSs, sharing only 80 product strings. Every synthetic genome now uses **BV-BRC PATRIC
annotation only**. There is no option to include RefSeq.
- `fast_build_genome` queries `eq(annotation,PATRIC)`. The full builder keeps only the
  `annotation == 'PATRIC'` rows that the codiffusion converter fetches (a run-time patch; the
  codiffusion file is unchanged).
- Every source genome dict, whether read from `bvbrc_cache/kbase_genome_cache/` or freshly built,
  passes through `build_synthetic_genomes.bvbrc_only()`. That function keeps a feature only if it
  is the genome's **own** PATRIC feature: it needs a `['PATRIC_id', id]` alias, and every such id
  must start with `fig|<that genome's id>.` (`is_bvbrc_feature`). The genome id is the dict's
  `id`, and a cache file must be named for it, otherwise the read raises. A non-empty id is not
  enough (next bullet). The callers are the serial and parallel builders,
  `deployment_d100/build_d100.py` and `reweight_build_e3.py`. A build **never rewrites** a cache
  file: files cached before the change still hold both annotations and are filtered on every read.
  New files hold PATRIC CDSs only. The exception is outside any build. 13 cache files proven
  truncated by the old 25,000-row window (below) and the 2 files holding another genome's ids
  (next bullet) were replaced atomically by complete PATRIC-only fetches, 13 + 2 in all. Each
  change is logged in `bvbrc_cache/CORRECTIONS_2026-11-13.json`.
- **Another genome's PATRIC ids (found and fixed 2026-11-13).** For some genomes (33 found),
  BV-BRC cross-references the imported RefSeq CDSs to a PATRIC feature of a DIFFERENT genome. Those
  rows carry a non-empty `fig|` id that is not the genome's own: all 6,160 RefSeq CDSs of 294.202
  carry `fig|294.71.peg.N`, and 57 of 44139.8's carry `fig|382639.5.peg.N`. Until the prefix rule,
  `bvbrc_only()` asked only for a non-empty id, so it kept them.
  - Two cache files held such rows: 294.202 and 44139.8. Both were re-fetched PATRIC-only, with
    reason `foreign_patric_id` in the log. 294.202 went from 12,452 to 6,292 features and from
    5,727 to 3,361 functions; 44139.8 from 6,928 to 3,529 features. The new files equal the old
    files' own-id features exactly.
  - Afterwards a scan of all 9,265 cache files found no foreign id and none that the filter lets
    through. In every file the old and the new rule now keep the same features.
  - One build made before the fix held such rows: EmilyKin `7ac9047b` (n = 44) in the
    BV-BRC-only d100 build, 1,926 of whose 13,061 functions came only from 294.202's RefSeq rows.
    That build was rebuilt the same day: `7ac9047b` now has 11,135 features, all of its sources'
    own, and no other ASV changed (`deployment_d100/README.md` section 10).
  - No PGFam cache holds RefSeq values, because no RefSeq row carries a `pgfam_id`. The cached
    PGFam sets of 294.202 and 44139.8 equal fresh fetches.
- So in a build made with this code, the merge, k/n (now over PATRIC CDSs only), core/accessory,
  `function_prevalence`, E3's product-match route and the source digests never see a RefSeq
  feature.
- Every manifest's `_meta.annotation` is `"BV-BRC PATRIC only (eq(annotation,PATRIC); cached dicts
  filtered on read)"`, in every `--pfunc` mode.
- `prefetch_gene_families.fetch_pgfams` also queries `eq(annotation,PATRIC)`. For a genome whose
  CDS rows fit the old 25,000-row window (below), the filter does not change its values, because
  RefSeq CDSs carry no `pgfam_id`. Checked 2026-11-13 on 200 random genomes of the shared PGFam
  cache, none of them over the window: 199 equal the cached list exactly. The 200th was cached as
  `[]`, and BV-BRC now returns 1,799 PGFams for it with or without the filter, so BV-BRC changed,
  not the filter. For the genomes over the window the cached values were truncated (below).

**The 25,000-row window (found 2026-11-13; fixed by paging).** Until 2026-11-13 both
`fast_build_genome` and `fetch_pgfams` sent ONE request with `limit(25000)` and no paging, and
without the annotation filter, so RefSeq rows counted toward the window too. Every genome whose CDS
rows exceeded it was cached **silently truncated**: either RefSeq rows filled part of the window,
or the PATRIC CDSs alone exceed 25,000 (62 genomes). An audit of every cached genome against exact
live counts found:
- **Genome cache:** 13 of 9,262 files (7 truncated by RefSeq rows, 6 over 25,000 PATRIC CDSs). Each
  missed 98-2,048 functions, and every cached file was a strict subset of the live data.
- **Shared PGFam cache:** 167 of 159,753 entries (105 by RefSeq rows, 62 by the PATRIC count). They
  miss a median 296 PGFams (6.3%), at most 5,417 (813.301) and up to 46.9% (165433.68). For
  example 1773.17156: 16,415 PATRIC + 8,585 RefSeq rows filled the window, giving 6,521 PGFams
  instead of 7,771. Copies of these lists sat in the d100 tie-set caches (11 EmilyKin, 19
  codiffusion), the interim `synthetic_genomes_d100_bvbrc` builds' `pfunc/pgfam_store.json`
  (deleted; rebuilt from the repaired caches as `synthetic_genomes_bvbrc_d100`,
  `deployment_d100/README.md` section 10) and some validation inputs.
- So the earlier statement here, that selection and the validations are unaffected because they
  read only PGFam sets, is **false for these genomes**. Selection (gene counts and novelty from
  PGFam sets) and the validations (gene capture, PICRUSt2, Stage E/O, the E3 panel gate) read
  truncated sets for them, before and after the BV-BRC-only change. For every other genome the
  sets are complete and unchanged.
- The fix: `prefetch_gene_families.fetch_patric_cds_rows` fetches all PATRIC CDS rows in pages of
  `limit(25000,start)` sorted by `feature_id`, until a short page. It raises, so that nothing is
  returned or cached, unless the rows equal the server's Content-Range total with no repeated
  `feature_id`; a page that fails mid-way raises too. `fast_build_genome`, `fetch_pgfams` and the
  `region_validation*/scripts/prefetch_pgfams.py` copies use it.
- **The repair (2026-11-13).** Every change was made atomically in place and logged in
  `bvbrc_cache/CORRECTIONS_2026-11-13.json` (genome, file, old and new size, reason):
  - **Shared PGFam cache: 1,006 entries.** These are the 167 truncated ones plus 839 empty lists
    that were stored fetch failures. Those 839 were cached as `[]` while the prefetchers saved any
    failed fetch as `[]`, and BV-BRC has PGFams for all of them. The other 963 empty lists are
    BV-BRC's own value (961 genomes have PATRIC CDSs but no PGFam, 2 have no CDS) and were kept.
  - **d100 tie-set caches:** 22 entries in EmilyKin (11 truncated, 11 empty lists) and 35 in
    codiffusion (19 + 16).
  - **Genome cache:** the 13 truncated files, and later the 2 files with another genome's ids
    (above), so 13 + 2.
  - **E3 clade catalogue:** rebuilt. It now includes the 839 genomes.

  The log is the record, and it holds the old values. Every replaced PGFam list is under
  `backup_old_values`. For every replaced genome-cache file the log has the old sha256 and the
  path of a verified gzip copy in `bvbrc_cache/CORRECTIONS_2026-11-13_backup/`, which also holds
  the old catalogue. Results computed from these caches before the repair keep the old sets for
  those genomes.

Measured on a 20-ASV smoke build (`deployment_d100/build_d100.py --selection`, 20 EmilyKin d100
audit records, the same selected genomes as the shipped build):
- **Features.** 63,051 in the shipped genomes, 34,864 after. The median ratio per genome is 0.556,
  ranging from 0.35 to 1.0. The ratio is 1.0 where the sources have no RefSeq CDSs.
- **PATRIC-only features.** Every feature and CDS has a non-empty `PATRIC_id` alias, in both copies.
- **n = 1 genomes.** In all 8, the function set equals the union of the source genome's PATRIC
  products (the n >= 2 genomes too).
- **PGFam resolution.** Features resolving to a PGFam rose from 45.5% to 82.2% over all 20 genomes.
  Over the 12 n >= 2 genomes that E3 reweighted it is 82.8%: own alias 74.7%, product match 8.2%.
- **Live check.** That build used only cached genomes, so it exercises the on-read filter. A live
  fetch of its 45 source genomes with the new query matched `bvbrc_only(cached file)` feature for
  feature in all 45; only the feature order differed, because the API order is not stable.

**Builds made before this change mix both vocabularies.** They are reproducible only from git at or
before `3ce12d0` (with the cache files of that time), not with this code. That covers every build so
far: the shipped `synthetic_genomes_d100` deployments, their `synthetic_genomes_d100_e3` re-weightings,
the 20-hit builds, and the KBase uploads made from them. `--pfunc kn` no longer reproduces any of them.
- `reweight_build_e3.py` refuses a source build without the annotation stamp, and writes nothing.
- `upload_kbase_genomes.py` refuses such a build (exit 1) before reading the token or contacting
  KBase, in every mode including `--dry-run`, so nothing is uploaded. There is no override.
- **The uploader's feature gate (2026-11-13).** The stamp records which query a build used, not
  where each feature came from. So the uploader also refuses a stamped build if any feature or CDS
  fails the check below (exit 1, before the token, in every mode, no override).
  - The check: the `PATRIC_id` must be present, non-empty, and start with `fig|<g>.` for one of
    that ASV's source genomes (`provenance/<asv>.json` `genomes`, which must equal the manifest
    entry's).
  - It reads every built `<asv>.json` once, one file at a time, in 8 processes
    (`--gate-workers`). For the EmilyKin d100 build (3,755 genomes, 13.7 M features and CDSs) that
    took 37 s.
  - It refused that build's first version on `7ac9047b` alone (4,040 features and CDSs with
    294.71's ids). The rebuilt EmilyKin build and the codiffusion build pass.
  - The gate is per ASV: an id of any of the ASV's sources passes. The per-genome rule is
    `bvbrc_only`'s.
- Re-running `deployment_d100/d100_pipeline.sh` makes a new BV-BRC-only build into a NEW `SYN`
  (`deployment_d100/README.md`).

## Feature probability of the synthetic genomes: E3 (default since 2026-11-12)

The synthetic-genome builders (`build_synthetic_genomes.py`, `build_synthetic_genomes_parallel.py`,
`deployment_d100/build_d100.py`) give every merged feature a probability `p`, which prFBA's objective
turns into a reaction cost. The merge's own value is **k/n**, the share of the ASV's n built source
genomes carrying the feature's BV-BRC product string. **E3** (`pfunc_estimator.py`, selected in Stage E
and tuned in Stage O, `region_validation/shared_reference/`) replaces it with an identity-weighted vote
of the ASV's 16S neighbours. The neighbours are the selected references, then the stage-0 survivors of
the first 100 audit hits, one per BV-BRC species, K = 100, w = exp(-(id1 - id)/0.02). The vote asks
whether each neighbour's BV-BRC PGFam set contains the feature's PGFam. It is shrunk toward the PGFam
prevalence of the anchor's NCBI family, else order (alpha = 2; at least 3 member species, at most 100,
one genome per species). The anchor is the first selected reference that built. A reference that failed
to build stays a neighbour.

**Scope: every selection size, n = 1 included (since 2026-12-17).** E3 replaces the merge's own value
for every ASV that resolves a PGFam, whatever its number of built source genomes. `--pfunc-min-n`
is the floor and its default is now **1**; `--pfunc-min-n 2` reproduces the earlier builds exactly.
Andrew's decision of 2026-12-17 (~9:45 AM CST, "proceed with E3 even for n=1"), taken with the
consensus vote (next section). Before it, n = 1 kept k/n (= 1.0) because Stage O had measured the
flux gain only at n >= 2:
- n >= 2: truth-absent flux falls by 0.0172 [0.0118, 0.0221] of D (held-out confirm half).
- n = 1: confirm half -0.0048 [-0.0113, +0.0063]; the tune half's gain did not replicate.

n = 1 is 62.5% (EmilyKin) / 67.9% (codiffusion) of the deployed genomes, so the change moves most of
them off 1.0. No flux measurement supports the n = 1 arm: the Stage O n = 1 stratum above did not
replicate, and the 10k gate below is an n >= 2 setting. A flux test at n = 1 was pre-declared on
2026-12-17, before any n = 1 E3-weighted solution was computed
(`gem_flux_validation/E3_N1_FLUX_PREDECLARE.md`, written by the taxfold session, uncommitted).

**A single source genome is not priced by E3 since 2026-12-30 (`--e3-n1 off`, the default).** That
pre-declared test ran (result: `gem_flux_validation/e3_n1/RESULT.md` in the `prFBA-votemag` worktree, on the
2026-12-17 PGFam vote content). E3 at n = 1 was worse than uniform p = 1 on full-length 16S (internal-flux
Ruzicka, mean -0.0150, BH q = 0.0006), inconclusive on V4 (-0.0031), and none of the eight primary or
secondary means favored E3. Andrew's rule (2026-12-30, decision 5): "if E3 has a demonstrable negative impact on
16S then omit it for 16S". So a genome built from ONE source genome now has p = 1 on every feature and CDS
(arm A of the test):
- in every key E3 prices: the `pgfam` key with `--pfunc e3` (union genomes, vote genomes, and the union genome a
  vote falls back to) and `role` / `string` with `--content-pricing e3`;
- a union genome's k/n is already 1.0 at n = 1, so an n = 1 union genome is the one `--pfunc kn` builds, as in
  the union builds of 2026-11-13 (`--pfunc-min-n 2`); with `--e3-n1 on` at the default `--pfunc-min-n 1` it had E3
  values instead (20 n = 1 union genomes of the codiffusion audit: 21,771 of 25,763 features below 1.0, mean
  0.71). A vote genome's initial p (the vote's q) is kept in provenance `probability_initial`;
- n is the number of BUILT reps, as for E3's `--pfunc-min-n` gate: a selection whose other reps fail to build
  is priced as n = 1 (p = 1), while the flux test took n from the selection size. No deployed genome has a
  failed rep today (0 in all six d100 builds, the shipped, the BV-BRC-only union and the PGFam vote build of
  each deployment: 3,276 codiffusion and 3,950 EmilyKin records each; checked 2026-12-30);
- n >= 2, `q` and `kn` pricing (no E3), and the MAG pipeline (it passes no `pfunc` and no content) are unchanged;
- stamps: `_meta.pfunc.e3_n1 = "off"` (absent = on), and the vote's rule id ends `p=E3(n>=2)/1(n=1)` or
  `p=E3[role](n>=2)/1(n=1)`; the out-dir guard refuses mixing the two settings in one directory;
- `--e3-n1 on` restores E3 at n = 1, the builds of 2026-12-17 to 2026-12-30, byte for byte
  (`d100_pipeline.sh`: `E3_N1=on`). The library default stays on (`PfuncContext`, `ContentContext`,
  `prepare_pfunc`, `prepare_content`, the stamp functions), so code that builds the contexts itself is unchanged.
The test used PGFam-key vote content; role-key E3 at n = 1 was never tested in flux, and the rule covers it by
Andrew's "omit it for 16S".

Practical consequence: the anchor set grows, so the shared PGFam store and the clade catalogue work
grow with it (genomes in the E3 store: EmilyKin 30,807 at min_n 1 vs 21,026 at min_n 2; codiffusion
29,782 vs 20,823).
More anchors need taxopy's NCBI taxdump for the family/order fallback, so the deployment pipeline now
links `nodes.dmp`, `names.dmp` and `merged.dmp` into the tree before the build (no download is ever
attempted; a missing dump stops the run).

**Validation gate (passed; `region_validation_d100/data/pfunc_e3_gate.json`).** This is the production
implementation on the 10k panel, in its own PGFam namespace. Setting: self-exclusion at 0.987,
n >= 2; 19,542 amplicons, 6,891 source genomes. E3 (species dedup) minus k/n:
- Brier -0.0520 [-0.0536, -0.0505]
- AUROC +0.0501 [+0.0484, +0.0519]

CIs are 95%, by bootstrap over source genomes. Two caveats from the gate review:
- The gain shrinks with n: dBrier -0.100 at n = 2, -0.062 at n = 3, -0.023 at n >= 4.
- About 48% of the Brier gain is calibration that a recalibrated k/n would also get. The AUROC gain
  survives recalibration.

> **Re-score 2026-11-16.** The gate figures above were re-derived from the gate re-run on the repaired BV-BRC PGFam cache (2026-11-13 repair; re-score R2.1: `pfunc_e3_gate.json`, `pfunc_e3_gate/review_recompute.json`). Changes: 19,158 -> 19,542 amplicons, 6,776 -> 6,891 source genomes, dBrier -0.0530 -> -0.0520, dAUROC +0.0538 -> +0.0501, calibration share of the Brier gain about 45% -> about 48%; both gate criteria still pass. The Stage O figures in the scope paragraph above were re-run on the repaired inputs (R4.3) and are unchanged at print precision. The smoke-build, deployment and downstream figures elsewhere in this file describe builds, not the re-scored benchmarks, and are unchanged.

**Namespace and reach.** E3 works on PGFams. A merged feature's family comes from its own `PGFAM`
alias, else from the PGFams of source-genome CDSs with the same product string. Features with neither
keep k/n.
- **Since the BV-BRC-only rule (2026-11-13):** about 17% of features keep k/n. On the 20-ASV smoke
  build, 82.8% of the 12 n >= 2 genomes' features resolve (own alias 74.7%, product match 8.2%).
  This is a 20-ASV estimate, not a deployment figure.
- **Before the rule:** about 55% kept k/n (55.2% over all 1,410 EmilyKin d100 n >= 2 ASVs). Those
  builds mixed in RefSeq CDSs, and a merged feature that a RefSeq CDS introduced has no PGFAM alias.

A reaction's p is the maximum over its genes, so E3 and k/n values mix there. With `--builder full`,
no feature should resolve to a PGFam, so E3 would keep k/n everywhere: the converter keeps PGFams out
of the feature aliases. This is inferred from the converter's code and was not run; the builder
warns.

**Flags** (all three builders; `build_d100.py` passes them through):

| flag | meaning |
|---|---|
| `--pfunc {e3,kn}` | default **e3**; `kn` keeps k/n everywhere: the genome, provenance and taxonomy files and the manifest entries are byte-identical to the same code's build without E3. The manifest `_meta` gains `pfunc: {estimator: kn, estimator_id: k/n, gating_rule, min_n}` plus the two input stamps below. Neither mode reproduces a build made at or before `3ce12d0`, because those mix RefSeq features |
| `--pfunc-min-n 2` | E3 only for ASVs with at least this many built source genomes |
| `--e3-n1 {off,on}` | default **off** since 2026-12-30: a genome built from one source genome has p = 1 on every feature, no E3; `on` = E3 at n = 1 too (2026-12-17 to 2026-12-30) |
| `--pfunc-dedup {species,genome}` | neighbour dedup (default species) |
| `--pfunc-pgfam-cache` | shared PGFam cache `bvbrc_cache/genome_gene_families.json`, streamed with ijson, never loaded whole or written (not `--gene-cache`, which a d100 build points at its small tie-set file) |
| `--pfunc-catalogue` | E3 clade catalogue `bvbrc_cache/e3_clade_catalogue.json`; `PRGR_PGFAM_CATALOGUE` changes this default for every step that reads it |
| `--pfunc-allow-stale-catalogue` | continue with a catalogue that does not match the PGFam cache |
| `--pfunc-no-fetch` | do not fetch PGFam sets missing from the cache from BV-BRC |
| `--pfunc-fetch-workers 8` | fetch threads |

The catalogue check runs **before selection**. An e3 run stops, printing the rebuild command, if the
catalogue is missing or no longer matches the PGFam cache (size and mtime). The rebuild takes about
45 s and 2.7 GB. It writes `bvbrc_cache/e3_clade_catalogue.json` (the `--out` default). That
in-place rebuild is for a catalogue that no longer matches the cache. A catalogue refused as made before
the merged.dmp repair is rebuilt into a new file instead (see "What is refused" below); for that one,
use the command the refusal prints, or `rebuild-command --out <new file>`:
```bash
/home/freiburger/Documents/py_venv/bin/python /home/freiburger/Documents/prFBA/pfunc_estimator.py rebuild-command   # prints the line below, with explicit --cache/--out
systemd-run --user --unit=e3-catalogue-$(date +%s) --collect -p MemoryMax=8G -p MemorySwapMax=0 \
  -p WorkingDirectory=/home/freiburger/Documents/prFBA --wait --pipe \
  /home/freiburger/Documents/py_venv/bin/python /home/freiburger/Documents/prFBA/pfunc_estimator.py build-catalogue
```
Sometimes the run's own selection or prefetch writes new genomes into the PGFam cache. That happens
with a `--gene-cache` equal to the shared cache, the serial builder's default. The run then warns and
records `staled_by_this_run`. Rebuild the catalogue before the next run.

With every needed genome cached, an e3 build makes no network call. A genome that cannot be fetched is
left out of the neighbour list and the prior, and is counted in `_meta.pfunc.pgfam_store`.

**Outputs.**
- `OUT/pfunc/pgfam_store.json` holds the slim PGFam sets the run used.
- `OUT/pfunc/pgfam_fetched.json` holds the genomes fetched from BV-BRC. It is never written to the
  shared cache, and a failed fetch is never stored.
- For E3 genomes, `provenance/{asv}.json` gains:
  - `probability_kn`: the replaced k/n values;
  - `pfunc`: the full diagnostics, including the clade rank, neighbour and member coverage, the anchor,
    `reps_not_built`, `anchor_built` and per-source `source_digests`.
- Each manifest entry gets a `pfunc` summary, with the reason whenever E3 was not applied.
- `_meta.pfunc` holds the estimator, its parameters, the gating rule, `code_provenance` (sha256 of
  `pfunc_estimator.py` and the builder files, git HEAD, dirty flag), the catalogue and store
  provenance, and counts.
- If E3 raises for an ASV, that genome keeps k/n with the reason `error: ...`. It is never lost.

**Input stamps (every build, `--pfunc kn` too).** They let the retro tool below tell whether a
build's inputs changed since. No per-ASV file changes.
- `_meta.selection_stamp`: `{sha256, size, mtime_ns}` of the selection audit, taken when the build
  reads it (`--selection`) or writes it (`--hits`). The parallel builder's `--hits --limit` run writes
  no audit and stamps `null`.
- `OUT/pfunc/source_digests.json`: `{genome_id: source_digest}` for every built source genome
  (`pfunc_estimator.source_digest`, a sha256 over the genome's sorted (function, PGFam) pairs),
  computed on the genome dicts as loaded, before the merge. `_meta.source_digests` records the file,
  the count and any genome whose digest differed between two ASVs of one run (stored as `null`).
- Cost: the digests add about 10% builder CPU. Measured on a serial `--pfunc kn` build of the first
  300 EmilyKin d100 ASVs: 210.8 s user time before, 232.5 s after. The per-ASV files stayed
  byte-identical 286/286.

**Applying E3 to an existing k/n build** (copy-on-write: only a NEW directory is written; the same
code as at build time). The source must be a BV-BRC PATRIC-only `--pfunc kn` build, i.e. its manifest
`_meta.annotation` must equal the stamp above. Any other build is refused before anything is written.
That includes the shipped `synthetic_genomes_d100` builds, which the tool re-weighted on 2026-11-12
into `synthetic_genomes_d100_e3` before the rule. Rebuild such a build instead; the rebuild applies
E3 by default.
```bash
systemd-run --user --unit=e3-retro-$(date +%s) --collect -p MemoryMax=40G -p MemorySwapMax=0 \
  -p WorkingDirectory=/home/freiburger/Documents/prFBA --wait --pipe \
  /home/freiburger/Documents/py_venv/bin/python /home/freiburger/Documents/prFBA/reweight_build_e3.py \
    --build-dir BUILD_KN --out-dir BUILD_KN_e3 --procs 8   # [--limit N] [--asvs LIST]
```
The retro tool reads the source genomes BV-BRC PATRIC-only, as the builders do. It applies E3 only
where the build's inputs are unchanged. Exactly these are checked, in this order:
1. **The selection audit (whole run).** For a build with `_meta.selection_stamp`: the audit's
   sha256 now must equal the stamp. Otherwise every built ASV in scope, n = 1 included, is copied
   unchanged (k/n) with `inputs drifted since build: selection audit`, and nothing is streamed or
   fetched. For a legacy build without the stamp: the run **stops before writing anything** if the
   audit's mtime is newer than the source manifest's, unless `--allow-audit-newer` (a warning,
   recorded in `_meta.pfunc.input_checks.selection_audit`). This is the only check on the audit's content
   beyond the selected genomes. A legacy build whose audit was rewritten but kept an older mtime is
   not caught. Every real build without the stamps (made before 2026-11-12) also lacks the
   annotation stamp and is refused before this check. The legacy rules therefore apply only to a
   stamped manifest that has lost its input stamps.
2. **Per ASV with n >= 2**, each failure copying that ASV unchanged (k/n):
   - `selected genomes`: the audit record's selected genome ids equal the built plus failed ones;
   - every built source genome is in `--genome-cache-dir` (else `source genome(s) missing from the
     genome cache`);
   - `function_prevalence` of the cached source genomes equals the provenance's;
   - `source digest`: with the build's `pfunc/source_digests.json`, each cached source genome's digest
     equals the recorded one (this also catches a changed PGFam alias alone). A legacy build without
     that file instead fails the ASV with `source genome cache newer than build` when any of its
     cached source-genome files has an mtime newer than the source manifest's, unless
     `--allow-cache-newer`. A scratch copy of the cache made without preserving mtimes trips this,
     so check such a copy and then pass the flag.
   The reason is `inputs drifted since build: <which>`, and the ids involved go to the entry's
   `pfunc.drift_genomes`.

Other cases:
- A record missing from the audit gets `record not in selection audit`.
- An ASV that raises is copied unchanged with `error: ...`.
- After every ASV, its `{asv}.json`, `genome_objects/` and `provenance/` outputs are parsed. If one is
  missing or unparseable (a source build that was already broken), the entry becomes `failed`, with
  the reason in `error`. The exit code is then 1, as it is when an ASV raises.

The tool does not write `mapping_provenance.json` or the abstention reports. Re-run
`write_mapping_provenance.py` on the new directory.

**Memory.** Measured on the full EmilyKin d100 retro (the mixed-annotation build, before the rule):
1,410 ASVs, 20,697 genomes, store file 0.69 GB,
354 s at `--procs 8`. That was before the per-ASV output parse was added. The parse costs about 94 ms
per built ASV (measured serially on 300 EmilyKin ASVs), about 6 CPU-minutes, or roughly 45 s at
`--procs 8`, for all 3,755 built EmilyKin genomes. The parent's RSS was 3.1 GB and each worker's PSS 0.6-0.8 GB; the workers share
the store copy-on-write through fork. The cgroup's `memory.peak` reached a 40G MemoryMax through page
cache (the 5 GB cache stream and the written genomes), not process memory. Run full builds and retros
under `systemd-run --user ... -p MemoryMax=40G -p MemorySwapMax=0`.

A build cannot know before the merge which references will build, so its store also holds the clade
members of every selected reference. That is about 13% more genomes than the retro tool's exact scope
(EmilyKin 23,709 vs 21,003; codiffusion 23,262 vs 20,774), all already in the cache. An e3 `--hits`
build therefore adds about 3-3.5 GB for the store to the parent; that full path was not measured at
deployment scale. The NCBI taxdump (several GB) is loaded only when an anchor is outside the catalogue.

**KBase.** `upload_kbase_genomes.py` records the estimator for E3 builds only, as provenance
`method_params[0].feature_probability` (the `_meta.pfunc` stamp) and ws metadata
`probability_estimator`. k/n uploads are unchanged. Objects are named by ASV and an existing name is
skipped, so an E3 rebuild of an already uploaded build needs a **new workspace or new object names**.

For a BV-BRC PATRIC-only build, the uploader also states that the functions are BV-BRC (PATRIC)
annotations. It does so in the RAST ontology event, the genome notes, the provenance description and
`method_params[0].function_annotation`, ws metadata `function_annotation`, and the GenomeSet
description. `write_mapping_provenance.py` says the same in its build-stage method text. For a build
made before the rule, `write_mapping_provenance.py` describes the functions as mixed PATRIC + RefSeq,
and the uploader refuses it (exit 1, nothing uploaded). The stamp certifies the vocabulary, not that
every source genome was fetched complete (see the 25,000-row window above).

**The tuned objective.** `prfba_objective.run_prfba(model, environment)` is prFBA's recommended prFBA
call, with the Stage O configuration `est/lin/G0/X1`:
- `TUNED_PRFBA_KWARGS`: ex_weight=1, min_prob=0.01, prob_exp=1, missing_probability=0.0, biomass bio1.
- `set_reaction_probabilities(model, feature_probabilities)` puts the genome's p onto the reactions.

It needs the ModelSEEDpy branch `fix-prfba-single-model` (`PYTHONPATH=~/Documents/ModelSEEDpy-prfba`).
The released library raises a clear ImportError.

Caveat on ex_weight=1: an import then costs the same as a gene-less reaction, so total exchange flux
rises, by +2.50 [+1.20, +3.39] units against a median of about 165. Which nutrients are taken up more
was not recorded, so check it against measured exchange data before relying on it. `tuned=False` or
`ex_weight=100` keeps the shipped exchange term. ModelSEEDpy's library default (ex_weight=100) is
unchanged, because other callers (community studies) use it.

Downstream users of p were not re-run with E3 (codiffusion's community gapfill penalty 2 - p,
ek_pipeline evidence filters). `deployment_d100/downstream_e3/` measures what E3 would change in
them. It was run first on the mixed-annotation d100 builds (`results/`, 2026-11-12) and again on the
BV-BRC-only builds (`results_bvbrc/`, 2026-11-13; re-run on the builds from the repaired caches,
`deployment_d100/README.md` section 10), where every k/n-vs-E3 conclusion held:
- penalties change for 1.17% of candidates;
- growth is unchanged;
- a median 1.7% of flux re-routes.

Its part 4 also measures what dropping the RefSeq CDSs does to k/n draft models:
- 0.76% of draft reactions are lost and none gained;
- 4.6% of GPRs lose genes;
- after gapfilling, growth changes by more than 2% in 6 of 90 genomes.

`METHODS.md` covers the embedding space and does not describe p(function).

## Gene content of the synthetic genomes: the consensus vote (`--content vote`, since 2026-12-17)

All three builders take `--content {union,vote}`. **`union` is the merge described above** (the
default up to 2026-12-20; `vote` is `build_synthetic_genomes.CONTENT_DEFAULT` since) and is
byte-identical to this code before the flag existed: no manifest key is added. **`--content vote`** replaces each answered
ASV's gene content by the consensus vote that Andrew adopted on 2026-12-16 (`consensus_vote.py`,
ported from `region_validation/shared_reference/picrust2_matching_review/consensus/`, benchmark of
2026-12-11). Since 2026-12-30 the vote's default key is `role`, the function strings (next
section); the PGFam vote this section describes is `--content-key pgfam`. Its rule id goes into the
manifest `_meta.content`:

```
VOTE|K=100|tau=0.02|species|reps_first=False|THR=0.5-1e-12|PGFam|TOPC=8|F2=reps|p=E3(n>=1)
```

- **Vote.** An identity-weighted PGFam vote over the ASV's 16S neighbours — the first 100 audit
  decisions, stage-0 survivors, one genome per BV-BRC species, reps **not** first, K = 100,
  w = exp(-(id1 - id)/0.02). A family enters at q >= 0.5 - 1e-12. Neighbours absent from the PGFam
  store, or with an empty set, are dropped and q is renormalised over the rest.
- **Donors.** A voted family enters with the function strings of its **first carrier** in weight
  order (at most 8 considered) whose BV-BRC PATRIC dict actually holds that family. A carrier not in
  the genome cache is fetched with an atomic write. With `--content-no-fetch` an uncached carrier
  is skipped and the next of the family's (at most 8) carriers is tried; the family is dropped, and
  counted in `n_no_donor_families`, only when none of them is usable.
- **F2.** The built references' PGFam-less functions are kept as they are.
- **Unchanged:** abstention (the selector's `n_selected == 0`), the reference set, and the taxonomy
  (still the merge of the built references). Provenance `genomes` stays the built references and
  `donor_genomes` lists the donors.
- **Pricing.** n is the number of built references. The initial p is the vote q for a voted function
  (max over the families that donate it) and k/n for an F2 function. With `--pfunc e3` the released
  E3 then re-prices the vote genome at **every n** (sources = references + donors); a feature E3 does
  not price (no PGFam, E3 = 0, no estimate) keeps its initial p. `--pfunc kn` keeps the initial p
  everywhere. E3 resolves a feature's PGFam as in a union build (its own PGFAM alias, else a product
  match against the sources), so two cases follow "E3 overrides wherever it is nonzero" (kept by
  Andrew, 2026-12-17): a voted function that a built reference also carries is priced on that
  reference's PGFam, and an F2 function whose product matches a PGFam-carrying feature of a reference
  or a donor is E3-priced, not k/n.
- **Stamps.** `_meta.pfunc.gating_rule` of a vote build names both kinds of genome: vote genomes keep
  the vote's initial p where E3 does not price, union-fallback genomes keep k/n. The uploader gives a
  fallback genome the union gating rule in its KBase provenance (`feature_probability`), and its
  notes the union `Feature.probability` text. A `--pfunc kn` vote build stamps
  `pfunc_estimator.KN_VOTE_GATING_RULE` instead of "k/n everywhere".
- **Fallbacks.** An answered ASV with no usable neighbour, an **empty vote** (no voted family with a
  donor and no F2 function — the D6 extension Andrew decided on 2026-12-17), or any error in the vote
  path keeps the **union** genome, with the reason in the manifest entry (`content.applied: false`).
  An E3 **pricing** failure is not a fallback: the vote genome ships at its initial p with
  `content.pricing_error: true`, counted in `_meta.content_meta.n_pricing_errors`. Neither case
  changes the exit code, so a build can finish rc = 0 with pricing errors — check `n_pricing_errors`.
- **Store.** One PGFam-store pass covers both neighbour orders (the vote's and E3's), so an e3 vote
  build streams the shared cache once.
- `--content vote` needs `--builder fast`. `reweight_build_e3.py` refuses vote builds (apply the vote
  at build time, into a new directory).

**Outputs.** `_meta.content` (the rule id), `_meta.content_meta` (parameters, the donor and pricing
rules in words, `code_provenance` for `consensus_vote.py` and the builders, the store record,
`n_applied`, `not_applied_by_reason`, `n_no_donor_families`, `n_donor_fallthroughs`,
`n_pricing_errors`, `pricing_feature_counts`), a per-entry `content` summary, and in
`provenance/{asv}.json` the keys `donor_genomes`, `content` and `probability_initial` (the initial p
of every feature E3 re-priced).

**Status.** The vote is the default gene content since 2026-12-20 (`CONTENT_DEFAULT = "vote"`; Andrew: "use the
consensus as the default for probabilistic genome reconstruction, given its matched performance compared with
PICRUSt"); pass `--content union` for the merge. From 2026-12-20 to 2026-12-30 the default vote was this PGFam
vote; since 2026-12-30 it is the function-string (`role`) vote, and `--content-key pgfam --e3-n1 on` reproduces the
earlier default's rule (`--content-key pgfam` alone prices a genome built from one source genome at p = 1). A builder refuses to write one content into an existing build of
the other. `build_for_asv` without a content argument (the MAG pipeline) stays the union. The two depth-100
deployments are rebuilt with it into new directories — `deployment_d100/README.md` section 12 has the
scripts, the private genome-cache overlay, the resource numbers and the upload.

## Function-string records: where they are, and getting them ready (the default vote key since 2026-12-30)

`--content-key role` / `string` and `--selection-key role` / `string` read one record per genome (its
BV-BRC function strings, `function_strings.py`) instead of the PGFam cache.

**The default (Andrew, 2026-12-30: "yes" to making the function-string vote the default).** A vote build
with no `--content-key` is `--content-key role --content-pricing e3 --pfunc kn`: the single functions of the
RAST product text (multi-function strings split), priced by E3 in the function namespace
(`pfunc_strings.py`), as the codiffusion deployment uploaded on 2026-12-25 was. The builders resolve the three
together (`build_synthetic_genomes.resolve_content_defaults`) right after reading the arguments, and never
change a value given on the command line: `--content-key role --pfunc e3` is still refused (the PGFam E3 prices
PGFam features). A union build resolves to the `pgfam` key and `--pfunc e3`, as before.
- **The PGFam vote rule** (the default vote of 2026-12-20 to 2026-12-30): add `--content-key pgfam --e3-n1 on`
  (`d100_pipeline.sh`: `CONTENT_KEY=pgfam E3_N1=on`, which `run_codif_vote_d100.sh` and
  `run_emilykin_vote_d100.sh` pin; `--e3-n1 on` because those builds priced n = 1 with E3, see the single
  source genome rule above). The flags reproduce the rule, not the builds of that period: a build made now
  reads the merged.dmp-repaired lineages and catalog, so its genomes differ, and the two wrappers do not
  build as they stand, because their `SELECTION_IN` (the 2026-11-13 union audits) is refused by the lineage
  check: they need a post-fix union audit first. A function-string build made before the switch with no `--content-pricing` was
  priced `q`: pass `--content-pricing q`; one priced `e3` (the 2026-12-24/25 deployments) also needs `--e3-n1 on`.
- **Not changed:** the selection key stays `pgfam` (`--selection-key`), the record sources stay BV-BRC
  (`--content-sources bvbrc`), `--content-near-empty` stays `keep`, and no record is fetched unless
  `--content-function-fetch` asks. The approved 2026-12-24 role builds also passed `--selection-key role`,
  which a default build does not.
- A role vote prices its union-fallback genomes (a built reference without a record) with `--pfunc kn`, k/n,
  where a PGFam vote build priced them with E3; the 2026-12-24 builds did the same.
- The library defaults stay `pgfam` / `q` (`CONTENT_KEY_DEFAULT`, `CONTENT_PRICING_DEFAULT`,
  `consensus_vote.KEY_DEFAULT`, the keyword defaults of `prepare_content`, `ContentContext` and the stamps), so
  code that builds the contexts itself (`port_check.py`, the region-validation gates, `mag_pipeline`) is
  unchanged.

**Where.** `bvbrc_cache/function_strings/` (untracked): `records/`, the index `fv_index.sqlite`, and the E3
clade catalogue `e3_clade_catalogue_fv.json`. `PRGR_FUNCTION_DIRS`, `PRGR_FUNCTION_INDEX`,
`PRGR_FUNCTION_CATALOGUE` and the builder options override them. While `records/` is not there, the
defaults are the scratch store the records were first fetched into, and a notice on stderr says so.

**Installed 2026-12-30** in the live tree's `bvbrc_cache/function_strings/` (copy of the scratch store, 168,367
records, 51 s), with its clade catalogue rebuilt there with merged.dmp (`--no-resume`, 36 s, 168,358 genomes).
What that wrote (measured 2026-12-30): `records/` (168,367 files, 11 GB, real copies with one link each),
`fv_index.sqlite` (4.6 GB) and `e3_clade_catalogue_fv.json` (14 MB), plus the PGFam catalog rebuilt with
merged.dmp beside the old one, `bvbrc_cache/e3_clade_catalogue.ncbi-merged-v1.json` (11 MB): 168,370 files,
about 15.4 GiB (16.5 GB). The filesystem that holds `bvbrc_cache` had 598 GB free at 10:04 PM CST that day.
A git worktree has no `bvbrc_cache`, so its builds and tests name the store with the three `PRGR_FUNCTION_*`
variables (without them a builder falls back to the scratch store, whose catalog predates merged.dmp and is
refused). `deployment_d100/d100_pipeline.sh` does this itself: in a tree without the store it passes the live
tree's records, index and catalog to the builder, unless any of them is given.

**Install** the scratch store there, once, from the checkout that will build (`--to DIR` for another place):
```bash
python prepare_function_records.py install                    # --mode copy, hardlink or symlink
python prepare_function_records.py status                     # where it is; is the catalogue current?
```
- Space, on 2026-12-23 (168,367 records): 16.5 GB, of which records 11.7 GB and index 4.9 GB; a new
  record adds about 0.1 MB in all. The full copy took about 2 minutes on one NVMe drive.
- `hardlink` needs only the index's 4.9 GB, and works on one file system only. `symlink` needs nothing,
  and the files stay in scratch. Where `bvbrc_cache` is a mount of another drive, use `copy`.
- Sizes and modification times are kept, so the index is not rebuilt and the catalogue stays valid.
- `status` exits 0 only when the catalogue was built from exactly the records now in the store; otherwise it
  prints what changed and the command that rebuilds it (40 s for 2,100 new records).

**Before a deployment-scale build.** A genome without a record is dropped from the vote and counted, and a
tied genome without one stops the selection. Nothing is fetched unless it is asked for:
```bash
python build_synthetic_genomes_parallel.py ... --content-function-dry-run missing.txt   # exit 1: some are
python function_strings.py index --ids missing.txt --fetch    # BV-BRC, read-only, 2 requests at once
python prepare_function_records.py status                     # then run the rebuild command it prints
python build_synthetic_genomes_parallel.py ... --content-function-fetch
```
- The dry run counts the tied, selected, voting and clade genomes, and writes nothing but the list.
- `--content-function-fetch` fetches whatever is still missing, the tied genomes before the selection and
  the others after it. A failed request stops the run before the build, and the same command goes on from
  there; a genome BV-BRC has no annotation for is counted. `_meta.function_records` has the numbers.

## Domain filter of the hit lists (`--domain-filter species`, opt-in, since 2026-12-24)

Some references carry a 16S gene of the wrong domain: a bacterial genome whose assembly holds an
archaeal 16S, or the reverse. An ASV then hits genomes of both domains, and a genome of the wrong domain
can be selected, vote and be priced. The filter removes those hits before anything else reads them.
Andrew approved the rule on 2026-12-24.

**Rule** (`select_references.DomainFilter`). For each ASV, count the distinct NCBI species among its
bacterial hits and among its archaeal hits. Each count is unweighted and comes from the genome's taxid
in the NCBI taxdump. The domain with more species wins, and the other domain's hits are dropped. That
happens before the selection, the vote's neighbours, E3's neighbours, the tie lists and the abstention
rule, so a dropped hit is used nowhere. Nothing is dropped when:
- the counts are equal (`tie`), 1 against 1 included;
- the ASV has no bacterial or archaeal hit (`unresolved`), or no hits at all (`no_hits`);
- all its hits are of one domain (`sole_domain`).

A hit of a third domain, of no domain, or with a taxid the dump does not hold, is counted on neither
side and never dropped. The audit counts the last two together as `hits_unknown_taxid`. The taxdump is
the one every PrGR lineage uses: `nodes.dmp`, `names.dmp` and `merged.dmp`. A taxid that NCBI retired is
read as the taxid it was merged into (see "Retired NCBI taxids" below).

Before that repair the filter read only `nodes.dmp` and `names.dmp`. On the two depth-100 deployments,
2,731 and 3,702 hits then had a taxid the dump did not hold (0.8% and 0.9% of all hits). Across both,
629 of these 630 taxids were retired ids. The remaining one is "metagenome" (256318), which the dump
holds under no domain, so it stays unknown.

With the selection held fixed, reading `merged.dmp` changed none of the filter's decisions on either
deployment (measured 2026-12-24). It caught one more genome of the dropped domain: a selected genome in
one codiffusion ASV, holding 0.003% of that deployment's summed abundance. It also removed 17 codiffusion
and 25 EmilyKin vote-neighbour entries. The retired ids also changed the selection itself, which that
measure did not cover (next section).

A dump that cannot be loaded stops the run. It is not read as "unknown taxid".

**Where.** `--domain-filter {none,species}` on `build_synthetic_genomes.py`,
`build_synthetic_genomes_parallel.py` and `deployment_d100/build_d100.py`. The default is `none`, which
touches no hit list and writes nothing new. Two more options:
- `--domain-map JSON`: a cache of taxid → (domain, species). The dumps take about 30 s and 2.7 GB to
  load, and with the cache they load only for taxids it lacks. The cache carries the size and mtime of
  all three dump files and the taxid rule `ncbi-merged-v1`. A map of another dump is refused, and so is
  a map written before the retired-taxid repair (no rule in its stamp): pass a new path, and the run
  writes a new map there. Leave the old file alone while code from before the repair still uses it:
  that code would rewrite a map at the same path with its own, older stamp.
- `--domain-taxdump DIR`: another directory holding the three dump files. It is accepted only with
  `--domain-filter species`, and the run's lineage repair reads the same directory. The other steps
  of a build (E3 catalogue lookups, the `--selection` audit check, the deployment scripts) read
  `PRGR_TAXDUMP_DIR` or the default dump: to have a whole run read one other dump, set
  `PRGR_TAXDUMP_DIR=DIR` instead.

The filter works on hit lists, so it needs `--hits`. `--selection` with `species` is refused. An audit
made with the filter keeps its stamp when it is built from later.

With the PGFam selection key, the parallel builder first fills the PGFam cache for the candidates of the
filtered hits. Without the filter it only reads a cache warmed beforehand. The serial builder already
did this, so the two builders now select alike. The filter can make other genomes tie, for example the
next hits once a contaminant at rank 1 is gone.

`build_d100.py --tieset` (the union route of `d100_pipeline.sh`) does not work with the filter. The tie
set is made from the unfiltered hits, so its guard stops the run. Build filtered deployments with
`--content vote` or a function-string key, which take no tie set.

**What it writes.**
- Every record of a filtered audit gets a `domain_filter` entry: the decision, the winning and dropped
  domains, both species counts, the hits in and dropped, the dropped hits themselves, and
  `best_identity_before`.
- `best_identity` and `best_align_score` are re-read from the first kept hit in rank order, as the
  aligners define them. If the dropped hit was the best one, the tier floor sees the next one.
- A record that abstains after losing hits to the filter gets the flag `abstain_after_domain_filter`,
  beside the rule that abstained. Some of these ASVs would have abstained without the filter as well.
  The new abstentions are the difference in abstain counts: 2 for codiffusion and 3 for EmilyKin. On
  codiffusion, 32 ASVs carry the flag, and on EmilyKin 75.
- `_meta.domain_filter` holds the rule, the counts and the taxdump stamp.
- The manifest records the mode, and `write_mapping_provenance.py` and `upload_kbase_genomes.py` name the
  filter in their texts. In the provenance, a filtered record's best identity, top hit and abstention
  reason are those of the hits the filter kept, and the text gives the best identity before the filter
  when a dropped hit was closer.
- `write_mapping_provenance.py` also now describes function-string builds, with or without the filter.
  Their selection reads function-record gene sets, not prefetched PGFam sets. Their vote, sources and
  pricing get the uploader's texts. Before this change, their provenance described the PGFam path.
- A builder refuses to write a filtered build into an unfiltered output folder, and the reverse, and
  refuses an audit whose records disagree with its `_meta`.

**Effect at depth 100** (accept run, 2026-12-24):

| | codiffusion | EmilyKin |
|---|---|---|
| ASVs that lose hits of the other domain | 886 of 3,276 | 828 of 3,950 |
| hits dropped | 2,403 | 1,645 |
| PGFam-keyed selections that change | 51 | 35 |
| … that lose all their selected genomes | 16 | 13 |
| ASVs that newly abstain | 2 | 3 |

Equal counts, unresolved ASVs and ASVs without hits: none. With the filter off, the code reproduces both
shipped selections record for record. Tests: `tests/test_domain_filter.py`.

## Retired NCBI taxids (`merged.dmp`, since 2026-12-28)

NCBI retires a taxid when it merges two taxa, and lists the old id in `merged.dmp` beside the id it now
belongs to. BV-BRC genome ids start with the taxid the genome was filed under, which can be a retired one
(3,531 of 314,557 genomes in the 16S universe). Until this repair PrGR read the taxdump without
`merged.dmp`, so such a genome had no lineage. It then counted as a species of its own in the species
dedup and the vote, gave its query no genus name, was missing from the E3 clade catalogue, was counted in
neither domain by the domain filter, and the benchmark's held-out rule kept own-taxon references filed
under the old id. Measured on the released sets: the selected references change for 40 of 3,225
codiffusion and 122 of 3,755 EmilyKin sequences, and genus accuracy in the 10k benchmark rises by 1–2
points (`~/prfba_funcvote/merged_taxid/MERGED_TAXID_RESULT.md`).

**The rule.** `ncbi_taxdump.py` finds and loads the dump for the selection, the builders, E3, the
upload and the deployment scripts:
- `taxdump_paths()` returns `nodes.dmp`, `names.dmp` and `merged.dmp` from one directory: the tree's
  root, else the live tree, or the directory in `PRGR_TAXDUMP_DIR`. A dump without `merged.dmp` is an
  error (`MergedDmpMissing`); it is never read without it.
- Some loaders find the dump their own way, all with `merged.dmp`: the benchmark scorers'
  `_common.py` copies read `PRGR_TAXDUMP_DIR`, else the live tree (not the tree's root);
  `edlib_biopython_hits.py` reads the live tree's three files (its `TAXDUMP_*` globals);
  `concordance.py` reads (or lets taxopy download) the three files in its working directory; the MAG
  pipeline's `refdb.py` resolves through the scorers' `_common.py`.
- `current_taxid(t)` maps a retired id to the id it was merged into. Every place that uses a taxid as a
  key (species dedup, catalogue rows, domain map, held-out rule) maps it first. taxopy alone is not
  enough: it gives a retired id the current names but keeps the old id as the lineage's first taxid.
- A genome's own `taxon_id` stays the raw genome-id prefix in hit files and audits, because it is part
  of BV-BRC's genome id. Where a current id is written next to it, it is named so
  (`anchor_taxon_id_current`).
- The domain map, the E3 catalogues and the `lineage_repair` records of audits and manifests carry
  `taxid_rule: ncbi-merged-v1` and the size and mtime of all three files. The MAG `lineages.tsv` is
  marked by `LINEAGE_VERSION` 2 and the stamps of the three files. A cache without the mark was made
  before this repair and is refused, not rebuilt silently.

**Hit files are repaired when they are read.** The stored hit files of the depth-100 deployments were
written without `merged.dmp` (2,464 codiffusion and 3,322 EmilyKin hits have an empty lineage, every one
under a retired id). They are not rewritten. `selection_hits()`, the entry point of both builders, runs
`ncbi_taxdump.LineageRepair` over them: each hit under a retired id with an empty lineage gets the
lineage of its current id, other hits are left as they are. The audit's `_meta.lineage_repair` records
the rule, the dump and the counts. A deleted taxid that `merged.dmp` does not list either (one genome,
2461416.6) stays without a lineage. It is not a retired id, so it is counted only in
`n_hits_empty_lineage_after` (and as `hits_unknown_taxid` by the domain filter), not in
`n_retired_taxids_unresolved`.

**What is refused** (each message names the command that fixes it, and nothing is written):

| what | when | fix |
|---|---|---|
| domain map (`--domain-map`) | made before the repair, or of another dump | pass a new `--domain-map` path; the run writes a new map there |
| E3 clade catalogue (PGFam or function-string) | made before the repair | rebuild it into a new file beside it (`<name>.ncbi-merged-v1.json`, the command is printed; the old file stays, as builds made from it name it) and give the run the new file: PGFam `--pfunc-catalogue NEW`, or `PRGR_PGFAM_CATALOGUE=NEW` for every step that reads the default (`d100_pipeline.sh` takes `CATALOGUE=NEW` and passes it to the union and the vote build); function strings `--content-catalogue NEW` (`--catalogue NEW` for `prepare_function_records.py`) or `PRGR_FUNCTION_CATALOGUE=NEW`. The function-string catalogue is rebuilt with `--no-resume`. Once the new file exists and passes, the refusal names it instead of printing the rebuild again |
| prebuilt audit (`--selection`) | made from unrepaired hits that select a genome under a retired id | select again from the hit file (`--hits`) |
| output folder | its manifest has no `lineage_repair` key (built before the repair), a value the fixed code never writes (neither None nor a current record, e.g. a trial record), or exists but cannot be parsed; checked before the content and domain-filter out-dir checks | use a new `--out-dir` |
| benchmark selection (`selection.json`) read by `score_taxacc`, `score_genecap`, `diagnose_self_recovery` and `genecap_tau0995` | made before the repair, or repaired from another dump than the one the scorer reads | re-make it with `select_references` (a variant selection with `build_variant_selection`) |
| MAG `lineages.tsv` (`mag_pipeline/refdb.py`) | made before the repair (`LINEAGE_VERSION` 1) or from another dump | `python -m mag_pipeline refdb lineages --rebuild`, the MAG pipeline owner's call |

`--pfunc-allow-stale-catalogue` does not override the taxonomy check: it only lets a catalogue that
lacks some genomes through. A domain map with no stamp at all (hand-built) is still read, but where the
dump is found its entries for retired ids are dropped and resolved again; the audit counts them under
`_meta.domain_filter.taxonomy.n_dropped_retired`. A `PRGR_TAXDUMP_DIR` that names a directory without
the dump is an error, also beside an existing `--domain-map`: it is never taken as "no dump on this
machine".

Every `--hits` run of the selection CLI and both builders now needs a dump with `merged.dmp`
(`PRGR_TAXDUMP_DIR`, the tree's root, or the live tree; `--domain-taxdump DIR` for both the repair and
the filter). A `--selection` build from an audit without a current `lineage_repair` reads `merged.dmp`
to check the audit. The aligners (`align_hits.py`, `edlib_biopython_hits.py`, `gpu_align.py --full`)
check the dump before any alignment. `align_hits.py` stamps it into `method_selection.json` and
`gpu_align.py --full` into `gpu_exhaustive_full_stats.json`; `edlib_biopython_hits.py` run on its own
writes no stamp. The rebuild commands the refusals print pass `PRGR_TAXDUMP_DIR` on to `systemd-run`
when it is set.

The benchmark refusal also stops `score_variant --which genecap`, a `run_validation.sh` rerun, and
`rescore_2026-11/tools/dump_genecap_reps.py` and `r14_d20.sh`, which re-score stored selections: no
stored selection carries the stamp yet. Reproducing a table made before the repair needs the code from
before it.

**What it writes.**
- Audits: `_meta.lineage_repair` (rule, `taxid_rule`, the dump's stamp and counts).
- Manifests: `_meta.lineage_repair` (the accepted record, or None for an accepted audit from before the
  repair that selects no genome under a retired id) and, for such an audit, its own record under
  `lineage_repair_in_audit`. E3 manifests also record the catalogue's taxdump stamp, and the code
  provenance includes `ncbi_taxdump.py`.
- `reweight_build_e3.py` keeps its source's `lineage_repair` when it is one the fixed code writes
  (None or a current record). A source built before the repair, or whose value is anything else (kept
  as `lineage_repair_in_source`), is checked on the audit records of every built ASV, and the verdict
  is stamped. When it cannot check them (`--pfunc kn`, an audit that does not match the build, records
  missing from the audit) it writes no `lineage_repair` and says why under `lineage_repair_unchecked`,
  so the builders keep refusing that folder. The lineage notes of a source that was itself such an
  unchecked re-weight are not copied (they stay in `reweighted_from.source_meta`).
- KBase genomes: `taxon_assignments` and `anchor_ncbi_taxon_id` hold the current id; the BV-BRC id is
  kept as `anchor_bvbrc_taxon_id`, and in the provenance as `taxon_id` beside `ncbi_taxon_id_current`.
  The mapping is made at upload, not stored in the genome JSON, so uploading an unchanged build again
  does not correct objects already in KBase; only a rebuild does.
- `write_mapping_provenance.py`: `asv_mapping_summary.csv` gains `anchor_taxon_id_current` when an
  anchor's id is retired, and `mapping_provenance.json` records the taxdump stamp.
- `deployment_d100/deployment_stats.py` reads its own tree's default dump (`PRGR_TAXDUMP_DIR`, else
  the tree's root; it used to read the live tree's) and stamps it in its JSON. That is the selection's
  dump unless the selection used `--domain-taxdump`; the two are not compared. A rerun resolves the
  retired ids; the published counts were made without them.
- The domain filter's taxonomy stamp (`_meta.domain_filter.taxonomy`) now names `merged.dmp` in its
  `source` text and carries `taxid_rule` when its dump stamp is current; with a stamp-less map that
  lost entries for retired ids it also has `n_dropped_retired`.

**Frozen panels keep the old gate.** The 10k, k-means and random panels were drawn with a taxdump
admission gate that dropped every unresolved taxid. Their selection scripts (`select_10k.py`,
`select_kmeans.py`, `select_random.py`) and the checks that re-derive them (`figdata_space.py`,
`knn_density.py`) still load the dump without `merged.dmp`, so a rerun reproduces the frozen panels.
Scoring uses the merged-aware lineage and held-out rule.

**The held-out rule's other changes.** Besides mapping retired ids, the scorers now compare ids as
integers on both sides: a hit whose `taxon_id` is the string `'562'` matches source taxon 562 in
`score_taxacc` too (`score_genecap` already did), and `prefetch_universe` keeps a hit with no taxon id
when the source's genome id is not numeric (as `score_genecap.exclude_self_record` does). Stored hit
files hold integer ids and numeric sources, so real runs are not affected.

**Not covered by this repair:** the stored benchmark hits and scores (rescoring is a separate step), the
copies of the aligner and filters in the EmilyKin, codiffusion and gpuSW folders, the scripts that
live only in the main tree, `genecap_vote_gate.py` and `genecap_vote_donors.py` (pinned to the
`prFBA-vote` worktree), and `manuscript_numbers/derived_numbers.py`, whose copy of the MAG held-out
rule still compares raw ids so that it reproduces the published numbers.

## Quick start

```bash
# reference a new sequence (or a FASTA of many) against the space
python query.py --fasta new.fasta --topk 10
python query.py --fasta new.fasta --topk 10 --min-len 1400 --max-len 1600   # full-length refs only

# re-run / extend the analysis (full space, or a length-restricted view)
PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True python analyze_space.py --store .
PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True python analyze_space.py --store . \
    --min-len 1400 --max-len 1600 --tag fulllen      # writes *_fulllen.* alongside the full run
```

Environment: uv venv at `~/Documents/py_venv`, torch 2.11+cu130, **transformers 4.44.2** (pinned —
NT-v2's gated FFN is incompatible with transformers ≥ 5).

## Large files (> 100 MB, git-ignored)

These exceed GitHub's 100 MB limit and are **git-ignored** (regenerable). Expected to be absent from a clone:

| file | size | regenerate |
|---|---|---|
| `embeddings.f16.npy` | 900 MB | `python embed_16s.py` |
| `v4v5_refs.json` | 534 MB | `python insilico_pcr.py` |
| `names.dmp` / `nodes.dmp` / `merged.dmp` | 277 MB / 206 MB / 2 MB | NCBI taxdump (`taxdump.tar.gz`; taxopy downloads it when `concordance.py` finds none); all three are required, `merged.dmp` maps retired taxids to current ones |
| `v4v5_store/embeddings.f16.npy` | 192 MB | `python embed_16s.py --fasta v4v5_refs.json --outdir v4v5_store` |
| `old_asv_comparison/asv_top100_hits.json` | ~100 MB | `python hit_amplicons.py --topk 100` |
| `bvbrc_cache/genome_gene_families.json` | ~1.5 GB | per-genome PGFam cache, rebuilt by `prefetch_gene_families.py` (whole `bvbrc_cache/` is git-ignored) |
| `region_validation/data/hits/asv_top20_alignment_hits.json` | 774 MB | `region_validation/scripts/run_validation.sh` (align stage; fanned md5→genome top-20 hits) |
| `region_validation/data/hits/raw/asv_top20_alignment_hits.json` | 690 MB | `region_validation/scripts/run_validation.sh` (align stage; raw md5-keyed top-20 hits) |
| `region_validation/data/selection.json` | 666 MB | `region_validation/scripts/run_validation.sh` (select_references over 67,991 amplicons) |
| `region_validation/data/taxacc_per_record.jsonl` | 270 MB | `region_validation/scripts/run_validation.sh` (score_taxacc per-record output) |

(Threshold = GitHub's 100 MB hard limit; no file is near 100 GB. The result-summary JSONs,
figure-input CSVs, figures, and the manuscript under `region_validation/` are all < 100 MB and **are** tracked.)
