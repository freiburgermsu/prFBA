# Depth-100 rerun of the two real-amplicon deployments

**Status (2026-11-12): run and uploaded.** Both depth-100 builds were made with k/n feature
probabilities (2026-10-29/30; RESULTS.md) and uploaded to KBase on 2026-11-04 by
`kbase_upload_d100.sh` (user-approved), 0 failures (`logs/kbase_upload_d100.log`):
codiffusion 3,225 genomes -> GenomeSet 261948/6467/1 (beside the 20-hit build in that workspace),
EmilyKin 3,755 genomes -> GenomeSet 275568/3757/1 in a new narrative. Since 2026-11-12 the
builders default to E3 for multi-genome selections (section 9). Since 2026-11-13 every build
uses BV-BRC (PATRIC) annotation only (section 10).
- The shipped builds and their uploads are k/n builds that also merged BV-BRC's imported RefSeq
  CDSs. They are reproducible only from git at or before `3ce12d0`.
- Re-running `d100_pipeline.sh` (default `PFUNC=e3`) makes a NEW BV-BRC-only build into a NEW
  `SYN`, and refuses to write into an existing one.

**Status (2026-12-17): consensus-vote builds prepared, not yet run.** The vote is the official
gene-content rule since 2026-12-16 and E3 prices every selection size from 2026-12-17 to 2026-12-30;
since 2026-12-30 a genome built from one source genome has p = 1 instead (`E3_N1=off`). Section 12
has the two `CONTENT=vote` entry points, their guards, resources and upload. The union builds and
their KBase objects are untouched by them.

The sections below record the setup as it was planned on 2026-10-29.

The benchmark moved to 100-hit records (`align_hits.py` defaults `--k2 100 --prefilter-k 500
--gpu-cand 200`; CUDA path: edlib top-500 prefilter, then GPU Smith-Waterman ranks all 500,
then Biopython traceback of the top 100). The two real-amplicon deployments were made on 20-hit
records:

| | ASVs | 20-hit hits | 20-hit build selection | 20-hit synthetic genomes |
|---|---|---|---|---|
| A codiffusion bioreactor (V4-V5) | 3,276 | `codiffusion_bioreactor/bvbrc_alignment_hits/asv_top20_alignment_hits_gpu.json` | `asv_reference_selection_gpu.54d1150.json` (KBase build) | `synthetic_genomes_54d1150/` (uploaded to ws 261948) |
| B EmilyKin | 3,950 | `EmilyKin/bvbrc_alignment_hits/asv_top20_alignment_hits_gpu.json` | `asv_reference_selection_gpu.json` | `EmilyKin/synthetic_genomes/` |

None of these files are touched. The depth-100 outputs go to NEW directories only:

| | depth-100 hits, selection, stats | depth-100 synthetic genomes |
|---|---|---|
| A | `/home/freiburger/Documents/codiffusion_bioreactor/bvbrc_alignment_hits_d100/` | `/home/freiburger/Documents/codiffusion_bioreactor/synthetic_genomes_d100/` |
| B | `/home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits_d100/` | `/home/freiburger/Documents/EmilyKin/synthetic_genomes_d100/` |

Inside each `bvbrc_alignment_hits_d100/`: `asv_top20_alignment_hits.json` (the pipeline's fixed
file name and `top20` key; each record holds up to 100 hits), `method_selection.json`,
`edlib_top500_shortlist.npz` + `gpu_scores.npy` + `shortlist_meta.json` (resume cache),
`gene_families_tieset.json` (+ `.tieset.json`), `asv_reference_selection_d100.json`,
`deployment_stats_d100.json`.

## 1. Which 20-hit file and counting method give the published numbers

`deployment_stats.py` (this directory) is the counting method. Run on
`EmilyKin/bvbrc_alignment_hits/asv_reference_selection_gpu.json` with the default
`--taxon-source index`, it reproduces every published 20-hit deployment number exactly
(`stats_d20/emilykin_gpu.json`):

| quantity | published (prFBA.tex l.211, 223, 290, 1072, 1134; deck) | reproduced |
|---|---|---|
| ASVs / answered / abstaining | 3,950 / 3,753 / 197 | 3,950 / 3,753 / 197 (139 below family, 58 reliability) |
| n_genomes = 1 | 2,344 (62.5%) | 2,344 (62.5% of answered) |
| n_genomes = 2 / >= 3 | 599 / 810 | 599 / 810 |
| mean n_genomes | 2.034 | 2.0341, **over answered ASVs** (the selection `_meta.summary.mean_handful` 1.933 is over all 3,950) |
| cross-phylum, two-genome | 31.7% (143/451) | 143/451 = 31.7% |
| cross-phylum, larger | 59.0% (462/783) | 462/783 = 59.0% |
| resolved multi-genome merges | 1,234 of 1,409 | 1,234 of 1,409 |
| Bacteria + Archaea merges | 18 | 18 |
| (None-counted variant, superseded) | 40.6% / 66.2% (old text) | 183/451 = 40.6% / 518/783 = 66.2% |

How the number is counted (mirrors the audit's re-run script that traced the published
figures, `scratchpad/v3/rerun.py`, which ran over the build's `provenance/*.json`):
* `n_genomes` = `len(selected)`; equals the build provenance's `genomes` list for all 3,753
  answered ASVs (checked: 0 mismatches).
* cross-phylum: for each merge with >= 2 genomes, genome_id -> NCBI taxon id from
  `prFBA/index.parquet` (rows with NaN taxon_id dropped; this index holds one representative
  genome per unique 16S sequence, so a selected genome that is no sequence's representative
  stays unresolved), lineage by taxopy on `prFBA/nodes.dmp` + `names.dmp` (the published numbers
  above; since 2026-12-28 also `merged.dmp`, so a retired taxon id resolves to its current id's
  lineage, and the three files are those `ncbi_taxdump.taxdump_paths()` of the script's own tree
  finds: `PRGR_TAXDUMP_DIR` when set, else that tree's root, else `prFBA/`, the same dump the
  selection, E3 and `write_mapping_provenance.py` read, stamped into the stats JSON as
  `taxdump`); a merge needs >= 2
  resolved members (else it leaves the denominator); it is bucketed by its full member count
  (2 vs >= 3); it spans phyla when its resolved members carry > 1 distinct non-None phylum.
  `--taxon-source selection` (the taxon_id recorded per selected genome) resolves 1,399 of
  1,409 and gives 171/589 = 29.0% and 480/810 = 59.3%; it is not the published method.

Every variant tried (`stats_d20/*.json`):

| selection file | answered | n1 | n2 | n>=3 | mean | x-phylum 2 | x-phylum >=3 | rule |
|---|---|---|---|---|---|---|---|---|
| **EmilyKin `_gpu.json`** (= `_gpu.preP3.json`, identical md5) | 3,753 | 2,344 | 599 | 810 | 2.0341 | **143/451** | **462/783** | union, P3 off |
| EmilyKin `_gpu.p3.json` | 3,753 | 2,344 | 599 | 810 | 2.0341 | 145/452 | 462/777 | union, P3 on |
| EmilyKin `_gpu.legacy.json` | 3,724 | 2,132 | 1,442 | 150 | 1.4901 | 359/943 | 28/139 | legacy |
| EmilyKin `asv_reference_selection.json` (edlib hits) | 3,727 | 2,135 | 1,442 | 150 | 1.4897 | 359/943 | 28/139 | legacy |
| EmilyKin `.estimated.json` (edlib hits) | 3,753 | 2,036 | 1,543 | 174 | 1.5337 | 364/984 | 38/162 | legacy, estimated genes |
| **codif `_gpu.54d1150.json` (KBase build)** | 3,224 | 2,188 | 525 | 511 | 1.8955 | 116/397 | 191/484 | union, P3 on |
| codif `_gpu.json` (= `.preP3`) | 3,224 | 2,188 | 525 | 511 | 1.8955 | 115/393 | 200/494 | union, P3 off |
| codif `_gpu.p3.json` | 3,224 | 2,188 | 525 | 511 | 1.8955 | 115/395 | 191/484 | union, P3 on |
| codif `_gpu.legacy.json` | 3,219 | 2,007 | 1,070 | 142 | 1.4467 | 152/677 | 30/135 | legacy |
| codif `_edlib.json` | 3,219 | 2,008 | 1,069 | 142 | 1.4464 | 152/676 | 30/135 | legacy |

Only EmilyKin `_gpu.json` / `.preP3.json` (the selection the current `EmilyKin/synthetic_genomes`
manifest points to) matches every published number; `.p3.json` matches the n_genomes figures
but not the cross-phylum ones.

**Deployment A, 20-hit KBase build** (`asv_reference_selection_gpu.54d1150.json`,
`stats_d20/codif_gpu.54d1150.json`): 3,276 ASVs, 3,224 answered, 52 abstaining (38 below family,
14 reliability); n_genomes = 1: 2,188 (67.9% of answered), 2: 525, >= 3: 511; mean 1.8955 over
answered (1.8654 over all); cross-phylum 116/397 = 29.2% (two-genome) and 191/484 = 39.5%
(larger), 881 of 1,036 multi-genome merges resolved, 33 Bacteria + Archaea; provenance check
against `synthetic_genomes_54d1150/provenance`: 0 mismatches.

## 2. Selection rule

* The depth-100 build applies the **shipped exact-tie union** (select_references
  `DEFAULT_KNOBS`: `select_all=True`, `select_all_window=0.0`, species dedup on) with the **P3
  gene-richest-conspecific tie-break on** (build_synthetic_genomes_parallel's default; the
  paper's l.180 "keeping the highest-identity assembly, gene-richest on a further tie"). The
  smoke selections confirm it: every answered ASV carries `select_all:window=0.0`, the selected
  identities never spread, and `deployment_stats.py` reports `rule=exact-tie union, P3=on`.
* Old builds: the published EmilyKin 20-hit build (`_gpu.json`) was the exact-tie union with
  **P3 off** -- in all 1,046 co-optimal conspecific cases the representative is the
  lexicographically smallest genome_id (in `.p3.json`, 569 of 1,042 are not). The codif KBase
  build (`.54d1150`) was the exact-tie union with **P3 on** (its log: `P3 gene-tiebreak=on`; 539
  of 983 representatives not the smallest id). The `.legacy` / edlib files are the legacy ordered
  reducer. `prFBA/emilykin_gpu_rebuild.log` records a legacy build (3,724 built / 226 abstain)
  that the later union build replaced in `EmilyKin/synthetic_genomes/` (left untouched).
* Consequence for the paper: its 20-hit cross-phylum figures come from a P3-off selection while
  its method text describes P3 on; under P3 on (`.p3.json`) they would be 145/452 = 32.1% and
  462/777 = 59.5% (1,229 of 1,409 resolved). The n_genomes figures do not depend on P3.

## 3. The pipeline (`d100_pipeline.sh`, per deployment; resumable)

1. **align**: `align_hits.py --force-backend cuda --k2 100 --prefilter-k 500 --gpu-cand 200
   --workers 12 --save-shortlist --fasta F --taxonomy-csv T --outdir <hits_d100>`. There is no
   `--backend` flag; `--force-backend cuda` is the equivalent and aborts if no GPU. `--outdir`
   is always explicit (the default is the 20-hit `EmilyKin/bvbrc_alignment_hits`). A crash after
   the edlib stage resumes with `--shortlist-in` (tested: byte-identical hits). The stage ends
   with a check that every record holds up to 100 hits, ranks 1..n.
2. **tieset**: `tieset_gene_cache.py` writes a NEW small PGFam cache with exactly the genomes an
   exact-tie union can consult, streamed read-only from the shared 5.09 GB
   `bvbrc_cache/genome_gene_families.json` (159,573 genomes). Loading the shared cache whole
   would take ~28 GB (lists, prefetch) to ~40 GB (sets, the provider) -- measured on a 500 MB
   prefix (2.72 GB / 3.88 GB) and scaled by bytes -- and the prefetch would rewrite the shared
   file another session may be using. Exactness: in union mode the gene cache reaches selection
   only through `gene_count_fn` (P3 tie-break, est_genes, gene_set_empty), which is queried only
   for the exact-tie pool (selected + species-deduplicated genomes), a set that does not depend
   on gene counts; copying those entries verbatim gives identical answers (and None where the
   shared cache has none). `build_d100.py --tieset` re-checks it at run time and aborts on any
   query outside the tie set (smoke: 481 and 495 queries, 0 outside). Since 2026-12-28 the tie
   set is computed from the hits after the same lineage repair the build runs
   (`ncbi_taxdump.LineageRepair`: a stored hit under a retired NCBI taxon id with an empty lineage
   gets its current id's lineage, in memory; the hit file is not rewritten), with the species-dedup
   key's retired ids mapped through the same `merged.dmp`; the repair's report is the side file's
   `lineage_repair` key. The dump is `ncbi_taxdump.taxdump_paths()` of the script's tree; no dump or
   no `merged.dmp` stops the stage before the hits are read and before anything is written. Under
   the shipped union the pool does not depend on lineages either, so the repair changes which
   pool member represents a species, not the tie set.
3. **prefetch**: `prefetch_gene_families.py --hits H --cache <small cache> --workers 8` fetches
   the selected genomes the shared cache lacks (BV-BRC read-only GETs) into the small cache.
4. **build**: `build_d100.py --tieset ... --hits H --gene-cache <small cache> --out-dir
   <synthetic_genomes_d100> --selection-out <hits_d100>/asv_reference_selection_d100.json
   --procs 8 --io-workers 8`. It runs `build_synthetic_genomes_parallel.main()` unchanged except
   for four run-time patches:
   * **BV-BRC User-Agent.** `build_synthetic_genomes._api_json` (the `fast` genome builder used
     by the warm step) sends urllib's bare User-Agent, which BV-BRC answers with HTTP 403
     (re-tested 2026-10-29: bare 403, with prefetch_gene_families' header 200). Without the
     patch every selected genome missing from `bvbrc_cache/kbase_genome_cache` fails to fetch
     and is silently dropped from its merge (or the ASV fails). In the codif smoke 61 of 130
     selected genomes had to be fetched (all succeeded with the patch). The permanent fix is to
     send the same header in `build_synthetic_genomes._api_json`, as
     `prefetch_gene_families.fetch_pgfams` does (not edited here).
   * the tie-set guard (above), and `gc.freeze()` before the merge pool forks (keeps the
     workers' GC from copy-on-write duplicating the parent's hits/audit; output unaffected).
   * **atomic genome-cache writes**: `build_synthetic_genomes.build_genome` writes
     `kbase_genome_cache/{gid}.json` in place, so a kill mid-write (e.g. by MemoryMax) would
     leave a truncated file in that shared cache that every later build fails to parse and
     silently drops from its merge; the wrapper writes a temp file and `os.replace`s it
     (tested from an empty scratch cache: 29 genomes fetched, 0 temp files left, selection
     identical).
   Since 2026-11-12 the builders' feature probability defaults to E3 (`--pfunc e3`; section 9).
   `d100_pipeline.sh` passes `PFUNC` as `--pfunc "$PFUNC"`, default `e3` since 2026-11-13. It used
   to pin `kn` to reproduce the shipped builds; no setting does that now (section 10).
   The warm step adds NEW per-genome files to the shared `bvbrc_cache/kbase_genome_cache/`
   (additive, as the 20-hit builds did). No ModelSEEDpy import anywhere in the chain
   (`modelseedpy imported: False` in every build log), so no PYTHONPATH pin is needed. The
   merge module is `codiffusion_bioreactor/bvbrc_to_kbase_genome.py` (d822b7f, clean); the
   pipeline logs its commit at start.
5. **stats**: `deployment_stats.py` -> `<hits_d100>/deployment_stats_d100.json`.

Caveat on P3 (pre-existing pipeline behaviour, unchanged): the tie-break counts genes only for
genomes present in the gene cache (an uncached conspecific counts 0), and the prefetch fetches
only the P3-off representatives. Which conspecific represents a species therefore depends on
the cache contents at run time; n_genomes and abstentions do not. The `.tieset.json` sidecar
records the shared cache's size, mtime and entry count at extraction.

Old entry points now forward to the new scripts (their 20-hit commands are in git history at
a90dd17): `run_newdata_gpu_align.sh` -> `run_codif_d100.sh` STAGE=align;
`run_newdata_build.sh` -> `run_codif_d100.sh` STAGE=build; `run_emilykin_gpu_rebuild.sh` ->
`run_emilykin_d100.sh` (all stages).

## 4. Smoke tests (scratch dirs; all passed)

Memory: every process tree sampled every 0.5 s (`smoke/mem_*.json`; PSS sum = physical
memory, RSS sum double-counts the fork-shared reference blob).

| test | n ASVs | wall | peak PSS sum | peak RSS sum | max 1-proc RSS | GPU |
|---|---|---|---|---|---|---|
| align codif (12 workers) | 24 | 74.6 s | 5.03 GB | 23.33 GB | 5.08 GB | 869 MiB |
| align EmilyKin (12 workers) | 48 | 111.2 s | 5.02 GB | 23.38 GB | 5.08 GB | 869 MiB |
| tieset codif / EmilyKin | 24 / 24 | 14.1 / 12.4 s | 0.86 / 0.80 GB | | | |
| build codif (8 procs; 61 genomes fetched) | 24 | 78.9 s | 1.34 GB | 3.15 GB | 0.59 GB | |
| build EmilyKin | 24 | 4.1 s | 0.25 GB | 0.53 GB | 0.09 GB | |
| whole `d100_pipeline.sh` codif | 20 | 181.9 s | 4.83 GB | 23.35 GB | 4.89 GB | 869 MiB |
| whole `d100_pipeline.sh` EmilyKin | 20 | 132.5 s | 5.02 GB | 23.35 GB | 5.10 GB | 869 MiB |

Checks: every record holds exactly 100 hits with ranks 1..100 (24 + 48 + 20 + 20 records);
0 GPU re-score fallbacks; the 20-ASV and 24-ASV codif runs give identical records and
selections for the shared ASVs; resume from the shortlist is byte-identical; selection = union
P3 on. Smoke stats (`smoke/stats_*20_d100.json`, the FASTA's first 20 ASVs, which are the most
abundant): codif mean n_genomes 6.25 (the same ASVs averaged far less at 20 hits; e.g. 12 -> 29
and 6 -> 17 genomes where the exact-tie cloud exceeded 20); EmilyKin mean 1.41, 3 abstaining.
At 20 hits the tie cloud was cut at the 20th hit in 148 codif and 89 EmilyKin records.

## 5. Resources (estimates for the orchestrator)

Alignment (per-ASV costs measured on the smokes, under the other session's ~32-core load):
edlib 14.8 worker-s/ASV (codif) and 16.9 (EmilyKin); traceback 2-4 worker-s/ASV; ~1 min fixed.
At 12 workers: **A 1.3-1.45 h, B 1.75-1.9 h.** The depth-100 region-validation run
(`region_validation_d100/data/hits/raw/method_selection.json`: 17,470 s edlib for 60,461
amplicons of mean 542 bp at 40 workers) scales to ~8.0 worker-s/ASV at the ASVs' 374-377 bp
mean, about half (47-54%) of the smoke rate, so on a less loaded machine the alignment may take
only A ~0.8 h, B ~0.95 h.
Peak memory: 5.0 GB PSS measured; full run est. **~10 GB** (+ ~2-3 GB of per-ASV
shortlists/records at 3,950 ASVs and copy-on-write in the 12 traceback workers).

Build: merge time is superlinear in the union size (profiled: 1 genome 0.2-0.8 s; 29 genomes
45.7 s); est. merge 0.2-0.5 h per deployment at 8 procs, plus fetching the selected genomes
missing from `kbase_genome_cache` at the measured 2.6-6.6 genomes/s with 8 threads (est. 1-3k
genomes, 3-20 min),
plus prefetch and tie-set extraction (minutes): **A ~0.5-1 h, B ~0.3-0.8 h.** Peak memory: 1.34
GB PSS measured on 24 heavy ASVs; full run est. **~8 GB typical, 20 GB worst case** (parent:
100-hit hits + audit ~1.1 GB, scaled from 0.21 GB measured for the 79,000-hit 20-hit EmilyKin
file; tie-set gene sets ~2-4 GB at 7.76 GB per GB of cache JSON; 8 merge workers at 0.6 GB
measured for a 29-genome union, up to ~2 GB for a 100-genome union).

**Chain: est. 2.5-5.5 h; peak est. 20 GB -> MemoryMax=26G** (x1.3), CPUQuota=1200%, GPU.
Disk: est. 30-60 GB of synthetic genomes per deployment (20-hit: 24 GB codif, 31 GB EmilyKin;
the smoke's heavy ASVs averaged 15 MB vs 7.4 MB per genome at 20 hits).

## 6. Launch (orchestrator)

```
bash /home/freiburger/Documents/prFBA/deployment_d100/launch_dep100.sh
```
runs (after preflight: MemAvailable >= 40 GB, GPU free >= 4 GB, disk >= 150 GB, unit absent):
```
systemd-run --user --unit=dep100-chain --collect -p MemoryMax=26G -p CPUQuota=1200% \
  -p WorkingDirectory=/home/freiburger/Documents/prFBA \
  -E OMP_NUM_THREADS=1 -E OPENBLAS_NUM_THREADS=1 -E MKL_NUM_THREADS=1 -E PYTHONUNBUFFERED=1 \
  /bin/bash -c "/bin/bash /home/freiburger/Documents/prFBA/deployment_d100/dep100_chain.sh > /home/freiburger/Documents/prFBA/deployment_d100/logs/dep100-chain.log 2>&1; echo EXIT=\$? >> /home/freiburger/Documents/prFBA/deployment_d100/logs/dep100-chain.log"
```
Logs: `logs/dep100-chain.log`, `logs/codif_d100.log`, `logs/emilykin_d100.log` (each stage logs
its wall time and the unit's cgroup memory.peak). That counter includes page cache charged to
the unit (the 5 GB gene-cache stream, the reference JSONs, written genomes), so it will read
higher than the PSS-based estimates in section 5 and is not an RSS overrun; MemoryMax reclaims
page cache before it kills anything. The chain also waits before each heavy stage
until MemAvailable >= 32 GB. Relaunching after a failure resumes (finished alignments are
skipped; a partial one restarts from its saved shortlist; the build reruns).

## 7. Statistics after the run (analyst)

The chain already writes `<hits_d100>/deployment_stats_d100.json`; to recompute:
```
cd /home/freiburger/Documents/prFBA
PY=~/Documents/py_venv/bin/python
E=/home/freiburger/Documents/EmilyKin; C=/home/freiburger/Documents/codiffusion_bioreactor
$PY deployment_d100/deployment_stats.py --selection $E/bvbrc_alignment_hits_d100/asv_reference_selection_d100.json \
    --hits $E/bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json \
    --provenance-dir $E/synthetic_genomes_d100/provenance --out deployment_d100/stats_d100_emilykin.json
$PY deployment_d100/deployment_stats.py --selection $C/bvbrc_alignment_hits_d100/asv_reference_selection_d100.json \
    --hits $C/bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json \
    --provenance-dir $C/synthetic_genomes_d100/provenance --out deployment_d100/stats_d100_codif.json
```
Fields: `answered`, `abstained` (+ `abstained_by_flag`), `n_genomes_1/2/3plus` (+ `_pct_of_answered`),
`mean_n_genomes_answered` (the paper's mean), `cross_phylum.{n=2,n>=3}.{cross_phylum,resolved}`
(the paper's numerators/denominators), `cross_phylum.all_multi.{resolved,multi_genome_merges,
bacteria_archaea}` (the "1,234 of 1,409" and "18"), `hits_audit` (hits per record), `selection_rule`,
`provenance_check` (must be 0 mismatched), and since 2026-12-28 `taxdump` (the stamp of the
`nodes.dmp`/`names.dmp`/`merged.dmp` the cross-phylum census read, `taxid_rule` = `ncbi-merged-v1`;
a stats file without it was counted without `merged.dmp`). Compare EmilyKin d100 against
`stats_d20/emilykin_gpu.json` (published) and codif d100 against `stats_d20/codif_gpu.54d1150.json` (KBase build). Places that
quote the 20-hit numbers: prFBA.tex and prFBA_andrew_voice.tex lines 211, 223, 290, 1072, 1127,
1134; `presentations/make_deck.py` DEPLOY_N1, XPHYLUM_DEPLOY, KBASE_ASVS/BUILT/ABSTAIN/WS,
DEPLOY_ASVS and the '20-hit records' footers/notes (lines 249-280, 815-816, 904, 1171-1190,
2882-2905).

## 8. KBase upload (done 2026-11-04 with `kbase_upload_d100.sh`; the plan below predates it)

Deployment A only (the uploader's GenomeSet description is hard-coded for the codiffusion V4-V5
ASVs). Run after the chain, by hand:
```
cd /home/freiburger/Documents/prFBA
~/Documents/py_venv/bin/python upload_kbase_genomes.py \
    --genome-dir /home/freiburger/Documents/codiffusion_bioreactor/synthetic_genomes_d100 \
    --ws-id 261948 --genomeset-name codiffusion_synthetic_genomes_prFBA_d100 --dry-run
# then the same command without --dry-run
```
**This writes into workspace 261948** (freiburgermsu:narrative_1780783998282, which holds the
20-hit build: 3,224 Genomes + GenomeSet 261948/3226/1 per `newdata_upload_54d1150.log`).
Before running it, note (from the local logs and code; the workspace itself was not queried):
* The uploader treats a Genome as "already present" by object NAME and names new objects by ASV
  md5. Per `synthetic_genomes_54d1150/kbase_upload_log.json` / `kbase_rename_log.json` the 20-hit
  objects were renamed to iterativeIDs (e.g. `Methanobacterium.1`), so the d100 genomes would
  not collide: all ~3.2k built d100 genomes would be saved as NEW objects (md5 names) next to the
  20-hit set (the 20-hit upload was 14.83 GB / 184 min). Any 20-hit object still carrying its
  md5 name would instead be "adopted", i.e. the d100 GenomeSet would point at the 20-hit genome.
  A fresh narrative (new `--ws-id`) avoids both.
* `--selection` defaults to the manifest's `_meta.selection` (the d100 selection). The optional
  `mapping_provenance.json` (commit + inputs for the object metadata) is written by
  `write_mapping_provenance.py`, which still hard-codes the 20-hit alignment description
  ("exhaustive GPU Smith-Waterman (gpu_align.py --full) ... top-20", l.334) and the codiffusion
  dataset name (l.325); fix those before generating it for a d100 upload:
  `write_mapping_provenance.py --hits <hits_d100>/asv_top20_alignment_hits.json --selection
  <hits_d100>/asv_reference_selection_d100.json --genome-dir <synthetic_genomes_d100> --asv-fasta
  .../dna-sequences_codif_all.fasta --taxonomy-csv .../taxonomy_codif_all.csv --alignment-stats
  <hits_d100>/method_selection.json --gene-cache <hits_d100>/gene_families_tieset.json`
  (tested on the smoke build: runs, 0.6 s).

## 9. Feature probability: E3 is the build default (2026-11-12)

The top-level `README.md` ("Feature probability of the synthetic genomes: E3") has the full
description. What it means for these deployments:

* **What changed.** `build_d100.py` passes everything through to the parallel builder, whose
  `--pfunc` now defaults to **e3**. `d100_pipeline.sh` passes the env variable `PFUNC` to the
  build stage as `--pfunc "$PFUNC"`. Until 2026-11-13 it pinned `PFUNC=kn` to reproduce the shipped
  k/n builds. Since the BV-BRC-only rule (section 10) no setting reproduces them, so the default
  is `e3`, the builders' default. The bullets below were written for the E3 build of 2026-11-12;
  section 10 lists what changed since.
  * **`PFUNC=kn`**: k/n everywhere. The manifest `_meta` gains
    `pfunc: {estimator: kn, estimator_id: k/n, gating_rule, min_n}` and the two input stamps
    (`selection_stamp`, `source_digests`, with `SYN/pfunc/source_digests.json`; top-level README).
  * **`PFUNC=e3` (the default) with a NEW `SYN`** gives an E3 build:
    * For ASVs with >= `--pfunc-min-n` built source genomes (2 for these builds, 1 by default since
      2026-12-17), the feature (and CDS) probabilities become the E3 estimate, a 16S-neighbour vote
      in PGFam space plus an NCBI family/order prior.
    * Features without a PGFam keep k/n. Before the BV-BRC-only rule that was about 55% of
      features, because of the RefSeq/PATRIC vocabulary mix in `fast_build_genome`'s CDS query.
      Now it is about 17% (20-ASV smoke, section 10).
    * n = 1 genomes are unchanged (at `--pfunc-min-n 2`; the default floor is 1 since 2026-12-17).
    * The build stage **refuses to start** (exit 2, nothing written) when `SYN` exists and is not
      empty, for any `PFUNC` since 2026-11-13. The shipped `synthetic_genomes_d100/` is such a
      directory, and so is a half-written build after a crash (delete it first). `SYN` must still
      end in `_d100` (the pipeline's guard), e.g. `synthetic_genomes_bvbrc_d100`.
    * The selection audit and the stats go to `$SYN/asv_reference_selection_d100.json` and
      `$SYN/deployment_stats_d100.json`, not `$OUT` (every `PFUNC` since 2026-11-13). So the
      shipped audit, which the shipped manifest points at, is not rewritten.
    * The build stage re-runs selection from `$OUT`'s hits and tie-set cache. Its prefetch adds any
      genome still missing from that cache, as every re-run does. So if a genome that failed to
      fetch before now succeeds, the build can select differently from the shipped one.
    * `run_codif_d100.sh` / `run_emilykin_d100.sh` export `SYN=<deployment>/synthetic_genomes_bvbrc_d100`,
      the BV-BRC-only builds made with them on 2026-11-13 (`STAGE=build`, section 10). Those
      directories exist, so the scripts' build and all stages are now refused; the shipped mixed
      builds stay in `synthetic_genomes_d100/`. For another build call the pipeline directly with
      a NEW `SYN`, e.g. for EmilyKin:
      ```
      systemd-run --user --unit=e3-build-ek-$(date +%s) --collect -p MemoryMax=40G -p MemorySwapMax=0 \
        -p WorkingDirectory=/home/freiburger/Documents/prFBA --wait --pipe \
        -E NAME=emilykin_bvbrc_d100 -E STAGE=build \
        -E FASTA=/home/freiburger/Documents/EmilyKin/asvs.fasta \
        -E TAXCSV=/home/freiburger/Documents/EmilyKin/bvbrc_embedding_hits/inputs/taxonomy.csv \
        -E OUT=/home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits_d100 \
        -E SYN=/home/freiburger/Documents/EmilyKin/<a new name>_d100 \
        /bin/bash /home/freiburger/Documents/prFBA/deployment_d100/d100_pipeline.sh
      ```
      This command form (then with `-E PFUNC=e3` and an `_e3_d100` SYN) was tested on 2026-11-12
      with codiffusion inputs, a scratch `OUT` holding a 37-ASV hits subset, a scratch `SYN` and a
      scratch `GENOME_CACHE_DIR` (plus `-E PYTHONHASHSEED=0 -E PROCS=4 -E IOW=4`), not on the
      deployment. Its output was byte-identical (33/33 ASVs, all four per-ASV files) to
      `reweight_build_e3.py` applied to the same subset's k/n build. On 2026-11-13 both deployments
      were built through the pipeline (`STAGE=build bash run_*_d100.sh`, section 10).
* **Why it was n >= 2 only, and why it no longer is.** Stage O established the flux gain only for
  multi-genome selections: -0.0172 [-0.0221, -0.0118] of D, against -0.0048 [-0.0113, +0.0063] at
  n = 1. n = 1 is 62.5% (EmilyKin) and 67.9% (codiffusion) of the built genomes. The builds of
  2026-11-13 recorded in this section were therefore made at `--pfunc-min-n 2`. **Since 2026-12-17
  (Andrew's decision) the default is `--pfunc-min-n 1`: E3 prices every selection size.** The
  deployment builds that use it are the vote builds of section 12; `--pfunc-min-n 2` reproduces the
  builds described here. **Since 2026-12-30 (Andrew's decision 5, after the pre-declared n = 1 flux
  test found E3 worse than p = 1 on full-length 16S) the builders' `--e3-n1 off` gives a genome built
  from one source genome p = 1 on every feature, with no E3** (`E3_N1`, section 12); n >= 2 is
  unchanged, and `--e3-n1 on` reproduces the pricing rule of the 2026-12-17 to 2026-12-30 builds (the
  builds themselves also need their pre-fix selection and catalog, which the merged.dmp checks refuse).
* **Gate.** The production estimator on the 10k panel (exclude_0.987, n >= 2), E3(species) minus
  k/n: Brier -0.0530 [-0.0547, -0.0513] and AUROC +0.0538 [+0.0517, +0.0560]
  (`region_validation_d100/data/pfunc_e3_gate.json`).
* **Inputs an e3 build needs.**
  * The shared PGFam cache `bvbrc_cache/genome_gene_families.json` (`--pfunc-pgfam-cache`). It is
    streamed and never written. It is NOT the tie-set `--gene-cache`.
  * The clade catalogue (`CATALOGUE`, else `PRGR_PGFAM_CATALOGUE`, else
    `bvbrc_cache/e3_clade_catalogue.ncbi-merged-v1.json` when it exists, else
    `bvbrc_cache/e3_clade_catalogue.json`; the pipeline passes it to both the union and the vote
    build, and its START line names the file and why). It must match the cache. Otherwise the run
    stops before selection and prints the rebuild command:
    `/home/freiburger/Documents/py_venv/bin/python /home/freiburger/Documents/prFBA/pfunc_estimator.py rebuild-command`;
    the rebuild takes ~45 s and 2.7 GB. A catalogue made before the NCBI merged.dmp repair is refused
    too, and is rebuilt into a new file beside it (`e3_clade_catalogue.ncbi-merged-v1.json`, the
    command is printed). The 2026-11-13 `e3_clade_catalogue.json` is such a file; its rebuilt
    counterpart exists since 2026-12-30, so with no setting the pipeline takes that one (review
    2026-12-30: before, every `PFUNC=e3` stage the four wrappers start stopped at the refusal).
  * The pipeline's `--gene-cache` is the tie-set file, so its prefetch never stales the catalogue.
  * PGFam sets missing from the cache are fetched into `OUT/pfunc/pgfam_fetched.json`
    (`--pfunc-no-fetch` skips this). With every needed genome cached, no network is used.
* **Outputs added:**
  * `OUT/pfunc/pgfam_store.json` and `pgfam_fetched.json`;
  * for E3 genomes, `provenance/{asv}.json` keys `probability_kn` (the replaced k/n) and `pfunc`
    (diagnostics);
  * a `pfunc` summary per manifest entry;
  * `_meta.pfunc`: estimator, parameters, counts, and `code_provenance`, which holds the sha256 of
    `pfunc_estimator.py`, the builders and `build_d100.py`, plus git HEAD and a dirty flag;
  * in every mode (k/n too): `_meta.selection_stamp` (sha256, size and mtime_ns of the audit) and
    `SYN/pfunc/source_digests.json` (`{genome_id: source_digest}` of every built source genome,
    recorded in `_meta.source_digests`). The retro tool checks both.
* **Tie-set guard with `--selection`.** No selection runs, so there are no gene_count_fn queries.
  `build_d100.py` therefore does not install the guard and logs "tie-set guard not applicable with
  --selection". Before this change it logged "tie-set guard on" even though the guard did nothing.
* **The shipped builds, retroactively: done 2026-11-12, now refused.** `reweight_build_e3.py`
  wrote `synthetic_genomes_d100_e3` from each shipped build. Those re-weightings, like the
  shipped builds, merge PATRIC and RefSeq features. Since 2026-11-13 the tool refuses any source
  build without the BV-BRC-only annotation stamp (section 10), so the command below now exits
  with that refusal and writes nothing. It is kept as the record of how the re-weightings were
  made (copy-on-write; it wrote a NEW directory and never touched the shipped one):
  ```
  systemd-run --user --unit=e3-retro-ek-$(date +%s) --collect -p MemoryMax=40G -p MemorySwapMax=0 \
    -p WorkingDirectory=/home/freiburger/Documents/prFBA --wait --pipe \
    /home/freiburger/Documents/py_venv/bin/python /home/freiburger/Documents/prFBA/reweight_build_e3.py \
      --build-dir /home/freiburger/Documents/EmilyKin/synthetic_genomes_d100 \
      --out-dir   /home/freiburger/Documents/EmilyKin/synthetic_genomes_d100_e3 --procs 8
  ```
  * Measured on all 1,410 EmilyKin n >= 2 ASVs (outputs since deleted): 354 s. Parent RSS 3.1 GB;
    each worker's PSS 0.6-0.8 GB. The store was 0.69 GB on disk with 20,697 of 21,003 genomes.
  * About 21 GB of genomes were written. The cgroup's memory.peak reached 40G through page cache,
    not process memory.
  * What the tool checks, in order (details in the top-level README):
    1. Run level, the selection audit. A stamped build (`_meta.selection_stamp`): the audit's sha256
       must equal the stamp, else every built ASV in scope (n = 1 too) is copied unchanged (k/n)
       with `inputs drifted since build: selection audit`. A legacy build: the run stops before
       writing anything if the audit's mtime is newer than the source manifest's, unless
       `--allow-audit-newer`.
    2. Per ASV with n >= 2, each failure copying the ASV unchanged (k/n):
       * `selected genomes`: the record's selected ids equal the built plus failed genomes;
       * every built source genome is in `--genome-cache-dir` (else `source genome(s) missing from
         the genome cache`);
       * `function_prevalence` of the cached source genomes equals the provenance's;
       * `source digest`: the cached source genomes' digests equal the build's
         `pfunc/source_digests.json`. For a legacy build without that file, the check is instead
         `source genome cache newer than build`: no cached source-genome file may be newer than
         the source manifest, unless `--allow-cache-newer`.
    The audit's `decisions[]` (the neighbour list) are covered only by check 1.
  * The shipped builds predate the input stamps, so the two legacy rules apply to them. Neither
    fires on them today (checked 2026-11-12, and every check above passes on all 1,410 EmilyKin
    and 1,034 codiffusion n >= 2 ASVs). Both audits are older than their manifests: EmilyKin
    22:24 vs 22:32, codiffusion 21:21 vs 21:32, both on 2026-10-29. No n >= 2 ASV uses a cached
    source genome newer than its manifest. A copy of the audit or of the genome cache that does
    not preserve mtimes will trip them.
  * Re-run `write_mapping_provenance.py` on the new directory.
* **Build memory.** An e3 build adds the PGFam store to the parent before the merge pool forks,
  about 3-3.5 GB for a whole deployment. `gc.freeze()` covers it.
  * The store holds the clade members of every selected rep, because the prior is anchored on the
    first rep that builds. Over the n >= 2 ASVs that is EmilyKin 23,709 genomes and codiffusion
    23,262 (~13% more than the retro tool's exact scope), all in the shared cache.
  * The full `--hits` e3 path was not measured at deployment scale.
* **KBase.** For E3 builds, the uploader records the estimator in each object's provenance
  (`method_params[0].feature_probability`) and ws metadata (`probability_estimator`); k/n uploads
  are unchanged. Objects are named by ASV md5 and an existing name is skipped or adopted. So
  uploading an E3 build into a workspace that already holds the same ASVs' k/n genomes would keep
  the k/n objects. Use a **new workspace** (`--ws-id`), new object names (section 8), or
  `--new-version` (section 11).

## 10. Source annotation: BV-BRC (PATRIC) only (2026-11-13)

The top-level `README.md` ("Source annotation of the synthetic genomes") has the full
description. BV-BRC serves two annotations per genome: its own PATRIC (RASTtk) one, and the
RefSeq (NCBI PGAP) one it imports. Up to `3ce12d0` the fast builder took both. Every build now
takes the PATRIC CDSs only, with no option to include RefSeq:
- `fast_build_genome` queries `eq(annotation,PATRIC)`.
- Every cached or fetched source genome passes through `build_synthetic_genomes.bvbrc_only`.
  That includes `build_d100.py`'s atomic cache patch, which now calls the same
  `load_source_genome` / `fetch_source_genome` helpers. Since the 2026-11-13 fix it keeps a
  feature only if its `PATRIC_id` is the genome's own, i.e. starts with `fig|<genome id>.`. A
  non-empty id is not enough: see "Another genome's PATRIC ids" below.
- A build never rewrites the shared `bvbrc_cache/kbase_genome_cache/`. Its older mixed files are
  filtered on read. Some files were replaced outside any build, each change logged in
  `bvbrc_cache/CORRECTIONS_2026-11-13.json`: 13 proven truncated by the old 25,000-row window
  (below), and 2 that held another genome's ids, so 13 + 2.
- Every manifest records `_meta.annotation`.

What this means here:
- **The shipped builds and their uploads mix both vocabularies.** These are
  `synthetic_genomes_d100/` (both deployments), their KBase GenomeSets 261948/6467/1 and
  275568/3757/1, and the `synthetic_genomes_d100_e3/` re-weightings. They are reproducible only
  from git at or before `3ce12d0`.
- **Re-running `d100_pipeline.sh` makes a NEW BV-BRC-only build into a NEW `SYN`.** This holds for
  any `PFUNC`; the default is now `e3`. The audit and the stats go into `$SYN`. An existing
  non-empty `SYN` is refused (exit 2, nothing written), and so are the build and all stages of
  `run_codif_d100.sh` / `run_emilykin_d100.sh`. Selection reads PGFam sets only, so the
  annotation filter does not change it. The 25,000-row window (next bullet) does.
- **The 25,000-row window (found 2026-11-13).** Until 2026-11-13, `fast_build_genome` and
  `fetch_pgfams` sent ONE request with `limit(25000)` and no paging, and before `552e23f` no
  annotation filter either. Every genome over that window was cached silently truncated (top-level
  `README.md`, "The 25,000-row window"). So the earlier claim here, that selection is unaffected
  because it reads only PGFam sets, is false for those genomes. Here, from the 2026-11-13
  read-only audit:
  - the tie-set caches that both selections read hold truncated lists for 11 (EmilyKin) and 19
    (codiffusion) genomes;
  - re-running selection on the ASVs that consult them reproduces the shipped audit exactly
    (93 and 62 ASVs). With the truncated lists completed, one selected genome changes in
    codiffusion `cb3f42ad` (1733.9289 -> 1733.9333). (Filling the tie-set caches' stale empty
    entries, a separate defect, also swaps one genome in EmilyKin `4ab56f9b` and two in
    codiffusion `717e65e6`.);
  - in the interim BV-BRC-only rebuilds `synthetic_genomes_d100_bvbrc` (built from the shipped
    audits before the repair; deleted 2026-11-13, replaced by the builds below), 7 built ASVs per
    deployment had a source genome whose cache file was truncated (for example EmilyKin
    `c0a213be`, n = 1, missed 449 functions, 16.2%), and their `pfunc/pgfam_store.json` copied 27
    (EmilyKin) and 38 (codiffusion) truncated lists.

  The fetches now page (`prefetch_gene_families.fetch_patric_cds_rows`: `limit(25000,start)` sorted
  by `feature_id`, raising unless the rows equal the server's total). The repair replaced entries
  atomically, and `bvbrc_cache/CORRECTIONS_2026-11-13.json` logs every change (genome, file, old
  and new size, reason):
  - **Shared PGFam cache: 1,006 entries.** These are the 167 truncated ones plus 839 empty lists
    that were stored fetch failures (BV-BRC has PGFams for all 839). The other 963 `[]` entries
    are BV-BRC's own value and were kept.
  - **Tie-set caches:** 22 entries in EmilyKin (11 truncated + 11 empty lists) and 35 in
    codiffusion (19 + 16).
  - **Genome cache:** 13 truncated files, plus the 2 with another genome's ids (below), so 13 + 2.

  The log holds the old values. The replaced PGFam lists are under `backup_old_values`. For each
  replaced genome-cache file the log has the old sha256 and the path of a verified gzip copy in
  `bvbrc_cache/CORRECTIONS_2026-11-13_backup/`. A build made before a repair keeps its old
  sources. The annotation stamp certifies the query, not that every source was complete or the
  genome's own; the uploader's feature gate (below) checks the second.
- **The BV-BRC-only builds (2026-11-13), from the repaired caches.** `synthetic_genomes_bvbrc_d100/`
  in each deployment, made with `STAGE=build bash run_{emilykin,codif}_d100.sh` (E3, the default),
  i.e. selection re-run from the shipped d100 hits with the repaired tie-set cache (the pipeline
  reused it; prefetch had 0 to fetch; the tie-set guard saw 0 queries outside the tie set). The
  audit and the stats are in that directory; `mapping_provenance.json` names the dataset
  "..., BV-BRC annotation only". `bvbrc_rebuild_summary.json` has every number; in short:
  - **Selection.** Re-running selection with the 22 / 35 repaired tie-set entries set back to their
    old values reproduces the shipped audit record for record, so every change comes from the
    repair. Three ASVs changed a selected genome, each a P3 species representative whose
    conspecific's gene count was repaired: EmilyKin `4ab56f9b` (1615674.39 -> 1615674.24, which was
    an empty-list entry) and codiffusion `717e65e6` (2954089.6 -> 2954089.3 and 2954099.6 ->
    2954099.4, both empty-list entries) and `cb3f42ad` (1733.9289 -> 1733.9333, 7,327 -> 11,273
    PGFams once complete). Another 10 / 6 records changed only gene-count fields (`est_genes`,
    the `anchor_no_gene_set` / `union_has_gene_set_empty` flags, the order of the P2 equivalent
    genomes). n_genomes, tiers and abstentions are unchanged (built 3,755 / 3,225; abstained
    195 / 51); `deployment_stats_d100.json` differs from the shipped one only in the count of
    lexicographically-smallest P3 representatives (+1 / +2).
  - **Sources.** Every selected source genome's cache file holds BV-BRC's PATRIC CDS rows: 7,492
    of 7,629 equal BV-BRC's `genome.patric_cds`; for 136 that summary field is 1-~80 above the rows
    BV-BRC's `genome_feature` serves, and the cached ids equal those rows exactly. The 10 repaired
    files used as sources (e.g. 165433.17: 50,172 PATRIC CDSs) and the 3 genomes fetched by this
    build all equal `patric_cds`. The exception is 294.202, below.
  - **Checks** (both deployments, E3 and the k/n arm built from the same audit): every feature and
    CDS has a non-empty `PATRIC_id` (with the later prefix rule: every codiffusion genome passes;
    EmilyKin failed on `7ac9047b` only, which was then rebuilt, below); every p in (0, 1]; n = 1 genomes' functions are their source's
    PATRIC products with p = 1 and no E3; k/n recomputed from the raw cache files; E3 applied to
    every n >= 2 genome (1,410 / 1,034) and none below. Against the interim builds, the k/n arm
    differs only in the 3 changed selections, the ASVs with a repaired source file (7 / 6), and
    one provenance file (P2 order); the E3 arm also differs in 328 / 241 more n >= 2 genomes whose
    E3 inputs changed (repaired PGFam lists of neighbours or clade members, and the 839 formerly
    empty genomes the rebuilt clade catalogue now includes).
  - **Another genome's PATRIC ids: 294.202 (fixed in code and cache; EmilyKin rebuilt).**
    - **The defect.** Two cache files fetched before the BV-BRC-only change (294.202, 44139.8)
      held RefSeq rows that BV-BRC cross-references to a `fig|` id of ANOTHER genome:
      `fig|294.71.peg.N` for all 6,160 RefSeq CDSs of 294.202, and `fig|382639.5.peg.N` for 57
      of 44139.8's. The `bvbrc_only()` of that time kept them because the alias was not empty.
      294.202 has 6,292 PATRIC CDSs, but its file had 12,452 features with a `PATRIC_id`.
    - **The fix (2026-11-13).**
      - `bvbrc_only()` keeps only a genome's own ids (`fig|<genome id>.`).
      - Both files were re-fetched PATRIC-only (294.202: 6,292 features; 44139.8: 3,529), with
        reason `foreign_patric_id` in the log. The new files equal the old files' own-id
        features exactly.
      - A scan of all 9,265 cache files then found no foreign id.
      - The PGFam caches were already right: their 294.202 / 44139.8 sets equal fresh fetches.
    - **The first build held them**, in EmilyKin `7ac9047b` (n = 44), built before the fix: 2,020
      features and their 2,020 CDSs carried 294.71's ids, which belong to none of the ASV's
      sources, and 1,926 of its 13,061 functions came only from those rows.
    - **EmilyKin rebuilt (2026-11-13, 14:48-14:57; k/n arm 15:04-15:09).** The same
      `STAGE=build bash run_emilykin_d100.sh` into the same `SYN`, after moving the first build
      aside (deleted once verified). BV-BRC requests (the E3 store's 306 PGFam fetches) were
      held to <= 5/s.
      - `7ac9047b`: 13,061 -> 11,135 features; the 1,926 RefSeq-only functions are gone and no
        function was added. k/n changed on 440 shared functions (294.202 no longer counts for a
        function it carried only on RefSeq rows), E3 on 56 (net, 65 more features resolve through
        their own PGFam alias and 65 fewer through the product name).
      - Every other ASV's four files are byte-identical to the first build, in E3 and k/n. So
        are the audit (selection unchanged), the PGFam store and its fetched side file. The
        manifest differs only in `7ac9047b`'s entry and the run stamps (code hashes,
        `seconds_prepare`, the audit's mtime); `source_digests` only in 294.202; the stats only
        in `wall_seconds`.
      - Checks on both deployments (EmilyKin rebuilt; codiffusion as built), E3 and k/n, both
        copies of every genome, all four feature collections (54.9 M / 46.8 M entries), with 0
        errors: every `PATRIC_id` is `fig|<g>.` of one of the ASV's sources, is a feature of g's
        cache file, and carries that feature's function; every p in (0, 1]; k/n recomputed
        from the cache files; n = 1 genomes identical E3 vs k/n with no E3; E3 on every n >= 2
        genome (1,410 / 1,034) and none below.
      - `mapping_provenance.json` was regenerated; its "RefSeq/PGAP features excluded" is now
        true for every ASV. 44139.8 is selected in no build, and `7ac9047b` is not among the
        genomes `downstream_e3/` models (only its census `--scan` was re-run).
  - **Near-empty genomes.** 34 (EmilyKin) / 13 (codiffusion) selected genomes have a degenerate
    PATRIC annotation (< 0.05 distinct products per CDS, RASTtk "hypothetical protein" for nearly
    every CDS); 29 / 6 built ASVs have only such sources, e.g. EmilyKin `38b74b94` 1,316 -> 40
    features and codiffusion `e0f5ac0f` 297 -> 12 against the shipped mixed builds (the only ones
    whose shipped genome had RefSeq functions: those two, EmilyKin `9d24654b` 928 -> 31 and
    `28353afe` 297 -> 12).
  - The k/n arm (`build_d100.py --selection <the new audit> --pfunc kn`) is in the session
    scratchpad, for the downstream comparison (`downstream_e3/`).
- **`reweight_build_e3.py` refuses the shipped builds.** Rebuild them instead.
- **`upload_kbase_genomes.py` refuses them too** (exit 1, nothing uploaded, also with
  `--dry-run`): their manifests lack the annotation stamp. `kbase_upload_d100.sh` is the record of
  the 2026-11-04 upload; run now, it fails at once (exit 1, nothing uploaded).
- **The uploader's feature gate (2026-11-13).** After the stamp, it streams every built
  `<asv>.json` once (8 processes, `--gate-workers`), before the token is read, in every mode. It
  refuses the build (exit 1, no override) if any feature or CDS has a `PATRIC_id` that is missing,
  empty, or not `fig|<g>.` for one of that ASV's source genomes (`provenance/<asv>.json`
  `genomes`). On the two BV-BRC-only builds:
  - **codiffusion passes:** 3,225 genomes, 11.7 M features and CDSs, 28 s.
  - **EmilyKin passes since its rebuild:** 3,755 genomes, 13.7 M features and CDSs. The first
    build (before the fix) was refused on `7ac9047b` alone, which had 4,040 features and CDSs with
    `fig|294.71.` ids (above).
- **Smoke test.** 20 EmilyKin d100 audit records (`build_d100.py --selection`, the same selected
  genomes as the shipped build; 2026-11-13; scratch output):
  - every feature and CDS carries a non-empty `PATRIC_id` alias;
  - features fell from 63,051 to 34,864 (median 0.556 of the shipped count per genome, range
    0.35-1.0);
  - the share of features resolving to a PGFam rose from 45.5% to 82.2%, and is 82.8% over the
    12 E3-reweighted n >= 2 genomes;
  - all 8 n = 1 genomes' function sets equal their source genome's PATRIC products.

## 11. KBase upload of the BV-BRC-only builds (done 2026-11-15)

**Result.** Uploaded 2026-11-15 11:38-16:49 CST (unit `kbase-bvbrc-d100-upload`, EXIT=0, 0 failed):
codiffusion 3,225 genomes as version 2 of their objects, GenomeSet
`codiffusion_synthetic_genomes_prFBA_d100_bvbrc` = 261948/6468/1 (9.67 GB, 143.5 min plus a
5-genome probe); EmilyKin 3,755 genomes as version 2, GenomeSet
`emilykin_synthetic_genomes_prFBA_d100_bvbrc` = 275568/3758/1 (11.31 GB, 166.9 min). A read-only
verification found every element's stamp equal to the local `{asv}.json` sha256 (6,980 of 6,980),
30 sampled genomes per workspace identical to the local build, the old GenomeSets 261948/6467/1 and
275568/3757/1 and all version-1 genomes unchanged, and the 20-hit objects untouched. The objects
record `uploader_commit = cc8014f+dirty`: the `--new-version` code that ran was committed afterwards,
unchanged, as the commit that adds this paragraph.


`kbase_upload_bvbrc_d100.sh` uploads both `synthetic_genomes_bvbrc_d100/` builds into the SAME
workspaces as the 2026-11-04 upload (261948, 275568), with `upload_kbase_genomes.py --new-version`.
It logs to `logs/kbase_upload_bvbrc_d100.log`.
- **Why new versions.** Checked read-only on 2026-11-15: GenomeSets 261948/6467/1 and
  275568/3757/1 store every genome ref with its version (3,225 and 3,755 refs, all `/1`). So a
  version 2 of the same md5-named object leaves them resolving to the mixed-annotation genomes. The
  workspace keeps one object per ASV with its history. A plain re-run (default mode) would instead
  adopt the old objects by name and upload nothing.
- **Stamp and resume.** Each new version's metadata carries `genome_json_sha256` (sha256 of the
  uploaded `{asv}.json`). An ASV counts as done only when the latest version of its object carries
  that stamp. The new GenomeSets (`*_d100_bvbrc`) are written only after a re-list confirms every
  built genome, and they reference those exact versions.
- **Guards.** A version is added only to an object that is a `KBaseGenomes.Genome`, whose
  metadata `asv` is the ASV, and that the old build's `kbase_upload_log.json` recorded
  (`--prior-upload-log`). The 20-hit objects in 261948 are therefore out of reach. A GenomeSet name
  that already exists and was made from another build dir is refused.
- **Notes text.** `--dataset-label EmilyKin` fixes the notes for the new EmilyKin versions. The
  2026-11-04 EmilyKin objects (version 1) still say "codiffusion bioreactor, V4-V5" in their notes.

## 12. Consensus-vote builds (`CONTENT=vote`; prepared 2026-12-17, not yet run)

Andrew adopted the consensus vote as the official gene-content rule on 2026-12-16 and released E3
pricing at **every** selection size, a single source genome included, on 2026-12-17 (~9:45 AM CST).
Both depth-100 deployments are rebuilt with it. The rule and the fallbacks are in the root
`README.md` ("Gene content of the synthetic genomes: the consensus vote").

**The vote's key (2026-12-30).** `CONTENT_KEY` is the vote's `--content-key`: `role` (the
function strings) by default since 2026-12-30, when Andrew made the function-string vote the
default; `pgfam` is the PGFam vote this section was written for, and `run_codif_vote_d100.sh` /
`run_emilykin_vote_d100.sh` pin `CONTENT_KEY=pgfam` (with `E3_N1=on`). The pins reproduce the PGFam vote
rule of 2026-12-18, not those builds: the wrappers' `SELECTION_IN` (the 2026-11-13 union audits) is
refused by the merged.dmp lineage check (codiffusion: 2,559 entries of 1,223 records, EmilyKin: 3,502
of 1,747 name genomes filed under retired taxon ids; checked 2026-12-30), so a vote build through them
needs a post-fix union audit first, and with it and the rebuilt catalog its genomes differ from the
uploaded ones. The script resolves `CONTENT_KEY`,
`CONTENT_PRICING` and `PFUNC` as the builders do (`build_synthetic_genomes.resolve_content_defaults`):
a role vote is `CONTENT_PRICING=e3 PFUNC=kn`, a PGFam vote `CONTENT_PRICING=q PFUNC=e3`, and passes
all three to the builder. `FUNCTION_DIRS` (':'-separated), `FUNCTION_INDEX` and `CONTENT_CATALOGUE`
name the function-string store. With none of them set (and no `PRGR_FUNCTION_*`), a tree that has
its own installed `bvbrc_cache/function_strings/` uses it (the builders' default), and a tree without
one (a git worktree) is given the live tree's three parts explicitly, as `CACHE_ROOT` falls back for
the PGFam inputs: the builders' own fallback is the scratch store, whose catalog predates merged.dmp
and is refused. The vote START line names the store and where it came from. Setting any one of the
six turns this off. With a function-string key the PGFam cache and
catalogue are not checked here: the builder checks the store before anything is written. The dataset
name then says "function-string (role) consensus-vote gene content". `kbase_upload_vote_d100.sh` still
accepts only PGFam vote builds.

**A single source genome (2026-12-30).** `E3_N1` is the builders' `--e3-n1`: `off` by default
(`E3_N1_DEFAULT`, the builders' default since 2026-12-30, Andrew's decision 5) gives a genome built
from one source genome p = 1 on every feature instead of E3, in either key E3 prices (`PFUNC=e3` on
the PGFam key, `CONTENT_PRICING=e3` on a function-string key); `on` keeps E3 at n = 1, as the builds
of 2026-12-17 to 2026-12-30 did, and `run_codif_vote_d100.sh` / `run_emilykin_vote_d100.sh` pin
`E3_N1=on` with `CONTENT_KEY=pgfam`. Both build stages pass it. The stamp of an `off` build ends
`p=E3(n>=2)/1(n=1)` (or `p=E3[role](n>=2)/1(n=1)`), which `kbase_upload_vote_d100.sh` (it requires
`p=E3(n>=1)`) does not accept yet.

**What is rebuilt and what is not.** Only the build stage runs. The alignment and the selection stay
the union builds': the vote build reads their audit, so gene content is the only difference.

| | codiffusion (A) | EmilyKin (B) |
|---|---|---|
| selection read (`SELECTION_IN`) | `synthetic_genomes_bvbrc_d100/asv_reference_selection_d100.json` | the same file in EmilyKin |
| new build dir (`SYN`) | `synthetic_genomes_vote_bvbrc_d100/` | `synthetic_genomes_vote_bvbrc_d100/` |
| private genome cache (`OVERLAY`) | `synthetic_genomes_vote_bvbrc_d100.genome_cache_overlay/` | the same, in EmilyKin |
| ASVs / built in the union build | 3,276 / 3,225 | 3,950 / 3,755 |
| entry point | `run_codif_vote_d100.sh` | `run_emilykin_vote_d100.sh` |

```bash
# TREE = the tree that holds these scripts (the consensus-vote worktree until the port is merged;
# systemd-run starts in $HOME, so the path must be absolute)
systemd-run --user --unit=prfba-codif-vote-d100 --collect -p MemoryMax=40G -p MemorySwapMax=0 \
  -E PYTHONHASHSEED=0 -E GIT_OPTIONAL_LOCKS=0 nice -n 10 \
  bash "$TREE/deployment_d100/run_codif_vote_d100.sh"
# then, sized from A's final mempeak line (see Resources), EmilyKin:
systemd-run --user --unit=prfba-emilykin-vote-d100 --collect -p MemoryMax=48G -p MemorySwapMax=0 \
  -E PYTHONHASHSEED=0 -E GIT_OPTIONAL_LOCKS=0 nice -n 10 \
  bash "$TREE/deployment_d100/run_emilykin_vote_d100.sh"
```
A and B run one after the other: the build stage takes `/tmp/prfba-vote-d100.lock` (`VOTE_LOCK`)
before its memory gate, so a B launched while A runs waits for it. Add `--wait -E CHECK_ONLY=1` to
either command to run every guard below and log the derived memory gate without writing anything.
**Commit and push the port before the production builds** (the stage refuses otherwise, below).

The scripts export `STAGE=build CONTENT=vote` and `exec` `d100_pipeline.sh`, which then runs, in
order: `build_d100.py --content vote --selection $SELECTION_IN --out-dir $SYN --genome-cache-dir
$OVERLAY`, `deployment_stats.py` (on the union's audit and hits), and
`write_mapping_provenance.py` (its dataset name and alignment method read from the union build's
`mapping_provenance.json`). The unit's output goes to the journal (`journalctl --user -u ...`).

**Guards (all new in `d100_pipeline.sh` and `build_d100.py`).**
- `CONTENT=${CONTENT:-$CONTENT_DEFAULT}`, with `CONTENT_DEFAULT` taken from the builder: `vote` since
  2026-12-20 (was `union`). A vote build needs a union build's selection, so an unset `CONTENT` with
  `STAGE=all` or `align` stops with rc 2 and says to pass `CONTENT=union`; `run_codif_d100.sh` and
  `run_emilykin_d100.sh` (the union builds) export `CONTENT=union`.
- `CONTENT=vote` is accepted **only** with `STAGE=build`, a non-empty `SELECTION_IN`, an existing
  PGFam cache and clade catalogue (`CONTENT_KEY=pgfam`), and an absolute `OVERLAY` that is neither the
  shared cache nor a file. A non-empty `SYN` aborts, naming `PFUNC` and `CONTENT`. `CONTENT=union`
  refuses a `CONTENT_KEY` other than `pgfam` and a `CONTENT_PRICING` other than `q`.
- `build_d100.py` refuses `--content vote` into a non-empty `--out-dir` ("Nothing was written.") and
  refuses `--tieset` with it.
- **The overlay is a directory of its own** (review 2026-12-17). `OVERLAY` must end in
  `.genome_cache_overlay`; it must not be, contain or lie inside the shared genome cache,
  `CACHE_ROOT`, `SYN`, `OUT` or `UNION`; and an existing `OVERLAY` must hold the marker
  `.prfba_vote_overlay`, which `overlay_setup` writes only into an overlay it creates. Before this
  guard an `OVERLAY` inside the shared cache, or pointing at a union build or the hits directory,
  was planted with `{gid}.json` symlinks.
- **Committed, pushed code** (`commit_guard`). The stage refuses any uncommitted or untracked
  `*.py`/`*.sh` in the tree (the pathspec `write_mapping_provenance.py` uses for
  `pipeline.git.clean`) and a HEAD on no remote-tracking branch. Otherwise every KBase object would
  cite a commit that does not hold the code that built it (19ea8ac holds none of the port).
  `ALLOW_DIRTY=1` lets a smoke test through, with a warning; the vote uploader refuses such a build.
  Note that the untracked `region_validation_d100/scripts/genecap_vote_*` and
  `.../consensus/port_check*` scripts count: commit or remove them too.
- **A memory cap and FM's floor** (`cap_guard`). The stage refuses to start unless its cgroup has a
  `memory.max` (`systemd-run -p MemoryMax=...`; `ALLOW_UNCAPPED=1` overrides), and raises the memory
  gate to cap + `FM_FREE_FLOOR_GB` (20): 60 GB for A at 40G, 68 GB for B at 48G. The old fixed gate of
  32 GB could admit a 40G build with 32 GB available and push FM below its 20 GB floor.
- **Private genome cache.** `overlay_setup` builds the overlay with
  `cp -as --update=none "$GENOME_CACHE_DIR/." "$OVERLAY/"` — a tree of symlinks into
  `prFBA/bvbrc_cache/kbase_genome_cache`. Every genome-cache writer (`build_genome`,
  `_build_genome_atomic`, `consensus_vote.atomic_cache_loader.fetch_atomic`) writes a temp file and
  `os.replace`s it, which replaces the symlink in the overlay instead of writing through it, so a
  donor the vote fetches lands in the overlay and the shared cache is never written.
  `shared_cache_check` afterwards lists anything in the shared cache newer than a stamp taken at the
  start.
- **Taxdump.** More anchors at `--pfunc-min-n 1` means more family/order fallbacks, and since
  2026-12-28 every build stage (any `PFUNC`, any `CONTENT`) reads the NCBI taxdump with `merged.dmp`
  (the selection's lineage repair and domain filter, E3, `deployment_stats.py`,
  `write_mapping_provenance.py`, and in a union build `tieset_gene_cache.py`'s lineage repair).
  All of them find it with `ncbi_taxdump.taxdump_paths()` of the running tree (`PRGR_TAXDUMP_DIR`
  when set, else the tree's root), so they read one dump. `taxdump_guard` links `nodes.dmp`,
  `names.dmp` and `merged.dmp` from `/home/freiburger/Documents/prFBA` into the running tree's
  root first, and refuses (rc 2) a trio that mixes a tree's own files with the shared tree's: own
  `nodes.dmp`/`names.dmp` with a missing `merged.dmp`, or all three present with one a link into
  the shared tree (or resolving into it, or a hard link of the shared tree's file) and another not
  the shared tree's file. Three files of the tree's own (no link into the shared tree; a link that
  stays inside the tree counts as its own, also for a worktree nested in the shared tree) are
  taken as one dump without further checks, and three links to the shared tree's files pass;
  nothing is linked in either case. It does not look
  at `PRGR_TAXDUMP_DIR`; with that set, the build stages read that directory instead.
  `pfunc_estimator` never downloads a taxdump: a missing dump raises an error and the build stops. The align stage reads the shared tree's three files (`edlib_biopython_hits`'
  absolute paths), checks them before it aligns and stamps them into `method_selection.json`.

**Resources.** The PGFam store grows with the n = 1 anchors and the vote's carriers: about
29,994 (codiffusion) / 31,003 (EmilyKin) genomes, computed from the union builds' audits, against the
23,318 / 23,734 those builds recorded. The store's clade members of references that fail to build add
a little more. The BV-BRC-only union builds peaked at **21,418 MiB (codiffusion)** and **32,523 MiB
(EmilyKin)** (cgroup `memory.peak`, which counts page cache, so the anonymous share is lower;
`logs/codif_bvbrc_d100.log`, `logs/emilykin_bvbrc_d100.log:3825`; EmilyKin's E3 then covered 1,410
ASVs against 3,755 now). Caps: **A 40G, B 48G**, with `MemorySwapMax=0`; both are estimates, since no
vote build of this size has been measured. Read A's last `memory.peak=` line before launching B: the
union builds' B/A ratio was 1.52, so if A's vote build peaked above about 31 GiB, raise B's cap (its
gate rises with it) or lower its merge pool (`-E PROCS=6`). There is **no GPU path** for this stage: the merge, the vote and E3 are
CPU and I/O bound (the GPU is used only by `align_hits.py`, which does not re-run).

**Fetching is ON in a production vote build** (the pipeline passes neither `--pfunc-no-fetch` nor
`--content-no-fetch`, because the adopted rule fetches a carrier it needs), and the e2e above ran
offline, so the fetch volume is an **upper bound, not a measurement** (counted 2026-12-17 against the
shared caches):

| | PGFam sets missing from the shared cache (-> `SYN/pfunc/pgfam_fetched.json`) | carrier genomes with a PGFam set but no genome JSON (-> the overlay) |
|---|---|---|
| codiffusion | 737 of 29,994 | 15,124 of 23,181 vote candidates |
| EmilyKin | 889 of 31,003 | 16,104 of 24,271 |

Only the carriers the donor rule actually reaches are fetched, so the real number is lower, but plan
for it: at the cached average of about 1.4 MB per genome JSON (16 GB over 11,815 genomes) the worst
case is roughly 20 GB in each overlay, plus the BV-BRC API time. Watch
`find $OVERLAY -maxdepth 1 -type f ! -name '.*' | wc -l` while the build runs.

**A failed vote build is not resumed.** An OOM kill under `MemoryMax`, or any crash, leaves a
partial, non-empty `SYN`, which both `d100_pipeline.sh` and `build_d100.py` refuse. Move it aside —
never `rm -rf` next to the shipped `synthetic_genomes_bvbrc_d100` — and relaunch:
```bash
mv "$SYN" "$SYN.failed-$(date +%F-%H%M)"   # SYN = .../synthetic_genomes_vote_bvbrc_d100
```
Keep the overlay: its marker lets the relaunch reuse it, and the genome files a fetch put there stay
valid (`cp -as --update=none` never clobbers them; `test_T17_d100_pipeline_vote_build_stage` runs the
stage twice on one overlay).

**Exit code.** The builders return `None`, so a failed ASV or an E3 pricing error does not fail the
run: an rc = 0 build can still carry `_meta.content_meta.n_pricing_errors > 0` (the genome then ships
at its initial p) and `not_applied_by_reason` entries (the ASV ships its union genome). Read both
before the upload.

**End-to-end check (2026-12-17, scratch, not a deployment build).** Real records of both deployments
(a subset of each audit and its hits: codiffusion 13 records, EmilyKin 6 chosen for anchors outside
the clade catalogue), fetching off, through the same pipeline the entry points run:
- codiffusion: 11 built (5 at n = 1) and 2 abstained, the vote applied to 11 of 11, 0 pricing errors,
  pricing 13,497 features by E3 and 1,825 at the initial p, 2 donor fall-throughs;
- EmilyKin: 4 built, 4 of 4 applied, 1 feature at the initial vote p, prepare 67.3 s against 39 s at
  `--pfunc-min-n 2`, `_meta.pfunc.catalogue.anchors_resolved_with_taxopy = 2` (the taxdump is really
  used at n = 1);
- the overlay held 11,815 symlinks and no regular file, the shared genome cache had no entry newer
  than the run's start, and the shared PGFam cache and catalogue kept their size and mtime;
- `deployment_stats.py` and `write_mapping_provenance.py` both rc = 0.

**Upload.** `kbase_upload_vote_d100.sh`, same shape as section 11: `--new-version` of the same
md5-named objects (version 3), `--prior-upload-log` = the union build's `kbase_upload_log.json`, new
GenomeSets `codiffusion_synthetic_genomes_prFBA_d100_vote` and
`emilykin_synthetic_genomes_prFBA_d100_vote`, `--dataset-label EmilyKin` for B. Its descriptions are
written from each build's own manifest (vote applied, fallbacks by reason, E3 vs initial feature
counts, pricing errors, the rule id and the estimator id), and it refuses a build whose
`_meta.content` is not a VOTE rule id, that recorded failures, or that was not priced as the
description says (`_meta.pfunc` estimator E3 with `min_n` 1 and the rule tail `p=E3(n>=1)`; a
`PFUNC=kn` or `--pfunc-min-n` > 1 build is refused rather than described as E3 at every size).
With `DRY_RUN=0` it also refuses a build whose `mapping_provenance.json` records an uncommitted tree
(`pipeline.git.clean` false) or a build commit on no remote-tracking branch; a dry run only warns, and
`upload_kbase_genomes.py` itself refuses the first case for any vote build. It names the uploading
tree with `git describe --always --dirty` and runs the feature gate with `GATE_WORKERS=4` (the
uploader's default is 8); launch it under `nice -n 10`. **`DRY_RUN=1` is the default**; only
`DRY_RUN=0` writes to KBase. It has been checked with `bash -n` and, with the uploader replaced by
`echo`, on synthetic build directories (a manifest and `mapping_provenance.json` written by
`tests/test_consensus_vote.py::test_vote_upload_wrapper_refusals`) only — it has not been run
against KBase or a real vote build.

## Files

| file | role |
|---|---|
| `deployment_stats.py` | selection (+hits, +provenance) -> stats JSON; the published counting method |
| `tieset_gene_cache.py` | small exact PGFam cache for an exact-tie union build |
| `build_d100.py` | build_synthetic_genomes_parallel + User-Agent fix + tie-set guard + gc.freeze + atomic cache writes; `--pfunc` default e3 passes through (section 9); BV-BRC PATRIC annotation only (section 10); `--content vote` refuses a non-empty `--out-dir` (section 12) |
| `d100_pipeline.sh` | the 5-stage pipeline (env-configured); `CONTENT` (default vote since 2026-12-20; the union wrappers set `CONTENT=union`) selects the vote build stage, with the overlay and taxdump guards (section 12) |
| `run_codif_d100.sh`, `run_emilykin_d100.sh` | deployment A / B entry points (STAGE=align/build/all); SYN = the BV-BRC-only `synthetic_genomes_bvbrc_d100` |
| `run_codif_vote_d100.sh`, `run_emilykin_vote_d100.sh` | the consensus-vote build of A / B (STAGE=build, CONTENT=vote); SYN = `synthetic_genomes_vote_bvbrc_d100`, selection read from the union build (section 12) |
| `kbase_upload_vote_d100.sh` | the vote builds as new versions of the same objects + `*_d100_vote` GenomeSets (section 12; `DRY_RUN=1` is the default) |
| `kbase_upload_d100.sh` | record of the 2026-11-04 upload of the mixed-annotation builds (refused now) |
| `kbase_upload_bvbrc_d100.sh` | the BV-BRC-only builds as new versions of the same objects + `*_d100_bvbrc` GenomeSets (section 11; `DRY_RUN=1` for a dry run) |
| `bvbrc_rebuild_summary.json` | the BV-BRC-only builds of 2026-11-13 from the repaired caches: selection changes vs shipped, verification, features per genome, E3 reach, near-empty and non-PATRIC sources |
| `dep100_chain.sh` | A then B (the unit's body) |
| `launch_dep100.sh` | preflight + the systemd-run command (unit `dep100-chain`) |
| `stats_d20/` | the 20-hit stats for every selection variant |
| `smoke/` | smoke-test memory samples, logs and stats |
