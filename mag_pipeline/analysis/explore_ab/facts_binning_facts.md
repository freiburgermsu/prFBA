> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

Inventory of how the salterns MAGs were made and what is left unbinned (2026-12-17, run 10:19–10:44 AM CST)

Summary
- The salterns assemblies are per-sample SPAdes 3.15.3 runs in default mode, not MEGAHIT. Contigs were cut at 1 kb.
- Binning used three binners with multi-sample site coverage, then DAS Tool. MaxBin2 was the only binner working at 1 kb; MetaBAT2 and CONCOCT started at 2.5 kb.
- For the request to lower the binning threshold to 1 kb:
  - MetaBAT2 cannot go below 1.5 kb. I tested it: it refuses anything under 1,500 bp.
  - CONCOCT can go to 1 kb.
  - Depth tables already exist for every contig of at least 1 kb in all 39 samples, so a 1 kb re-binning needs no re-mapping.
  - Going below 1 kb would need new read mapping: no depth exists there.
- Contigs of 1–2.5 kb hold 42.1% of the assembled bp of at least 1 kb, and 91.3% of them are unbinned.
- Over all 39 samples, 61.3% of the assembled bp of at least 1 kb (6,025 Mbp) is in no final MAG. Of that:
  - 36.4% (2,193 Mbp) is residual no-hit sequence that nothing credits;
  - 72.7% of the residual is in contigs under 2.5 kb.
- 55.8% of all read pairs end as residual no-hit.
- Most residual contigs were not unseen by the binners: in 15 samples, 74.7% of residual bp was already in a raw binner bin that DAS Tool did not keep.
- Recommended pilot: R2A_B_H2O, with R2_restored_H2O as the alternative most likely to yield new genomes and R2_C_D2 as a sediment replicate.

1. Sources and method
- Workflow facts come from `~/Documents/salterns/reassembly_2026/WORKFLOW.md` (sections 3–5; "Exact commands" at lines 187–212), its README, and `rollout_final/results/samples_summary.tsv`. Pipeline facts come from `mag_pipeline/DESIGN.md` sections 7–9.1 and each run's `run.json`.
- My measurements come from read-only scripts in `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/binning_inventory/`:
  - `inventory.py` writes one JSON per sample to `out/`;
  - `aggregate.py` writes `per_sample.tsv` (all 39 samples, every column used below) and `totals.json`;
  - `rawbins.py` writes `rawbins.tsv`.
- Per sample, `inventory.py` reads:
  - scaffold header lengths;
  - the DAS Tool `contig2bin` file and `keep/kept.txt`;
  - `final/membership.tsv` and `final/refine_summary.tsv` (`keep_final`);
  - `recruit/contig_assignments.tsv` and `fragments/routing.tsv`;
  - from `greedy/`: `fragment_clusters.parquet`, `build/assignment.parquet` (hard label = highest w), `build/genomes.tsv`, and `stage/hits.npz` for the A1 m and c values;
  - the campaign's `<S>.unassembled.json` and `recruit/read_assignments.parquet`.
- Fate categories are mutually exclusive and sum exactly to the unbinned total in every sample (checked difference 0.000 Mbp).
- A1 rule (the landing-2 defaults in `prFBA-landing2/mag_pipeline/a1_bar.py`):
  - contigs: at least 500 columns aligned, no identity floor;
  - read pairs: coverage ≥ 0.8 and identity ≥ 0.96.
- My A1 contig counts equal taxfold's `production/a1_contig_recount.tsv` "bar" column on all 27 samples it covers (30,481 contigs each way).
- Greedy outputs read:
  - 29 samples are the parity builds before amendment 11;
  - 10 are amendment-11 builds;
  - the build times are in each JSON's `greedy_build_mtime`.
  - The owner's pending amendment-11 redo of the 29 may shift the greedy and A1 numbers slightly; that redo is not run.
- Compute: everything ran on FM's CPU (systemd-run, nice 10, one thread per lane, MemoryMax 16G; runtimes 20–100 s per sample). These are file reads with no GPU path; nothing was written outside the scratchpad.

2. How the salterns MAGs were made
- **Reads:** 39 HiSeq 2500 2×151 libraries (`manifest.tsv`), cleaned with BBDuk (BBTools 39.81).
  - Assembly input: bbmerge with extension, Tadpole error correction twice, then quality trimming (the "Arm C" read preparation).
  - Mapping reads: `map_*` (quality-trimmed, at least 45 bp).
- **Assembly:** per sample, SPAdes 3.15.3 in default (non-meta) mode, `--only-assembler`, k 33,55,77,99,127, with merged reads (WORKFLOW line 187).
  - All 39 ran in default mode at attempt 1; no meta fallback (`samples_summary.tsv`, `assembly_mode`).
  - Scaffolds of at least 1 kb (length including Ns) become `asm/contigs.fa` (line 194).
  - No co-assembly is in the MAG pipeline.
- **MEGAHIT** appears only in the first-pass KBase site co-assemblies: MEGAHIT 1.2.9 meta-large, 4 sediment units.
  - Their 718 DAS Tool bins gave 520 kept MAGs (`coasm_final/run.log`), which are outside the 1,394 bins the MAG pipeline processes.
  - The co-assembly FASTAs are in KBase; only the kept MAGs are local (`reassembly_2026/work/coasm_mags_kept`).
- **Depth:** multi-sample coverage from every library of the sample's site group (R1 9, R2 12 including the restored samples, R2A 9, SF2 9).
  - Each library was mapped with bowtie2 2.5.5 to that sample's own assembly.
  - `jgi_summarize` wrote per-library tables at 2,500 bp (`d2500`) and 1,000 bp (`d1000`) floors (lines 199–201).
  - The `d2500` tables were merged into `metabat_depth.txt` (KBase merge logic, `btlib.py` merge-depth); the `d1000` tables became the MaxBin2 `abund_<lib>.txt` files.
  - CONCOCT coverage came from the BAMs over 10 kb cut-ups of every contig of at least 1 kb.
  - The BAMs were deleted afterwards.
- **Binners and their length floors** (lines 208–212):

| Binner | Version | Length floor | Other settings |
|---|---|---|---|
| MetaBAT2 | 2.12.1 | `--minContig 2500` | `--maxEdges 500` |
| MaxBin2 | 2.2.7 | `-min_contig_length 1000` | `-markerset 40`, `-prob_threshold 0.8` |
| CONCOCT | 1.1.0 | `-l 2500` | `-c 400`, `-k 4`, cut-ups of 10 kb |
| DAS Tool | 1.1.7 | none of its own | diamond, score 0.5, duplicate penalty 0.6, megabin penalty 0.5 |

- **DAS Tool bins:** 1,394 in total.
  - By source binner: 569 MaxBin2, 484 MetaBAT2, 341 CONCOCT (MAG-name prefixes in the 39 `run.json` files).
- **Rollout KEEP** (CheckM2 ≥ 50% complete and < 10% contaminated, plus GUNC pass): 935 MAGs (`mags_kept.tsv`).
- **Refinement:** the MAG pipeline's loop (rule combined:031) ran on all 1,394 DAS Tool bins, not only the kept ones.
  - KEEP went from 935 to 1,054 and HQ from 473 to 505 (`refine_summary` `keep_0`/`keep_final` and `hq_0`/`hq_final` summed).
  - "Unbinned" means contigs of at least 1 kb in no final MAG, including contigs the loop removed. Contigs of final MAGs that fail KEEP count as binned.

3. Depth files and where they are
- All 39 samples have, on FM, 9 or 12 per-library `d1000` and `d2500` tables plus the abund files.
  - 15 FM-processed samples: `~/Documents/salterns_rollout_local/rollout/<S>/depth/`.
  - 18 R1/SF2 and 6 other poplar-processed samples: `rollout_poplar/<S>/depth/`. Their `abund_list.txt` points at poplar paths.
- On R2A_B_H2O, the `d1000` and `d2500` depths are identical for all 15,610 shared contigs. The `d1000` table covers all 57,886 contigs.
- MetaBAT2's merged `metabat_depth.txt` covers only contigs of at least 2.5 kb.
- CONCOCT's `coverage_table.tsv`, `split_contigs.fa` and `temp.bed`, plus the raw MetaBAT2, MaxBin2 and CONCOCT `contigs2bin` files, are on FM only for the 15 FM-processed samples:
  - R2A_{A_D1, A_D2, B_D1, B_D2, B_H2O, C_D1, C_D2}
  - R2_{A_H2O, B_D1, B_H2O, C_D1, C_D2, C_H2O}
  - R2_restored_C_black, R2_restored_H2O
- For the other 24 samples these files are on poplar under `/scratch1/afreiburger/salterns_2026/rollout/<S>/`.
- Reads are on FM for all 39: `rollout/reads/<lib>/map_{1,2}.fq.gz` (21 R2/R2A) and `/mnt/hot/salterns_reads_poplar/<S>/` (18 R1/SF2).

4. Totals over 39 samples (`per_sample.tsv`)

Assembly by length:

| Measure | Value | Share |
|---|---|---|
| All SPAdes scaffolds | 16,611.9 Mbp | 100% |
| Scaffolds of 500–999 bp | 6,689.7 Mbp (9.92 M scaffolds) | 40.3% of scaffold bp |
| Scaffolds under 500 bp | 96.6 Mbp | |
| Contigs of at least 1 kb | 9,825.6 Mbp (3.66 M contigs; matches `samples_summary` `asm_Mbp_ge1000`) | 59.1% of scaffold bp |
| Contigs of 1–2.5 kb | 4,135.1 Mbp | 42.1% of the ≥ 1 kb bp (per sample 27.5–72.5%, median 40.2%) |

Where the ≥ 1 kb bp sits:

| Measure | Value | Share of ≥ 1 kb bp |
|---|---|---|
| DAS Tool bins | 3,908.5 Mbp | 39.8% |
| Rollout KEEP | 2,724.7 Mbp | 27.7% |
| Final KEEP MAGs | 2,974.4 Mbp | 30.3% |
| Final MAGs failing KEEP | 826.6 Mbp | 8.4% |
| Unbinned | 6,024.6 Mbp (3,061,098 contigs) | 61.3% (per sample 47.8–82.4%) |

- Only 383.4 Mbp of the 1–2.5 kb contigs is in DAS Tool bins, so 91.3% of the 1–2.5 kb bp is unbinned. Final KEEP MAGs hold 177.0 Mbp in 1–2.5 kb contigs (6.0% of their bp).
- Unbinned bp by contig length:

| Length | Mbp | Share of unbinned |
|---|---|---|
| 1–1.5 kb | 2,045.2 | 33.9% |
| 1.5–2.5 kb | 1,728.1 | 28.7% |
| 2.5–5 kb | 1,073.8 | 17.8% |
| 5–10 kb | 551.7 | 9.2% |
| ≥ 10 kb | 625.8 | 10.4% |

- Step-6 status of the unbinned bp:

| Status | Mbp | Share of unbinned |
|---|---|---|
| UNCLASSIFIED | 4,466.7 | 74.1% |
| LOW_IDENTITY | 1,060.3 | 17.6% |
| DECOY | 307.6 | 5.1% |
| LOW_COVERAGE | 57.0 | |
| GATE_REVERTED | 55.6 | |
| RECRUITED | 37.3 | |
| COMP_COV_OUTLIER | 31.7 | |
| AMBIGUOUS | 4.5 | |
| CLUSTER_CREDIT | 3.6 | |
| REMOVED_RETURN_BLOCKED | 0.4 | |

- Fate of the unbinned bp:

| Fate | Mbp | Share of unbinned |
|---|---|---|
| Step-6 RECRUITED | 37.3 | 0.6% |
| Step-6 CLUSTER_CREDIT | 3.6 | 0.1% |
| Step-7 own genome | 1,572.2 | 26.1% |
| Greedy-genome member | 1,693.6 | 28.1% |
| Hit a reference, placed on a MAG target | 342.4 | 5.7% |
| A1 (no hit, placed on a MAG, ≥ 500 columns; 45,705 contigs) | 113.9 | 1.9% |
| No hit, on a MAG, below the A1 bar | 64.1 | 1.1% |
| Residual no hit (no target alignment; 1,278,857 contigs) | 2,193.0 | 36.4% |
| Other | 4.5 | |

- The residual is 1,593.8 Mbp under 2.5 kb, 599.2 Mbp at 2.5 kb or more, and 140.4 Mbp at 10 kb or more.
- Raw binners vs DAS Tool (`rawbins.tsv`; measured only on the 15 FM-processed samples, 787.0 Mbp residual, 2,180.8 Mbp unbinned):
  - 74.7% of residual bp and 79.3% of unbinned bp sat in some raw binner bin that did not end up in a final MAG.
  - MaxBin2 held 69% of the residual bp, CONCOCT 24%, MetaBAT2 9.1%.
  - 99.99% of the residual bp in contigs of at least 2.5 kb (189.1 Mbp) was in a raw bin; CONCOCT clusters every contig above its floor.

5. Detail for 8 samples (Mbp; all 39 in `per_sample.tsv`)

Contigs:

| Sample | ≥ 1 kb asm | 500–999 scaffolds | Final KEEP (n) | Final non-KEEP | Unbinned (share) | Unbinned 1–2.5 kb | Step 6 credit | Step-7 own | Greedy | Ref hit on MAG | A1 | No hit on MAG, below A1 | Residual (≥ 2.5 kb) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R2A_B_H2O | 183.1 | 105.0 | 26.4 (14) | 26.1 | 130.7 (71.4%) | 56.8 | 0.98 | 41.9 | 24.9 | 8.9 | 1.95 | 1.58 | 50.4 (21.1) |
| R2_C_D2 | 260.9 | 157.3 | 96.3 (33) | 32.8 | 131.8 (50.5%) | 92.2 | 0.36 | 46.3 | 29.8 | 5.6 | 3.06 | 1.75 | 45.0 (10.8) |
| R2_restored_H2O | 104.1 | 27.9 | 7.4 (4) | 13.4 | 83.2 (80.0%) | 26.8 | 0.02 | 0.9 | 13.9 | 8.4 | 5.91 | 1.98 | 51.1 (31.0) |
| R1_A_D1 | 393.9 | 190.7 | 160.2 (57) | 37.7 | 196.0 (49.8%) | 125.4 | 1.32 | 60.1 | 55.6 | 14.7 | 3.91 | 2.44 | 57.9 (14.7) |
| R2A_C_D1 | 196.6 | 200.8 | 74.8 (23) | 8.9 | 113.0 (57.5%) | 91.2 | 0.04 | 22.8 | 43.3 | 3.8 | 1.35 | 0.78 | 40.9 (3.8) |
| SF2_C_D1 | 98.8 | 137.2 | 26.1 (8) | 10.2 | 62.4 (63.2%) | 53.1 | 0.62 | 24.5 | 16.3 | 3.1 | 0.42 | 0.42 | 17.1 (1.3) |
| SF2_C_H2O | 318.3 | 170.6 | 29.3 (18) | 26.9 | 262.1 (82.4%) | 111.2 | 2.09 | 63.8 | 38.6 | 15.0 | 19.0 | 5.0 | 118.4 (51.3) |
| R2_B_D2 | 590.2 | 309.5 | 216.0 (75) | 40.4 | 333.8 (56.6%) | 212.9 | 1.35 | 94.8 | 97.3 | 20.2 | 5.33 | 3.46 | 111.2 (26.3) |

Reads (M pairs unless marked):

| Sample | Pairs | Unassembled | Step-6 pool (share) | On unbinned contigs only | Step-6 RECRUITED (P + L) | Greedy | A1 pairs | Residual no hit (share of all) |
|---|---|---|---|---|---|---|---|---|
| R2A_B_H2O | 27.08 | 51.0% | 19.26 (71.1%) | 5.46 | 0.73 | 3.01 | 110 | 15.25 (56.3%) |
| R2_C_D2 | 17.74 | 56.5% | 12.20 (68.8%) | 2.19 | 0.09 | 2.74 | 361 | 9.21 (51.9%) |
| R2_restored_H2O | 26.25 | 9.0% | 8.14 (31.0%) | 5.79 | 0.06 | 0.63 | 2,641 | 7.19 (27.4%) |
| R1_A_D1 | 28.83 | 35.4% | 14.14 (49.0%) | 3.94 | 0.26 | 3.45 | 535 | 10.15 (35.2%) |
| R2A_C_D1 | 22.22 | 78.4% | 18.99 (85.5%) | 1.57 | 0.04 | 2.82 | 1,139 | 16.02 (72.1%) |
| SF2_C_D1 | 25.86 | 88.3% | 23.93 (92.6%) | 1.10 | 0.08 | 2.75 | 46 | 20.97 (81.1%) |
| SF2_C_H2O | 32.03 | 46.3% | 25.14 (78.5%) | 10.32 | 0.79 | 4.08 | 132 | 19.94 (62.3%) |
| R2_B_D2 | 38.68 | 45.7% | 23.85 (61.6%) | 6.18 | 0.22 | 5.93 | 644 | 17.39 (45.0%) |

6. Unassembled reads and the GPU campaign
- "Unassembled" means no mate covered over ≥ 90% of its length at ≥ 90% identity by a contig of at least 1 kb (`<S>.unassembled.json`). Reads on 500–999 bp scaffolds are therefore counted as unassembled; how many there are was not measured.
- Totals: 559.6 M of 1,042.1 M pairs (53.7%) are unassembled; per sample 9.0% (R2_restored_H2O) to 91.5% (R2A_B_D1).
- The step-6 read pool (unassembled plus pairs only on unbinned contigs) is 726.3 M pairs (69.7%). Of it:
  - step 6 credited 9.13 M at tier P and 2.18 M at tier L;
  - step 8 put 123.1 M (11.8% of all pairs) into greedy genomes;
  - 4.00 M hit a reference and were placed on a MAG;
  - A1 took 0.19 M;
  - 5.09 M placed on a MAG fell below the A1 bar;
  - 581.2 M (55.8% of all pairs) are residual no-hit.
- The campaign (`reassembly_2026/unassembled_gpu/results/tiers_by_sample.tsv`, README) gives:
  - own-tier leaf calls on 0.006–15.0% of unassembled pairs and dataset-tier leaf calls on 0.5–32.2% (1,455 MAGs folded into 585 species);
  - U (no hit to any salterns MAG at 80% identity over 80% of the read) of 462.9 M pairs, 44.4% of all pairs;
  - tier 3 (external genomes) has not run.
- The campaign README (point 3) shows *Methanolobus* reads are unassembled in single-sample assemblies but assemble in the co-assemblies. That is direct evidence that co-assembling unassembled reads can recover genomes.

7. Corrections to the owner's pointers
- The 11-11 experiment (`dastool_min_contig/README.md`, lines 3, 11, 23, 41) ran on the first-pass KBase metaSPAdes assemblies and KBase binning (43 units, 1,324 MAGs), not on the rollout assemblies the pipeline uses.
  - Its "47–72% of bp under 2.5 kb" describes those assemblies. On the rollout assemblies the share is 27.5–72.5% of the ≥ 1 kb bp (median 40.2%).
  - It tested only higher floors. Lowering the floor has never been tested.
- The FM `rollout/` directory has 21 sample folders, but only the 15 listed in section 3 hold binner outputs.

8. Tools on each machine
**FM:**
- MetaBAT2 2.12.1: `~/Documents/salterns_rollout_local/envs/bt_metabat2` (MetaBAT2, `jgi_summarize`).
- MaxBin2 2.2.7: `envs/bt_maxbin2`.
- CONCOCT 1.1.0: `envs/bt_concoct`.
- bowtie2 2.5.5, samtools 1.25, seqkit: `envs/bt_map`.
- SPAdes 3.15.3: `envs/spades3153`.
- BBTools 39.81: `envs/bbtools`.
- CheckM2 1.1.0 and GUNC 1.1.1: `envs/checkm2`, `envs/bt_gunc` (databases in `refdata/`).
- DAS Tool 1.1.7: `~/Documents/dastool_env/env`.
- KBase-pinned MEGAHIT 1.2.9 (static), MetaBAT 2.12.1 binaries, MaxBin 2.2.4, CONCOCT 1.1.0, CheckM 1.1.2: `~/Documents/metag_env` (`VERSIONS.md`).
- minimap2 2.28, skani 0.4.0 (`~/Documents/gtdbtk_venv`), sylph 1.0.0 (`~/opt`).

**TF:**
- `~/metag_env` with MaxBin 2.2.4, CONCOCT and bowtie2 2.2.3/2.3.0; a minimap2 under `tf_runs/wetland_reasm1k`.
- No MetaBAT2, DAS Tool or MEGAHIT found under `~/metag_env`, `~/venvs`, `~/bin` or `tf_runs/wetland_reasm1k`. `~/tf_runs` outside wetland_reasm1k and `~/FM*` were not searched.

**poplar:**
- `/scratch1/afreiburger/salterns_2026/envs/` holds `bt_metabat2`, `bt_maxbin2`, `bt_concoct`, `bt_dastool`, `bt_map`, `spades3153`, `bt_checkm1`, `bt_gunc`, `gtdbtk280`, `dram15`.
- The EmilyKin snakemake envs add MetaBAT2 2.18, CoverM 0.7.0, minimap2, CheckM2 and skani.
- The wetland driver uses MEGAHIT 1.2.9 through a wrapper.

**GPU binners:**
- SemiBin2, VAMB and COMEBin are not installed on any of the three machines.
- py_venv has torch 2.11 (CUDA 13.0), but installing a binner there or making a new environment changes an environment. That is your decision.

**Machine state at check time:**
- FM 10:15 AM: load 96, 51 GB available, GPU 5.5 of 16 GB used.
- TF 10:11 AM: load 24, 42 GB available, GPU 1.5 of 8 GB used.
- poplar 10:13 AM: load 260, 1,568 GB available, H100s at 47 and 36 of 96 GB, 0% use. It takes no new CPU jobs while Bakta runs.

9. Recommended pilot: R2A_B_H2O
**Why this sample:**
- It is FM-processed, so every input is local.
- It is the MAG pipeline's longest-studied sample.
- Its ≥ 2 kb contigs already have clearinghouse calls (`analysis/clearinghouse_capture/pilot_R2A_B_H2O/contigs/hits_{gtdb_r232,novel_reps}.tsv.gz`). New bins can be checked against them: 70.4% of those contigs have no clearinghouse hit (clearinghouse_capture README).
- Residual: 24,688 contigs, 50.4 Mbp, of which 21.1 Mbp is at least 2.5 kb and 6.1 Mbp at least 10 kb. 81% of the residual bp was in raw bins.
- Rollout runtimes on FM at 16 threads (rollout `ledger.jsonl`): MetaBAT2 6.7 min, MaxBin2 23.4 min, CONCOCT 6.3 min, DAS Tool 1.3 min.

**Alternatives:**
- R2_restored_H2O, for the most new genomes: residual 51.1 Mbp, 31.0 Mbp at 2.5 kb or more, 12.3 Mbp at 10 kb or more, only 7 DAS Tool bins, MaxBin2 5 min.
- R2_C_D2, as the sediment replicate: it is the parity/gate sample with 12 libraries; residual 45.0 Mbp, 10.8 Mbp at 2.5 kb or more.

**Inputs for R2A_B_H2O:**
- Contigs: `~/Documents/salterns_rollout_local/rollout/R2A_B_H2O/asm/contigs.fa` (57,886 contigs, 183.1 Mbp).
- Input sets to compare:
  - (a) Residual: contig rows of `/mnt/hot/magp_runs/R2A_B_H2O/greedy/fragment_clusters.parquet` with status `no_hit` and no row in `greedy/build/assignment.parquet`.
  - (b) All unbinned, including credited contigs (your question): the 50,460 rows (130.7 Mbp) of `runs/salterns_all/R2A_B_H2O.combined_031/recruit/contig_assignments.tsv`.
  - (c) Set (b) plus the contigs of final MAGs failing KEEP (26.1 Mbp; `final/membership.tsv` joined to `refine_summary` `keep_final=0`). This covers the contaminated bins where the 11-11 experiment found the lost originals.
  - (d) Control: the whole assembly.
- Depth:
  - MetaBAT2 at 1.5 kb: `depth/<lib>.d1000.txt` for the 9 R2A libraries, merged over the subset FASTA with `btlib.py` merge-depth (`reassembly_2026/annotation_runs/rollout/scripts/btlib.py`).
  - MaxBin2: `depth/abund_<lib>.txt` (9 files, `abund_list.txt`).
  - CONCOCT at `-l 1000`: `concoct/coverage_table.tsv`, `split_contigs.fa` and `temp.bed`, filtered to the subset.
- DAS Tool: same settings, reusing `dastool/out/R2A_B_H2O_proteins.faa.{bacteria,archaea}.scg` with `--resume` (the 11-11 trick); not yet checked on a subset.
- QC: CheckM2, GUNC and the KEEP rule, as in the rollout.
- Design: input set × floor (2.5 kb vs 1–1.5 kb). This separates "lower floor" from "fewer competing contigs". Both use the same depth, so no re-mapping is needed.
- Optional arm below 1 kb: 156,859 scaffolds of 500–999 bp (105.0 Mbp) from `asm/spades/scaffolds.fasta`. This needs bowtie2 of 9 libraries (reads in `rollout/reads/<lib>/`), and MetaBAT2 cannot use them. I would not include it in the first pilot.
- Compute: CPU only on FM, at most 8 threads, MemoryMax 24G (CheckM2 about 15 GB, GUNC about 9 GB; DESIGN §10).

**Not measured:**
- whether binning at 1–1.5 kb gives passing MAGs;
- CheckM2 behaviour on 1 kb contigs;
- read counts on scaffolds under 1 kb;
- re-assembly yield from the 19.26 M pool pairs of R2A_B_H2O. Available assemblers: SPAdes 3.15.3 and MEGAHIT 1.2.9 on FM, both CPU only.

Files are in `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/binning_inventory/`:
- per_sample.tsv
- totals.json
- rawbins.tsv
- inventory.py
- aggregate.py
- rawbins.py
- out/