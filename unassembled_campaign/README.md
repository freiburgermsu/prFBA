# Unassembled-read campaign: salterns, GROW, wetlands (GPU)

Started 2026-12-02 (CST). For every metagenome sample, the read pairs that do not map to the sample's own assembly
("unassembled") go through a three-tier cascade of genome references:

1. **own**: the MAGs binned from that sample (plus, for salterns, the co-assembly that includes the sample);
2. **dataset**: the project's MAG catalogue (salterns 1,455 MAGs; wetlands the 6,198 species representatives);
3. **external** (pending): genomes from GTDB r232 and the KBDL novel representatives, chosen per sample.

A pair stops at the first tier that places it on a species-level leaf. Every tier keeps every scored candidate
alignment, so thresholds and tier rules can be re-decided without remapping. Classification rules are those of
`mag_read_lca.py` (ties on alignment score -> LCA; identity tiers: leaf >= 0.95, else family, floor 0.80; Illumina knobs
`--min-block 50 --cov-min 0.8`).

## Engine: all mapping on the GPU

`gpusw.seedmap` + `gpusw.warp` (gpuSW branch `warp-cooperative-kernel`, installed editable in `py_venv` from
`~/Documents/gpuSW-warp`; TF venv `~/venvs/gpusw`):
- minimizer index (k 19, w 10) in 400 Mbp parts; read minimizers, seed lookup, diagonal voting, banded warp-cooperative
  scoring (score, matches, gap-compressed identity) and the best-per-genome collapse all run on the GPU;
- the CPU only decompresses (isal) and parses FASTQ, and writes parquet;
- per-read decisions are vectorized (`gpu_write_outputs`), byte-identical to the per-read reference path on 502,118
  salterns pairs.

Validation (salterns pilot R2_C_D1 / R2A_B_D1, 1 M pairs each):

| check | result |
|---|---|
| pass 0 (unassembled = no mate covered >= 90% at >= 90% identity) vs the pilot's Bowtie2 | 49.0% / 91.5% vs 49.8% / 91.7%; Jaccard 0.968 / 0.995 |
| tier 2 vs CPU minimap2 (502,118 unassembled pairs) | leaf calls 15.99% vs 16.01%; the same MAG for 99.97% of pairs both credit; GPU adds 7.7 points of family-level calls (80-95% identity) |
| speed, tier 2 (4.2 Gbp, 11 parts), RTX 5070 Ti | 2.5 s per 502k pairs of mapping (pinned parts) |

## Storage: lean (user decision 2026-12-02, 11:10 PM CST)

Keeping every scored candidate costs ~8.6 GB per 27 M-pair sample (wetlands ~14 TB, GROW ~4 TB: more than FM or
poplar can hold). 77% of tier-2 candidates are bare seed hits of 19-49 aligned columns, below the 50 bp block every call
requires. Workers run with `--lean` (`lean.py`):
- mapping parquet files keep candidates aligning >= 50 columns plus each mate's best candidate (highest score, then
  most columns); `identity` is not stored (= matches / columns exactly). `.meta.json` records the rule (`stored`).
  Calls are identical with and without pruning (test `test_paired_streaming_and_cascade`).
- no FASTQ of unresolved reads. Bit masks (`np.packbits`, big bit order) map every tier back to the raw reads:
  `<S>.unassembled.mask.npy` (raw pairs -> cascade input), `<S>.<tier>.unresolved.mask.npy` (cascade input -> passed
  on), `<S>.tier3_input.mask.npy` (raw pairs without a leaf call = tier 3's input). Tier 3 re-reads the raw reads
  (local for salterns and GROW, ENA for wetlands). `<S>.lean.json` records counts and pruning.
- Salterns samples finished before the switch were converted post hoc (unit `salterns-lean`: same pruning, masks
  rebuilt by walking the raw read ids).

## Layout (`~/Documents/unassembled_nt_lca/` on FM; TF sees `~/Documents` through sshfs)

| path | what |
|---|---|
| `salterns/db_dataset/` | 1,455 MAGs, species clusters as leaves, GTDB R232 lineages; `gpu_index_k19w10/` |
| `salterns/meta/samples_local.tsv`, `own_<sample>.txt` | the 15 samples with reads + assembly on FM; tier-1 MAG lists |
| `salterns/runs/<sample>/` | per sample: `.unassembled.json`, `.assembly.mappings.parquet` (pass 0), `.<tier>.mappings.parquet`, `.<tier>.calls.parquet` (+ `.meta.json`), `.<tier>.summary.json`, `.final.parquet`, `.manifest.json`, masks + `.lean.json` |
| `salterns/runs/events.log` | worker events (start/done/FAILED per sample) |
| `grow/meta/` | `grow_build_meta.py` output: 2,206 MAGs (`genomes/` symlinks), `lineages.tsv`, skani `species_groups.json` (1,449 groups at ANI >= 95, AF >= 50% of either genome), `own_<sample>.txt`, `samples.tsv` (FM; r1/r2 = comma lists of a sample's runs), `samples_tf.tsv` (TF: `FMmount:/path`, fetched with scp) |
| `grow/db_dataset/` | GROW tier 2: 1,449 species representatives, 13-part GPU index (5.05 Gbp); TF holds its own copy in `~/tf_runs/unasm_db/grow/` |
| `grow/assemblies/` | the 133 GROW per-sample MEGAHIT assemblies (KBase Shock, md5-checked) |
| `grow/runs/<sample>/` | as for salterns |
| `wetland/db_dataset/` | 6,198 species representatives (13,164 MAGs in the taxonomy); 49-part GPU index (61 GB, memory-mapped) |
| `wetland/handoff/<run>/` | runs handed off by the FM and TF wetland drivers (reads + 1 kb assembly + READY) |
| `wetland/out/runs/<run>/`, `wetland/out/events.log` | per-run outputs, as for salterns |

Poplar (`/scratch1/afreiburger/unasm_wetland/`, wetlands only): `code/` (prFBA files + gpuSW branch, editable in the
uv venv `/scratch1/afreiburger/venvs/gpusw`), `db/wetland/` (tier 2 rebuilt on poplar from
`wetland_coverm_pilot/all_mags`: FM -> poplar moves ~5 MB/s through the TF jump host), `meta/`, `asm/` (1 kb
assemblies of FM/TF runs), `handoff/` (+ `.stage/`, `linker.log`, `redownload.log`), `redownload/`, `out/`.

Mapping parquet columns: read_ordinal, mate, gid, contig_id, strand, ref_end, query_end, score, matches, columns,
seeds (+ identity in full, non-lean stores; names in the `.meta.json`). Calls parquet: read_ordinal, original_ordinal,
read_id, status, taxid, node_depth, lca, tier, reason, best_gid, best_AS, best_identity, block, n_tied, tied_gids,
second_*, read_len.

## Processes

| unit / process | host | what |
|---|---|---|
| `unasm-salterns-fm1`, `unasm-salterns-fm2` | FM (systemd --user) | `gpu_campaign.py`, salterns (15 local samples), GPU share 3 |
| `unasm-grow-fm1`, `unasm-grow-fm2` | FM | `gpu_campaign.py --lean`, GROW, start when the salterns units end |
| `unasm-grow-tf` | TF | `gpu_campaign.py --lean --stage --local-out`, GROW (`samples_tf.tsv`, local index); FM<->TF moves ~5-10 MB/s, so TF computes locally and copies each finished sample back |
| `unasm-wetland-fm` | FM | `wetland_handoff_worker.py`, consumes `wetland/handoff/` (FM and TF driver handoffs) |
| wetland drivers | FM, TF | `reasm1k_driver.sh` restarted 22:20 CST 12-02 with `UNASM_HANDOFF` set (queue cap 4; when full, reads are deleted as before: `HANDOFF_SKIP`) |
| wetland drivers | poplar | unchanged (running since before the hook); tmux `unasm_linker` (`handoff_linker.sh`) hard-links each run's reads as soon as they are downloaded and hands them off when the run is DONE |
| tmux `unasm_redl` | poplar | `redownload_handoff.sh`: the 227 runs re-assembled before any hook (226 collected on FM + 1), reads re-downloaded from ENA (the driver's `pget`), queue cap 6 |
| tmux `unasm_w0`, `unasm_w1` | poplar | `wetland_handoff_worker.py --lean`, one per H100 |
| `salterns-lean` | FM | post-hoc lean conversion of salterns samples |

Stop a worker cleanly between samples: `touch <out>/STOP` (salterns: `salterns/runs/STOP`; GROW: `grow/runs/STOP`;
wetland: `wetland/out/STOP`; poplar: `/scratch1/afreiburger/unasm_wetland/out/STOP`). Poplar sidecars:
`touch handoff/STOP_LINKER`, `handoff/STOP_REDOWNLOAD`. To stop the FM/TF handoff, restart the driver without
`UNASM_HANDOFF`.

## Pending

- **salterns, 24 more samples**: 18 have reads only on poplar, 6 have no local assembly (poplar, or Zenodo
  `assemblies_persample39.tar.zst`). Poplar computes wetlands only (user, 12-02), so their data has to come to FM
  (~5 MB/s from poplar).
- **GROW**: assemblies were built from KBase-Trimmomatic reads; the local reads are raw (pass 0 counts
  adapter-bearing reads as unassembled).
- **wetlands**: calibrate the wetland pass-0 rule against the driver's own mapped-read counts
  (`done/<run>/contig_reads.tsv`) on the first handoffs (`mates_aligned_share` in `.unassembled.json`).
- **tier 3**: design in `TIER3.md` (sylph selects genomes on poplar, the GPU maps; decisions pending).
