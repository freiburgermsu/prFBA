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

## Layout (`~/Documents/unassembled_nt_lca/`, reachable from TF through its sshfs mount)

| path | what |
|---|---|
| `salterns/db_dataset/` | 1,455 MAGs, species clusters as leaves, GTDB R232 lineages; `gpu_index_k19w10/` |
| `salterns/meta/samples_local.tsv`, `own_<sample>.txt` | the 15 samples with reads + assembly on FM; tier-1 MAG lists |
| `salterns/runs/<sample>/` | per sample: `.unassembled.json`, `.assembly.mappings.parquet` (pass 0), `.<tier>.mappings.parquet`, `.<tier>.calls.parquet` (+ `.meta.json`), `.<tier>.summary.json`, `.final.parquet`, `.manifest.json`, `.dataset.unresolved_{1,2}.fq.gz` (tier-3 input) |
| `salterns/runs/events.log` | worker events (start/done/FAILED per sample) |
| `wetland/db_dataset/` | 6,198 species representatives (13,164 MAGs in the taxonomy); 49-part GPU index (61 GB, memory-mapped) |
| `wetland/handoff/<run>/` | runs handed off by the wetland driver (reads + 1 kb assembly + READY) |
| `wetland/out/runs/<run>/`, `wetland/out/events.log` | per-run outputs, as for salterns |
| `grow/assemblies/` | GROW per-sample assemblies (KBase Shock download; waiting for KBase to answer) |

Mapping parquet columns: read_ordinal, mate, gid, contig_id, strand, ref_end, query_end, score, matches, columns,
identity, seeds (names in the `.meta.json`). Calls parquet: read_ordinal, original_ordinal, read_id, status, taxid,
node_depth, lca, tier, reason, best_gid, best_AS, best_identity, block, n_tied, tied_gids, second_*, read_len.

## Processes

| unit / process | host | what |
|---|---|---|
| `unasm-salterns-fm1`, `unasm-salterns-fm2` | FM (systemd --user) | `gpu_campaign.py`, salterns, GPU share 3 |
| `unasm-salterns-tf` | TF (systemd --user) | `gpu_campaign.py`, salterns, reads over sshfs |
| `unasm-wetland-fm` | FM | `wetland_handoff_worker.py`, consumes `wetland/handoff/` |
| wetland drivers | FM, TF | `reasm1k_driver.sh` restarted 22:20 CST 12-02 with `UNASM_HANDOFF` set (queue cap 4; when full, reads are deleted as before: `HANDOFF_SKIP`) |
| `grow-asm-fetch-loop` | FM | retries the GROW assembly download every 30 min until KBase answers |

Stop a worker cleanly between samples: `touch <out>/STOP` (salterns: `salterns/runs/STOP`; wetland: `wetland/out/STOP`).
To stop the wetland handoff, restart the wetland driver without `UNASM_HANDOFF`.

## Pending

- **salterns, 24 more samples**: 18 have reads only on poplar, 6 have no local assembly (poplar, or Zenodo
  `assemblies_persample39.tar.zst`); poplar was unreachable from FM on 12-02.
- **GROW**: assemblies only in KBase (ws 276048); KBase unreachable since ~9 PM CST 12-02. GROW assemblies were built
  from KBase-Trimmomatic reads; the local reads are raw (pass 0 will count adapter-bearing reads as unassembled).
- **wetlands**: the 224 runs already re-assembled before the hook kept no reads: re-download them after the driver
  pass. Calibrate the wetland pass-0 rule against the driver's own mapped-read counts (`done/<run>/contig_reads.tsv`) on
  the first handoffs (`mates_aligned_share` in `.unassembled.json`).
- **tier 3**: needs per-sample genome selection (sylph on poplar, or a GPU screen) over GTDB r232 + novel
  representatives; the tier-2 unresolved pairs are kept for it.
- **poplar H100s**: add workers when poplar answers (venv with cupy-cuda12x/13x + the gpuSW branch).
