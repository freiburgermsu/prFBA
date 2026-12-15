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
| `unasm-grow-fm1`, `unasm-grow-fm2` | FM | `gpu_campaign.py --lean`, GROW. Since 2026-12-03 ~11 PM CST only `unasm-grow-fm1` runs, started by `fm-gpu-guard` (`~/Documents/maintenance_2026-12-03/fm_gpu_guard.sh`) and only while FM's 5070 Ti is capped at 250 W (clock locked at 1500 MHz). The guard freezes it if the caps go. It reads `grow/meta/samples_fm_mid.tsv` (from mid-list) with `--out grow/runs`, no `--stage`, `--gpu-share 2`, and shares TF's `.lock` claims. `fm2` stays off |
| `unasm-grow-tf` | TF | `gpu_campaign.py --lean --stage --local-out`, GROW (`samples_tf.tsv`, local index); FM<->TF moves ~5-10 MB/s, so TF computes locally and copies each finished sample back |
| `unasm-wetland-fm` | FM | `wetland_handoff_worker.py`, consumes `wetland/handoff/` (FM and TF driver handoffs) |
| wetland drivers | FM, TF | `reasm1k_driver.sh` restarted 22:20 CST 12-02 with `UNASM_HANDOFF` set (queue cap 4; when full, reads are deleted as before: `HANDOFF_SKIP`) |
| wetland drivers | poplar | unchanged (running since before the hook); tmux `unasm_linker` (`handoff_linker.sh`) hard-links each run's reads as soon as they are downloaded and hands them off when the run is DONE |
| tmux `unasm_redl` | poplar | `redownload_handoff.sh`: the 227 runs re-assembled before any hook (226 collected on FM + 1), reads re-downloaded from ENA (the driver's `pget`), queue cap 6 |
| tmux `unasm_w0`, `unasm_w1` | poplar | `wetland_handoff_worker.py --lean`, one per H100 |
| `salterns-lean` | FM | post-hoc lean conversion of salterns samples |

### Since 2026-12-03: no GPU jobs on FM; GPU work on poplar's two H100 NVL and TF

FM lost power twice on 2026-12-03 (1:32 and 8:19 AM CST) with GPU workers on top of a full CPU load, most likely a PSU
protection trip (`~/Documents/maintenance_2026-12-03/`). Andrew: no GPU jobs on FM until he upgrades the PSU, and run all GPU
work on TF and especially on poplar's H100s. The FM GPU units above (`unasm-salterns-fm*`, `unasm-grow-fm*`,
`unasm-wetland-fm`) stay stopped. Scripts are in `poplar_grow/`; every poplar worker uses `--gpu-share 4`, so up to 4 workers
(wetland + GROW) share one card without restarts. CPU thread pools are pinned to 2 (the 160-thread cap on poplar).

| unit / process | host | what |
|---|---|---|
| tmux `unasm_w0`…`unasm_w3` | poplar | `wetland_poplar_worker.sh` (`wetland_handoff_worker.py --lean`, two per H100: w0/w2 on GPU 0, w1/w3 on GPU 1). Tier 2 is `db/wetland_reps`. The 12-02 `db/wetland` indexed all 13,164 MAGs (41 Gbp; `build_db.py` omitted `--include @meta/reps.txt`), not the 6,198 representatives of FM's `wetland/db_dataset`. `build_db_reps.py` rebuilt it, and `db_fingerprint.py` must equal FM's |
| tmux `unasm_fwd` | poplar | `fwd_loop.sh`: every 15 min, `redownload_handoff.sh` on `meta/fmtf_forward.tsv` (own staging `redownload_fwd/`) |
| `wetland-forward-poplar` | FM (user service) | `wetland_forward_poplar.sh`: runs the FM/TF drivers finish after the hook. Their 1 kb assembly goes to poplar `asm/` and their ENA line to `meta/fmtf_forward.tsv`; poplar re-downloads the reads from ENA |
| tmux `unasm_g0`, `unasm_g1` | poplar | `grow_poplar_worker.sh` (`gpu_campaign.py --lean` on `/scratch1/afreiburger/unasm_grow/meta/samples_poplar.tsv`, FM's list reversed). Tier 2 is `unasm_grow/db_dataset`, rebuilt on poplar from the same 2,206 MAGs (fingerprint = FM's) |
| tmux `unasm_gfetch` | poplar | `grow_poplar_fetch.sh`: GROW reads from ENA (JOBS 1, MAXQ 6), once each sample's assembly has arrived |
| `grow-poplar-sync` | FM (user service) | `grow_poplar_sync.sh`: FM/TF claims become stubs on poplar and back, so TF (top of the list) and poplar (bottom) never take the same sample. Copies poplar's finished samples into `grow/runs/`; pushes assemblies 10 ahead |
| `unasm-grow-tf` | TF | RTX 4060 Ti; stopped 3:28-10:51 PM CST 12-03 for the salterns loop, then relaunched (see "Evening" below). GPU time per sample is small; the rest is staging over the FM link (~18 min for 6 GB) and CPU work |

Poplar performance notes (2026-12-03):
- **`NUMPY_MADVISE_HUGEPAGE=0` is required there** (both worker scripts export it). numpy madvises large arrays for
  transparent huge pages, and poplar's THP defrag is `madvise` with ~2 TB of page cache. Every fresh large allocation then
  stalled in direct compaction: touching 1.36 GB took 5-19 s instead of 1.4 s. Workers sat at 100% kernel time with idle GPUs,
  and loading the tier-2 index ran at 10-20 MB/s.
- **Index load:** the 62 GB `db/wetland_reps` index (49 parts) is read once per worker process from `/scratch1`
  (netapp NFS) and pinned. `seedmap.load_npz` reads each npz member at its offset (2x `np.load`). `SeedIndex._pin` allocates
  exact-size pinned buffers, because CuPy's pinned pool rounds every buffer up to a power of two: the index held 103 GB, now
  ~65 GB. Copies to the GPU run at ~57 GB/s from pinned memory and 8-11 GB/s from pageable memory. w0/w1 started before
  the exact-pinning change and keep ~103 GB until their next restart. A load takes 10-15 min when NFS is busy and a few
  minutes from page cache. Warm it with parallel `dd` of the parts.
- **Throughput:** a wetland run takes ~15-30 min. The GPU part is a few minutes; the rest is CPU (gz reads and writes,
  LCA, parquet), niced on a node at load 300-500 on 336 threads. So GPU utilization stays bursty (a 75 s sample averaged
  0-6%). Two workers per card overlap the CPU phases. Inputs (ENA ~5 MB/s from poplar) limit the rate once the handoff
  queue is empty. The first poplar result was SRR10156758 at 12:24 PM CST: 2,870,007 pairs; 38,020 dataset leaf,
  682,205 clade, 2,055,801 unresolved.
- **Queue race (fixed 12:46 PM):** a worker works through the READY list it read before its previous run. A run another
  worker had since finished (handoff dir removed) raised `FileNotFoundError` at the claim `mkdir` and killed the worker
  process, costing a full index reload. `wetland_handoff_worker.py` now skips such runs (claim and mtime sort).
  Workers started earlier keep the old code until their next restart.
- **Per-run split** (output mtimes, index already resident). SRR10156724: pass 0 ~1.5 min, dataset-tier mapping ~6.4 min,
  then LCA and writing ~9.2 min on the CPU, finalize ~10 s. A restarted worker first spends 14-20 min loading the index.
  A run with own MAGs first builds `db_own`. `cmd_build` reads every genome file, including excluded ones (13,164 MAGs,
  39 GB from NFS at ~20 MB/s), so the first such run on a cold cache took ~30 min longer.
- **ENA outage (since ~08:00 AM CST, 12-03).** ftp.sra.ebi.ac.uk (one address, 193.62.193.165) refuses most HTTPS
  connections with a reset after ~90 ms. This hits poplar, FM and TF alike: FM, with no connections of its own open, got 3
  of 8 accepted at 1:40 PM. Connections that do open run at 10 KB/s to 0.9 MB/s. ENA also answers some files with
  "301 Moved Permanently" pointing to `<file>/`, an empty directory listing. That happened for 6 of 70 pending files at
  1:55 PM (SRR5823773_2, SRR7151614_1/_2, SRR9617297_1/_2, SRR11595477_1); several of these samples also failed on 11-29.
  `curl -L` appended that listing to the part file, so the md5 failed and the file started over. FTP did no better. The
  old `part()` gave each range 8 tries (~6 min), then `pget` discarded every finished range and the sample lost one of its
  two attempts. Download failures in the poplar main driver rose from 0 per hour before 08:00 to 14 in the 12:00 hour.
- **New `part()`/`pget()` (12-03, 1:41-2:07 PM).** The same code is in poplar's `reasm1k_driver.sh`, `redownload_handoff.sh`
  and `poplar_grow/grow_poplar_fetch.sh`; the reference copy is `~/Documents/maintenance_2026-12-03/poplar_scripts/`. It:
  - keeps only bytes from 206 responses and does not follow redirects;
  - retries a range until `PART_TRIES` (40) tries in a row bring no new bytes, with backoff up to 60 s; any progress
    resets the count;
  - drops a transfer slower than 20 KB/s for 2 min and resumes it on a new connection;
  - keeps finished ranges for the next `pget` and records `NPART` in the parts dir;
  - gives up a file at its first 3xx/403/404/410/416 answer.

  It was tested on poplar against real ENA files: kill and resume, an oversized part, an NPART mismatch, a give-up that
  keeps finished ranges, and a 301 file. The first production file to finish was SRR23247709_2, md5 OK, at ~2:03 PM. The
  running drivers (started 1:55 PM) give up such files only after one probe at the start of `pget`. The per-range give-up
  is in the file on disk and takes effect at their next restart.
- **Queue limits.** Every feeder counts READY runs, claimed ones included, so with 4 workers the old `MAXQ=6` let at most
  2 runs wait. The new limits are `unasm_redl` MAXQ 10 with 3 downloads, now looped every 30 min (redownload_list.tsv:
  227 + the 9 runs whose reads were deleted after their assembly = 236); `unasm_fwd` MAXQ 10 (`fwd_loop.sh`); and the
  linker MAXQ 20, so a finished driver run's reads are not deleted for lack of queue room.
- **Poplar drivers (restarted 1:55 PM):** tmux `wetland_main` (JOBS 5) and `wetland_big` (JOBS 1), both THREADS 24 at nice
  10, with the new downloader. MEGAHIT and minimap2 run in at most `cat /scratch1/afreiburger/wetland_reasm1k/cpu_slots`
  samples at once (3, lowered to 2 at 2:42 PM: our poplar threads peaked at 153 of 160 while the Bakta job ran 16-thread
  DIAMONDs; back to 3 when Bakta ends). The slots are flocks in
  `/dev/shm/afreiburger_reasm1k_slots`, and the file is read at every wait, so `echo 5 > .../cpu_slots` takes effect
  without a restart. 60 samples whose only failure was one ENA download had `FAILED` renamed to `FAILED.ena_20261203` so
  they get two fresh attempts. The 44 samples reassigned to TF keep their markers.
- **GROW from FM (since 2:18 PM).** The FM user service `grow-poplar-push` (`poplar_grow/grow_poplar_push.sh`) sends GROW
  read pairs from FM's ENA-md5-checked copies in `/mnt/cold/Documents/GROW_raw_metagenomes`. Measured 2.7-12 MB/s: the
  ControlMaster runs FM -> TF -> login.kbase.us -> poplar because Argonne drops FM's own address (since 2026-12-02), and the
  FM -> TF leg over Tailscale is the limit: a second stream on that leg halves the push, while TF's upload has headroom; the
  leg carries 6-12 MB/s in total. A GROW sample is 12-33 GB: about 0.5-3.5 h this way, 2-3 h from ENA at its current
  ~3.5 MB/s. Once FM's address is unblocked, close both TF-routed masters (`ssh -O exit poplar; ssh -O exit login-gce`;
  a surviving login-gce master would carry the new login through TF again) and log in again through `poplar-conn`, then
  check the route from the master's peer address. Tested end to end on a scratch
  layout (2:31 PM: resume of a cut file, assembly, READY and fetch.log line; a fetcher-held sample is refused). It
  takes the next sample in poplar's order that nobody holds, marks `reads/<S>.part/FM_PUSH` (the fetcher skips those), and
  queues it exactly like the fetcher. The fetcher keeps its 4 started samples.

Paused 2:45 PM CST at Andrew's request (session "Job status across machines and project ETAs"): `STOP_FETCH` and
`STOP_REDOWNLOAD` are in place, so the 1 kb re-assembly drivers get ENA to themselves. Don't restart those feeds unless he
says so. GROW on poplar is then fed by `grow-poplar-push` alone. The poplar GROW path was tested at 2:53 PM (500k pairs of
pringlecreek, exit 0 in 1171 s, scratch output dir). First full GROW sample on poplar: pringlecreek, pushed in 7,831 s
(3.6 MB/s), run on g1 in 11,525 s (4:31-7:43 PM). Its results are 14 GB (one 8.2 GB parquet), about half the input, and come
back to FM over the same TF route. So each sample moves ~43 GB through TF, which keeps about one GROW worker busy, not two,
until FM has a direct route. `grow_poplar_sync.sh` copies results with `--partial-dir=.rsync-partial` since 8:11 PM, so a
copy cut by its 2 h timeout resumes instead of starting the file over.

Stop on poplar: wetland workers `touch /scratch1/afreiburger/unasm_wetland/out/STOP`; GROW workers
`touch /scratch1/afreiburger/unasm_grow/out/STOP`; GROW fetcher `touch /scratch1/afreiburger/unasm_grow/reads/STOP_FETCH`;
forward loop `touch /scratch1/afreiburger/unasm_wetland/handoff/STOP_REDOWNLOAD` (also stops `unasm_redl`); GROW push
from FM `systemctl --user stop grow-poplar-push` (a cut transfer resumes). The poplar drivers have no stop file: stop
one between samples by `tmux kill-session -t =wetland_main` while no MEGAHIT runs (it resumes with `--continue`
anyway), and check that `flock -n <B>/driver.lock true` succeeds before a relaunch.

Stop a worker cleanly between samples: `touch <out>/STOP` (salterns: `salterns/runs/STOP`; GROW: `grow/runs/STOP`;
wetland: `wetland/out/STOP`; poplar: `/scratch1/afreiburger/unasm_wetland/out/STOP`). Poplar sidecars:
`touch handoff/STOP_LINKER`, `handoff/STOP_REDOWNLOAD`. To stop the FM/TF handoff, restart the driver without
`UNASM_HANDOFF`.

### Why the GPUs run in bursts (diagnosed 2026-12-03, 3:00 PM CST)

`seedmap.map_stream` is a generator. Its consumer (per-read decisions, parquet and gz writes, all on one CPU thread) must
finish batch N before the GPU maps batch N+1; `prefetch` overlaps only FASTQ parsing. So within a tier the GPU works for
seconds, then waits. Between tiers and samples it waits for minutes: the unresolved reads are rewritten, `db_own` is built,
the index reloads after a restart, and samples are staged. A run's speed is set by the CPU side, so more workers per card (or
a parallel CPU side) add throughput; more GPU does not.

### Evening 2026-12-03: more work for poplar's H100s (Andrew, 10:44 PM CST: "maximize the use of poplar's H100s")

- **Salterns:** 4 more workers, tmux `unasm_s2`, `unasm_s3`, `unasm_s4` (GPU 0) and `unasm_s5` (GPU 1), started 10:47 PM. Same
  `samples_poplar.tsv` and `runs/` as the other session's `unasm_s0`/`unasm_s1` (mkdir claims share the list), `--gpu-share 12`
  (~7 GB pool cap; salterns ran in ~5 GB on FM), thread pins at 2, nice 10. Logs: `unasm_salterns/logs/worker_s<N>.log`.
  GPU slots are bounded by the sum of the pool caps, not by a count of 4.
- **Wetland reads from KBase (`kb_handoff_feeder.py`, tmux `unasm_kbfeed`, started 10:55 PM).** ENA still refused
  port 443 from poplar at 10:46 PM, and the wetland workers had 1 queued run. poplar reaches KBase directly (~70 MB/s) and
  has `~/.kbase/token`. Every wetland run's reads are in ws 261700 as `<run>_reads` (781 libraries, one interleaved fastq.gz
  each; map in `meta/ws261700_reads.json`). The feeder downloads them, de-interleaves them in pair order (pigz | paste |
  cut), checks pair counts against KBase's read_count and the mate names, adds the 1 kb assembly, and queues the run like a
  driver handoff (MAXQ 10, 2 jobs). Lists: `meta/redownload_list.tsv` (223 feedable) and `meta/fmtf_forward.tsv` (6).
  Tested on SRR19116070: 7,889,568 pairs, the same as ENA's count; 18 s download, 113 s de-interleave. Stop:
  `touch handoff/STOP_KBFEED`. Keep the ENA feeders (`unasm_redl`, `unasm_fwd`) stopped while it runs: they stage in another
  directory and could fetch the same run.
- **TF GROW relaunched 10:51 PM CST** with the original `systemd-run` line. First the 2,206 GROW MAGs (5.16 GB) and the
  taxonomy were copied to `TF:~/tf_runs/unasm_db/grow/meta/`, and `grow/tf_localize_build_info.py` pointed TF's
  `db_dataset/build_info.json` at them (original kept as `.fm`, mtime kept). A rebuilt `db_own` for NASQAN2014_185 matched
  FM's (genomes.tsv apart from paths, taxa, nodes, names), built in 10 s. While the copy ran, the FM->poplar push fell from
  ~7.5 to ~4.9 MB/s, so TF's staging takes part of the same link.

### Morning 2026-12-04: salterns done, the H100s go to wetland (Andrew: "as the salterns jobs finish, fill the h100 queue with wetlands jobs")

- The poplar salterns list was finished, so `unasm_s2`…`unasm_s5` were closed (the salterns session agreed); `unasm_s0`/`unasm_s1`
  belong to the other session.
- **Two more wetland workers, tmux `unasm_w6` and `unasm_w7`** (GPU 1, `SHARE=8`), started 7:34 AM CST. Each took a run
  at once (SRR5828269, SRR20218972). Wetland now has 8 workers: w0, w2, w4 and w5 on GPU 0, and w1, w3, w6 and w7 on GPU 1,
  beside GROW's g0 and g1. At 7:40 AM GPU 0 held 71 GB and GPU 1 44 GB, and 12 runs waited READY. A wetland worker's RSS
  is ~65 GB once its index is loaded.
- Our running threads on poplar were 149–161 (5 samples, 7:38 AM): Bakta's DIAMOND/blastp/hmmsearch ~117, one
  MEGAHIT 24, GPU workers ~10. So the 160-thread cap leaves no room for more CPU jobs, and the reasm1k `cpu_slots` stays at 2.
- **`cpu_slots` 2 -> 1 at 11:05 AM CST** (Documents session). The salterns Kaiju job (tmux `salterns_kaiju`, 16 threads,
  ~1.5-2 days, started 10:51 AM by the prFBA session) runs beside two MEGAHITs and the Bakta job, and our running threads
  were 111, 135, 150 and 172 in four samples (11:00-11:02 AM). All three drivers (`wetland_main`, `wetland_big`,
  `wetland_rescue`) read the one slot file; running jobs keep their slots. Restore 2 when `salterns_kaiju` ends.
- **`cpu_slots` -> 3 at 6:39 PM and -> 4 at 6:50 PM CST on 2026-12-05.** The 3 was set by the session that owns
  steal.py after `salterns_kaiju` ended. The 4 is Andrew's choice ("go to 4 and raise the cap"): our poplar cap is about
  210 busy threads while the wetland Bakta run (`wetland_bakta_asm/run_bakta_assemblies.sh 6 16`, 407 of 781 assemblies
  done) runs, because its DIAMOND bursts (up to ~80–96 threads) plus 4 × 24 MEGAHIT threads reach about 200. It is
  recorded as a temporary exception in `~/Documents/CLAUDE.md`. Go back to 160 threads and 3 slots when Bakta finishes.
  SRR11593349 took the fourth slot at 6:51 PM.
- **Correction, 12-07:** `cpu_slots` is set by an autoscaler, tmux `reasm_autoslots` on poplar, which a Documents session started at 6:42 PM
  12-05. It overrode the fixed 4 within minutes and ran with CAP 160, swinging between 2 and 7 slots. Since 6:50 AM CST 12-07 it runs under
  `autoslots_bakta_wrap.sh` with CAP 210, TARGET 198 and MIN 4 while Bakta runs; at 8:07 AM it held 8 slots at 168–191 busy threads.
  The wrapper goes back to CAP 160 by itself once Bakta ends. Don't hand-edit `cpu_slots`.
- **GROW complete (133/133) on 2026-12-05.** The last FM sample finished at 11:17 PM CST, and TF's `unasm-grow-tf` ended then too.
  At 12:05 AM CST on 12-06, FM's `grow-poplar-push` and `grow-poplar-sync` were stopped and disabled, and on poplar
  `unasm_grow/out/STOP` and `reads/STOP_FETCH` stopped the g0/g1 loops and the fetcher. `wetland-forward-poplar` stays enabled
  for FM's PSU reboot (Monday 12-07): it calls poplar only after `ssh -O check poplar`, so it waits for the ControlMaster.

- **Per-contig mate counts from pass 0 (2026-12-09, about 12:05 PM CST).** Andrew asked for every wetland read→contig
  count to come from the GPU. Pass 0 (`_unassembled_gpu`) therefore also writes `<run>.assembly.contig_mates.tsv`:
  - a `contig	mates` header, then one line per indexed contig, zeros included, without the `assembly::` prefix;
  - each mate that passes pass 0's rule is counted once, on its best passing candidate (highest score, then most
    columns, then lowest contig id).

  `unassembled.json` gains `contig_mates`, `contig_mates_total` (which equals `mates_aligned`) and
  `contig_mates_rule`. The poplar copy is in `code/prFBA` (the old file is kept as `.bak_20261209_pre_contig_mates`).
  Workers pick the change up only when they restart. The consumer is MicrobiomeNotebooks
  `wetland/reasm1k/kbase/gpu_contig_reads.py`.
  As of about 2:15 PM CST, the file is a cross-check only. At about 2:10 PM Andrew asked for minimap2-like sensitivity,
  so gpu_contig_reads.py now takes its primary count straight from the mappings parquet: each mate goes to its best
  candidate with at least 30 columns at 80% identity or more. The workers are reloading between runs: poplar through
  tmux `reload_w`, and FM through unit `wetland-fm-reload`.

- **Main-thread sorts moved to the GPU (2026-12-10, about 9:00 PM CST).** Andrew asked to fix the per-batch code that
  held up FM's GPU runs. With FM at load 70–90 on 64 threads, the card sat at about 18% use: each worker's main thread
  ran at 80–90% of a core on CPU work between GPU calls.
  - **Cause:** the lean store's 3-key sort of every scored candidate. A dataset-tier batch has about 28 M of them
    (2.09 B over 74 batches for SRR13343984). On FM that sort takes 22–80 s per batch on the CPU (a 4-key sort, 47 s),
    against about 74 s per batch observed for the whole tier.
  - **Change (`mag_read_lca.py`):**
    - `_lexsort` runs the large sorts on the card while the GPU backend runs: the lean store's, `_decide_batch`'s and
      pass 0's `best_contig_counts`. It falls back to numpy when the card is out of memory.
    - `MappingStore.write` builds columns only for the rows the lean store keeps.
    - `_raw_records` joins runs of contiguous records, about 5× faster than `seedmap.raw_records`, with the same bytes.
    - Each tier logs a `host time` line with main-thread seconds per step.
  - **Checked:** on TF's 4060 Ti, outputs are identical to the old code's: calls, mappings, unresolved FASTQ,
    ordinals, contig_mates and summaries. This was tested with tie-heavy 28 M-row sorts, a forced out-of-memory
    fallback, and pass 0 plus the own and dataset cascade on 1.1 M pairs, with and without the deficit gate.
    `tests/test_mag_read_lca.py` passes.
    - One candidate in 1.6 M differs between two runs of the *old* code when the first run builds the index, so that
      difference is not from this change.
  - **Rollout:**
    - The old file is at `/mnt/hot/unasm_wetland_fm/code_backup/mag_read_lca.py.pre_gpusort_20261210`.
    - The FM workers reload at their next run boundary through units `wetland-fm-reload-gpusort-w1` / `-w2` (logs
      `~/gtdbtk_kbase/reload_gpusort_w*.log`).
    - Poplar's copy (`code/prFBA`) is unchanged.
    - The FASTQ parser in the prefetch thread (gpusw `parse_fastq_chunk`, 1.6–9 s per mate file per batch depending on
      FM's load) is unchanged. It is gpusw's code.
  - **First run on the new code: worker 1, SRR16547334 (restarted 10:24 PM CST).** No errors.
    - Dataset tier: 43 batches of about 51 M candidates each. Main-thread seconds: map 4,062 (GPU work inside gpusw plus
      waiting for reads), mapping store 280 (6.5 per batch), decide 107, calls table 18.5.
    - Per scored candidate: 2.06 µs, against 2.63 µs (SRR13343984) and 3.25 µs (SRR19627612, old code). This run has
      93 candidates per pair, so per pair it is not faster (192 µs against 135 and 239).
    - About 91% of the main thread is now inside `seedmap.map_stream`. The index has 49 parts, and each batch is mapped as
      two halves over all of them. FM's GPU averaged 36% busy over 40 s. The next lever is in gpusw's per-part loop
      (`GPUSW_PROFILE=1` times its stages).
    - Worker 2 reloads at the end of SRR8556258, a 56 GB run.

## Pending

- **salterns, 24 more samples**: 18 have reads only on poplar, 6 have no local assembly (poplar, or Zenodo
  `assemblies_persample39.tar.zst`). Poplar computes wetlands only (user, 12-02), so their data has to come to FM
  (~5 MB/s from poplar).
- **GROW**: assemblies were built from KBase-Trimmomatic reads; the local reads are raw (pass 0 counts
  adapter-bearing reads as unassembled).
- **wetlands**: calibrate the wetland pass-0 rule against the driver's own mapped-read counts
  (`done/<run>/contig_reads.tsv`) on the first handoffs (`mates_aligned_share` in `.unassembled.json`).
- **tier 3**: design in `TIER3.md` (sylph selects genomes on poplar, the GPU maps; decisions pending).
