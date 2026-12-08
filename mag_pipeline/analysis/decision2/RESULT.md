# Decision 2: step 6's read sub-step on poplar's GPUs (2026-12-05, CST)

Andrew's answer to decision 2 (12-05): "yes, process these via the poplar gpus". The 18 salterns R1/SF2 samples
keep their raw reads on poplar. Their step-6 read sub-step runs there, with mag_read_lca's GPU backend
(gpusw.seedmap on an H100). Every other sample used the CPU backend (minimap2). Two checks came first, both on the
pilot R2A_B_H2O.v2.

## 1. GPU equivalence gate: PASSED

The criterion is `criterion.json`. It was declared at 8:06 PM CST, before any GPU output existed; the smoke test
started at 8:06:13 PM CST.

The data are the pilot's 19,253,881 step-6 unbinned pairs, classified against the same DB (`recruit/db`, copied to
poplar without `*.mmi`). Both runs used preset sr with `--cov-min 0.8 --min-block 50 --t-species 0.995`. The
mag_read_lca.py hash matched the CPU run's (sha256 8b9149555fd9…). Statuses come from `recruit.read_status` with the
run's own leaves. The CPU side reproduces `recruit/summary.json` exactly; a CPU-against-CPU self-check gives
agreement 1.0000.

| Gate | Limit | Result |
|---|---|---|
| G1 same pairs | all 19,253,881, none on one side only | 19,253,881; 0 / 0: PASS |
| G2 wrong MAG (pairs RECRUITED by both) | ≤ 0.5% | 0 of 189,158: PASS |
| G3 credited-set Jaccard (what step 8 removes from its pool) | ≥ 0.90 | 0.940: PASS |
| G4 total RECRUITED / each MAG with ≥ 1,000 CPU pairs | ±5% / ±10% | +3.6% / 9 MAGs, +1.1% to +4.8%: PASS |

What differs:

* **RECRUITED pairs:** 191,793 on CPU and 198,670 on GPU, with 189,158 in both. 9,512 pairs went from LOW_IDENTITY
  to RECRUITED and 2,577 the other way.
* **The shift has one direction.** The GPU backend credits every large MAG slightly more, by +1.1% to +4.8%.
  It also leaves fewer pairs UNCLASSIFIED: 414,588 pairs went from UNCLASSIFIED to LOW_IDENTITY.
  The backends align differently. minimap2 chains alignments, gpusw seeds and extends, and they measure coverage
  as query span and as alignment columns respectively.
* **Status agreement over all pairs:** 0.9773.
* **No CLUSTER_CREDIT on the pilot:** neither backend gives a read pair CLUSTER_CREDIT here, so G3 equals the
  RECRUITED Jaccard. The tie-to-cluster path, which credits a species shared by several MAGs, is not exercised on
  the GPU backend.
* **Runtime:** GPU 196 s of classify, 3 min 17 s wall, peak RSS 17.9 GB, on one H100. CPU: 585 s on FM with
  8 threads.

**Caveat, accepted by Andrew (2026-12-05, 11:20 PM CST: "yes keep the gpu route"):** the 18 R1/SF2 samples will
be the only ones on this backend. Their read credit would therefore run about 3–4% higher than the CPU backend would
give. That backend effect is confounded with the sample group, so cross-group comparisons of read credit should
allow for it. Every R1/SF2 read section records `classify.backend: gpu`.

## 2. The route itself: regression PASSED

The route has four steps:

1. `recruit-reads-job` on FM writes the pool mask and `job.json`.
2. The job and the DB are copied to the reads host.
3. On that host, `tools/reads_job_remote.py` checks the job, extracts the pairs and classifies them. It then
   writes a manifest.
4. `recruit-import-reads` on FM re-checks everything against the run and writes the parquet, the summary section
   and the done file.

DESIGN section 7 describes it in full.

The regression ran the whole route on FM, on a scratch copy of the pilot's `recruit/`, with the CPU backend (the
pilot's own). Results (`files/regress_result.json`):

* the imported `read_assignments.parquet` equals the pilot's, row for row (19,253,881 rows, all five columns);
* `by_status`, `recruited_by_mag` and the pool mask's sha256 are equal.

A second import into the same scratch copy, after the pilot's applied step-6 gate (`recruit/qc/`) was copied in,
leaves the gate state `applied`. The read table stays valid (`_reads_valid` and `_reads_done_ok` true), so a
contig rerun with the same DB keeps it (`files/regress_result.json`, `after_applied_gate`). That is the order the
18 samples follow: contig stage and gate in the lane, then the import.

`tests/test_reads_job.py` (12 tests) covers the rest:
* the remote extraction is byte-identical to `recruit.extract_pairs`;
* the remote script refuses a mismatched mask, code or DB;
* the import refuses a mismatched DB key, mask, pair count, knob, code hash or backend.

## Code for the 18-sample batch

Code snapshot `runs/code_snapshots/reads_route_2026-12-05` (8:44 PM CST). It holds commit a1b28b4 plus the
stale-reuse fixes of the next commit, and its mag_read_lca.py is a frozen copy (sha256 8b9149555fd9…). The batch
runs `recruit-reads-job` and `recruit-import-reads` from it, so a later edit of the live tree cannot change the
key the imports check. The lane's own steps keep running from `prod_gate_2026-12-04`. The import accepts runs made by that snapshot,
because the code behind the DB key is the same in both:
* recruit.py differs from prod_gate's only by added functions and subcommands;
* refs.py, common.py, contig_audit.py and mag_read_lca.py (sha256 8b9149555fd9…) are identical;
* runs.py differs only in LATER_STAGE_DIRS.

The pilot, built by `prod_2026-12-04` and regated by prod_gate's gate code, imports cleanly.

## Files

* `compare_gpu_cpu.py`: the gate; `criterion.json` holds the pre-declared rules; `decision2_gate.json`, the result.
* `files/run_gpu.sh`: the poplar GPU run, which refuses on a code-hash mismatch.
* `files/extract_pilot.py`: the pilot's pairs, extracted with `recruit.extract_pairs`.
* `files/poplar_run.status`: the poplar run log.
* `files/gpu_reads_all.summary.json`, `files/gpu_time.txt` and `files/gpu_gpusw_sha256.txt`: the GPU run's summary,
  its `/usr/bin/time -v` lines, and the hashes of the gpusw sources.
* `files/smoke_compare.json`: the 200,000-pair smoke test (plumbing only, not gated). Status agreement 0.977,
  RECRUITED Jaccard 0.944, no wrong MAG.
* `files/regress.sh`, `files/regress_result.json` and `files/regress_cpu_manifest.json`: the route regression.

## Step 8 for these samples (proposed 2026-12-05, awaiting Andrew's go)

Step 8 reads raw pairs by file position (`cluster.py`, which is never edited). The proposal
replaces copying the 105 GB to FM, and replaces `cluster --no-reads`: only the 2 M sampled pairs leave poplar,
as a position-preserving sparse FASTQ pair that cluster.py reads unchanged. The pilot check is
byte-identical: `analysis/step8_reads/RESULT.md`.

## 3. Cross-GPU check, FM RTX 5070 Ti against the H100: PASSED (2026-12-07, CST)

Andrew asked on 12-06 to run every sample's read sub-step on a GPU ("run everything on gpu"). The 21 samples whose raw reads are on FM were to run on FM's card after the PSU swap and this check. The PSU confirmation and the release of FM's GPU reached this session through the job-status session (documents-b0, 2:30 and 2:45 PM).

* **Criterion:** `crossgpu_criterion.json`, declared at 2:46 PM before the unit `magp-crossgpu-fm` started. Identity was expected. Any difference would have kept the 21 off FM's GPU and gone to Andrew.
* **Data and code:** the pilot's 19,253,881 unbinned pairs, the same FASTQs the H100 classified. mag_read_lca.py sha256 8b9149555fd9…, and gpusw sources byte-identical to the H100 run's. The GPU index was built fresh on FM, in a copy of the pilot's DB.

| Gate | Result |
|---|---|
| X1 same pairs | 19,253,881 on both sides, none on one side only: PASS |
| X2 identical calls | `reads_all.reads.tsv.gz` byte-identical (sha256 18dfdd60…): PASS |
| X3 identical statuses | 0 of 19,253,881 differ; FM output against CPU reproduces decision 2's G1–G4 exactly (agreement 0.9773, Jaccard 0.9397, +3.6%): PASS |

* **Runtime:** 3 min 30 s wall (H100: 3 min 17 s). Peak 9.2 GB on the 16 GB card (`files/crossgpu_fm_nvsmi.csv`). Peak RSS 7.4 GB.
* **Route test on FM** (scratch copy of R2A_A_D1.combined_031, 24,529,816 unbinned pairs of 27.3 M; not the largest of the 21: R2_B_D2 has 41.2 M read pairs; `files/fm_route.sh`):
  * Path: recruit-reads-job, then `reads_job_remote.py --backend gpu` on a DB copy (so the run's `recruit/db` gets no GPU index files), then recruit-import-reads.
  * The import over the existing CPU read section was accepted.
  * The gate stays `applied`, and the DB key is unchanged (37d5e7c2…). The read section now records backend gpu.
  * 7 min 41 s wall. RECRUITED 11,117 on GPU against 11,027 on CPU (+0.8%).
* **First poplar GPU run of the route** (R1_A_H2O, H100 GPU 1, `files/poplar_run_one.sh`):
  * 19,320,449 pairs in 12 min 48 s wall. The manifest keys match the job.
  * Imported at 3:02 PM: the gate stays applied, the DB key is unchanged (bdcdcadd…), RECRUITED 29,587.
* **Batches (3:02 and 3:07 PM):**
  * `magp-poplar-reads-gpu0` and `magp-poplar-reads-gpu1` run the other 17 R1/SF2 samples on poplar, one per H100 (`files/poplar_batch.sh`). Work is in `/mnt/hot/magp_reads_gpu_poplar`.
  * `magp-fmgpu-batch` runs the 21 FM-read samples on FM, one at a time, each after its refine lane writes DONE (`files/fm_batch.sh`). Work is in `/mnt/hot/magp_reads_gpu_fm`.
* **Consequence, pending the audit:** once both batches finish and `/mnt/hot/magp_reads_gpu_poplar/audit_reads.py` passes for all 39 runs (backend gpu, classified pairs = the job's, gate applied, DB key unchanged), every sample carries GPU read calls. The decision-2 caveat, about 3–4% more read credit than the CPU backend, then applies to every sample and is no longer confounded with the R1/SF2 group. Until then the 39 are a CPU/GPU mix. The FM route keeps each sample's CPU read summary (`work/<S>/summary.cpu_before_gpu.json`), so the shift can be reported per sample.
* **Hardening (3:15 PM):** `fm_route.sh` now exits non-zero unless the gate is applied, the backend gpu, the pairs equal the job's and the DB hash unchanged. `fm_batch.sh` skips a sample whose lane FAILED instead of waiting on it. The batch was restarted after R2A_A_D1 as `magp-fmgpu-batch2`. R2A_A_D1 itself ran with the first version and is covered by the audit.
* **Poplar batch finished (5:05 PM):**
  * All 17 queued R1/SF2 samples ran, imported and passed the gate, with no FAILED lines and no retries. Each took 10–15 minutes per H100, and the batch ran from 3:02 to 5:05 PM.
  * Audit at 5:30 PM (`files/audit_reads.tsv`): all 18 R1/SF2 rows OK, meaning backend gpu, classified pairs equal to the job's, gate rc 0 and applied, DB key unchanged.
  * The audit also has 6 R2A rows OK, 1 in progress (R2A_C_D1, whose lane finished at 5:26 PM and which still carries the lane's CPU calls until its GPU import), and 14 PENDING whose lanes are still running or queued.
  * The audit now reports such samples as PENDING (lane status) instead of stopping on them.
* **CPU→GPU per FM sample, the first 6** (`files/fm_cpu_vs_gpu_by_status.tsv`, CPU from `summary.cpu_before_gpu.json`):

| Sample | RECRUITED CPU → GPU | LOW_IDENTITY CPU → GPU |
|---|---|---|
| R2A_A_D1 | 11,027 → 11,117 (+0.8%) | 286,484 → 835,855 |
| R2A_A_D2 | 12,137 → 12,121 (−0.1%) | 107,507 → 552,358 |
| R2A_A_H2O | 844,112 → 884,425 (+4.8%) | 3,488,520 → 3,922,649 |
| R2A_B_D1 | 22,115 → 22,335 (+1.0%) | 116,268 → 370,972 |
| R2A_B_D2 | 27,988 → 28,218 (+0.8%) | 90,056 → 435,572 |
| R2A_B_H2O | 177,956 → 184,570 (+3.7%) | 1,333,478 → 1,741,793 |

  * **Credit:** the RECRUITED shift stays within decision 2's G4 band (±5%) and has the same one-sided direction as the pilot. No CLUSTER_CREDIT on either backend.
  * **LOW_IDENTITY:** the GPU backend moves 255k–550k pairs per sample from UNCLASSIFIED to LOW_IDENTITY. The pilot moved 414,588 of R2A_B_H2O's. So "classified" pairs rise 1.6–4.3× in the sediment samples, where few reads classify at all.
  * LOW_IDENTITY is never credited and stays in step 8's pool, so read credit and the step-8 pool move only with RECRUITED. Compare backends on RECRUITED, not on `classify.classified`.
* **All 39 samples on GPU read calls (2026-12-08, 8:20 AM CST): the audit PASSED, 39 of 39 OK** (`files/audit_reads.tsv`). Each run reads backend gpu, its classified pairs equal its job's unbinned pairs, its gate check exits 0 with state applied, and its DB key is unchanged.
  * **FM batch:** all 21 FM-read samples, from 3:07 PM CST 12-07 to 8:05 AM CST 12-08, one at a time after each lane's DONE. Each took 4–10 minutes of route wall time. No FAILED or SKIPPED sample.
  * **Poplar batch:** the 18 R1/SF2 samples, done 5:05 PM CST 12-07.
  * **No CPU baseline for 8 samples.** From 10:44 PM CST 12-07 the lanes skipped the in-refine CPU read step for the samples still queued: R2_B_D2, R2_B_H2O, R2_C_D1, R2_C_D2, R2_C_H2O and the three R2_restored. Andrew had said "yes, run everything on the gpu", relayed by the salterns session. These runs went refine `--no-reads` → GPU route, as the R1/SF2 runs did.
  * **CPU→GPU on the 13 FM samples with a CPU baseline** (`files/fm21_cpu_vs_gpu.tsv`):
    * RECRUITED changes by **−0.27% to +4.78%**. The H2O samples move most: R2A_A_H2O +4.78%, R2A_C_H2O +4.48%, R2A_B_H2O +3.72%.
    * The largest change for a MAG with ≥ 1,000 CPU pairs is 7.5%, in R2A_A_H2O.
    * Both stay inside decision 2's G4 band (±5% total, ±10% per MAG).
    * LOW_IDENTITY rises in every sample, by 0.36 M–1.29 M pairs, and it is never credited.
  * **Consequence:** read credit now comes from one backend in all 39 samples, so the decision-2 shift is no longer confounded with the R1/SF2 group. The GPU backend still credits a few percent more than the CPU backend would.
