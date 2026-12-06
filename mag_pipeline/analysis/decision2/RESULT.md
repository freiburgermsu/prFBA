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
