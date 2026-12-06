# Step 8's read pairs from the reads host: pilot check PASSED (2026-12-05, CST)

Andrew asked on 2026-12-05 (11:20 PM CST): "for the 18 samples, why can't they be run on whatever
machine already has the reads?" The 18 salterns R1/SF2 samples keep their raw reads (about 105 GB)
on poplar only.

Step 8 (`cluster.py`, never edited) touches raw reads in one place only. Its pool stage pulls the
read pairs it samples (`--max-read-pairs`, 2,000,000 in production) out of reads1/reads2 by raw pair
ordinal (`build_pool`, `extract_pairs`). Everything after that runs on the query FASTA it writes:
minimap2 against REFDB, skani, consensus and the genomes. So the route moves only the sampled pairs,
in a form cluster.py reads through its own `--reads1/--reads2`. DESIGN section 7 describes the
route. The pieces:

* `cluster_reads.py` (FM): `cluster-reads-job` and `cluster-reads-check [--after-pool]`;
* `tools/sparse_pairs_remote.py` (the reads host; standard library and numpy only);
* `tests/test_cluster_reads.py` (7 tests). Their reference is cluster.py's own `build_pool`.

## Check on the pilot (R2A_B_H2O.v2; its raw reads are on FM)

`pilot_check.sh` ran the whole route on FM, 11:32:59–11:37:39 PM CST. It worked on a scratch copy of
the pilot's step-6/7 tables (`runs/step8_reads_pilot/run`) and only read the pilot itself:

1. `cluster-reads-job --max-read-pairs 2000000`: 2,000,000 of the 19,062,088 pool pairs.
2. `sparse_pairs_remote.py` against the raw reads:
   * 27,080,937 raw pairs, every pair's mate names checked, 2,000,000 sampled pairs written.
   * The sparse pair is 451 MB (232.6 + 218.5 MB), against 5.58 GB of raw FASTQ (2.88 + 2.69 GB).
   * Run: 2 min 41 s on one core, peak RSS 64 MB (`files/remote_time.txt`).
3. `cluster-reads-check`: OK.
4. `cluster --reads1/--reads2 <sparse> --max-read-pairs 2000000 --stop-after pool` built the pool in
   1 min 47 s, with the pilot's own target list. `cluster-reads-check --after-pool` then passed.
5. `compare_pilot.py` (`files/pilot_compare.json`) gave **PASS**:
   * the four `pool.npz` arrays (contig names and lengths, read ordinals and lengths) equal the
     pilot's;
   * the decompressed `queries_reads.fa.gz` text is identical to the pilot's and to the manifest's
     `queries_sha256` (34712a380807…);
   * `queries_contigs.fa` is identical (37c336784c3f…);
   * the counts and read bp (595,669,516) are equal.

   The only parameters that differ are reads1/reads2, the sparse paths. The minimap2 input is
   therefore the same bytes as the pilot's, so the rest of step 8 does not depend on where the
   pairs came from.

## For the 18 samples (proposed; awaits Andrew's go)

* The sparse step has not yet run on poplar. Its time and memory above were measured on FM's local
  disk with isal; poplar's NFS under load may be slower, and the script falls back to gzip
  without isal.
* The raw pair count check works for imported samples: `recruit-import-reads` writes
  `reads.pool.pairs` (the decision-2 regression copy: 27,080,937).
* The driver can pass the sparse paths to cluster (`--args 'cluster=...'`). The after-pool check is
  not wired into it, so the sequence below is manual for now.
* Order per sample:
  1. lane steps 1–6 with the contig stage and gate on FM;
  2. the decision-2 read route (GPU on poplar), then `recruit-import-reads`;
  3. step 7 (`fragments`);
  4. `cluster-reads-job`;
  5. copy `step8_reads/job/` to poplar, run `sparse_pairs_remote.py` against `/scratch1/afreiburger/salterns_2026/rollout/reads/<S>/map_{1,2}.fq.gz`, and copy `step8_reads/sparse/` back (~0.45 GB);
  6. `cluster-reads-check`;
  7. `cluster ... --stop-after pool`, `--after-pool` check, then `cluster` with the same arguments.
* Give `--reads1/--reads2` as absolute paths. Step 8's resume compares the path strings, and the
  check resolves them from its own working directory.
* The step on poplar uses one core for about 3 minutes per sample. It is a CPU job, so under the
  wetland-Bakta exception in CLAUDE.md ("Add no other CPU jobs on poplar") it waits for Andrew's go
  or for Bakta to finish. Run it under nice, in tmux.
* If Andrew approves, neither alternative is needed: copying 105 GB to FM, or `--no-reads`.
* Running all of step 8 on poplar was the other option:
  * It would need REFDB there (about 41 GB; poplar holds a partial 6.3 GB copy from 12-03), the
    pipeline's Python stack in a new poplar venv, and 32-thread mapping plus skani. The Bakta
    exception rules out the CPU for now.
  * It gains nothing over the sparse route, because the mapping input is the same.
