# The greedy stage: integration plan

Andrew, 2026-12-11 ~5:16 PM CST: "yes, incorporate the greedy stage and afterwards reflect on how this integration
went". This file is the plan, written before the code. The reflection goes at the end, after the work.

Revision 2 (5:55 PM CST): revised after an adversarial review of revision 1. Four lenses reviewed it (parity, keys,
operations, rules), and a skeptic re-checked each finding: 35 findings, 25 confirmed, 8 of them major. Review data:
`review_rev1.json`. What changed is listed in "Changes from revision 1" at the end.

## What is being integrated

The taxfold session built the greedy cover that replaces step 8's k-means; Andrew retired k-means on 12-09. It runs
as a per-sample chain of `/mnt/hot/prfba_taxfold_runs/_cpg_prod/run_chain.sh`, from the taxfold worktree:

1. `cpg_prod targets`
2. `cpg_prod map-mags`
3. `cpg_prod hits`
4. `cpg_algos run --prod --half all --variants G1m --uninformative ignore --censor-n 1000`
5. `cpg_pool shadow`, then main's `cluster-pool` and `clearinghouse local` on a shadow run directory.

Andrew's decisions this carries:
- greedy replaces k-means;
- step 8 at -N 1000 -p 0.2, stopping at top hits;
- G1m;
- genus-only fold, FG;
- uninformative fragments stay unassigned;
- 20 / 5,000 bp eligibility;
- the same pool QC and clearinghouse as k-means genomes;
- gene DNA in generated genomes. The objects are not built yet; that decision is still open.

## Rule for the port: behaviour-preserving

- The stage must reproduce the chain's outputs exactly on the same inputs.
- Any change of method is a separate decision, Andrew's or the taxfold owner's, and is not made here.
- The open questions stay open and are listed at the end.
- The only differences allowed:
  - where files go: into the run, through the stage's own directory, placed on /mnt/hot;
  - records and checks the chain lacked: input keys, code provenance, memory guard, atomic publish, a calibration
    label ("uncalibrated", as cluster_merge writes);
  - one gate the chain logged but never enforced, C0. The chain's owner says C0 "must read passed True".

## Design

**Module.** `mag_pipeline/greedy.py`, `STAGE = "greedy"`, registered in `__main__.STAGE_MODULES`.

    python -m mag_pipeline greedy --run-dir R [--threads 8] [--redo targets|map|hits|build|format]
                                  [--stop-after targets|map|hits|build] [--wait-mem-h 12] [--no-mem-guard]

**Directory.** The stage owns `<run>/greedy/`. Its private work goes in `greedy/stage/`, not `greedy/work/`: every
reader of a `--clusters-subdir` treats `<subdir>/work` as step 8's work directory (clearinghouse, cluster_pgenome).

    greedy/stage/targets.json      record; mag_targets.fa, mag_targets.json (cpg_prod targets)
    greedy/stage/map.json          record; mags_contigs.paf.gz(+.log), mags_reads.paf.gz(+.log) (cpg_prod map-mags)
    greedy/stage/hits.json         record, with C0; hits.npz (cpg_prod hits = cpg_assign.build_hits)
    greedy/build/                  cpg_algos G1m outputs: assignment.parquet, cover.tsv, genomes.tsv, fold_genus.tsv,
                                   fold_check.tsv, metrics.json, trajectory.tsv; build.json record
    greedy/clusters.tsv            step 8's cluster format, as cpg_pool shadow writes it into <shadow>/clusters/
    greedy/fragment_clusters.parquet
    greedy/synth/manifest.json     object_status "deferred" (objects: open decision); calibration "uncalibrated"
    greedy/greedy_map.tsv
    greedy/summary.json            written last: cpg_pool's summary (its `counts` unchanged) plus the format record
                                   and the calibration label; OUTPUTS["greedy"]

**Placement (greedy/, pool/ and clearinghouse/).**
- FM's root disk is 96% full. On R2_C_D2, hits.npz is 0.8 GB, the shadow's clearinghouse/ 1.0 GB and pool/ 0.1 GB;
  SF2 has 2.3 times the fragments.
- One helper, `runs.place_beside_clusters(run_dir, name)`. When `<run>/clusters` is a symlink and `<run>/<name>`
  does not exist, it makes `<dirname(realpath(clusters))>/<name>` and links `<run>/<name>` to it. It does nothing
  when `clusters/` is a real directory or `<run>/<name>` exists. It refuses when the physical target exists but the
  link does not (an orphan left by `runs._remove`, which unlinks a stage link and keeps its target).
- Called by `greedy.run`, `cluster_pool.run` and `clearinghouse` export/local, each time they run, so hand-run
  commands are covered as well as the driver.
- All temporaries go inside `realpath(<run>/greedy)` (`.tmp-<sub-stage>-<pid>`), never in /tmp or beside the link;
  `os.replace` across devices fails. Stale `.tmp-*` entries are swept at start. Before each publish the stage asserts
  the temporary and its destination share `st_dev`.

**Sub-stages and keys.**
- Each sub-stage writes a record `{stage, key, inputs, params, versions, code, finished, ...}` with
  `key = sha256(json(inputs + params + versions + source stamps))`. It chains the previous sub-stage's key.
- A finished sub-stage with the same key is skipped. A different key raises `StaleStage` naming the earliest
  sub-stage whose key changed and `--redo <sub-stage>`. `--redo X` removes X's outputs and those of every later
  sub-stage (implementation, after the 2026-12-12 reviews: the sub-stages before X are checked first, so a stale
  one refuses before anything is removed, and so does a `--redo` that cannot check one because an earlier
  sub-stage is unfinished; removal runs from format back to X, each record before its outputs, under a
  `greedy/.redo` mark, written atomically, that the next run resumes. The exception: finishing an interrupted
  `--redo` is not re-checked; it removes what that `--redo` asked for, and a sub-stage before it that went stale
  meanwhile is then refused as usual. A corrupted mark redoes every sub-stage. A sub-stage rerun for a missing
  output loses its record before its body runs).
- Keys are content-based, never path-based, so a new code snapshot, a moved run or a symlinked directory does not
  make finished work look stale. This fixes the path-keyed targets_digest in the new stage only; cluster.py and
  fragments.py stay untouched.
  - Files under 64 MB: sha256. Files at or above 64 MB: size and mtime_ns (rsync -a, which hot_room uses, keeps them).
  - Step 8's own state: the stored fingerprints in `clusters/work/{pool,map,tophits}.json` (path-keyed upstream, so
    read, not recomputed), plus content stamps of `pool.npz` and `tophits.npz`.
- **Code is keyed by version, not by whole-file hashes.** Whole-file hashes of the cpg_* modules would make all
  39 finished runs stale after any docstring or pilot-only edit (half of cpg_assign.py and most of cpg_algos.py's
  variants never run in production), at 14-40 min and up to 13 GB per rebuild.
  - `greedy.VERSIONS = {targets, map, hits, build, format}`, integers, bumped when that sub-stage's output would
    change. Each is in its own sub-stage's key.
  - Source stamps (`sha256(inspect.getsource(f))`) of the few step-8 functions the stage calls, which sit in files
    edited often for other reasons: hits keys `cluster._paf_block`, `iter_paf_runs`, `genome_hits`, `merge_mates`
    and `cluster.fragsearch_sha256()` (fragsearch.py has one commit); build keys `cluster.tier_of`.
  - The values of every cluster constant the stage uses, not the file: flags and presets at map; `TIERS`,
    `TIER_TOL`, `TH_*`, `FRAGMENT_STATUS`, `MIN_MEMBERS`, `MIN_BP` at build; `TH_*`, `FRAGMENT_STATUS`,
    `STATUS_UNCLUSTERED`, `KIND_NAMES`, `C.SEP` at format.
  - Whole-file sha256 of cpg_prod, cpg_assign, cpg_algos, taxfold, cpg_pool and greedy, plus
    `C.code_provenance()`, are recorded in each record, not keyed. On resume, a recorded hash that differs under an
    unchanged version is logged ("code changed since <sub-stage>; kept under version N; --redo <sub-stage> to
    rebuild") and appended to the record's `code_seen`; it does not raise.
  - A missed bump is caught by a test: golden digests of the toy run's build and format outputs are stored with the
    versions they were made under, and the test fails when an output digest changes while its version has not.
- What each key covers:
  - **targets:** `final/selection.json`, every file in `final/bins/`, the selected refs' `recruit/db/inputs/refs/<g>.fna`.
  - **map:** the targets key; step 8's `queries_contigs.fa` / `queries_reads.fa.gz`; presets and flags from cluster;
    the minimap2 version. Threads are not keyed (the review checked: -t 1 and -t 8 give byte-identical PAFs).
  - **hits:** the map key; step 8's `contigs.paf.gz` / `reads.paf.gz` stamps; `map.json` and `tophits.json`
    fingerprints; the source stamps above.
  - **build:** the hits key; `pool.npz` and `tophits.npz` stamps; `recruit/plan.json`;
    `recruit/read_assignments.parquet` (credited pairs for the fold split); params (variant G1m, half all,
    eligibility, uninformative ignore, censor_n 1000, AMB, M-step constants); the cluster constants above.
    Lineages: not `lineages.tsv` whole (a shared table that grows with REFDB), but a digest of the GTDB species,
    genus and family of the gids the build can reach (the hits vocabulary and the selected step-1 refs), absent
    gids as null. The digest is taken again after the build; a change refuses the publish (a concurrent step-7/8
    `ensure_lineages` can rewrite the table).
  - **format:** the build key; the sample the stage passes (`run.json` sample), by value; the constants above.

**Checks the chain lacked.** Run in this order, before any key comparison and before `--redo` removes anything:
1. **Step 8 is complete and consistent** (records against each other and against their files):
   - `map.json params.pool` = `pool.json fingerprint`; `tophits.json params.map` = `map.json fingerprint`;
   - `map.json params.contig/reads` = `[CONTIG_PRESET, *CONTIG_MM_EXTRA]` / `[READ_PRESET, *READ_MM_EXTRA]`, and the
     `[M::main] CMD:` lines of `contigs.paf.gz.log` / `reads.paf.gz.log` carry them (verify_run's check);
   - file order by the files' own mtimes, floored to seconds: queries and `pool.npz` ≤ `pool.json` ≤ the PAFs ≤
     `map.json` ≤ `tophits.npz` ≤ `tophits.json`. This catches a failed step-8 redo that left a new
     `contigs.paf.gz` beside old records;
   - kinds: a kind is mapped when `map.json` holds its result (cluster.run writes both kinds' flags into params
     either way), and `pool.npz` must hold queries for exactly the mapped kinds (implementation, 2026-12-12);
   - `tophits.json` params (ratio, max_tophits, cap_rule) and `pool.json` params (credited, own_routes, seed) equal
     cluster's constants today (2026-12-12 review: the driver skips a recorded cluster stage, so only greedy would
     see them change);
   - step 8 not running: no step-8 temporary of a live writer in `clusters/work` (`<file>.tmp.<pid>`,
     `.mm2split.<pid>`, `.<file>.part<pid>`; a name without a pid counts as live) and no `mag_pipeline cluster`
     process on the same physical `clusters/` (the lane keeps its split index outside it, `--tmp-dir`). Checked
     first and reported alone; it raises `Step8Running` (exit 10) and says to wait, never to redo step 8. A
     temporary of a dead writer (a stopped or killed unit: no such pid, or a pid reused by a process started
     after the temporary last changed) is an orphan: not refused, listed in the gate's `step8_orphans` for
     deletion by hand (2026-12-12 reviews);
   - no `imports` in `map.json` (the chain never handled imported PAFs).
   A failure raises `Step8Mismatch`, not `StaleStage`, naming both sides and saying "redo step 8"; it never suggests
   `greedy --redo map`.
2. **Step 8 still matches step 6** (also a driver gate: greedy joins `GATE_STAGES`): for each file in
   `pool.json params.inputs` (`fragments/routing.tsv`, `recruit/contig_assignments.tsv`,
   `recruit/read_assignments.parquet`), the current file under the run has the recorded size and sha256 (path
   ignored; `os.stat` follows the /mnt/hot links). The driver's gate also requires `recruit.gate_state` "applied"
   and the existing `fragments/pool.json` step-6 stamp check.
3. **C0 before the build:** the step-8 and MAG-target alignments must agree on ≥ 99% of shared (fragment, step-1
   ref) pairs. The C0 block moves out of `cpg_prod.setup_prod` into a pure `c0_check(work)` that `setup_prod`
   calls, so `metrics.json["c0"]` stays byte-identical. The hits sub-stage calls it and stores the result in
   `hits.json`; a failure refuses before the build, not after it.
4. **Memory, wait then refuse.**
   - `need_gib = max(6 + 0.35 × nfrag / 1e6, 14.7)`, with `nfrag = len(contig_names) + len(read_ordinal)` from
     `clusters/work/pool.npz` (setup_prod's "fragments"). GiB throughout, as `cluster._mem_available_gb`.
     Calibration points: 8.39 GiB at 12.15 M (R2_C_D2, -p 0.2, 32.5 M hit rows); 12.68 GiB at 28.12 M (SF2,
     -p 0.5 hits, 33.0 M hit rows). The floor of 12.7 + 2 covers hit-row growth until SF2's -p 0.2 build is
     measured; refit then, before the 38-run fan-out.
   - The guard keeps `KEEP_FREE_GB` (20) plus a reserve free. The reserve comes from `runs.lane_state()`
     (implementation, 2026-12-12: on by default). It reads `MAGP_LANE_STATUS`, else `/mnt/hot/magp_s78/lane.status`
     (an empty `MAGP_LANE_STATUS` turns it off). When the current run has started step 8, has no `rc=` line, and
     a process still runs s78_one.sh for it (a /proc scan; fails closed), the reserve is `MAGP_LANE_STEP8_GB`
     (default 50), the taxfold owner's rule for the same work; else 0. It is re-read at every poll and logged with
     the lane run. The driver's `wait_for_memory` adds the same reserve, so cluster-pool and clearinghouse get it.
   - It polls every 5 min up to `--wait-mem-h` (default 12, as s78_one.sh), then refuses with its own exit code.
   - `ru_maxrss`, nfrag, hit rows, the need, the reserve and the lane run go into `build.json`.

**Code moves (after taxfold's commit is merged).**
- `cpg_pool.shadow` is split into `write_cluster_format(run_dir, build, tophits, out_dir, sample)`, which writes the
  five cluster-format files into any directory, and `shadow()`, which makes the links and calls it.
- `cpg_pool`'s copied step-8 constants are imported from cluster; `cpg_prod`'s hard-coded flags are replaced by
  cluster's (`-c -N 1000 -p 0.2`, plus `--secondary=yes --frag=no` for reads: equal, in the same order).
- `cpg_prod.c0_check` is split out of `setup_prod`.
- Behaviour is unchanged. The taxfold worktree keeps its own copy until the switch; the taxfold owner is told of
  each move, since later taxfold merges touch the same files.

**Downstream stages.**
- `cluster-pool --clusters-subdir greedy` exists. It gains the placement call.
- `clearinghouse` gains `--clusters-subdir`, default `clusters`. Only the parquet read follows it
  (`<subdir>/fragment_clusters.parquet`, line 114) and its input label. `pool.npz` and the query FASTAs stay at
  `clusters/work` (line 129), step 8's. Its no-hit query set is step 8's no_hit status, the same set either way.

**Driver (`pipeline.py`).**
- `STAGES`: refine, checkm1-final, checkm1-fixed, recruit, recruit-qc, fragments, cluster, **greedy**, cluster-pool,
  clearinghouse. cluster-merge (V3) leaves the driver: it needs k-means output (`clustering.npz`), and k-means is
  retired. Its module and CLI stay.
- `cluster`: argv gains `--stop-after tophits`; `OUTPUTS["cluster"] = ("clusters/work/tophits.json",)`.
- `greedy`: argv `greedy --run-dir R --threads T`; `OUTPUTS["greedy"] = ("greedy/summary.json",)`; `EXPECT_GB`
  None, since it waits for memory itself. `GATE_STAGES` gains greedy.
- `POOL_CLUSTERS_SUBDIR = "greedy"`. clearinghouse argv gains `--clusters-subdir greedy`.
- `--adopt` is tightened:
  - a stage is adopted only if no earlier stage in the same plan is set to run (once one runs, every later stage
    without a record runs, as `--redo` does);
  - cluster-pool is adopted only when `pool/manifest.json` `_meta.clusters_subdir` equals `POOL_CLUSTERS_SUBDIR`
    (a k-means or V3 pool, or one from before the field, is rebuilt, not adopted).
- `wait_for_memory` adds the reserve of `runs.lane_state()` and logs the lane run it is kept for.
- `runs.LATER_STAGE_DIRS` gains `greedy`. That also fixes `test_later_stage_names_are_the_drivers`, which has failed
  since fca2ff0 because `clusters_v3` was missing.
- Reports, README and DESIGN are updated.

**Compute and launch.**
- CPU only, on FM. minimap2 must stay on step 8's alignment-score scale (cpg_assign RULE.md:416, :457), and any
  backend swap would break the byte-identical parity; hit parsing and the G1m build are single-thread sparse work
  with no GPU path in our stack. The inputs live on FM (/mnt/hot and the run dirs), so data gravity rules out TF.
- Measured per run on R2_C_D2: map 1:09 at ~6 cores, 2.2 GB; hits 12:39 on one thread, 0.9 GB; build 14:21 on one
  thread, 8.4 GB; pool QC and clearinghouse 42 min, 8.9 GB.
- Every real-data run is a `systemd-run --user --wait --collect` unit, as run_chain.sh does: `nice -n 10`,
  `OMP/OPENBLAS/MKL_NUM_THREADS=1`, `-p LimitNOFILE=1048576`, `/usr/bin/time -v`, `MAGP_CACHE` and
  `MAGP_LANE_STATUS=/mnt/hot/magp_s78/lane.status`. MemoryMax 32G for greedy (the chain's build cap);
  `max(24, ceil(16 + 0.5 × n_pool / 1e6))` G for cluster-pool and clearinghouse (run_chain.sh).
- Unit names `magp-greedy-<S>`, `magp-gpool-<S>`, `magp-gch-<S>` (not `cpg-`, which job_watch labels "Pool
  assignment"). `[[purpose]]` entries go into `~/Documents/job_watch/purposes.toml` before the first launch.

**Where the code is written, and the lane.**
- The lane reads files from the live tree `~/Documents/prFBA` outside its snapshot: lane.sh, s78_one.sh,
  verify_run.py, gene_dna/rebuild.py (which imports the live `mag_pipeline.common`, `gene_seqs`, `synth`),
  hot_room.sh, prefetch_dna.py, and every top-level prFBA module through the snapshot's links.
- Taxfold's pool step and its ch-fetch units run `python -m mag_pipeline` from the live tree, which imports every
  stage module.
- So the code is written and tested in a separate worktree (`~/Documents/prFBA-greedy`, branch `greedy-stage`,
  from this branch). The live tree is untouched until landing.
- Landing is one fast-forward merge in the live tree inside a quiet window: no active `cpg-*` unit (any state),
  no `run_chain.sh|run_sample.sh|fetch_ch_hits.sh` process, and the taxfold owner has paused its chain cron and
  agreed. No `git checkout`, `switch`, `stash`, `rebase`, `reset --hard` or `clean` in the live tree while
  `magp-s78-lane`, `magp-hot-room` or `magp-dna-prefetch` is active. The merge must not touch
  `analysis/step78_launch/*`, `analysis/gene_dna/rebuild.py`, `common.py`, `gene_seqs.py`, `synth.py` or any
  top-level prFBA module.

**Verification.**
1. Unit tests (`tests/test_greedy.py`, run in the worktree):
   - a toy run through real `cluster.run(stop_after="tophits")` (test_cluster's toy fixture), with a minimal `final/`
     and `recruit/`; the stage end to end; resume is a no-op;
   - a changed input raises `StaleStage` naming the right sub-stage; `--redo` works; a patched hits source stamp
     names `--redo hits`, not build; an unrelated lineages.tsv row leaves the build key unchanged;
   - a changed recorded code hash under the same version logs and does not raise; the golden-digest test;
   - `Step8Mismatch` cases: flags, fingerprint chain, file order, a running step 8, imports;
   - C0 refusal before the build; memory: waits, then refuses after the timeout (patched clock); the lane reserve;
   - placement of greedy/, pool/ and clearinghouse/ beside a symlinked `clusters/`, including across devices
     (clusters/ target under /dev/shm; skipped when it shares st_dev with the test dir) and the orphan refusal;
   - `cluster_pool.run(dry_run=True, clusters_subdir="greedy")` and `clearinghouse export` with
     `clusters_subdir="greedy"` read the stage's output and step 8's `clusters/work`;
   - driver: a lane-shaped run (done through fragments, `tophits.json`, no cluster record) plans cluster
     "skip (adopted)" with `--adopt` and "run" without; an R2A_B_H2O.v2-shaped run (k-means pool, no
     `clusters_subdir`) plans greedy, cluster-pool and clearinghouse "run"; the stage argv.
2. **Parity on R2_C_D2.**
   - Reference identity, before anything runs: the reference files equal `reference_R2_C_D2.json` (frozen
     5:53 PM CST by `freeze_reference.py`), and the merged cpg_* files equal the hashes the shadow recorded
     (cpg_algos 2e518a80, cpg_assign ef918276, cpg_hits 33833811, cpg_prod 95151411, cpg_pool d902b257, taxfold
     347f7bcb), apart from the reviewed code-move hunks. If taxfold commits different content, the reference is
     regenerated from the committed code first.
   - Input identity: step 8's records and stamps are those the chain read (all older than the chain's 2:21 PM
     start).
   - Run the stage on the real run as a unit.
   - Compare with the chain (`_cpg_prod/R2_C_D2/` and the shadow):
     - `mag_targets.*`, `mags_*.paf.gz` content (decompressed) and `hits.npz` arrays equal;
     - `genomes.tsv`, `fold_genus.tsv`, `fold_check.tsv`, `cover.tsv` and `trajectory.tsv` byte-identical;
       `assignment.parquet` equal as tables; `metrics.json` equal except `seconds`;
     - the cluster-format files equal, the manifest after dropping `calibration`; `summary.json` `counts` equal.
   - Downstream: `clearinghouse export --clusters-subdir greedy` on the real run gives the shadow's
     `contigs_sha256` (e6f78cb8…) and `reads_sha256` (2c61a88c…); `cluster-pool --clusters-subdir greedy` gives
     the shadow's `pool/qc/DONE.json` members digest and `cluster_qc.tsv`.
   - Any difference blocks the switch.
3. An independent adversarial review of the code and the parity result.

**Switch-over (coordinated, not automatic).**
- Taxfold's run_chain.sh keeps running for lane runs until parity passes and the taxfold owner agrees.
- Per finished lane run (`<S>: rc=0`, verify ok), from a new code snapshot, through the driver:
  1. `pipeline run --run-dir R --adopt --until clearinghouse --threads 12 --dry-run`. Proceed only if it shows
     refine to fragments "skip (done)", cluster "skip (adopted)", and greedy, cluster-pool and clearinghouse "run"
     with `--clusters-subdir greedy`.
  2. The same without `--dry-run`, as a unit. A lane run never gets a bare `pipeline run` without `--adopt` before
     cluster has a record: its pool params hold explicit read paths, so cluster would rerun and fail.
- Runs the chain already finished (R2_C_D2, and any others by then, named at the time): after the stage and
  cluster-pool, run `clearinghouse export`; only if its `contigs_sha256` equals the shadow's, copy the poplar hits
  (`hits_gtdb_r232.tsv.gz`, `hits_novel_reps.tsv.gz`, `skani_*.log`, `poplar_run.log`) from the shadow, then
  `clearinghouse summarize`. Never copy them before the export (clearinghouse deletes hits it cannot match). The
  shadows stay until each real run's summary matches.
- The poplar contig search stays manual, as now.

## Implementation notes (2026-12-15: the bodies)

Taxfold's production path was committed on 2026-12-15 ~12:30 PM CST (8b0dd4b, with Andrew's approval) and merged
into `greedy-stage` (120842a). Its cpg_* files have the blob hashes the parity reference holds. Where the code
differs from the plan above:
- **Code moves (37df24b).**
  - `cpg_prod.c0_check(h, vocab, ng, refs1)` takes the hits `setup_prod` has already loaded, not `c0_check(work)`.
    `Ctx` loads hits.npz twice already, and a third load would move the peak `need_gib` was fitted on.
  - `cpg_pool.write_cluster_format` writes four files (CLUSTER_FORMAT); `shadow()` still writes its own
    `summary.json`. The stage's `summary.json` is its format record, written last.
  - The calibration label is a field of each manifest entry, as `cluster.build_cluster_genomes` writes it, not a
    top-level key: `cluster_pool.run` reads the manifest by genome key.
  - Flags and constants come from cluster. The values are equal (tests).
  - Checked on taxfold's frozen R2_C_D2 chain (reference files unchanged): the four cluster-format files are
    byte-identical, the counts are equal, and C0 is equal (0.9975, passed).
- **Bodies.**
  - Each runs taxfold's own entry point into a temporary and publishes the result.
  - map-mags runs in a fresh temporary (`mag_targets.fa` linked in), so its reuse of an existing PAF never
    applies.
  - hits keeps the chain's source order: `build_hits` numbers the vocabulary by first appearance.
  - C0 is recorded in `hits.json`. The refusal comes at the start of the build (exit 7), so a rerun refuses
    without redoing hits.
  - The build's argv comes from the key's params.
  - The lineages are digested from the path `fold_inputs` reads (`C.CACHE_ROOT`) before and after the build. A
    change refuses the publish as `StaleStage` (exit 6).
  - `ru_maxrss` is recorded as the process's lifetime peak.
- **One check added.** `step8_kinds`: the gate refuses a step 8 that did not map both kinds (exit 5). The chain reads
  both unconditionally. None of the 39 runs is affected.
- **Before the port, from the data.**
  - Every one of the 39 runs has selected step-1 references, so C0 has pairs to compare.
  - All 23 chain builds so far passed C0. The lowest is 0.9930 (R2A_B_H2O), close to the 0.99 line.
  - The gate passes R2_C_D2 and R2_C_H2O (step 8 "ok").
- **Tests.**
  - A toy run through the real step 8 (minimap2), with:
    - the chain's own commands run on the same run, whose outputs equal the stage's;
    - a moved run resuming as a no-op;
    - stale cases naming the right sub-stage;
    - lineage keying;
    - C0 and memory refusals;
    - the PAF-reuse case;
    - golden digests (`tests/greedy_golden.json`, under minimap2 2.28-r1209).
  - Suite: 1305 passed, 27 skipped.

### Review of the bodies (2026-12-15) and the fixes

A 9-agent review of 951615d (five lenses: parity, keys, ops, tests, rules; each finding verified by an independent
agent) found no parity problem. These findings were confirmed (all minor after verification), and these are the fixes:
- **ops 0: the chain's lane preconditions were missing.** run_chain.sh and run_sample.sh start only when the run's
  last lane line is `<S>: rc=0` and `<S>.out` has no `verify: FAILED`; lane.sh's `rc=held` relies on that. Now
  `runs.lane_release`, checked by `pipeline.gate_check` for greedy before step 8 (a run the lane is still in has no
  finished step 8, and the step-8 remedy would start a second one): `LaneHold`, exit 11, remedy "wait, or check and
  clear by hand".
- **ops 1: the lane reserve missed the pre-step-8 wait.** `runs.lane_state` now reserves on `step 8 to top hits` or
  `waiting for memory` in the lane run's `.out`, run_sample.sh's regex (the owner's 12-14 rule). This also moves
  the driver's wait for cluster-pool and clearinghouse.
- **keys 0: build inputs were keyed before a memory wait of up to 12 h.** Every input keyed by the invocation
  (targets to build) is stamped again after the wait and after the build (`_changed_inputs`); a change refuses
  before the build or before the publish (exit 6). Keys are unchanged.
- **keys 1: `inspect.getsource` reads the file on disk.** The stamps are computed once per run (`step8_stamps`, at
  the start of `_run_locked`), and `loaded_source` refuses a block that is no longer the function's own (its def
  line, its line span): `SourceChanged`, a `StaleStage`. A bytecode comparison was tried and dropped: the `.pyc`'s
  `LOAD_GLOBAL` differs from a fresh compile of the same text (`cluster._paf_block`). Same stamp values.
- **keys 3 / ops 2: a missing lineage table was keyed as None.** A resume without `MAGP_CACHE` read as a stale
  build, and the advised `--redo build` deleted the build. Now `MissingInput`, exit 12, before any sub-stage runs.
- **rules 0: `--no-reads` dead-ended at greedy.** `check_gate_plan` refuses a plan that runs greedy after a cluster
  `--no-reads`; the gate gives a contigs-only step 8 its own remedy (classify reads, redo step 8, or `--until
  cluster`); check_plan's message, the help texts, README, DESIGN and test_pipeline follow.
- **rules 1 and 2: docstring.** The "writes nothing" sentence is split by exit code; the R2_C_D2 parity claim is
  now limited to the toy until Verification 2 is recorded.
- **tests 0: the toy did not reach the production paths.** It now has an organism with no target (no_hit), one near
  51 copies of a genome (uninformative, ignored by the cover), and a mosaic of 105.1 and 106.1 with an organism
  near 106.1 (three EM rounds with moved fragments, one subset merge). Censoring at -N 1000 cannot happen in a toy,
  so the build's argv is asserted equal to run_chain.sh's literal (`RUN_CHAIN_BUILD`). For edits in branches no
  toy reaches, the golden file has a code tripwire: the cpg_* modules whole and the stage's spec and body
  functions, per sub-stage; a change fails, naming each sub-stage, until versions are bumped where output can
  change and the file is regenerated.
- **tests 1 and 2: golden attribution.** The hits digest includes hits.json's C0, rows and vocabulary; the golden
  file holds the toy's input digests, so a change in the toy's inputs asks for regeneration, not a bump.
- Refuted, and left as they were: hits keyed on tophits.json and C0_MIN; the lineage "before" timing; the chain arm
  of the toy test running the moved modules (equality with frozen code is Verification 2's job). `greedy.C0_MIN`,
  dead, was removed; C0's threshold is `cpg_prod.C0_MIN`.

### Verification of the fixes (2026-12-15) and the second round

A second workflow (12 findings, each verified by an independent agent) checked the fixes above. Ten held (all minor),
two were refuted. Fixes:
- **The lane at plan time (lane 0, plan 5).** `check_gate_plan` skipped the lane whenever recruit, recruit-qc,
  fragments or cluster ran before greedy in the plan, so a plan on a run the lane had not released passed and
  dead-ended at greedy (or ran cluster beside the lane). Now any plan that runs greedy is judged by the lane at
  plan time: no stage changes the lane's files.
- **Remedy per lane state (lane 1, plan 6).** The reason said "wait, or clear a held run" for every state. Now it
  names the state's remedy: the lane is still in the run (wait; relaunch a stopped lane); held (`rc=held`: check by
  hand, append `<S>: rc=0 (cleared by hand: <reason>)`); failed (fix and rerun through the lane, or the same
  clear); and a failed verify, which no status line releases (taxfold's chain reads the log too): after the check
  (`verify_run.py`), move `<S>.out` aside. The gate's reason ends "Never redo step 8 for this".
- **Missing lineage table, before anything (keys 3, plan 7).** `MissingInput` was raised after `greedy/`, its lock
  and a `--redo`'s removal; `--redo targets` deleted the finished stage and then refused. Now `run()` checks the
  table before the stage directory is made.
- **Decorated functions (keys 4).** `loaded_source` refused unedited functions with a decorator over several lines
  or a `functools.wraps` wrapper (latent: no keyed function is decorated). It now unwraps (`inspect.unwrap`), parses
  the block (`ast`) and checks that its first statement is a def of that name whose span covers the loaded code.
  Same stamp values for the keyed functions.
- **Golden order (tests 8, 9, 11).** One bumped sub-stage silenced a missed bump of another; the code tripwire fired
  before outputs were compared, so a real output change got the advisory text a refactor gets; and another
  minimap2 skipped the version and code checks too. `_golden_verdict` now walks SUBSTAGES: the first sub-stage
  whose outputs changed under its golden version, with its inputs and the earlier sub-stages unchanged, must bump
  (a bump elsewhere does not excuse it; the walk stops at the first changed sub-stage, since later ones follow
  through the chained keys). A code change is advisory only where the toy's outputs did not change or were not
  compared. Bumped versions and changed toy inputs ask for regeneration. Under another minimap2 the versions and
  code are still checked. `GREEDY_GOLDEN_WRITE=1` refuses while a mandatory bump is missing. Five unit tests
  cover the verdict on synthetic digests (the review's cases).
- **Toy coverage (tests 10, refuted as not a present failure, done anyway).** test_toy_stage_end_to_end asserts what
  the toy is meant to reach: no-hit and uninformative fragments, uninformative pairs and contigs ignored by the
  build, at least 2 EM rounds that move read pairs, and a subset merge. A regenerated toy that loses them fails.
- Refuted: lane 2 (judging by sample name is taxfold's own rule; run directories of one sample share the lane's
  lines) and tests 10 as a failure.

### Third round (2026-12-15)

A third workflow (4 lenses, each finding checked by 2 independent agents) reviewed 9cf2451: 10 findings, 2 of them
duplicates; 7 confirmed (all minor), 1 split, 1 refuted. Fixes:
- **Lane remedies follow the lane (lane 0, 2).** The rc=N text advised rerunning or clearing seven SF2 runs that the
  live lane still lists after its current run (their 12-13 `rc=3`), and the stopped-run text advised a relaunch
  that skips a run whose top hits exist (lane.sh writes only `lane: skipped`). `lane_release` now reads the running
  lanes from `/proc` (`_lane_lists`: lane.sh processes writing this status file and their run lists) and the
  full-disk retry line, and gives: wait (a process runs it; the lane's full-disk retry reruns it whatever it left;
  a running lane's list holds it after its current run and its top hits are missing); check by hand and clear (held,
  or top hits exist); rerun through the lane, never beside a running one (no top hits and no lane will reach it);
  and says when it cannot tell (`/proc` or a list unreadable). Live check: SF2_A_D2 and SF2_C_H2O read "a running
  lane will reach it again: wait"; SF2_A_D1 "the lane is in the run now".
- **loaded_source on indented blocks (keys 3 = docs 9).** `dedent` left a method or nested def whose block continues
  a line at column 0 (a docstring, a backslash, brackets) unparseable, so an unedited function was refused for
  good. Indented blocks are now parsed under `if 1:`. Latent (the keyed functions are module-level), and tested.
- **A wrapper without functools.wraps (keys 4, split).** `step8_stamps` refuses a keyed cluster function whose
  unwrapped function has another name (`inner`, `wrapper`): its stamp would key the wrapper.
- **Golden wording and writes (golden 5 = docs 8, golden 6, golden 7).** The advisory now says, per sub-stage,
  whether its outputs were judged (unchanged) or not (where the walk stopped and why). Under another minimap2 the
  targets digests, which do not depend on minimap2, are still compared. `_golden_write_refusal` holds
  `GREEDY_GOLDEN_WRITE=1` on a missed bump (always), on another minimap2, and on a code change in a sub-stage that
  the toy's own change kept from being judged (two-step regeneration); `=force` overrides all but a missed bump. A
  missing golden file fails with its path.
- Refuted: lane 1 (the hand clear offered while the lane runs the sample; the text no longer offers it there
  anyway).

### The build's speed (2026-12-15)

The parity unit's build took 3720 s; the chain's own build of the same run took 794 s on 12-11. Targets, map and hits
ran at the chain's speed (41 s and 673 s against 69 s and 759 s). The unit spent 3461 s in the kernel against
1292 s user, with 16.6M minor page faults (the chain's four steps: 5.3M). FM's THP is `madvise`, defrag `madvise`,
and numpy madvises its large arrays for huge pages: on fragmented memory each such fault compacts synchronously
(FM's /proc/vmstat: 25.1M compaction stalls since boot, 22.3M failed). Measurements:
- 12 GiB of 1 GiB numpy allocations, touched: 77, 66 and then 1.6 s of system time with the madvise (the same
  minute, as memory came and went), a steady ~8.5 s with `NUMPY_MADVISE_HUGEPAGE=0`.
- The chain's build command, two units started together at 4:40 PM CST from the same inputs: with
  `NUMPY_MADVISE_HUGEPAGE=0` it finished in 508 s (G1m 475 s; 427 s user, 79 s system), with outputs identical to
  the stage's and the chain's (`genomes.tsv`, `fold_*.tsv`, `cover.tsv`, `trajectory.tsv` byte for byte,
  `assignment.parquet` and `metrics.json` equal); with the madvise it had spent 1160 s in the kernel and 79 s in
  user code after 21 min, not past EM round 1, and was stopped.
So the slowness was FM's memory, not the stage. `body_build` now turns numpy's madvise off around `cpg_algos`
(`no_numpy_hugepages`, numpy's runtime switch, restored after; recorded in build.json). Outputs and keys are
unchanged (no version bump; the golden code stamp of `body_build` was regenerated). Taxfold's chain builds run
the same code on the same machine; that is the taxfold owner's call.
- The in-code switch itself, checked 5:21-5:29 PM CST: the chain's build command run inside
  `with no_numpy_hugepages():` (the stage's own wrapper; scratch unit, same inputs) printed `off`, finished in
  453 s (381 s user, 70 s system), and the process's AnonHugePages (/proc/<pid>/smaps_rollup, 16 samples 30 s
  apart) stayed 0 kB throughout. Its outputs equal the stage's parity build (`genomes.tsv`, `fold_*.tsv`,
  `cover.tsv`, `trajectory.tsv`, `assignment.parquet` byte for byte; `metrics.json` equal but for `seconds`).
  Files: /mnt/hot/magp_greedy_parity/R2_C_D2/thp_ctx/.
- What it saves depends on FM's memory at the time: on R2_C_D2 the build took 3720 s with the madvise in the
  parity unit and 794 s in the chain on 12-11, against 453-508 s without it. So up to about 50 min a build, and a
  few minutes when memory is not fragmented.

### Verification 2 and 3: results (2026-12-15)

- **Reference and inputs.** Checked before the unit started (`/mnt/hot/magp_greedy_parity/R2_C_D2/precheck.json`).
- **The stage on R2_C_D2.** Unit `magp-greedy-R2_C_D2` from the greedy-stage worktree, 3:18 to 4:33 PM CST, 8.6 GB
  peak (`time_greedy.txt`). Compared with `_cpg_prod/R2_C_D2` and the shadow (`compare.py` ->
  `parity.json`, `all_equal: true`), all equal:
  - `mag_targets.fa` and `.json`; both `mags_*.paf.gz`, decompressed; the `hits.npz` arrays;
  - `genomes.tsv`, `fold_genus.tsv`, `fold_check.tsv`, `cover.tsv`, `trajectory.tsv`, byte for byte;
  - `assignment.parquet` as a table; `metrics.json` without `seconds`;
  - `clusters.tsv`, `greedy_map.tsv` and `fragment_clusters.parquet`, byte for byte;
  - the manifest without `calibration`; the summary counts.
- **Downstream, on the real run** (units `magp-gpool-R2_C_D2`, 29 min; `magp-gch-R2_C_D2`, 6.5 min; from the
  fixed code), equal to the shadow:
  - `cluster-pool --clusters-subdir greedy`: `pool/qc/DONE.json` `members_sha256` 3a41337f… (2,080 bins), and
    `cluster_qc.tsv` byte for byte. 33 MAGs and 0 cluster genomes pooled, as in the shadow.
  - `clearinghouse export --clusters-subdir greedy`: `contigs_sha256` e6f78cb8… and `reads_sha256` 2c61a88c…
    (29,030 no-hit contigs, 9,273,390 no-hit pairs). Poplar hits not copied and summarize not run: that is the
    switch-over's step.
- **The fixed code on the finished run.** After the fixes, a resume of greedy on R2_C_D2 (9cf2451) is a no-op:
  every key is unchanged, and the only change is a `code_seen` note in the records. The build's madvise change
  (8fcfbb0) leaves the keys unchanged.
- **Verification 3 (adversarial review).** Three rounds:
  - 951615d: 12 findings confirmed (fixed in 2755319);
  - 2755319: 10 held (fixed in 9cf2451);
  - 9cf2451: 7 confirmed (fixed in 3c9aeea).
  A last narrow round over 3c9aeea and 8fcfbb0 asked only for reproduced failures of production behaviour (lane,
  stamps and keys, numpy state, golden): none was found.
- No difference blocks the switch. The switch-over itself waits for the taxfold owner (below).

## Decided 2026-12-16 (Andrew; landing 2)
- Greedy genomes, or fold into the nearest QC-passing MAG: build the greedy genomes. greedy_vs_fold answered
  "build" (dfb3f0a, 2026-12-12: median D +0.70 Biolog / +0.57 PGFam at species, +0.66 / +0.52 at genus), and
  Andrew confirmed it: "build greedy genomes and only fold them if they fail QC". Their objects and GEMs are the
  object stage, which needs its own approval (below).
- QC before or after the fold: QC first, and the fold is a label (decision B). A fold candidate folds only when its
  QC fails (FAILED_QC or NOT_ASSESSABLE); a candidate that passes QC is kept (`kept:qc_passed`); a folded genome is
  flagged, kept, and nothing is removed or re-credited. cluster-pool writes `pool/greedy_fold.tsv`
  (`greedy_fold.py`; `cluster-pool --labels-only` relabels; `fold_labels_chain.py` labels the chain's shadows).
- Whether no-hit fragments the build placed stay clearinghouse queries ("yes, A1" and "yes, B1", 12:26 PM CST;
  greedy format version 2, `cpg_pool.py`): one placed on a greedy genome loses its membership there and stays a
  query (B1); one placed on a MAG target whose own alignment to that MAG clears the bar (contigs >= 500 aligned
  columns; read pairs coverage >= 0.80 and identity >= 0.96, 1:58 PM CST; no F1 bar) is credited to the MAG as a
  separate, flagged count and is no query (A1); the rest stay queries. The contig identity floor and the exclusion
  of gate-reverted contigs are one-constant switches, off (`A1_CONTIG_MIN_IDENTITY`, `A1_EXCLUDE_GATE_REVERTED`).
  The four constants live in `a1_bar.py`, outside the code digests: a flip is one line there and `greedy --redo
  format` (the driver refuses a done greedy recorded under another bar), with no VERSIONS bump.
- The clearinghouse reads (12:34 PM CST): one joint profile, GTDB r232 and the novel representatives in one sylph
  call, plus the GTDB-only profile as the control (export version 2, `clearinghouse.py`; sketched at -t 12, it
  equals the chain's except column 1, Sample_file, the run's own path, when no pair is A1-credited, and
  `landing2_gate.py --control-profile` checks that with Sample_file dropped; the joint profile is never compared
  row by row). The joint block's r232 split is three named buckets plus `novel_reps_twin_unresolved` (61 novel
  reps whose census genome is not an r232 genome), with `r232_split_sum_pct` equal to the joint share. GTDB
  fields come only from a GTDB record, or for a contig call from a novel representative's r232 twin (ANI >= 95);
  a novel representative's read rows stay null. There is no NCBI lineage field.
- The redo of the 39 runs on build version 2 (amendment 11) and format version 2: `greedy_lane_redo.sh`; a build
  redo admits a sample only with taxfold's exact parity row (the amendment-11 redo gate: `parity_exact` true, no
  `parity_failures`), R2_restored_H2O and SF2_A_H2O by their tol-None copies; no run starts while taxfold's
  `compare_old_new` runs; `landing2_gate.py` checks every run. Its snapshot holds real copies (not links) of
  the four pre-merge prFBA files in `runs/code_snapshots/premerge_prfba_pins_2026-12-16/SHA256SUMS`, so the
  consensus-vote port in the live tree does not reach the redo, and the two clearinghouse tables under
  `reference_maps/`; the launcher refuses a snapshot without them and logs the tables' sha256s.

## Open, not decided here (Andrew's)
- The object stage: greedy genome objects and GEMs, built only after its own approval.
- Objects with gene DNA for all greedy genomes or only pooled ones.
- What a fold does once flagged (read credit to the targets, no object): no production code acts on the flag.
- The MAG-target gap: `--mag-refs selected`, or exclude every selected step-1 reference from candidacy.
- Key names (`<S>__greedy.NNNN` here) and a dataset-wide `_c` iterativeID registry.
- Fold targets include MAGs that fail QC. This is RULE amendment 9; the wording elsewhere says "QC-passing".
- The greedy cover has no ground-truth calibration; `CALIBRATION.json` is bound to the k-means rule.

## Changes from revision 1

Confirmed by the review and adopted (finding ids from `review_rev1.json`):
- Code keyed by per-sub-stage versions, source stamps of the step-8 functions and constant values; whole-file
  hashes recorded, not keyed (keys k0, k1, k5; parity p1).
- lineages.tsv keyed by the reachable gids' rows (k2).
- Step-8 checks run first, compare records with files, and raise their own error (k3 narrowed, k4).
- Placement of pool/ and clearinghouse/ as well as greedy/ (ops o0, rules r2); temporaries on the physical
  filesystem (o8); `greedy/stage/` not `greedy/work/` (o10).
- Memory: lane reserve, wait then refuse, the formula defined, C0 before the build, units with MemoryMax (o2, o6,
  r1).
- Driver: switch-over through `--adopt`, adoption tightened (o1, o4, r5); greedy gated against step 6 (o5).
- Worktree and quiet window for landing (o3, r4); reference and code identity frozen (p5, o9); downstream parity
  (p4); chain-finished runs carried over (o7); calibration label (r7); compute section and job_watch (r8).

Rejected by the skeptics: the summary.json collision (p0: one merged file, written last, as now stated); build
defaults without argparse (p2); `work`/`summary.json` names in general (p3, replaced by o10's narrower rename);
flags in the taxfold tree (p6); driver `--redo` propagation (k6); V3 leaving the driver as an unrecorded decision
(r0: V3 needs k-means, which Andrew retired); C0 as a hard gate (r3: the owner's rule); pooled genomes without
objects (r6); the public-repo merge hazard (r9).

## Reflection so far (2026-12-12, written 8:20–9:40 PM CST; interim: the sub-stage bodies are not ported yet)

Andrew asked on 2026-12-11 ~5:16 PM CST to incorporate the greedy stage and then reflect on how the integration
went. This is the interim account, written at the point where the rest depends on taxfold's commit; the final one
follows the parity check and the landing.

**Where it stands.** On the branch `greedy-stage` (worktree `~/Documents/prFBA-greedy`; pushed to origin from
7250770 on, no pull request): the plan (a1001c7, revision 2), the stage framework, the step-8 checks, placement,
the lane's memory reserve and the driver wiring (cb872ac, e25f2f5), and three rounds of review fixes (ac2c4a4,
414fd47, 7250770 at 8:51 PM CST). The full suite passes (1266, 27 skipped). At 9:38 PM CST, on the code of
7250770, the gate passed the ten finished lane runs and refused R1_C_H2O, then mapping reads in step 8, as
running (its `reads.paf.gz.tmp.<pid>` read as a live writer, no orphans listed), saying to wait. A rerun of the
reviewers' fuzz (every record, output and key state crossed with every mark and `--redo`) found no advice loops
and no unexpected exceptions; the states that remove and then refuse all finish a pending `--redo`, by design. Not done: the sub-stage bodies, the parity check against `reference_R2_C_D2.json`, the
quiet-window landing and the switch-over. The bodies are taxfold's production path (cpg_prod, cpg_pool,
cpg_algos `--prod`), which is uncommitted in its worktree; this plan forbids copying uncommitted files, so the port
waits for Andrew to ask taxfold to commit. Until then the branch must not land: its driver includes a stage whose
bodies raise NotImplementedError.

**What worked.**
- Reviewing the plan adversarially before writing code (revision 1 to 2) settled the expensive design questions
  first: content keys instead of paths, step-8 checks before key checks, placement beside a symlinked `clusters/`,
  and a worktree with a quiet-window landing. None of these had to be reworked in code.
- Freezing the parity reference before touching anything gives the port a fixed, byte-level target.
- The worktree kept the live tree untouched while the step-7/8 lane ran from its code snapshot. R1_C_D1 finished
  and R1_C_D2 ran during this work, with no interruption.
- Running the checks on the real lane runs, not only on fixtures, found what no fixture had. map.json lists both
  kinds' flags even when one kind is not mapped. The lane keeps minimap2's split index outside `clusters/work`
  (`--tmp-dir`), so "step 8 is running" needs a process scan, not only a look for temporaries.

**What did not.**
- My own tests encoded my own assumptions. A tests-from-the-spec review found 5 real defects that my tests had
  passed: a private numpy call, a contigs-only step 8 misread, the stage not registered on the CLI, a parked
  directory that escaped the sweep, and code changes never recorded. A second, independent review found 8 more.
  Verifying those fixes found 4 more, and verifying those found 2 more: one was a livelock that the previous fix
  itself introduced, where finishing an interrupted `--redo` was refused with advice that led back to the same
  refusal. Each round found less, and some of each round's defects came from the round before. Most sat on paths
  that only a crash, a stopped unit or a hand-run stage reaches, which is where production goes and unit tests do
  not:
  - temporaries of a killed step 8 that blocked greedy for good;
  - a "redo step 8" remedy, given for a step 8 that was still running, that would have started a second map
    beside the lane's;
  - `--redo` removing outputs before finding a stale earlier sub-stage;
  - a body failing after publishing yet left recorded as done;
  - `--adopt` taking an old k-means clearinghouse, or one whose reads were never profiled;
  - a pid reused by an unrelated process read as a live writer.
  The fuzzing in the later rounds (every record/output/key state crossed with every `--redo`, and a kill at every
  filesystem call of a `--redo`) is what found the interaction defects. Exhaustive state checks of this kind should
  come before a fix is called done, not after.
- A safety default was off at first. The lane's memory reserve read an environment variable that a production
  unit might not set, so the build could have run beside the lane's read map with no reserve. It is now on by
  default and checks that the lane run is alive.
- Order of work. The port's critical input, taxfold's commit, was not requested when the plan was approved
  (12-11). The framework is done, but the stage cannot do its job yet. Asking for the commit with the plan would
  have let the port start as soon as the framework was ready.

**Next, and the real test.** The framework only guarantees that the stage refuses inputs that are prepared wrong
and recovers from interruptions. Whether it reproduces taxfold's genomes is settled only by the parity check:
the reference identity, then hits, build and format, the clearinghouse export hashes and the cluster-pool
digest. Then an independent review of the ported bodies, then the landing.

## Reflection (2026-12-15, written ~5:20 PM CST, after the parity check; the landing and the switch-over are pending)

**Where it stands.**
- Branch `greedy-stage` at 6e6d15a, pushed, no pull request.
- The stage runs taxfold's production path as five keyed sub-stages behind the driver. On R2_C_D2 every output
  equals taxfold's chain, and so do cluster-pool's QC and clearinghouse export downstream (Verification 2).
- Four review rounds today; the last, scoped to production behaviour, found nothing (Verification 3).
- Suite: 1351 passed, 27 skipped.
- Not done:
  - the landing: a fast-forward of the live tree, in a quiet window taxfold gives (asked ~5:17 PM CST);
  - the switch-over: per finished lane run, once the taxfold owner agrees;
  - amendment 11 (`--stop-tol`): when it lands, `BUILD` params gain it and `VERSIONS['build']` is bumped;
  - the build's memory refit for the SF2 runs, before the fan-out;
  - Andrew's open decisions above.

**Timeline.**
- Request: 12-11 ~5:16 PM CST.
- Framework and its reviews: 12-12.
- Then the port waited about 2.6 days for taxfold's commit (8b0dd4b, 12-15 ~12:30 PM).
- Bodies: 951615d at 3:16 PM.
- Parity on R2_C_D2: 3:18–4:33 PM.
- Downstream parity: 4:40–5:16 PM.

**What worked.**
- Porting taxfold's own entry points rather than reimplementing them. The first real run was byte-identical to
  the chain, so no numerical debugging was needed. The frozen reference and `compare.py`, both written before the
  run, gave the verdict in minutes.
- The worktrees: the lane and taxfold's units ran from the live tree all day without interruption. The parity unit
  ran from one worktree while fixes went into a second; the second was merged back by fast-forward and removed.
- The parity run doubled as a performance measurement. The stage records seconds and peak memory and the unit ran
  under `/usr/bin/time`, so the 4.7× slower build was visible at once. A side-by-side test traced it to FM's
  transparent huge pages, not to the stage (PLAN, "The build's speed"). The fix saved up to about 50 min on this
  build (a few minutes when FM's memory is not fragmented), with outputs unchanged, checked once more on the code
  path itself: 38 runs and SF2's larger pools were next.
- Checking the fixed code on the real finished run (a resume that is a no-op, keys unchanged) before calling the
  fixes done.

**What did not.**
- The first port missed the chain's preconditions. run_sample.sh and run_chain.sh start a run only after the
  lane's `<S>: rc=0` and a clean verify; that rule lived in shell, not in the Python entry points I ported. The
  first review found it (ops 0). Porting a pipeline means porting its wrappers' checks too.
- Fix rounds made the next round's findings. Almost every confirmed finding in rounds 2 and 3 was in code the
  previous round of fixes had written:
  - the golden test's reordering silenced a missed bump;
  - the decorator fix broke indented blocks;
  - the per-state remedy text became wrong for runs the live lane still lists.
  Each round added surface (remedy texts, test machinery), and that surface fed the next round. The round scoped to
  reproduced failures of production behaviour converged. After the first round, reviews should be scoped that way.
- Advice text is behaviour. The lane remedies went through three versions. The second told an operator to rerun
  through the lane seven runs the running lane was about to rerun, which would have put two lanes on one run. The
  refusal was right every time; the advice next to it was not. It is now computed from the lane's processes and
  tested state by state.
- The wait for taxfold's commit (already noted on 12-12) cost about 2.6 days. Asking for it with the plan would
  have saved them.

**Compute (all on FM; no GPU path for any step).**
- minimap2 for the MAG targets stays on CPU to keep step 8's alignment-score scale; cpg_algos is single-thread
  sparse numpy; CheckM2 and GUNC are DIAMOND-based; the tests are CPU.
- Units today:
  - parity: 1 h 15 min on about one core, 8.6 GB;
  - huge-page A/B: 8.5 min, and 21 min before it was stopped;
  - cluster-pool: 29 min, about 4 cores;
  - clearinghouse export: 6.5 min.
- poplar and TF were not used.

## Switch-over B: all 39 samples through the stage (2026-12-16)

**Decisions.** Both typed by Andrew in the taxfold session; I read them in its transcript (human-origin
messages), not only in the peer's relay:
- 10:32 AM CST: "yes, run the outstanding runs through the new pipeline and rerun the old runs through the new
  pipeline too so that there is exclusively new pipeline content. also compare the results between the new and old
  pipelines to assess value of the new pipeline" (the question put to him: B = the stage runs the 12 runs without a
  chain, plus reruns of the 27 the chain finished).
- 10:28 AM CST: amendment 11 for the build ("yes build and implement it as i outlined and you described"): hard
  E/M stops at the first round whose moved share is below 0.001, at a repeated state or an exact fixed point
  (HARD_MAX 30 stays). Taxfold's patch to cpg_algos.py is under review; the stage then passes `stop_tol` and bumps
  `VERSIONS["build"]`, which leaves targets, map and hits valid.

**Order.**
1. Now, greedy only (`pipeline run --adopt --until greedy`, from snapshot greedy_B_2026-12-16, one run at a time,
   each under `/usr/bin/time -v`): R2_restored_H2O first as the gate (stamps, keys and the memory guard were only
   exercised on R2_C_D2), then one SF2 run, read for its peak (the build's memory model was never refit on SF2),
   then the rest. The launcher waits for room on /mnt/hot and /.
2. Port parity on the 27 chain runs, recorded before any rebuild (a rebuild replaces build/).
3. Once amendment 11 is in the stage: check that the bump reruns only build and format and how the driver treats
   a done greedy record with a stale build key; then rebuild, cluster-pool and clearinghouse once per run.
4. Clearinghouse contig hits: the 27 reuse the chain's poplar hits only where export's `contigs_sha256` equals the
   shadow's (copied after export, then summarize). The 12 new runs need a poplar skani search (Andrew's call; their
   summaries stay pending until then).

**Comparison, stage against chain (what Andrew asked for).**
- Must be equal (port parity, step 2): build outputs (`genomes.tsv`, `fold_*.tsv`, `cover.tsv`, `trajectory.tsv`
  byte for byte, `assignment.parquet` as a table, `metrics.json` without `seconds`) and the cluster format files.
- Amendment 11's effect (after step 3): rounds run and stop_reason; live genomes; fold count; test read-pair and
  contig shares; fragment weight moved against the converged result; genomes added, lost or changed (by ordered
  refs); pool outcomes; the clearinghouse summary.
- Cost: user and system CPU seconds and peak RSS per unit, against the chain's time_*.txt. Wall time is reported
  with its confounds: the chain ran with the huge-page stalls and beside the lane.
- The 12 new runs have no chain baseline and are reported on their own.
- Records: the stage records seconds for map, hits and build and peak RSS for build only; per-stage peaks come from
  each unit's `/usr/bin/time -v` file.
- Taxfold keeps `_cpg_prod/` and `_cpg_pool/` for this comparison (the stage never writes there).
