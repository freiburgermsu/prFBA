# mag_pipeline: synthetic probabilistic genomes for MAGs, contamination refinement, and recruitment of unbinned sequence

`mag_pipeline` turns each MAG of a sample into a synthetic probabilistic genome with prFBA's
MAG path, uses those genomes' references to find and remove contaminating contigs, iterates
until no contig is suspected, and then gives the sample's unbinned contigs and reads a home:
the best MAG, a synthetic genome of their own when they are long enough, or a genome built from
a cluster of fragments that share top hits.

The frozen contracts (schemas, rules, thresholds, validation protocols) are in
[DESIGN.md](DESIGN.md); this README is the map.

## Steps

| step | what | module | status |
|---|---|---|---|
| 1 | MAG → synthetic genome: skani vs GTDB r226, GCA/GCF → BV-BRC ids, majority-aware anchor, `select_representatives(ANI_KNOBS)`, `build_for_asv` | `synth.py` | done; pilot R2A_B_H2O |
| 2 | each contig aligned (minimap2 asm20) to its MAG's own references and to a competitor panel; composition, coverage, GUNC per-contig taxonomy | `contig_audit.py` | done |
| 3 | contamination calls: positive competitor evidence (rule `competitive`), plus GUNC and composition/coverage channels (rule `combined`); caps and guards | `contig_audit.py` | done; default rule chosen by the planted benchmark |
| 4–5 | prune → rebuild → CheckM2/GUNC → QC gate → re-audit, until nothing is flagged; final/ outputs and REPORT.md | `refine.py`, `qc.py` | done; pilot running |
| 6 | unbinned contigs and reads mapped against the MAGs and their grouped references (`mag_read_lca`, CPU); contigs join the best MAG | `recruit.py` | in progress |
| 7 | fragments ≥ L\* get their own synthetic genome; L\* from the V4-floor length study | `fragsearch.py`, `fragments.py`, `refdb.py`, `validation/length_study/` | in progress |
| 8–9 | shorter fragments and reads: top hits vs REFDB (`cluster --stop-after tophits`) → greedy cover of the top-hit sets with a genus fold (taxfold's G1m/FG; step 8's k-means was retired 2026-12-09) → a probabilistic genome per greedy genome | `cluster.py`, `greedy.py`, `validation/cluster_sim/` | top hits in production; greedy stage being ported (`analysis/greedy_stage/PLAN.md`) |

Validation: `validation/planted/` (steps 2–5: planted contaminants in real HQ MAGs; chooses
the default rule by a pre-declared criterion), `validation/length_study/` (step 7 floor),
`validation/recruit_holdout/` (step 6), `validation/cluster_sim/` (steps 8–9).

## Running it

From the prFBA directory, with the only allowed interpreter:

```bash
cd ~/Documents/prFBA
PY=~/Documents/py_venv/bin/python

# a run for one local salterns sample (all its DAS Tool bins)
$PY -m mag_pipeline init --run-dir mag_pipeline/runs/R2A_B_H2O --salterns-sample R2A_B_H2O

# steps 1-5 as a resumable systemd unit (CheckM2 ~12 GB, GUNC ~9 GB, skani ~12 GB)
systemd-run --user --unit magp-refine-R2A_B_H2O -p LimitNOFILE=1048576 \
  --working-directory=$HOME/Documents/prFBA \
  /bin/bash -c "$PY -m mag_pipeline refine --run-dir mag_pipeline/runs/R2A_B_H2O --threads 16 \
                >> mag_pipeline/runs/R2A_B_H2O/refine.log 2>&1"

# independent check outside the loop: CheckM1 on the final bins (one pplacer thread, 14 GB),
# then both versions of each changed MAG under one marker set (no placement, little memory)
$PY -m mag_pipeline checkm1-final --run-dir mag_pipeline/runs/R2A_B_H2O
$PY -m mag_pipeline checkm1-fixed --run-dir mag_pipeline/runs/R2A_B_H2O

# other settings on the same iteration 0, without repeating step 1 and QC
$PY -m mag_pipeline clone-run --src mag_pipeline/runs/R2A_B_H2O --dst mag_pipeline/runs/R2A_B_H2O.combined
$PY -m mag_pipeline refine --run-dir mag_pipeline/runs/R2A_B_H2O.combined --rule combined
```

`init` refuses, before anything changes (DESIGN 2, 5.1):

* an existing `run.json` without `--force` (`--force` re-initializes: iter0 is replaced whole,
  its `qc/` and `audit/` records included);
* the outputs of the stages after the loop (`recruit/`, `fragments/`, `clusters/`, or a
  `pipeline.json` that records a stage other than init as done), with or without `--force` or
  `--reset`: use a new run dir or `clone-run`;
* a refine loop's state (`refine_state.json`, `iter<k>` for k ≥ 1, `final/`) without
  `--reset`. `--reset` deletes exactly that state and replaces iter0; it does not lift the
  `run.json` check, so an initialized run needs `--force --reset`. `logs/` and other files
  stay. The new iter0 is staged in a temporary sibling first, so a failed staging changes
  nothing.

Without either flag, an existing iter0 with no `run.json` and no loop state is staged in place
and keeps its other files (step-1, `qc/` and `audit/` records), which the next `refine` may
reuse or refuse (`run_qc`'s refusal, see the run layout below); when they belong to other bins,
use `--reset`, which replaces iter0 whole. The end-to-end driver plans init only when
`run.json` is missing (or with `--only init`) and passes neither flag.

`refine --param KEY=VALUE` (repeatable) takes keys of `contig_audit.DEFAULT_PARAMS` and is
validated by `contig_audit.parse_params`, under the same rules as `audit --param` (DESIGN 4.4):
an unknown key is refused, and each value takes its default's type (`mm_args` as shell words
or a JSON list, integers integral and ≥ 0, floats finite, `preset` one word). `--gate
KEY=VALUE` takes keys of `qc.GATE` (finite numbers). Anything else is refused before the run
records its settings in `refine_state.json`; a resumed run must use the same settings
(DESIGN 5.1).

End to end, one command (each stage its own process, skipped once it has finished; logs in
`<run>/logs/`, bookkeeping in `<run>/pipeline.json`, summary in `<run>/PIPELINE_REPORT.md`):

```bash
systemd-run --user --unit magp-pipeline-R2A_B_H2O -p LimitNOFILE=1048576 -p Nice=10 \
  --working-directory=$HOME/Documents/prFBA \
  $PY -m mag_pipeline pipeline run --run-dir mag_pipeline/runs/R2A_B_H2O \
      [--salterns-sample R2A_B_H2O] [--rule competitive] [--threads 8] [--no-reads]
$PY -m mag_pipeline pipeline status --run-dir mag_pipeline/runs/R2A_B_H2O
```

Stages: (init) → refine → checkm1-final → checkm1-fixed → recruit → recruit-qc → fragments →
cluster (step 8 to its top hits: `--stop-after tophits`) → greedy → cluster-pool → clearinghouse.
cluster-pool and clearinghouse read the greedy genomes (`--clusters-subdir greedy`); cluster-merge
and its `clusters_v3/` left the driver on 2026-12-11 with the k-means clusters they merged (DESIGN
9.0, 9.0a). `--until`, `--only`, `--redo STAGE` (that stage and every later one), `--args
'STAGE=extra args'`, `--adopt` (stages already run by hand count as done when their outputs
exist; only stages before the first one that runs; greedy only at today's build and format
versions and A1 bar; cluster-pool only when its manifest was made from `greedy/` at the current greedy key;
clearinghouse only when its export, version 2 with the route column, names `greedy/`, still matches
the cluster table and step 8's `pool.npz`, and was summarized after it with the no-hit reads profiled,
both profiles against today's databases), `--allow-ungated-recruit` (below), `--dry-run`. Before a stage without its
own memory guard the driver waits until FM has the stage's expected peak plus `--min-free-gb`
(20 GB, the FM rule since 2026-12-11) available, plus 50 GB while the step-7/8 lane's current run
is in step 8 or waiting for memory to start it (`runs.lane_state`, from
`/mnt/hot/magp_s78/lane.status`: 'step 8 to top hits' or 'waiting for memory' in its `<S>.out`,
the taxfold owner's rule; `MAGP_LANE_STATUS=''` turns it off, `MAGP_LANE_STEP8_GB` changes it).

* greedy (`greedy.py`; DESIGN 9.0a) runs its sub-stages targets → map → hits → build → format,
  each with a record and a content key. It refuses before writing anything while the step-7/8 lane
  has not released the run (`runs.lane_release`, taxfold's chain rule: the run's last lane line
  must be `<S>: rc=0` and its `<S>.out` must not hold `verify: FAILED`; also refused at plan time,
  whatever runs before greedy; the reason names the remedy the lane allows: wait while a process
  runs the run or a running lane will run it again (its list, or its full-disk retry); a held run,
  or one whose top hits exist (a relaunched lane skips it), is checked by hand and released with
  `<S>: rc=0 (cleared by hand: <reason>)`; one without top hits that no lane will reach is rerun
  through the lane, never beside a running one; a failed verify is released by moving `<S>.out`
  aside after the check), when step 8 is incomplete, inconsistent, not at today's flags, built from
  step-6/7 files that changed since, made under other cluster constants (top-hit ratio, cap,
  credited statuses, seed) or without read pairs, and when REFDB's lineage table is missing. Exit 4
  for recruit-qc's gate, 5 for step 8, 6 for a stale sub-stage (`--redo SUB` named; checked before
  a `--redo` removes anything), 7 when C0 (the step-8 and MAG-target alignments' agreement) is
  below 0.99, 8 when memory stayed short for `--wait-mem-h` (12 h), 9 when another greedy stage
  holds `greedy/.lock`, 10 while step 8 is still running (a temporary of a live writer in
  `clusters/work`, or a `mag_pipeline cluster` process on the same `clusters/`): wait for it, then
  rerun greedy; never redo step 8 meanwhile; 11 while the lane holds the run, 12 when the lineage
  table is missing (set `MAGP_CACHE`; refused before `greedy/` is made or a `--redo` removes anything). C0 (7), memory (8) and a build whose inputs changed while
  it waited for memory or ran (6) come after targets, map and hits, which keep their outputs and
  records; nothing of the build is published. Temporaries of a dead step 8 (a stopped or killed
  unit; its pid gone, or reused by a process started after the temporary last changed) are not
  refused; `pipeline gate-check --stage greedy` lists them as `step8_orphans`, to delete by hand.
  An interrupted `--redo` is finished by the next run, the driver's included (`greedy/.redo`,
  written atomically; a corrupted mark redoes every sub-stage). Finishing it is not re-checked: it
  removes what that `--redo` asked for even when an earlier sub-stage has gone stale since, which is
  then refused (exit 6) as usual. A `--redo` that cannot check every
  earlier sub-stage first (one unfinished before another with a record) is refused: run without
  `--redo` first. When `clusters/` is a
  symlink (the lane's `/mnt/hot` runs), `greedy/`, `pool/` and `clearinghouse/` are made beside
  its target and linked from the run (`runs.place_beside_clusters`).

* Landing 2 (2026-12-17; DESIGN 9.0a, 9.1): greedy's format version 2 applies the no-hit rules (B1:
  a no-hit fragment on a greedy genome loses its membership; A1: one on a MAG target that clears the
  bar is credited to the MAG, `greedy/mag_credit.tsv` and `a1_fragments.parquet`, and is no
  clearinghouse query); cluster-pool writes the fold labels `pool/greedy_fold.tsv` (`greedy_fold.py`;
  `cluster-pool --labels-only` relabels); the clearinghouse export is version 2 (version 1 for a
  `clusters/` table, which has no route column). The A1 bar is the four constants of `a1_bar.py`: a flip
  is one line there, then `--redo format`, with no version bump. A run whose greedy is recorded done at an
  older build or format version, or under another A1 bar, is refused at plan time, naming `--redo greedy
  --args 'greedy=--redo build|format'`; cluster-pool and clearinghouse outputs made from older inputs
  run again. The redo of the salterns runs goes through `analysis/greedy_stage/greedy_lane_redo.sh`.

* recruit-qc's gate (2026-12-04 CST): recruit-qc reverts each MAG whose recruited version fails
  the QC gate to its final FASTA (`recruit/bins_gated/`) and rewrites
  `recruit/contig_assignments.tsv` in place from its pre-gate copy
  (`recruit/contig_assignments.pregate.tsv`): the reverted MAGs' RECRUITED rows become
  GATE_REVERTED, which fragments and cluster pool instead of crediting; `recruit/qc/gate.json`
  records the sha256 of both tables. Before fragments and before cluster the driver checks the
  gate (`pipeline.gate_check`, `recruit.gate_state`): an applied gate passes; a `gate.json`
  without the contig-table record (written before the change, e.g. R2A_B_H2O.v2's of 2:52 AM
  CST), one that no longer describes the files, or gate outputs without `gate.json` are refused
  with the remedy named (rerun recruit-qc: `pipeline run --only recruit-qc`, which reuses the
  CheckM2/GUNC outputs while the recruited FASTAs are unchanged; or, where recruit-qc itself
  would refuse, `--redo recruit --until recruit-qc`); no gate at all (recruit-qc not run, or the
  recruit contig stage ran again after it and cleared the gate) is refused unless
  `--allow-ungated-recruit` (recorded in the stage record's `gate`). A recruit-qc that fails in
  CheckM2 or GUNC writes no gate output, so the state stays as it was. Before cluster, a
  `fragments/pool.json`, when it exists, must come from the current table. The check runs when
  the plan is made (refused before anything is printed; a pass is printed as a note) and again
  right before the stage starts (exit 4 when refused there). `pipeline gate-check --run-dir RUN
  [--stage fragments|cluster|greedy]` prints the check as JSON (exit 0, or 4) and writes nothing;
  for greedy it also runs the step-8 checks (`step8`: "ok" or the problems).

* fragments always gets `--skip-reads` (DESIGN 8.3, decision 2026-12-03 CST). The reason is
  recorded in the fragments stage record of `pipeline.json` (`decisions`, also in its attempt)
  and follows the arguments of the run that starts fragments: with reads in use, they stay out of
  step 7 and go to step 8 unrouted; with `--args 'cluster=--no-reads'` they are classified in
  step 6 only; with `--no-reads` no stage uses them (both stop at cluster: `--until cluster`, since
  greedy needs step 8's read-pair map and a plan that runs it after cluster `--no-reads` is
  refused). In the last two cases the flag only keeps
  fragments' reads gate from refusing. `fragments/summary.json` `reads` records the gate's
  outcome (`eligible_skipped` when a read pair could reach a floor, else `too_short`, `no_reads`
  or `no_floor`).
* fragments gets no `--min-len-*`: its floors are the length study's L\* (fragments.py reads
  `validation/length_study/work/full/report.json`). A floor passed with `--args
  'fragments=--min-len-e1 N'` still reaches it: fragments records that engine's source as `user`,
  so `floor_source` reads `e1:user,e2:panel_length_study` when only E1 is given and `user` when
  both engines are.
* `--args 'recruit=--reads-max-pairs N'` classifies only the first N unbinned pairs, into
  `recruit/read_assignments.head<N>.parquet`; cluster reads the whole pool's
  `recruit/read_assignments.parquet` and cannot read the head table (its `--max-read-pairs` is a
  different, random subset). The driver therefore refuses, before anything runs or is printed, a
  plan that runs cluster with reads after such a recruit stage:
  * this run's recruit stage, when recruit runs in the plan: always refused;
  * else the one `pipeline.json` records (a resumed run, `--only cluster`, `--redo fragments`):
    refused unless that stage is done and `recruit/summary.json`'s whole-pool `reads` section
    passes recruit's own check (`recruit._reads_valid`: `read_assignments.parquet` and its done
    file in place, made with the summary's `db_key`), as after a head pilot on a run whose whole
    pool was classified before. cluster then clusters that whole pool, not the head subsample;
    the plan prints a note, and the run records it in `pipeline.json` (`notes` of its `runs`
    entry).

  Use the head subsample with `--until fragments` (or earlier) or with `--args
  'cluster=--no-reads'` (or an abbreviation cluster accepts, e.g. `--no-read`) and `--until
  cluster`; rerunning recruit
  without the cap (`--only recruit`, or `--redo recruit`) lifts the refusal. A recruit stage
  counted by `--adopt` has no recorded argv and is not checked.

Long runs from frozen code: each stage is a new process that imports the code when it starts, so
an edit to the live tree reaches every stage that starts after it. `tools/code_snapshot.sh <tag>`
copies the code to `runs/code_snapshots/<tag>/prFBA` (data, runs and caches stay links to the
live ones); start the driver from there with an absolute `--run-dir`.

Compare finished runs: `$PY mag_pipeline/tools/compare_runs.py label=<run dir> ... [--out FILE]`
(KEEP/HQ, statuses, flagged-but-kept counts, CheckM2 and fixed-marker CheckM1 deltas, the MAGs
whose outcome differs and the contig-level differences of each consecutive pair).

Single stages: `step1`, `audit`, `replay` (re-decide a stored evidence table under another rule
or decision parameters, no realignment; `replay --param` refuses the evidence-only parameters,
`contig_audit.EVIDENCE_ONLY_PARAMS`, DESIGN 4.4), `qc`, `refine --report-only` (rewrites
final/ from a finished loop). `python -m mag_pipeline -h` lists everything registered.

## Which salterns run is current

Since the refine-first merge (Andrew, 2026-12-26 and 2026-12-30), the current run of 38 salterns samples is
`runs/salterns_rf/<S>.rf_merged`. SF2_C_D1 gains no genome and keeps production's
`runs/salterns_all/SF2_C_D1.combined_031`. The table and resolver are `adopted.py`; the plan is
`analysis/cutover_2026-12-30/PLAN.md`.

```
python -m mag_pipeline adopted list      # sample, kind, run folder, pool MAGs / HQ / pooled / pooled HQ
python -m mag_pipeline adopted verify    # folders, pinned sha256 values, counts (1,316 / 514 / 7 / 0)
```

```python
from mag_pipeline import adopted
adopted.run_dir("R2_C_D2")               # an unknown sample raises AdoptedError; there is no fallback
```

* Each row pins the sha256 of `final/manifest.json`, `final/refine_summary.tsv` and `pool/manifest.json` as they
  were after the read-tie fix of 2026-12-29, so `verify` reports any later write to them.
* Nothing was moved. `runs/salterns_all/` still holds production's 39 runs, and the builders (`rfmerge.py`,
  `tools/rf_*.sh`, `tools/refine_lane.sh`) and `novel_db.py` still read them.
* Don't relaunch refine, step 6 or pool QC in these folders until Andrew decides on the CheckM2 rescore. QC reuse
  goes by input stamps, which do not record the CheckM2 recipe, so a relaunch could mix the two recipes in one run.

## Run layout

```
runs/<run>/run.json                     inputs, input stamps, code provenance
runs/<run>/refine_state.json            loop state (phase markers; resume) and the loop's settings
runs/<run>/iter<k>/bins/<mag>.fa        contigs named <mag>|<original contig>
runs/<run>/iter<k>/{skani/,hits_mapped.json,selection.json,synth/,step1.json}
runs/<run>/iter<k>/skani/skani_calls.json   the search's calls (> 50 MAGs: skani/c000/, c001/, ...);
                                            top-level hits JSON: every record, canonical hit order
runs/<run>/iter<k>/qc/{input/,checkm2/,gunc/,qc.tsv}
runs/<run>/iter<k>/qc/<tool>/qc_input_stamp.json   the staging a finished tool ran on
runs/<run>/iter<k>/gate.json            k > 0: each proposal against its accepted version
runs/<run>/iter<k>/rejected/            proposals the gate rejected (reverted in place)
runs/<run>/iter<k>/audit/{panel.tsv,contigs_vs_panel.paf.gz,own/,contig_evidence.tsv,mag_summary.tsv,audit.json}
runs/<run>/iter<k>/refine.json          what was removed, statuses (FROZEN_QC included), stop reason
runs/<run>/final/{bins/,selection.json,manifest.json,removed_contigs.tsv,unapplied_removals.tsv,
                  trajectory.tsv,refine_summary.tsv,REPORT.md,qc/checkm1/,qc/checkm1_fixed/}
runs/<run>/recruit/  fragments/  clusters/   steps 6-9
runs/<run>/pipeline.json  logs/<stage>.log  PIPELINE_REPORT.md   the end-to-end driver's records
cache/genomes/  cache/ref_contigs/      synthetic-genome inputs and reference DNA (shared by runs)
```

* `run.json` (DESIGN 2): `input_stamps` covers every input path. A file has its sha256, size and
  mtime (size and mtime only above 500 MB). A directory has the sha256 of its top-level bin
  FASTAs and `other_files`: every other regular file at most 2 levels down, such as
  `depth/<lib>.d1000.txt` or the baseline QC's `checkm1/qa.tsv` (sha256 up to 256 MB; at most
  20,000 files, then `truncated`). `settings` stays as init wrote it; the loop's settings
  (rule, `--param`, `--gate` and `--knob` overrides, max iterations, GUNC, topk) are in
  `refine_state.json`.
* `iter<k>/step1.json` (DESIGN 2, 3): `code` (`common.code_provenance()`) and `input_stamps`:
  the bin FASTAs searched in k (a carried MAG is stamped in the iteration that searched it)
  and, when k searched any MAG, the GTDB → BV-BRC accession map and the two GTDB r226
  taxonomy files. The skani database is named in `synth/manifest.json` `_meta.db`, not hashed.
* `iter<k>/qc/` (DESIGN 5.1, 5.3): `qc_input_stamp.json` holds the staged MAG list and the
  sha256 of each staged `qc/input/<mag>.fa`. `run_qc` compares `qc/input/` with `iter<k>/bins`
  by content and reuses a tool's output only when its stamp matches the current staging; an
  output without a stamp (made before the Batch B merge, 2026-12-03 10:26 PM CST, such as the
  pilot's hand-run iteration-0 QC) only when its table holds exactly the staged MAGs and the
  staging did not change. Any other output is removed, and rerun when the tool is asked for.
  Once `iter<k>/gate.json`, `iter<k>/audit/audit.json` or `iter<k>/refine.json` exists,
  `run_qc` refuses (RuntimeError, before touching anything) any call that would restage the
  iteration: other bins content (the gate reverts a rejected proposal's FASTA after its QC),
  another `--mags` set, or a plain `qc --iter k` at k ≥ 1 (QC there ran on the proposals only).
  A call with the same staging is still served.
* `iter<k>/refine.json` (DESIGN 5.4): `statuses` lists every MAG that finished in k, the gate's
  `FROZEN_QC` included, so each MAG appears in exactly one iteration's statuses. Records
  written before the Batch B merge (2026-12-03, 10:26 PM CST) lack the `FROZEN_QC` entries
  (the four pilot runs: 2, 3, 2 and 2 MAGs).
* `final/` (DESIGN 4.3, 4.5, 5.5): the `selection.json` and `manifest.json` entries of a MAG
  whose final status is `MINORITY_ANCHOR` or `IDENTITY_CONFLICT` carry `audit_status` and the
  flag `audit_status:<status>` in `flags` (the iteration records they are copied from stay as
  they were), and `manifest.json` `_meta.code` records the code that wrote final/. A final/
  written before the Batch B merge (2026-12-03, 10:26 PM CST) has neither until
  `refine --report-only` rewrites it; that also changes the stamp of `final/selection.json`
  that recruit's summary recorded (`final_selection`). The four pilot runs' finals were
  rewritten on 2026-12-04 at 2:16 AM CST (`R2A_B_H2O`, `.combined`, `.v2.combined`) and 2:24 AM
  CST (`.v2`, by the `checkm1-fixed` stage of the production run, unit `magp-prod-v2`, whose
  last step is the same `refine.finalize`); DESIGN 5.5 lists what changed.
  `validation/recruit_holdout/standin.py` compares a stand-in's final/ with its source's both
  without the `audit_status` key and the `audit_status:` flags (`selection_equal`) and as stored (`selection_equal_raw`).

## Ground rules

* Inputs are read-only: the salterns rollout, `bvbrc_cache/`, the reassembly tree and the GPU
  campaign outputs are never written (`common.check_writable` enforces it).
* Step 1 selects one reference per MAG at present (`n = 1`, every feature `p = 1.0`); widening
  it is a knob that stays off unless asked.
* CPU only on FM (`mag_read_lca --backend cpu`); jobs above ~24 GB or long read-scale mapping
  go to poplar per the compute-placement rules.
* Python: `~/Documents/py_venv/bin/python` only. Times in logs and reports are US Central.
* Tests: `~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests`.
