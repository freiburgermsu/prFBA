"""mag_pipeline.pipeline: the end-to-end driver for one sample's run directory (steps 1-9).

    python -m mag_pipeline pipeline run --run-dir RUN [--salterns-sample S | --init KEY=VALUE ...]
                                        [--rule R] [--threads T] [--no-reads]
                                        [--until STAGE] [--only STAGE] [--redo STAGE]
                                        [--args STAGE=ARGS] [--allow-ungated-recruit]
                                        [--dry-run]
    python -m mag_pipeline pipeline status --run-dir RUN
    python -m mag_pipeline pipeline report --run-dir RUN
    python -m mag_pipeline pipeline gate-check --run-dir RUN [--stage fragments|cluster|greedy]

Stages, in order, each run as its own process `python -m mag_pipeline <stage> ...` from the prFBA
directory (so a stage sees the code on disk when it starts):

    init            only when RUN/run.json is missing (needs --salterns-sample or --init)
    refine          steps 1-5: the refinement loop, then final/ (REPORT.md, refine_summary.tsv)
    checkm1-final   CheckM1 on final/bins, the independent check
    checkm1-fixed   CheckM1 of the iteration-0 and final version under one marker set
    recruit         step 6: unbinned contigs (and, unless --no-reads, unbinned read pairs)
    recruit-qc      CheckM2 + GUNC gate of the MAGs that gained contigs; the RECRUITED rows of
                    the MAGs it reverts become GATE_REVERTED in recruit/contig_assignments.tsv
    fragments       step 7: leftover fragments >= L* get their own synthetic genomes; always
                    with --skip-reads (reads stay out of step 7 and go to step 8 unrouted,
                    DESIGN 8.3) and no --min-len-* (the floors are the length study's L*)
    cluster         step 8 to top hits (--stop-after tophits): what is left is mapped against REFDB
                    at -N 1000 -p 0.2 and each fragment's top hits are kept; k-means is retired
                    (Andrew, 2026-12-09)
    greedy          the greedy cover of those hits with the genus fold (greedy.py, taxfold's G1m/FG
                    production path), written in step 8's cluster format to greedy/ (uncalibrated)
    cluster-pool    decision 8: the greedy genomes QC'd like MAGs (pool/; --clusters-subdir greedy)
    clearinghouse   step 8's no-hits searched against the clearinghouse (clearinghouse/; the contig
                    search runs on poplar)
cluster-merge (V3, 2026-12-06) left the driver on 2026-12-11: it merges k-means clusters. Its module
and CLI stay. greedy/, pool/ and clearinghouse/ are placed beside a symlinked clusters/
(runs.place_beside_clusters).

Reads and step 7 (DESIGN 8.3, decision 2026-12-03 CST): the driver always passes fragments
--skip-reads and records why in the fragments stage record of pipeline.json ('decisions'), chosen
from the arguments of the run that starts fragments: with reads in use, they stay out of step 7
and go to step 8 unrouted; when cluster gets --no-reads through --args, they are classified in
step 6 only; with --no-reads no stage uses them. In the last two cases the flag only keeps
fragments' reads gate from refusing. fragments/summary.json 'reads' records the gate's outcome
('eligible_skipped' when a read pair could reach a floor, else 'too_short', 'no_reads' or
'no_floor').

recruit-qc's gate and steps 7-8 (2026-12-04 CST). recruit-qc reverts each MAG whose recruited
version fails its gate to the final FASTA (recruit/bins_gated) and rewrites
recruit/contig_assignments.tsv in place from its pre-gate copy: the RECRUITED rows of those MAGs
become GATE_REVERTED, which fragments and cluster do not credit, so step 7 pools them (and step 8
after it) like unbinned contigs; recruit/qc/gate.json records the sha256 of the gated table and
of the pre-gate copy (recruit.py item 6). Before fragments and before cluster the driver checks
the gate (gate_check: recruit.gate_state of <run>/recruit):
  * 'applied' (gate.json describes the current table, pre-gate copy, bins_gated/ and
    membership_gated.tsv) passes; so does a run directory without recruit/ ('no_recruit');
  * 'legacy' (a gate.json without the contig_table record, written by a recruit-qc that did not
    gate the table, e.g. R2A_B_H2O.v2 at 2:52 AM CST), 'stale' (the files changed after the
    gate) and 'incomplete' (gate outputs without gate.json: a gate run cut short after its first
    write) are refused, and the reason names the remedy (recruit.gate_state): rerun recruit-qc
    (--only recruit-qc, or --redo recruit-qc; it reuses the CheckM2 / GUNC outputs while the
    recruited FASTAs are unchanged), or, when recruit-qc would refuse the files too (e.g. a
    table rewritten after the gate, or a gated table whose pre-gate copy is lost), rerun the
    recruit contig stage, which clears the gate state, and recruit-qc after it (--redo recruit);
  * 'no_table' (recruit/ without contig_assignments.tsv) is refused: finish the recruit stage;
  * 'absent' (recruit-qc has not run on this table: e.g. --until recruit then --only fragments,
    or the recruit contig stage ran again after recruit-qc and cleared its gate) is refused
    unless --allow-ungated-recruit. That flag is how recruit-qc is skipped on purpose: fragments
    and cluster then read the ungated step-6 output (recruit/bins, every RECRUITED contig
    credited, as before the gate; fragments records 'gate absent' in its pool), and the stage
    record says so ('gate'). It never passes a legacy, stale or incomplete gate. A recruit-qc
    that fails in CheckM2 or GUNC writes no gate output, so it leaves the state it found
    ('absent' before the first gate: the flag still works);
  * before cluster, when fragments/pool.json exists, it must have been built from the current
    table (its step6_stamp sha256), else rerun fragments (--redo fragments --args
    'fragments=--redo-from pool').
The check runs when the plan is made (PlanRefused before anything is printed, like the head
subsample check below; a passing check is printed and recorded as a note), except for a stage
that recruit-qc precedes in the same plan: it is checked right before it starts, where a
refusal stops the run with exit code GATE_EXIT (4) and the run record holds 'refused'. A plan
that runs recruit but not recruit-qc before fragments or cluster is refused (recruit clears the
gate) unless --allow-ungated-recruit. Every fragments or cluster stage is checked again right
before it starts, and the passing check goes into its stage record ('gate').
`pipeline gate-check` prints the same check as JSON and exits 0, or 4 when refused; it writes
nothing.

A head subsample of the reads (--args 'recruit=--reads-max-pairs N') goes to
recruit/read_assignments.head<N>.parquet, while cluster reads the whole pool's
recruit/read_assignments.parquet and has no option to read the head table (its --max-read-pairs
draws a different, random subset of the whole pool). So the driver refuses, before anything runs
or is printed, a plan that runs cluster with reads after such a recruit stage:
  * this run's recruit stage, when recruit runs in the plan: always refused;
  * else the recruit stage pipeline.json records (a resumed run, --only cluster, --redo
    fragments): refused unless that stage is done and recruit/summary.json's whole-pool 'reads'
    section passes recruit's own check (recruit._reads_valid: read_assignments.parquet and its
    done file in place, made with the summary's db_key), as after a head pilot on a run whose
    whole pool was classified before. Then cluster clusters that whole pool, not the head
    subsample: the plan says so in a note, which the run records in pipeline.json ('notes' of
    its 'runs' entry).
It is allowed with --until fragments or earlier, or when cluster gets --no-reads (driver
--no-reads, or --args 'cluster=--no-reads' or an abbreviation cluster's argparse accepts, e.g.
--no-read) and the plan stops at cluster (--until cluster: greedy needs step 8's read-pair map, so
a plan that runs greedy after a cluster --no-reads is refused); rerunning recruit without the cap
(--only recruit, or --redo recruit) lifts it. A recruit stage counted by --adopt has no recorded
argv and is not checked.

Versions of the greedy tail (landing 2, 2026-12-16). greedy's format version 2 (cpg_pool's no-hit rules), the pool's
fold labels and clearinghouse export version 2 change what a finished greedy, cluster-pool or clearinghouse is, so
the driver no longer takes an older one as done. --adopt counts greedy only at the current versions
(greedy/summary.json 'version' == greedy.VERSIONS['format'], greedy/build/build.json 'version' ==
VERSIONS['build']); cluster-pool only when pool/manifest.json's _meta.greedy_key is greedy/summary.json's key (and
pool/greedy_fold.tsv exists); clearinghouse only at export.json export_version == clearinghouse.EXPORT_VERSION with
its route rule applied and, when it has no-hit read pairs, a summary whose reads.joint is present and not pending and
profile jsons whose databases (path and size) are today's sylph databases (clearinghouse.SYLPH_DB, SYLPH_NOVEL_DB).
A greedy recorded done on older versions, or whose greedy/summary.json holds another A1 bar than a1_bar.py's now (a
flip of one constant: greedy_a1_stale; --adopt does not count such a greedy either), is refused when the plan is made
(PlanRefused), naming the remedy, since running greedy without a sub-stage redo would stop at its stale key (exit 6):
--redo greedy --args 'greedy=--redo build' when build.json is older, else --args 'greedy=--redo format'. A
cluster-pool recorded done whose greedy_key is not greedy/summary.json's, or a clearinghouse recorded done with
export_version < 2 or whose export.json input stamps no longer describe the fragment table or pool.npz (a greedy
--redo format run by hand since), runs again. A --redo covering the stage (or --only) bypasses these checks.

Bookkeeping: RUN/pipeline.json holds, per stage, the argv, status (running / done / failed),
exit code, start and end times (US Central), wall seconds, peak RSS and log path, plus every
attempt in order; RUN/logs/<stage>.log holds the stage's output (appended across attempts). A
stage whose last attempt exited 0 is skipped on the next run; --redo STAGE reruns it and every
later stage (each stage's own resume rules still apply: refine resumes its loop, fragments and
cluster reuse their keyed intermediates); --only runs one stage. The driver stops at the first
stage that fails and exits with its code. Before a stage without its own memory guard it waits
(--wait-mem-h, default 6 h) until FM's MemAvailable covers the stage's expected peak plus
--min-free-gb (20, the FM rule; 40 before 2026-12-11); fragments and cluster guard their mapping themselves.

Run it detached, e.g.
    systemd-run --user --unit magp-pipeline-<S> -p LimitNOFILE=1048576 -p Nice=10 \\
        --working-directory=$HOME/Documents/prFBA \\
        ~/Documents/py_venv/bin/python -m mag_pipeline pipeline run --run-dir mag_pipeline/runs/<S>

Finally RUN/PIPELINE_REPORT.md: the stage table and each stage's headline numbers, with links to
the stage reports (final/REPORT.md, recruit/, fragments/, clusters/).
"""
from __future__ import annotations

import argparse
import collections
import json
import os
import re
import shlex
import subprocess
import sys
import time

from . import common as C
from . import runs as RU

PIPELINE_JSON = "pipeline.json"
REPORT = "PIPELINE_REPORT.md"
STAGES = ("refine", "checkm1-final", "checkm1-fixed", "recruit", "recruit-qc", "fragments",
          "cluster", "greedy", "cluster-pool", "clearinghouse")
#: the step-8 output cluster-pool pools and clearinghouse reads: the greedy stage's (Andrew 2026-12-11 ~5:16 PM CST:
#: "yes, incorporate the greedy stage"; clusters_v3, V3, from 2026-12-06 until then)
POOL_CLUSTERS_SUBDIR = "greedy"
# expected peak RSS (GB) for the driver's memory wait; None = the stage guards itself
EXPECT_GB = {"init": 1, "refine": 15, "checkm1-final": 16, "checkm1-fixed": 6, "recruit": 20,
             "recruit-qc": 16, "fragments": None, "cluster": None, "greedy": None, "cluster-merge": 8,
             "cluster-pool": 16,
             "clearinghouse": 24}
# files that a finished stage leaves (checked after exit 0: a missing one fails the stage)
OUTPUTS = {"init": ("run.json",),
           "refine": ("final/REPORT.md", "final/refine_summary.tsv"),
           "checkm1-final": ("final/qc/checkm1/qa.tsv",),
           "checkm1-fixed": (),
           "recruit": ("recruit/summary.json",),
           "recruit-qc": ("recruit/qc/gate.json",),
           "fragments": ("fragments/summary.json",),
           "cluster": ("clusters/work/tophits.json",),
           "greedy": ("greedy/summary.json", "greedy/mag_credit.tsv"),
           "cluster-merge": ("clusters_v3/summary.json",),
           "cluster-pool": ("pool/manifest.json", "pool/greedy_fold.tsv"),
           "clearinghouse": ("clearinghouse/summary.json",)}
TIME_BIN = "/usr/bin/time"
# why the driver passes fragments --skip-reads (recorded in the fragments stage record)
SKIP_READS_WHY = ("reads stay out of step 7 and go to step 8 unrouted (DESIGN 8.3, decision "
                  "2026-12-03 CST): routing reads in step 7 is not implemented and the sr read "
                  "path has no measured floor; fragments/summary.json 'reads' records the gate's "
                  "outcome (status 'eligible_skipped' when a read pair could reach a floor)")
SKIP_READS_WHY_NO_READS = ("--no-reads: no stage uses the reads (recruit without --reads, "
                           "cluster --no-reads); --skip-reads only keeps fragments' reads gate "
                           "from refusing when a read pair could reach a floor (DESIGN 8.3, "
                           "decision 2026-12-03 CST); fragments/summary.json 'reads' records "
                           "the gate's outcome")
SKIP_READS_WHY_CLUSTER_NO_READS = (
    "cluster --no-reads (--args): the reads are classified in step 6 only (recruit --reads) and "
    "no later stage uses them; --skip-reads only keeps fragments' reads gate from refusing when "
    "a read pair could reach a floor (DESIGN 8.3, decision 2026-12-03 CST); "
    "fragments/summary.json 'reads' records the gate's outcome")
# cluster's --no-reads and the shortest abbreviation cluster's argparse resolves to it (no other
# cluster option starts with '--no-r'; test_pipeline checks this against cluster.add_cli)
CLUSTER_NO_READS, CLUSTER_NO_READS_SHORTEST = "--no-reads", "--no-r"
#: Stages that read step 6's contig table: recruit-qc's gate is checked before each (gate_check); greedy
#: also needs step 8 built from the current step-6 and step-7 files (greedy.step8_fresh)
GATE_STAGES = ("fragments", "cluster", "greedy")
#: Exit code of a run refused when a GATE_STAGES stage was about to start (and of gate-check)
GATE_EXIT = 4


class PlanRefused(ValueError):
    """A plan the driver refuses before anything runs (the CLI exits with the message)."""


# ------------------------------------------------------------------------------ state
def _pj(run_dir):
    return os.path.join(run_dir, PIPELINE_JSON)


def load(run_dir):
    p = _pj(run_dir)
    if os.path.exists(p):
        return C.read_json(p)
    return {"run_dir": run_dir, "created": C.now_ct(), "stages": {}, "attempts": []}


def save(run_dir, st):
    st["updated"] = C.now_ct()
    C.write_json(_pj(run_dir), st)


def stage_argv(stage, a):
    """argv after `python -m mag_pipeline` for one stage (a: the parsed run arguments)."""
    rd, t = a.run_dir, str(a.threads)
    if stage == "init":
        argv = ["init", "--run-dir", rd]
        if a.salterns_sample:
            argv += ["--salterns-sample", a.salterns_sample]
        for kv in a.init or []:
            k, _, v = kv.partition("=")
            if k in ("sample", "bins-src", "bins_src"):
                argv += [f"--{k.replace('_', '-')}", v]
            else:
                argv += ["--input", kv]
    elif stage == "refine":
        argv = ["refine", "--run-dir", rd, "--rule", a.rule, "--threads", t]
    elif stage in ("checkm1-final", "checkm1-fixed", "recruit-qc"):
        argv = [stage, "--run-dir", rd, "--threads", t]
    elif stage == "recruit":
        argv = ["recruit", "--run-dir", rd, "--threads", t] + ([] if a.no_reads else ["--reads"])
    elif stage == "fragments":
        # always --skip-reads (stage_decisions); no --min-len-*: fragments takes the length
        # study's L* unless --args gives a floor
        argv = ["fragments", "--run-dir", rd, "--threads", t, "--skip-reads"]
    elif stage == "cluster":
        # step 8 stops at its top hits: k-means is retired (Andrew 2026-12-09); the greedy stage clusters
        argv = ["cluster", "--run-dir", rd, "--threads", t, "--stop-after", "tophits"] + (
            ["--no-reads"] if a.no_reads else [])
    elif stage == "greedy":
        # taxfold's greedy cover (G1m) and genus fold (FG), ported as a stage (2026-12-11); waits for memory itself
        argv = ["greedy", "--run-dir", rd, "--threads", t] + (
            ["--allow-ungated-recruit"] if getattr(a, "allow_ungated_recruit", False) else [])
    elif stage == "cluster-merge":
        # V3 (2026-12-06): merge clusters whose lead references share an ANI-85 neighbourhood
        argv = ["cluster-merge", "--run-dir", rd, "--threads", t]
    elif stage == "cluster-pool":
        # decision 8 (2026-12-05): QC the cluster genomes like MAGs, flag, pool those that pass;
        # the greedy stage's genomes since 2026-12-11 (V3-merged clusters from 2026-12-06)
        argv = ["cluster-pool", "--run-dir", rd, "--threads", t, "--clusters-subdir", POOL_CLUSTERS_SUBDIR]
    elif stage == "clearinghouse":
        # step 8's no-hits against the clearinghouse (2026-12-05): export, reads, summary on FM;
        # the contig search runs on poplar (clearinghouse/contigs/run_skani.sh), then summarize
        argv = ["clearinghouse", "local", "--run-dir", rd, "--threads", t, "--clusters-subdir",
                POOL_CLUSTERS_SUBDIR]
    else:
        raise ValueError(f"unknown stage {stage}")
    return argv + shlex.split((a.stage_args or {}).get(stage, ""))


def _abbrev_given(argv, option, shortest):
    """True when argv holds `option` or an abbreviation argparse resolves to it: a prefix of the
    option at least as long as `shortest` (the shortest prefix no other option of that stage's
    parser shares)."""
    return any(len(t) >= len(shortest) and option.startswith(t) for t in argv or ())


def cluster_reads_off(a):
    """True when this run's cluster argv carries --no-reads: the driver's --no-reads, or --args
    'cluster=--no-reads' or an abbreviation of it that cluster's argparse accepts ('--no-r' ..
    '--no-read')."""
    return _abbrev_given(stage_argv("cluster", a), CLUSTER_NO_READS, CLUSTER_NO_READS_SHORTEST)


def stage_decisions(stage, a):
    """{flag: why} for the flags the driver adds to a stage's argv by a design decision rather
    than by an option of this run; run_stage records it in the stage's pipeline.json record (and
    so in each attempt). The reason for fragments --skip-reads follows this run's arguments:
    --no-reads, else cluster's argv (cluster_reads_off), else reads go to step 8."""
    if stage == "fragments":
        if a.no_reads:
            why = SKIP_READS_WHY_NO_READS
        elif cluster_reads_off(a):
            why = SKIP_READS_WHY_CLUSTER_NO_READS
        else:
            why = SKIP_READS_WHY
        return {"--skip-reads": why}
    return {}


def _reads_cap(argv):
    """The value recruit's argparse gives --reads-max-pairs in argv: '--reads-max-pairs N',
    '--reads-max-pairs=N' or an abbreviation ('--reads-max N': any token that starts with
    '--reads-' and is a prefix of the option, '--reads' itself being another option); the last
    one wins. An int, the raw text when it is not one, or None when absent (0 = whole pool)."""
    argv, val = list(argv or ()), None
    for i, tok in enumerate(argv):
        name, eq, v = tok.partition("=")
        if name.startswith("--reads-") and "--reads-max-pairs".startswith(name):
            if not eq:
                v = argv[i + 1] if i + 1 < len(argv) else ""
            try:
                val = int(v)
            except ValueError:
                val = v
    return val


def whole_pool_reads_db(run_dir):
    """The db_key of <run>/recruit/summary.json when its whole-pool 'reads' section passes
    recruit's own check (recruit._reads_valid: made with that db_key, read_assignments.parquet
    and its done file in place, the parquet's stamp unchanged), else None; None too when
    summary.json, the section or db_key is missing or unreadable, or recruit cannot be imported.
    <run>/recruit whatever --out-dir a recruit stage had: it is the directory cluster reads."""
    out = os.path.join(run_dir, "recruit")
    try:
        summ = C.read_json(os.path.join(out, "summary.json"))
        sec, db = summ.get("reads"), summ.get("db_key")
        if not (isinstance(sec, dict) and db):
            return None
        from . import recruit as RC       # lazily: only a resumed run after a head pilot needs it
        return db if RC._reads_valid(out, "reads", sec, db) else None
    except (OSError, ValueError, TypeError, AttributeError, KeyError, ImportError):
        return None


def check_plan(st, a, steps):
    """Refuse (PlanRefused) a plan whose cluster stage would read reads after a recruit stage
    that classified only a head subsample (module docstring): recruit --reads-max-pairs N writes
    recruit/read_assignments.head<N>.parquet, cluster reads recruit/read_assignments.parquet
    and cannot read the head table. The recruit argv judged is this run's when recruit runs in
    this plan (refused), else the one pipeline.json records (an adopted stage has none: not
    checked): refused unless that stage is done and whole_pool_reads_db finds a valid whole-pool
    table, which cluster then clusters (returned as a note). Nothing is refused when cluster does
    not run or gets --no-reads (cluster_reads_off). Returns the notes (list of str) for run() to
    print and record."""
    act = dict(steps)
    if act.get("cluster") != "run" or cluster_reads_off(a):
        return []
    rerun = act.get("recruit") == "run"
    if rerun:
        rec, rargv, src = None, stage_argv("recruit", a), "this run's recruit stage"
    else:
        rec = st["stages"].get("recruit") or {}
        rargv = rec.get("argv")
        src = "the recruit stage recorded in pipeline.json (not rerun by this plan)"
    if not rargv or "--reads" not in rargv:
        return []
    n = _reads_cap(rargv)
    if n is None or n == 0:
        return []
    if rerun:
        table = "(missing, or left by another recruit run)"
    elif rec.get("status") != "done":
        table = f"(the recorded recruit stage is {rec.get('status')!r}, not done)"
    else:
        db = whole_pool_reads_db(a.run_dir)
        if db:
            return [f"{src} ran with --reads-max-pairs {n} (a head subsample, "
                    f"recruit/read_assignments.head{n}.parquet), but recruit/summary.json's "
                    "whole-pool 'reads' section passes recruit's own check "
                    "(recruit/read_assignments.parquet and its done file, made with db_key "
                    f"{str(db)[:12]}): cluster reads that table and clusters the whole pool, "
                    "not the head subsample"]
        table = ("(recruit/summary.json has no whole-pool 'reads' section that recruit's own "
                 "check accepts: the parquet and its done file, made with the summary's db_key)")
    raise PlanRefused(
        f"{src} classifies only a head subsample of the unbinned read pairs (--reads-max-pairs "
        f"{n}), written to recruit/read_assignments.head{n}.parquet, but cluster reads the whole "
        f"pool's recruit/read_assignments.parquet {table} and has no option to read the head "
        "table (its --max-read-pairs draws a different, random subset). Stop before cluster "
        "(--until fragments or earlier), cluster contigs only and stop there (--args "
        "'cluster=--no-reads' --until cluster: greedy needs read pairs), or "
        "classify the whole pool in recruit (rerun it without --reads-max-pairs: --only recruit, "
        "or --redo recruit to rerun the later stages too)")


def gate_check(run_dir, stage, *, allow_ungated=False, check_pool=None, check_step8=None):
    """Whether `stage` (fragments, cluster or greedy) may read step 6's output now (module docstring):
    {'ok', 'stage', 'state', 'reason', ...} from recruit.gate_state of <run>/recruit. 'applied'
    and 'no_recruit' pass; 'absent' passes only with allow_ungated (--allow-ungated-recruit);
    every other state is refused. With check_pool (default: stage cluster or greedy) an existing
    fragments/pool.json must also have been built from the current contig table. With check_step8
    (default: stage greedy) the step-7/8 lane must have released the run (runs.lane_release: its last
    lane line '<S>: rc=0', no 'verify: FAILED'; 'lane_hold'), then step 8 must be complete, consistent,
    built from the current step-6 and step-7 files and have mapped both contigs and read pairs
    (greedy.step8_problems). Writes nothing."""
    run_dir = os.path.abspath(run_dir)
    rec = os.path.join(run_dir, "recruit")
    out = _gate_recruit(run_dir, rec, stage, allow_ungated, check_pool)
    if out["ok"] and (stage == "greedy" if check_step8 is None else check_step8):
        from . import greedy as GR          # lazily, as recruit
        hold = RU.lane_release(run_dir)
        if hold:
            # judged before step 8: a run the lane is still in has no complete step 8, and redoing it would start a
            # second step 8 beside the lane's
            out.update(ok=False, lane_hold=hold, reason=lane_hold_reason(hold))
            return out
        probs = GR.step8_problems(run_dir)
        out["step8"] = "ok" if not probs else probs
        if probs and all(p.startswith(GR.RUNNING) for p in probs):
            out.update(ok=False, step8_running=True, reason=(
                "step 8 is not ready for the greedy stage: " + "; ".join(probs)
                + ". Wait for it to finish, then rerun greedy; do not start cluster on this run while it runs"))
        elif probs and all(p.startswith(GR.KINDS) for p in probs):
            out.update(ok=False, reason=(
                "step 8 is not ready for the greedy stage: " + "; ".join(probs)
                + ". Classify the read pairs in step 6 (recruit --reads, the whole pool) and redo step 8 with them "
                  "(cluster --redo pool without --no-reads, --stop-after tophits); a contigs-only run stops at "
                  "cluster (--until cluster)"))
        elif probs:
            out.update(ok=False, reason=(
                "step 8 is not ready for the greedy stage: " + "; ".join(probs)
                + ". Redo step 8 (cluster --redo pool, or --redo map, with --stop-after tophits) from the "
                  "current code snapshot"))
        _, orphans = GR.step8_temporaries(run_dir)
        if orphans:
            out["step8_orphans"] = orphans      # temporaries of a dead step 8: not refused; delete them by hand
    return out


def lane_hold_reason(hold):
    """The refusal of a run the step-7/8 lane has not released (runs.lane_release's reason carries the remedy)."""
    return f"{hold}. Never redo step 8 for this: the lane owns the run's steps 7 and 8"


def _gate_recruit(run_dir, rec, stage, allow_ungated, check_pool):
    if not os.path.isdir(rec):
        return {"ok": True, "stage": stage, "state": "no_recruit",
                "reason": "no recruit/: step 6 has not run in this run directory (fragments "
                          "routes without it, recorded; cluster needs its contig table)"}
    from . import recruit as RC          # lazily, as whole_pool_reads_db
    gs = RC.gate_state(rec)
    out = {"ok": gs["ok"], "stage": stage, "state": gs["state"], "reason": gs["reason"]}
    out.update({k: gs[k] for k in ("created", "accepted", "reverted", "table_sha256",
                                   "n_recruited_pregate", "n_gate_reverted") if k in gs})
    if gs["state"] == "absent":
        if allow_ungated:
            out["allowed_by"] = "--allow-ungated-recruit"
            out["reason"] = (f"gate absent, allowed by --allow-ungated-recruit: {stage} reads the "
                             "ungated step-6 output (recruit/bins; every RECRUITED row credited, "
                             "also those of MAGs recruit-qc's gate would revert)")
        else:
            out.update(ok=False, reason=(
                "recruit/qc/gate.json is missing: recruit-qc has not run on this contig table "
                "(or the recruit contig stage ran again after it and cleared its gate), so "
                f"{stage} would credit every RECRUITED contig, also those of the MAGs the gate "
                "would revert. Run recruit-qc first (pipeline run --only recruit-qc, or --redo "
                "recruit-qc), or pass --allow-ungated-recruit to use the ungated step-6 output "
                "on purpose (recorded)"))
    if not gs["ok"] and gs["state"] != "absent":
        out["reason"] = f"recruit-qc's gate is {gs['state']!r}: {gs['reason']}"
    table = os.path.join(rec, "contig_assignments.tsv")
    if out["ok"] and (stage in ("cluster", "greedy") if check_pool is None else check_pool) and \
            os.path.isfile(table):
        pj = os.path.join(run_dir, "fragments", "pool.json")
        if os.path.isfile(pj):
            try:
                pool = C.read_json(pj)
            except ValueError:
                pool = {}
            built = (((pool.get("inputs") or {}) if isinstance(pool, dict) else {})
                     .get("step6_stamp") or {}).get("sha256")
            now = gs.get("table_sha256") or C.sha256_file(table)
            out["fragments_pool_step6_sha256"] = built
            if built != now:
                out.update(ok=False, reason=(
                    f"fragments/pool.json was built from another contig table (sha256 "
                    f"{str(built)[:12]}; recruit/contig_assignments.tsv is now {now[:12]}, "
                    f"recruit-qc's gate {gs['state']!r}): {stage} would join step 7's routing "
                    "to a table step 7 did not pool from. Rerun fragments first (--redo "
                    "fragments --args 'fragments=--redo-from pool')"))
    return out


def check_gate_plan(run_dir, st, a, steps):
    """The gate checks of a plan (module docstring), before anything runs or is printed: each
    GATE_STAGES stage the plan runs is checked now (gate_check; refused: PlanRefused), unless
    recruit-qc runs before it in this plan (then it is checked when it starts). A plan that runs
    recruit but not recruit-qc before it is refused unless --allow-ungated-recruit (recruit
    clears the gate). A plan that runs greedy after a cluster stage with --no-reads is refused
    (greedy needs step 8's read-pair map), and so is a plan that runs greedy on a run the
    step-7/8 lane has not released (runs.lane_release), whatever runs before greedy. Returns
    notes (list of str) for run() to print and record."""
    allow = bool(getattr(a, "allow_ungated_recruit", False))
    runs = [s for s, act in steps if act == "run"]
    if "greedy" in runs and "cluster" in runs[:runs.index("greedy")] and cluster_reads_off(a):
        raise PlanRefused(
            "greedy runs after cluster in this plan, but cluster gets --no-reads (the driver's --no-reads or "
            "--args 'cluster=--no-reads'): greedy runs taxfold's chain unchanged, which needs step 8's read-pair "
            "map as well as its contig map. Stop at cluster (--until cluster), or drop --no-reads")
    if "greedy" in runs:
        # whatever runs before greedy: no stage of the plan changes the lane's status file or log, and a plan that
        # runs cluster on a run the lane is still in would start a second step 8 beside the lane's
        hold = RU.lane_release(run_dir)
        if hold:
            raise PlanRefused(f"greedy: {lane_hold_reason(hold)}")
    notes = []
    for stage in GATE_STAGES:
        if stage not in runs:
            continue
        before = runs[:runs.index(stage)]
        if "recruit-qc" in before:
            notes.append(f"{stage}: recruit-qc runs before it in this plan, so recruit-qc's gate "
                         f"is checked when {stage} starts")
            continue
        if "recruit" in before:
            if not allow:
                rq = (st["stages"].get("recruit-qc") or {}).get("status")
                raise PlanRefused(
                    f"recruit runs in this plan and clears recruit-qc's gate (its contig stage "
                    "writes a fresh, ungated contig table), but recruit-qc does not run after it "
                    f"(pipeline.json records it as {rq!r}), so {stage} would read the ungated "
                    "table: rerun recruit-qc as well (--redo recruit reruns every later stage), "
                    "or pass --allow-ungated-recruit (recorded)")
            notes.append(f"{stage}: recruit runs before it without recruit-qc; the ungated "
                         "step-6 output is allowed by --allow-ungated-recruit (checked when "
                         f"{stage} starts)")
            continue
        upstream = {"recruit", "recruit-qc", "fragments", "cluster"} & set(before)
        if stage == "greedy" and upstream:
            notes.append(f"greedy: {', '.join(sorted(upstream))} runs before it in this plan, so step 8 is checked "
                         "when greedy starts")
        chk = gate_check(run_dir, stage, allow_ungated=allow,
                         check_pool=stage in ("cluster", "greedy") and "fragments" not in before,
                         check_step8=stage == "greedy" and not upstream)
        if not chk["ok"]:
            raise PlanRefused(f"{stage}: {chk['reason']}")
        notes.append(f"{stage}: {chk['reason']}")
    return notes


def _outputs_exist(run_dir, stage):
    outs = OUTPUTS.get(stage, ())
    return bool(outs) and all(os.path.exists(os.path.join(run_dir, o)) for o in outs)


def _read_version(path):
    """A record's 'version' (greedy/summary.json, greedy/build/build.json), or None when the file is missing or
    unreadable."""
    try:
        rec = C.read_json(path)
    except (OSError, ValueError):
        return None
    return rec.get("version") if isinstance(rec, dict) else None


def greedy_versions(run_dir):
    """(build version, format version) of <run>/greedy's records (None: missing or unreadable)."""
    g = os.path.join(run_dir, "greedy")
    return _read_version(os.path.join(g, "build", "build.json")), _read_version(os.path.join(g, "summary.json"))


def greedy_a1(run_dir):
    """(recorded, today) A1 bars: greedy/summary.json's params.nohit_rules.a1 (its bar keys, cpg_pool.A1_KEYS; None when
    the record names none) and cpg_pool.a1_params() now (a1_bar.py's constants); None when summary.json is missing or
    unreadable."""
    from . import cpg_pool as Q
    try:
        rec = C.read_json(os.path.join(run_dir, "greedy", "summary.json"))
    except (OSError, ValueError):
        return None
    if not isinstance(rec, dict):
        return None
    now = Q.a1_params()
    a1 = ((rec.get("params") or {}).get("nohit_rules") or {}).get("a1")
    return ({k: a1.get(k) for k in now} if isinstance(a1, dict) else None), now


def greedy_a1_stale(run_dir):
    """Whether greedy/summary.json's A1 bar differs from cpg_pool.a1_params() now (an a1_bar.py constant flipped
    since the format ran; a record that names no bar counts as differing): the format must be redone. False when
    summary.json is missing or unreadable (the format sub-stage simply runs)."""
    got = greedy_a1(run_dir)
    return got is not None and got[0] != got[1]


def greedy_stale(run_dir):
    """None when greedy's records are at today's versions (greedy.VERSIONS) and A1 bar (greedy_a1_stale), or both
    records are absent (greedy runs from scratch); else the greedy sub-stage to redo: 'build' when build.json is
    missing or older (the format follows), 'format' when only summary.json is older or holds another A1 bar. A missing
    summary.json behind a current build.json is no refusal (the format sub-stage simply runs)."""
    from . import greedy as GR
    bv, fv = greedy_versions(run_dir)
    if bv is None and fv is None:
        return None
    if bv != GR.VERSIONS["build"]:
        return "build"
    if fv is not None and (fv != GR.VERSIONS["format"] or greedy_a1_stale(run_dir)):
        return "format"
    return None


def greedy_redo_hint(run_dir):
    """The greedy sub-stage a stale or missing greedy table needs: greedy_stale's, else 'format' (for the refusals of
    cluster-pool and clearinghouse, which read the table)."""
    return greedy_stale(run_dir) or "format"


def _greedy_key(run_dir):
    try:
        rec = C.read_json(os.path.join(run_dir, "greedy", "summary.json"))
    except (OSError, ValueError):
        return None
    return rec.get("key") if isinstance(rec, dict) else None


def _pool_current(run_dir):
    """pool/manifest.json pooled from POOL_CLUSTERS_SUBDIR with _meta.greedy_key == greedy/summary.json's key."""
    try:
        meta = C.read_json(os.path.join(run_dir, "pool", "manifest.json")).get("_meta") or {}
    except (OSError, ValueError, AttributeError):
        return False
    key = _greedy_key(run_dir)
    return (isinstance(meta, dict) and meta.get("clusters_subdir") == POOL_CLUSTERS_SUBDIR and key is not None
            and meta.get("greedy_key") == key)


def _profiles_current(run_dir):
    """Every read profile clearinghouse.PROFILES names has its json, made against today's sylph databases: each of
    its databases' recorded path and size equal clearinghouse.SYLPH_DB / SYLPH_NOVEL_DB on disk."""
    from . import clearinghouse as CH
    paths = {"gtdb_r232": CH.SYLPH_DB, "novel_reps": CH.SYLPH_NOVEL_DB}
    rdir = os.path.join(run_dir, "clearinghouse", "reads")
    for name, dbs in CH.PROFILES.items():
        try:
            meta = C.read_json(os.path.join(rdir, f"profile_{name}.json"))
            got = (meta.get("dbs") or {}) if isinstance(meta, dict) else {}
            for db in dbs:
                want = paths[db]
                rec = got.get(db) or {}
                if rec.get("path") != os.path.abspath(want) or rec.get("size") != os.path.getsize(want):
                    return False
        except (OSError, ValueError, KeyError, AttributeError):
            return False
    return True


def _adoptable(run_dir, stage):
    """--adopt counts a stage as done only when its outputs exist and, for greedy, its records are at today's
    versions (greedy_stale); for cluster-pool, it was pooled from POOL_CLUSTERS_SUBDIR (pool/manifest.json
    _meta.clusters_subdir; a k-means or V3 pool, or one written before the field, is pooled again, not adopted) from
    the greedy table there now (_meta.greedy_key == greedy/summary.json key); for clearinghouse, when its export.json
    is at clearinghouse.EXPORT_VERSION with the route rule applied, names POOL_CLUSTERS_SUBDIR and its input stamps
    (the cluster table and step 8's pool.npz) still describe the files (_same_file), its summary is not older than
    its export, and, when the export has no-hit reads, the summary has their profiles (the GTDB keys and reads.joint,
    neither pending) made against today's sylph databases (_profiles_current; the contig search stays a poplar
    batch, as after clearinghouse local)."""
    if not _outputs_exist(run_dir, stage):
        return False
    if stage == "greedy":
        from . import greedy as GR
        return (greedy_versions(run_dir) == (GR.VERSIONS["build"], GR.VERSIONS["format"])
                and not greedy_a1_stale(run_dir))
    if stage == "clearinghouse":
        from . import clearinghouse as CH
        ch = os.path.join(run_dir, "clearinghouse")
        try:
            ex = C.read_json(os.path.join(ch, "export.json"))
        except (OSError, ValueError):
            return False
        if not isinstance(ex, dict) or ex.get("clusters_subdir") != POOL_CLUSTERS_SUBDIR:
            return False
        if ex.get("export_version") != CH.EXPORT_VERSION or not (ex.get("rule") or {}).get("route_column"):
            return False
        if not _export_inputs_current(run_dir, ex):
            return False
        try:
            if os.stat(os.path.join(ch, "summary.json")).st_mtime < os.stat(os.path.join(ch, "export.json")).st_mtime:
                return False
            summ = C.read_json(os.path.join(ch, "summary.json"))
        except (OSError, ValueError):
            return False
        # clearinghouse local profiles the no-hit reads; an export summarized without those profiles is not its output
        reads = summ.get("reads") if isinstance(summ, dict) else None
        if not (ex.get("read_pairs") or {}).get("n"):
            return True
        if not isinstance(reads, dict) or reads.get("pending"):
            return False
        joint = reads.get("joint")
        if not isinstance(joint, dict) or joint.get("pending"):
            return False
        return _profiles_current(run_dir)
    if stage == "cluster-pool":
        return _pool_current(run_dir)
    return True


def _export_inputs_current(run_dir, ex):
    """Whether export.json's input stamps (its <clusters_subdir>/fragment_clusters.parquet and step 8's pool.npz) are
    both there and still describe the files (_same_file): a greedy --redo format run by hand since the export (an A1
    flip) changes the table under a clearinghouse recorded done."""
    sub = ex.get("clusters_subdir") or "clusters"
    inputs = ex.get("inputs") or {}
    want = (f"{sub}/fragment_clusters.parquet", "clusters/work/pool.npz")
    return not (set(want) - set(inputs)) and all(_same_file(os.path.join(run_dir, p), inputs[p]) for p in want)


def _same_file(path, rec):
    """Whether a common.file_stamp record still describes path: the same size, and the same mtime_ns or sha256."""
    if not isinstance(rec, dict) or not os.path.isfile(path):
        return False
    st = os.stat(path)
    if st.st_size != rec.get("size"):
        return False
    return st.st_mtime_ns == rec.get("mtime_ns") or C.sha256_file(path) == rec.get("sha256")


def _done_but_stale(run_dir, stage):
    """For a stage pipeline.json records done: 'run' when its outputs are older than today's versions or inputs and
    the stage simply runs again (a cluster-pool not made from greedy/summary.json's key; a clearinghouse export before
    version 2, or whose input stamps no longer describe the fragment table or pool.npz), PlanRefused for a greedy on
    older versions or another A1 bar (running it without a sub-stage redo stops at its stale key, exit 6), else
    None."""
    if stage == "greedy":
        sub = greedy_stale(run_dir)
        if sub:
            bv, fv = greedy_versions(run_dir)
            from . import greedy as GR
            if (bv, fv) == (GR.VERSIONS["build"], GR.VERSIONS["format"]):
                got, now = greedy_a1(run_dir)
                raise PlanRefused(
                    f"greedy is recorded done, but greedy/summary.json's A1 bar {got} is not today's {now} "
                    f"(a1_bar.py): rerun it with --redo greedy --args 'greedy=--redo {sub}' (cluster-pool and "
                    "clearinghouse rerun after it)")
            raise PlanRefused(
                f"greedy is recorded done, but greedy/ is at build version {bv} and format version {fv} (today "
                f"{GR.VERSIONS['build']} and {GR.VERSIONS['format']}): rerun it with --redo greedy --args "
                f"'greedy=--redo {sub}' (cluster-pool and clearinghouse rerun after it)")
    elif stage == "cluster-pool":
        if not _pool_current(run_dir):
            return "run"
    elif stage == "clearinghouse":
        from . import clearinghouse as CH
        try:
            ex = C.read_json(os.path.join(run_dir, "clearinghouse", "export.json"))
        except (OSError, ValueError):
            return "run"
        if not isinstance(ex, dict) or (ex.get("export_version") or 1) < CH.EXPORT_VERSION:
            return "run"
        if not _export_inputs_current(run_dir, ex):
            return "run"
    return None


def plan(run_dir, st, a):
    """[(stage, action)] with action 'run', 'skip (done)' or, with --adopt, 'skip (adopted)'
    for a stage pipeline.json has no record of but whose outputs exist (run outside the driver;
    _adoptable), and only while no earlier stage of this plan runs: once one runs, every later stage
    without a record runs too, as --redo does; init first when run.json is missing. A stage recorded
    done is checked against today's versions (_done_but_stale): greedy on older versions is refused
    (PlanRefused naming the sub-stage redo), cluster-pool and clearinghouse made from older outputs run.
    A --redo covering the stage skips the checks."""
    stages = list(STAGES)
    if not os.path.exists(os.path.join(run_dir, "run.json")):
        if not (a.salterns_sample or a.init):
            raise ValueError(f"{run_dir}/run.json is missing: give --salterns-sample or --init")
        stages = ["init"] + stages
    if a.only:
        return [(a.only, "run")]
    if a.until:
        stages = stages[:stages.index(a.until) + 1]
    redo_from = stages.index(a.redo) if a.redo in stages else None
    out, started = [], False
    for i, s in enumerate(stages):
        rec = st["stages"].get(s)
        if redo_from is not None and i >= redo_from:
            out.append((s, "run"))
        elif (rec or {}).get("status") == "done":
            out.append((s, _done_but_stale(run_dir, s) or "skip (done)"))
        elif rec is None and getattr(a, "adopt", False) and not started and _adoptable(run_dir, s):
            out.append((s, "skip (adopted)"))
        else:
            out.append((s, "run"))
        started = started or out[-1][1] == "run"
    return out


# ----------------------------------------------------------------------------- memory
def mem_available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    return float("inf")


def wait_for_memory(stage, need_gb, min_free_gb, max_wait_h, poll_s=60):
    """Block until MemAvailable >= need + min_free + the lane's step-8 reserve (runs.lane_state, re-read at each
    poll; 0 unless the lane is in step 8), or raise after max_wait_h."""
    if need_gb is None:
        return mem_available_gb()
    t0, last_log = time.time(), 0.0
    while True:
        lane = RU.lane_state()
        reserve = lane["reserve_gb"]
        why = f" + {reserve:.0f} lane reserve for {lane['lane_run']} ({lane['status']})" if reserve else ""
        want = need_gb + min_free_gb + reserve
        avail = mem_available_gb()
        if avail >= want:
            return avail
        waited = time.time() - t0
        if waited > max_wait_h * 3600:
            raise RuntimeError(f"{stage}: MemAvailable stayed below {want:.0f} GB "
                               f"({need_gb} expected + {min_free_gb} kept free{why}) for "
                               f"{max_wait_h} h; last {avail:.0f} GB")
        if time.time() - last_log >= 600:
            C.log(f"{stage}: waiting for memory ({avail:.0f} GB available, need {want:.0f}{why})",
                  "pipeline")
            last_log = time.time()
        time.sleep(poll_s)


# ------------------------------------------------------------------------------- spawn
_RSS = re.compile(r"Maximum resident set size \(kbytes\): (\d+)")


def _spawn(cmd, log_path, cwd):
    """Run cmd with stdout+stderr appended to log_path; returns (exit code, peak RSS GB or
    None). Under /usr/bin/time -v when present (its report lands at the end of the log)."""
    use_time = os.path.exists(TIME_BIN)
    full = ([TIME_BIN, "-v"] if use_time else []) + cmd
    with open(log_path, "a") as fh:
        fh.write(f"\n[pipeline {C.now_ct()}] $ {' '.join(shlex.quote(x) for x in full)}\n")
        fh.flush()
        rc = subprocess.run(full, stdout=fh, stderr=subprocess.STDOUT, cwd=cwd).returncode
    rss = None
    if use_time:
        with open(log_path, "rb") as fh:
            fh.seek(max(0, os.path.getsize(log_path) - 8192))
            m = _RSS.findall(fh.read().decode(errors="replace"))
        if m:
            rss = round(int(m[-1]) / 1048576, 2)
    return rc, rss


def run_stage(run_dir, st, stage, argv, decisions=None, gate=None):
    """Run one stage and record it; decisions ({flag: why}, stage_decisions) and the passing gate
    check (gate_check, for fragments and cluster) go into the stage record and its attempt."""
    logs = os.path.join(run_dir, "logs")
    log_path = os.path.join(logs, f"{stage}.log")
    C.check_writable(log_path, in_place=True)      # _spawn appends to it; checked before logs/
    os.makedirs(logs, exist_ok=True)
    cmd = [sys.executable, "-m", "mag_pipeline", *argv]
    rec = {"argv": argv, "status": "running", "started": C.now_ct(), "log": log_path,
           "exit": None, "finished": None, "wall_s": None, "max_rss_gb": None}
    if decisions:
        rec["decisions"] = dict(decisions)
    if gate:
        rec["gate"] = dict(gate)
    st["stages"][stage] = rec
    save(run_dir, st)
    C.log(f"{stage}: start ({' '.join(argv)})", "pipeline")
    t0 = time.time()
    rc, rss = _spawn(cmd, log_path, C.PRFBA)
    missing = [o for o in OUTPUTS.get(stage, ()) if not os.path.exists(os.path.join(run_dir, o))]
    rec.update(exit=rc, finished=C.now_ct(), wall_s=round(time.time() - t0, 1), max_rss_gb=rss)
    if rc == 0 and missing:
        rec["status"], rec["missing_outputs"] = "failed", missing
    else:
        rec["status"] = "done" if rc == 0 else "failed"
    st["attempts"].append(dict(rec, stage=stage))
    save(run_dir, st)
    C.log(f"{stage}: {rec['status']} (exit {rc}, {rec['wall_s']:.0f} s, peak "
          f"{rss if rss is not None else '?'} GB)"
          + (f"; missing outputs {missing}" if rec.get("missing_outputs") else ""), "pipeline")
    return rec


def run(a):
    run_dir = os.path.abspath(a.run_dir)
    a.run_dir = run_dir
    C.check_writable(_pj(run_dir))
    st = load(run_dir)
    steps = plan(run_dir, st, a)
    notes = check_plan(st, a, steps)          # PlanRefused before anything is printed or written
    notes += check_gate_plan(run_dir, st, a, steps)               # the same for recruit-qc's gate
    for s, action in steps:
        print(f"{s:15s} {action:12s} {' '.join(stage_argv(s, a)) if action == 'run' else ''}")
    for note in notes:
        print(f"note: {note}")
    if a.dry_run:
        return 0
    os.makedirs(run_dir, exist_ok=True)
    run_rec = {"started": C.now_ct(), "argv": sys.argv[1:], "plan": steps,
               "code": C.code_provenance()}
    if notes:
        run_rec["notes"] = notes
    st.setdefault("runs", []).append(run_rec)
    for s, action in steps:
        if action == "skip (adopted)":
            st["stages"][s] = {"status": "done", "adopted": C.now_ct(), "argv": None,
                               "exit": None, "log": os.path.join(run_dir, "logs", f"{s}.log")}
    save(run_dir, st)
    rc = 0
    allow = bool(getattr(a, "allow_ungated_recruit", False))
    for s, action in steps:
        if action != "run":
            continue
        avail = wait_for_memory(s, EXPECT_GB.get(s), a.min_free_gb, a.wait_mem_h)
        C.log(f"{s}: {avail:.0f} GB available", "pipeline")
        gate = gate_check(run_dir, s, allow_ungated=allow) if s in GATE_STAGES else None
        if gate is not None and not gate["ok"]:
            msg = f"{s} refused before it started: {gate['reason']}"
            C.log(msg, "pipeline")
            print(f"refused: {msg}")
            run_rec["refused"] = {"stage": s, "at": C.now_ct(), "gate": gate}
            save(run_dir, st)
            rc = GATE_EXIT
            break
        rec = run_stage(run_dir, st, s, stage_argv(s, a), stage_decisions(s, a), gate=gate)
        if rec["status"] != "done":
            rc = rec["exit"] or 1
            break
    write_report(run_dir, st)
    return rc


# ------------------------------------------------------------------------------ report
def _scalars(d, limit=30):
    """[(key, value)] of a JSON object's top-level scalars (numbers, strings, booleans)."""
    out = []
    for k, v in (d or {}).items():
        if isinstance(v, (int, float, str, bool)) or v is None:
            out.append((k, v))
        if len(out) >= limit:
            break
    return out


def _refine_headline(run_dir):
    p = os.path.join(run_dir, "final", "refine_summary.tsv")
    if not os.path.exists(p):
        return []
    rows = C.read_tsv(p)

    def n(key):
        return sum(1 for r in rows if str(r.get(key)) in ("1", "True", "true"))
    status = collections.Counter(r["status"] for r in rows)
    bp_rm = sum(int(float(r["bp_removed"] or 0)) for r in rows)
    return [f"{len(rows)} MAGs; KEEP {n('keep_0')} -> {n('keep_final')}, HQ {n('hq_0')} -> "
            f"{n('hq_final')}; {bp_rm / 1e6:.2f} Mbp removed; statuses "
            + ", ".join(f"{k} {v}" for k, v in sorted(status.items())) + "."]


def write_report(run_dir, st=None):
    st = st or load(run_dir)
    L = [f"# Pipeline report: {os.path.basename(run_dir)}", "",
         f"Run directory `{run_dir}`; written {C.now_ct()}.", "",
         "| stage | status | exit | started | wall | peak RSS | log |", "|---|---|---|---|---|---|---|"]
    for s in ("init",) + STAGES:
        r = st["stages"].get(s)
        if not r:
            if s != "init":
                L.append(f"| {s} | not run | | | | | |")
            continue
        wall = f"{r['wall_s'] / 60:.1f} min" if r.get("wall_s") is not None else ""
        rss = f"{r['max_rss_gb']} GB" if r.get("max_rss_gb") is not None else ""
        L.append(f"| {s} | {r['status']} | {r.get('exit') if r.get('exit') is not None else ''} | "
                 f"{r.get('started') or ''} | {wall} | {rss} | "
                 f"`{os.path.relpath(r['log'], run_dir)}` |")
    sections = [
        ("Steps 1-5: refinement (`final/REPORT.md`)", _refine_headline(run_dir), None),
        ("Step 6: recruitment (`recruit/summary.json`)", None, "recruit/summary.json"),
        ("Step 6: recruitment gate (`recruit/qc/gate.json`)", None, "recruit/qc/gate.json"),
        ("Step 7: fragments (`fragments/summary.json`)", None, "fragments/summary.json"),
        ("Step 8: top hits (`clusters/work/tophits.json`)", None, "clusters/work/tophits.json"),
        ("Greedy cover and genus fold (`greedy/summary.json`)", None, "greedy/summary.json"),
        ("Pool: cluster genomes QC'd as MAGs (`pool/manifest.json`)", None, "pool/manifest.json"),
        ("Clearinghouse: step 8's no-hits (`clearinghouse/summary.json`)", None,
         "clearinghouse/summary.json"),
    ]
    for title, lines, js in sections:
        L += ["", f"## {title}", ""]
        if lines is not None:
            L += lines or ["(not yet written)"]
            continue
        p = os.path.join(run_dir, js)
        if not os.path.exists(p):
            L.append("(not yet written)")
            continue
        kv = _scalars(C.read_json(p))
        L += [f"* `{k}`: {v}" for k, v in kv] or ["(no top-level numbers; see the file)"]
    with C.atomic_open(os.path.join(run_dir, REPORT)) as fh:
        fh.write("\n".join(L) + "\n")
    return os.path.join(run_dir, REPORT)


def status(a):
    run_dir = os.path.abspath(a.run_dir)
    st = load(run_dir)
    for s in ("init",) + STAGES:
        r = st["stages"].get(s)
        if r:
            print(f"{s:15s} {r['status']:8s} exit {r.get('exit')}  started {r.get('started')}  "
                  f"wall {r.get('wall_s')} s  peak {r.get('max_rss_gb')} GB")
        elif s != "init":
            print(f"{s:15s} not run")
    return 0


# --------------------------------------------------------------------------------- CLI
def _stage_args(items):
    out = {}
    for t in items or []:
        k, sep, v = t.partition("=")
        if not sep or k not in ("init",) + STAGES:
            raise argparse.ArgumentTypeError(f"--args takes STAGE=ARGS with STAGE in "
                                             f"{', '.join(STAGES)}: {t}")
        out[k] = (out.get(k, "") + " " + v).strip()
    return out


def add_cli(sub):
    from . import contig_audit as A
    p = sub.add_parser("pipeline", help="end-to-end driver: refine -> CheckM1 -> recruit -> "
                                        "fragments -> cluster, with bookkeeping")
    ps = p.add_subparsers(dest="pipeline_cmd", required=True)
    r = ps.add_parser("run", help="run the stages that are not done yet")
    r.add_argument("--run-dir", required=True)
    r.add_argument("--salterns-sample", help="init from the local salterns rollout (new run)")
    r.add_argument("--init", action="append", metavar="KEY=VALUE",
                   help="init input (sample=..., bins-src=..., or an --input KEY=PATH); repeatable")
    r.add_argument("--rule", choices=sorted(A.RULES), default=A.DEFAULT_RULE)
    r.add_argument("--threads", type=int, default=8)
    r.add_argument("--no-reads", action="store_true",
                   help="contigs only: recruit without --reads, cluster --no-reads (fragments "
                        "gets --skip-reads either way: DESIGN 8.3); greedy needs read pairs, so "
                        "a plan with --no-reads stops at cluster (--until cluster)")
    r.add_argument("--until", choices=STAGES)
    r.add_argument("--only", choices=("init",) + STAGES)
    r.add_argument("--redo", choices=STAGES, help="rerun this stage and every later one")
    r.add_argument("--args", dest="stage_args_raw", action="append", metavar="STAGE=ARGS",
                   help="extra arguments for one stage, e.g. --args 'cluster=--no-build' "
                        "(repeatable). 'recruit=--reads-max-pairs N' (a head subsample in "
                        "read_assignments.head<N>.parquet) is refused when cluster would then "
                        "run with reads (a later plan that does not rerun recruit is allowed "
                        "only while recruit's whole-pool table is valid; module docstring): "
                        "add --until fragments (or earlier), or 'cluster=--no-reads' with "
                        "--until cluster")
    r.add_argument("--min-free-gb", type=float, default=20.0)
    r.add_argument("--wait-mem-h", type=float, default=6.0)
    r.add_argument("--adopt", action="store_true",
                   help="count a stage with no record but with its outputs present as done "
                        "(stages run by hand before the driver)")
    r.add_argument("--allow-ungated-recruit", action="store_true",
                   help="let fragments and cluster read step 6's output when recruit-qc has not "
                        "run on it (no recruit/qc/gate.json: every RECRUITED contig credited; "
                        "recorded). Never passes a legacy, stale or incomplete gate")
    r.add_argument("--dry-run", action="store_true", help="print the plan only")

    def _run(a):
        a.stage_args = _stage_args(a.stage_args_raw)
        if a.only and a.until:
            raise SystemExit("--only and --until exclude each other")
        try:
            rc = run(a)
        except PlanRefused as exc:
            raise SystemExit(f"pipeline run refused: {exc}")
        sys.exit(rc)
    r.set_defaults(fn=_run)
    s = ps.add_parser("status", help="print pipeline.json's stage table")
    s.add_argument("--run-dir", required=True)
    s.set_defaults(fn=status)
    w = ps.add_parser("report", help="rewrite PIPELINE_REPORT.md")
    w.add_argument("--run-dir", required=True)
    w.set_defaults(fn=lambda a: print(write_report(os.path.abspath(a.run_dir))))
    g = ps.add_parser("gate-check", help="check recruit-qc's gate as the driver does before "
                                         "fragments / cluster / greedy; print JSON, exit 4 when refused "
                                         "(writes nothing)")
    g.add_argument("--run-dir", required=True)
    g.add_argument("--stage", choices=GATE_STAGES, default="fragments")
    g.add_argument("--allow-ungated-recruit", action="store_true")

    def _gate_check(a):
        chk = gate_check(a.run_dir, a.stage, allow_ungated=a.allow_ungated_recruit)
        print(json.dumps(chk, indent=1))
        sys.exit(0 if chk["ok"] else GATE_EXIT)
    g.set_defaults(fn=_gate_check)
