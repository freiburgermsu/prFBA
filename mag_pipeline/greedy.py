"""mag_pipeline.greedy: the greedy cover and genus fold of step 8's top hits, as a pipeline stage.

Andrew retired step 8's k-means on 2026-12-09 ("Greedy cover REPLACES step 8's k-means") and approved this stage on
2026-12-11 ~5:16 PM CST ("yes, incorporate the greedy stage"). It ports, behaviour unchanged, the taxfold session's
per-sample production chain (_cpg_prod/run_chain.sh): cpg_prod targets, map-mags and hits, cpg_algos G1m with the FG
genus fold, and cpg_pool's step-8 cluster format. The plan, its review and the parity record are in
analysis/greedy_stage/ (PLAN.md).

    python -m mag_pipeline greedy --run-dir R [--threads 8] [--redo targets|map|hits|build|format]
                                  [--stop-after targets|map|hits|build] [--wait-mem-h 12] [--no-mem-guard]

Sub-stages, each with a record and a content key (never a path), skipped when finished with the same key:

    targets  greedy/stage/targets.json  mag_targets.fa/.json: the final MAGs and their selected step-1 refs
    map      greedy/stage/map.json      mags_contigs.paf.gz, mags_reads.paf.gz: step 8's queries on those targets,
                                        with step 8's presets and flags
    hits     greedy/stage/hits.json     hits.npz (cpg_assign.build_hits) and C0, the agreement of the step-8 and
                                        MAG-target alignments; C0 < 0.99 refuses before the build
    build    greedy/build/build.json    cpg_algos G1m (--prod --half all, uninformative ignore, censor_n 1000,
                                        stop_tol 0.001: amendment 11, version 2)
    format   greedy/summary.json        clusters.tsv, fragment_clusters.parquet, synth/manifest.json, greedy_map.tsv:
                                        step 8's cluster format, read by cluster-pool and clearinghouse
                                        (--clusters-subdir greedy); version 2 adds the no-hit rules (cpg_pool:
                                        B1, the nohit_route column, A1 from stage/hits.npz) and their outputs
                                        mag_credit.tsv and a1_fragments.parquet; version 3 A1's QC gate and move
                                        (final/refine_summary.tsv) and b1_fragments.parquet

A key covers the sub-stage's input files (sha256 under 64 MB, size and mtime_ns above), step 8's stored
fingerprints, the parameters and cluster constants it uses (by value), source stamps of the few step-8 functions it
calls, and VERSIONS[sub-stage], which is bumped when that sub-stage's output would change. Whole-file hashes of the
modules are recorded, not keyed: a code change under an unchanged version is logged, not refused. A changed key
raises StaleStage naming --redo <sub-stage>; --redo X removes X and every later sub-stage.

Each body runs taxfold's own entry point (cpg_prod.cmd_targets, cmd_map_mags, cmd_hits; cpg_algos.main; cpg_pool.
write_cluster_format) into a temporary inside greedy/ and publishes its outputs; the record is written last. On the
test toy and on R2_C_D2 (PLAN Verification 2, 2026-12-15: every output, and downstream cluster-pool and clearinghouse
export) the outputs equal the chain's (analysis/greedy_stage/PLAN.md). Format version 2 (2026-12-16) writes the
no-hit rules, which the chain's `cpg_pool shadow` writes only with --nohit-rules --hits (its default stays version 1);
on the toy the two are equal with those flags (tests/test_greedy.py).

Before anything runs, as the driver's gate checks them (pipeline.gate_check): recruit-qc's gate, fragments' step-6
stamp, the step-7/8 lane's release of the run (runs.lane_release, taxfold's chain rule: its last lane line
'<S>: rc=0' and no 'verify: FAILED' in its lane log) and step 8 (step8_problems: complete, consistent with its own
records and files, at the current flags, built from the current step-6 and step-7 files, and with both contigs and
read pairs mapped, which the chain reads); then REFDB's lineage table, which the build reads. Each refusal has its own
exit code: 4 for recruit-qc's gate or fragments' pool (pipeline.GATE_EXIT), 5 for step 8, 6 for a stale sub-stage, 7
for C0, 8 for memory, 9 when another greedy stage holds the run's lock (greedy/.lock), 10 while step 8 is running
(wait, then rerun; never redo step 8 meanwhile), 11 while the lane holds the run (the reason names the remedy for
the lane's state; the driver also refuses it at plan time), 12 when the lineage table is missing (set MAGP_CACHE;
checked before greedy/ is made or a --redo removes anything). Refusals 4, 5, 9, 10, 11 and 12, and 6
raised before a body runs, write nothing. C0 (7), memory (8) and a build whose inputs changed while it waited or ran
(6) come after targets, map and hits have finished: those keep their outputs and records (a rerun resumes from them),
and nothing of the build is published. Step 8 counts as running while a temporary of a live writer is in
clusters/work or a 'mag_pipeline cluster' process has the same clusters/ (its split index may be elsewhere); a
temporary whose writer is dead is an orphan and is ignored.

greedy/ is placed beside a symlinked clusters/ (runs.place_beside_clusters); every temporary is inside it.
CPU only: minimap2 must stay on step 8's alignment-score scale, and the build is single-thread sparse work.
"""
from __future__ import annotations

import contextlib
import hashlib
import inspect
import json
import os
import re
import shutil
import sys
import time
import zipfile

from . import common as C
from . import runs as RU

STAGE = "greedy"
SUBSTAGES = ("targets", "map", "hits", "build", "format")
#: bump a sub-stage's version when its output would change (tests/test_greedy.py holds golden digests per version)
# format 3 (2026-12-20): A1's QC gate (route residual_mag_failed_qc, input final/refine_summary.tsv, new columns), the
# move to the best passing MAG, a read pair's c > 0 at any coverage floor (Andrew 2026-12-20 9:37, 9:39 and 10:01 PM
# CST) and B1's per-fragment record b1_fragments.parquet
VERSIONS = {"targets": 1, "map": 1, "hits": 1, "build": 2, "format": 3}
BIG_FILE = 64 * 1024 * 1024          # stamped by size and mtime_ns at or above this; sha256 below
# C0's threshold is cpg_prod.C0_MIN (0.99, the chain owner's rule: C0 "must read passed True"): c0_check, the hits key
# and the build's refusal all read it there
# memory of the build (GiB): max(base + per_M x fragments / 1e6, floor). Points: 8.39 at 12.15 M (R2_C_D2, -p 0.2,
# 32.5 M hit rows); 12.68 at 28.12 M (SF2_A_H2O, -p 0.5 hits, 33.0 M hit rows). The floor (12.7 + 2) covers hit-row
# growth until SF2's -p 0.2 build is measured.
MEM_BASE_GIB, MEM_PER_M_GIB, MEM_FLOOR_GIB = 6.0, 0.35, 14.7
MEM_POLL_S = 300
WAIT_MEM_H = 12.0
TMP_PREFIX = ".tmp-"
LOCK_NAME = ".lock"                  # flock held by a running stage (not a temporary: never swept)
# exit codes: 4 is pipeline.GATE_EXIT (recruit-qc's gate or fragments' pool refused)
EXIT_GATE, EXIT_STEP8, EXIT_STALE, EXIT_C0, EXIT_MEM, EXIT_BUSY, EXIT_STEP8_RUNNING = 4, 5, 6, 7, 8, 9, 10
EXIT_LANE, EXIT_INPUT = 11, 12
REDO_MARK = ".redo"                  # a --redo whose removal has not finished (resumed by the next run)


class StaleStage(RuntimeError):
    """A finished sub-stage's key no longer matches its inputs."""


class GateRefused(RuntimeError):
    """recruit-qc's gate (or fragments' pool) refuses the stage, as pipeline.gate_check refuses fragments and
    cluster; fix step 6 or 7, not step 8."""


class Step8Mismatch(RuntimeError):
    """Step 8 is incomplete, inconsistent or stale for this stage (redo step 8, not this stage)."""


class Step8Running(Step8Mismatch):
    """Step 8 is running on this run's clusters/: wait for it, then rerun greedy (never redo step 8 meanwhile)."""


class SourceChanged(StaleStage):
    """A keyed function's source on disk is not the code this process loaded (its module was edited since the
    import): rerun greedy; nothing needs redoing."""


class LaneHold(RuntimeError):
    """The step-7/8 lane has not released the run (runs.lane_release, whose reason names the remedy for the lane's
    state); never redo step 8 for it."""


class MissingInput(RuntimeError):
    """An input outside the run is missing: REFDB's lineage table, which the build's genus fold reads (MAGP_CACHE)."""


class C0Refused(RuntimeError):
    """The step-8 and MAG-target alignments disagree (C0 below cpg_prod.C0_MIN)."""


class MemoryRefused(RuntimeError):
    """MemAvailable stayed below the need for --wait-mem-h."""


class Busy(RuntimeError):
    """Another greedy stage holds this run's lock."""


# ------------------------------------------------------------------------------------------------ stamps and keys
def stamp(path):
    """Content stamp of a file, never its path: {'sha256', 'size'} below BIG_FILE, {'size', 'mtime_ns'} at or above
    (rsync -a, which the hot-room mover uses, keeps both); None when the file is missing."""
    try:
        st = os.stat(path)
    except FileNotFoundError:
        return None
    if st.st_size >= BIG_FILE:
        return {"size": st.st_size, "mtime_ns": st.st_mtime_ns}
    return {"sha256": C.sha256_file(path), "size": st.st_size}


def loaded_source(f):
    """inspect.getsource of f, checked to be f's own block. f is unwrapped first (inspect.unwrap follows
    functools.wraps' __wrapped__, so a wraps-decorator's wrapper is not what is keyed; step8_stamps refuses a keyed
    function behind a wrapper without wraps). inspect reads the file on disk at the loaded line numbers, so a module
    edited since the import (lines inserted or removed above f) would give another function's text: the block must
    parse to f's def (decorators allowed; an indented block, a method or a nested def, is parsed under 'if 1:', so a
    line continued at column 0 parses as it does in the file) and reach the last line f's code has (SourceChanged
    otherwise). An edit inside f that moves no line is not seen; step8_stamps keeps that window to the moments
    between the import and the start of a run. (The bytecode cannot be compared: a .pyc's differs from a fresh
    compile of the same text.)"""
    import ast
    f = inspect.unwrap(f)
    src = inspect.getsource(f)
    code = f.__code__
    indented = src[:1].isspace()
    try:
        tree = ast.parse("if 1:\n" + src if indented else src)
        body = tree.body[0].body if indented else tree.body
        node = body[0] if len(tree.body) == 1 and len(body) == 1 else None
    except (SyntaxError, AttributeError):
        node = None
    last = max((ln for _, _, ln in code.co_lines() if ln is not None), default=code.co_firstlineno)
    if not (isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == code.co_name
            and last <= code.co_firstlineno + node.end_lineno - indented - 1):
        raise SourceChanged(f"{f.__module__}.{f.__qualname__}: the source on disk ({code.co_filename}) is not the code "
                            "this process loaded (edited since the import?): rerun greedy; nothing needs redoing")
    return src

def source_stamp(*funcs):
    """sha256 of the source of each function, in order (loaded_source): keys the few step-8 functions the stage calls
    without keying the whole of cluster.py, which is edited often for other reasons."""
    h = hashlib.sha256()
    for f in funcs:
        h.update(f"{f.__module__}.{f.__qualname__}\n".encode())
        h.update(loaded_source(f).encode())
    return h.hexdigest()


def step8_stamps():
    """The source stamps the hits and build keys hold, computed once per run (_run_locked) right after the imports,
    so a cluster.py edited during a run cannot change a key half-way: {'step8_source', 'tier_of'}."""
    from . import cluster as K

    def keyed(name):
        f = getattr(K, name)
        inner = inspect.unwrap(f)
        if getattr(inner, "__qualname__", "").rsplit(".", 1)[-1] != name:      # a wrapper's own name (inner, wrapper)
            raise RuntimeError(f"cluster.{name} is a wrapper ({getattr(inner, '__module__', '?')}."
                               f"{getattr(inner, '__qualname__', '?')}) that is not functools.wraps of the step-8 code: "
                               "its stamp would key the wrapper, not cluster's code (decorate it with functools.wraps)")
        return f
    return {"step8_source": source_stamp(*map(keyed, ("_paf_block", "iter_paf_runs", "genome_hits", "merge_mates"))),
            "tier_of": source_stamp(keyed("tier_of"))}


def key_of(*parts):
    """sha256 (first 16 hex) of the canonical JSON of the parts."""
    return hashlib.sha256(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()[:16]


def _json(path):
    try:
        return C.read_json(path)
    except (OSError, ValueError):
        return None


def npz_len(path, key):
    """Length of one array in an .npz from its header, without loading the array."""
    import numpy as np
    fmt = np.lib.format
    with zipfile.ZipFile(path) as z, z.open(f"{key}.npy") as fh:
        version = fmt.read_magic(fh)
        read = fmt.read_array_header_1_0 if version == (1, 0) else fmt.read_array_header_2_0
        shape = read(fh)[0]
    return int(shape[0]) if shape else 1


def nfrag(run_dir):
    """Step 8's fragments: contigs plus read pairs in clusters/work/pool.npz (setup_prod's 'fragments')."""
    p = os.path.join(run_dir, "clusters", "work", "pool.npz")
    with zipfile.ZipFile(p) as z:
        names = z.namelist()
    return npz_len(p, "contig_names") + (npz_len(p, "read_ordinal") if "read_ordinal.npy" in names else 0)


def need_gib(n_fragments):
    return max(MEM_BASE_GIB + MEM_PER_M_GIB * n_fragments / 1e6, MEM_FLOOR_GIB)


# ----------------------------------------------------------------------------------------------- step-8 checks
_CMD = re.compile(r"\[M::main\] CMD: (.*)$")
# (map.json result key, map.json params key, PAF, queries, pool.npz array that counts the kind's queries)
_STEP8_KINDS = (("contigs", "contig", "contigs.paf.gz", "queries_contigs.fa", "contig_names"),
                ("reads", "reads", "reads.paf.gz", "queries_reads.fa.gz", "read_ordinal"))
# step-8 temporaries: '<file>.tmp.<pid>' (PAFs, parquet, atomic_open), '.mm2split.<pid>' (minimap2's split index
# without --tmp-dir), '.<file>.part<pid>' (cluster's atomic JSON). A temporary whose writer is dead (a unit stopped
# or killed: Python's finally does not run on SIGTERM or SIGKILL) is an orphan, not a running step 8; one with no pid
# in its name counts as live.
_TEMP = re.compile(r"\.tmp\.|^\.mm2split|^\..+\.part\d+$")
_TEMP_PID = re.compile(r"\.tmp\.(\d+)$|^\..+\.part(\d+)$")
_SPLIT_PID = re.compile(r"^\.mm2split\.(\d+)$")
#: every problem of a running step 8 starts with this (pipeline.gate_check gives those another remedy)
RUNNING = "step 8 is running"
#: every problem of step8_kinds starts with this (pipeline.gate_check gives those another remedy)
KINDS = "step 8 did not map"


def _temp_pid(name):
    """The writer's pid in a step-8 temporary's name, or None when the name carries none (or pid 0)."""
    m = (_SPLIT_PID if name.startswith(".mm2split") else _TEMP_PID).search(name)
    pid = int(next(g for g in m.groups() if g)) if m else 0
    return pid or None


_PID_SLACK_S = 2.0                  # btime has 1 s resolution


def _writer_alive(proc, pid, mtime):
    """Whether process `pid` can be the writer of a temporary last changed at `mtime`: it exists and started no
    later than that change (a pid reused by a process started afterwards is not the writer). A process whose start
    time cannot be read counts as the writer (fails closed)."""
    d = os.path.join(proc, str(pid))
    if not os.path.exists(d):
        return False
    try:
        with open(os.path.join(d, "stat")) as fh:
            ticks = int(fh.read().rsplit(")", 1)[1].split()[19])      # field 22, after the comm field
        with open(os.path.join(proc, "stat")) as fh:
            btime = next(int(ln.split()[1]) for ln in fh if ln.startswith("btime "))
        start = btime + ticks / os.sysconf("SC_CLK_TCK")
    except (OSError, ValueError, IndexError, StopIteration):
        return True
    return start <= mtime + _PID_SLACK_S


def _last_change(path):
    """mtime of a temporary; for a directory (minimap2's split index), the latest of it and its entries (a file
    rewritten in place does not change the directory's mtime)."""
    t = os.lstat(path).st_mtime
    if os.path.isdir(path) and not os.path.islink(path):
        for e in os.scandir(path):
            try:
                t = max(t, e.stat(follow_symlinks=False).st_mtime)
            except OSError:
                pass
    return t


def step8_temporaries(run_dir, proc="/proc"):
    """(live, orphans): the step-8 temporaries in clusters/work whose writer is alive (or unknown: no pid in the
    name, or an unreadable start time), and those whose writer is dead (no such pid, or one reused by a process
    that started after the temporary last changed)."""
    w = os.path.join(os.path.abspath(run_dir), "clusters", "work")
    live, orphans = [], []
    try:
        names = sorted(os.listdir(w))
    except OSError:
        return live, orphans
    for n in names:
        if not _TEMP.search(n):
            continue
        pid = _temp_pid(n)
        try:
            mtime = _last_change(os.path.join(w, n))
        except OSError:
            continue                                                    # gone since the listing
        (orphans if pid is not None and not _writer_alive(proc, pid, mtime) else live).append(n)
    return live, orphans


def step8_busy(run_dir, proc="/proc"):
    """Problems (each starting with RUNNING) when step 8 is running on this run: live temporaries in clusters/work,
    or a 'mag_pipeline cluster' process on the same clusters/."""
    live, _ = step8_temporaries(run_dir, proc)
    probs = []
    if live:
        probs.append(f"{RUNNING} (temporaries of a live writer in clusters/work: {', '.join(live[:3])})")
    pids = step8_running(run_dir, proc)
    if pids:
        probs.append(f"{RUNNING} on this clusters/ (pid {', '.join(map(str, pids[:3]))})")
    return probs


def step8_flags():
    """The minimap2 presets and flags step 8 must have used: {'contig': [...], 'reads': [...]} from cluster."""
    from . import cluster as K
    return {"contig": [K.CONTIG_PRESET, *K.CONTIG_MM_EXTRA], "reads": [K.READ_PRESET, *K.READ_MM_EXTRA]}


def _cmd_flags(log_path, n):
    """The n tokens after '-x' on the last '[M::main] CMD:' line of a minimap2 log, or None."""
    cmd = None
    try:
        with open(log_path, errors="replace") as fh:
            for line in fh:
                m = _CMD.search(line.rstrip("\n"))
                if m:
                    cmd = m.group(1).split()
    except OSError:
        return None
    if not cmd or "-x" not in cmd:
        return None
    i = cmd.index("-x")
    return cmd[i + 1:i + 1 + n]


def step8_consistent(run_dir, proc="/proc"):
    """Problems (list of str; empty when fine) with step 8 as the greedy stage reads it: its records exist and chain
    (map.json params.pool = pool.json fingerprint, tophits.json params.map = map.json fingerprint); map.json and the
    PAF logs carry today's presets and flags (cluster's); the files are in the order step 8 writes them (mtimes
    floored to seconds: queries and pool.npz <= pool.json <= PAFs <= map.json <= tophits.npz <= tophits.json), which
    a failed step-8 redo that replaced one PAF breaks; the top hits and the pool were made under today's cluster
    constants; no imported PAF (the chain never handled one). A running step 8 (step8_busy) is reported alone,
    before anything else. Reads nothing large."""
    busy = step8_busy(run_dir, proc)
    if busy:
        return busy
    w = os.path.join(os.path.abspath(run_dir), "clusters", "work")
    probs = []
    recs = {n: _json(os.path.join(w, f"{n}.json")) for n in ("pool", "map", "tophits")}
    for n, r in recs.items():
        if not isinstance(r, dict):
            probs.append(f"clusters/work/{n}.json is missing or unreadable")
    for f in ("pool.npz", "tophits.npz"):
        if not os.path.isfile(os.path.join(w, f)):
            probs.append(f"clusters/work/{f} is missing")
    if probs:
        return probs
    pool, mp, th = recs["pool"], recs["map"], recs["tophits"]
    mparams, tparams = mp.get("params") or {}, th.get("params") or {}
    if mparams.get("pool") != pool.get("fingerprint"):
        probs.append(f"map.json was made from pool {mparams.get('pool')}, pool.json is {pool.get('fingerprint')}")
    if tparams.get("map") != mp.get("fingerprint"):
        probs.append(f"tophits.json was made from map {tparams.get('map')}, map.json is {mp.get('fingerprint')}")
    if "imports" in mparams or any(isinstance(mp.get(k), dict) and mp[k].get("imported") for k in ("contigs", "reads")):
        probs.append("map.json records imported PAFs; the greedy stage reads only PAFs mapped under clusters/work")
    probs += _step8_constants(pool.get("params") or {}, tparams)
    want = step8_flags()
    with zipfile.ZipFile(os.path.join(w, "pool.npz")) as z:
        arrays = z.namelist()
    queries_first, pafs = [], []
    for res_key, kind, paf, queries, array in _STEP8_KINDS:
        # a kind was mapped when map.json holds its result (cluster.run records the flags of both kinds in params
        # and skips a kind the pool does not hold); the pool must agree
        mapped = isinstance(mp.get(res_key), dict)
        pooled = f"{array}.npy" in arrays and npz_len(os.path.join(w, "pool.npz"), array) > 0
        if mapped != pooled:
            probs.append(f"map.json {'maps' if mapped else 'does not map'} {res_key}, but pool.npz holds "
                         f"{'some' if pooled else 'none'}")
        if not mapped:
            continue
        flags = mparams.get(kind)
        if flags is None or list(flags) != want[kind]:
            probs.append(f"step 8 mapped {res_key} with {' '.join(flags or ['(no flags)'])}; today's flags are "
                         f"{' '.join(want[kind])}")
        got = _cmd_flags(os.path.join(w, paf + ".log"), len(want[kind]))
        if got != want[kind]:
            probs.append(f"clusters/work/{paf}.log's minimap2 command carries {got}, not {want[kind]}")
        for f in (paf, queries):
            if not os.path.isfile(os.path.join(w, f)):
                probs.append(f"clusters/work/{f} is missing")
        pafs.append(paf)
        queries_first.append(queries)
    if not pafs and not probs:
        probs.append("map.json maps neither contigs nor reads")
    if probs:
        return probs
    sec = {f: int(os.stat(os.path.join(w, f)).st_mtime) for f in
           queries_first + ["pool.npz", "pool.json", "map.json", "tophits.npz", "tophits.json"] + pafs}
    chain = (queries_first + ["pool.npz"], ["pool.json"], pafs, ["map.json"], ["tophits.npz"], ["tophits.json"])
    for before, after in zip(chain, chain[1:]):
        for a in before:
            for b in after:
                if sec[a] > sec[b]:
                    probs.append(f"clusters/work/{a} is newer than {b}: step 8 was redone in part (a failed redo?)")
    return probs


def _step8_constants(pparams, tparams):
    """Problems when step 8's top hits or pool were made under cluster constants other than today's (cluster.run's
    own resume refuses them; the driver skips a cluster stage it recorded as done, so greedy checks them here)."""
    from . import cluster as K
    probs = []
    for rec, got, want in (("top hits", tparams, {"ratio": K.TOPHIT_RATIO, "max_tophits": K.MAX_TOPHITS,
                                                  "cap_rule": K.CAP_RULE}),
                           ("the pool", pparams, {"credited": sorted(K.CREDITED),
                                                  "own_routes": sorted(K.OWN_GENOME_ROUTES), "seed": K.SEED})):
        for k, v in want.items():
            if K._jsonable(got.get(k)) != K._jsonable(v):
                probs.append(f"step 8 made {rec} with {k}={got.get(k)!r}; today's is {v!r}")
    return probs


def _argv_run_dir(argv, cwd):
    """The --run-dir of a 'mag_pipeline cluster' command line, else None. (Not 'pipeline run': the driver is the
    greedy stage's own parent, and it runs step 8 as a 'mag_pipeline cluster' child, which is matched.)"""
    if "mag_pipeline" not in argv:
        return None
    rest = argv[argv.index("mag_pipeline") + 1:]
    if not rest or rest[0] != "cluster":
        return None
    for i, tok in enumerate(rest):
        if tok == "--run-dir" and i + 1 < len(rest):
            return os.path.join(cwd, rest[i + 1])
        if tok.startswith("--run-dir="):
            return os.path.join(cwd, tok.split("=", 1)[1])
    return None


def step8_running(run_dir, proc="/proc"):
    """Pids of live 'python -m mag_pipeline cluster' processes (and wrappers such as /usr/bin/time around them) whose
    run directory's clusters/ is this run's (same physical directory). The step-7/8 lane keeps minimap2's split index
    outside clusters/work (--tmp-dir), so the temporaries check alone would miss it."""
    mine = os.path.realpath(os.path.join(run_dir, "clusters"))
    me, hits = os.getpid(), []
    try:
        pids = [int(p) for p in os.listdir(proc) if p.isdigit()]
    except OSError:
        return hits
    for pid in pids:
        if pid == me:
            continue
        try:
            with open(os.path.join(proc, str(pid), "cmdline"), "rb") as fh:
                argv = [a.decode(errors="replace") for a in fh.read().split(b"\0") if a]
            cwd = os.readlink(os.path.join(proc, str(pid), "cwd"))
        except OSError:
            continue
        rd = _argv_run_dir(argv, cwd)
        if rd and os.path.realpath(os.path.join(rd, "clusters")) == mine:
            hits.append(pid)
    return sorted(hits)


def step8_fresh(run_dir):
    """Problems (list of str) when a step-6 or step-7 file step 8 was built from has changed since: each file in
    clusters/work/pool.json params.inputs, judged under this run (the recorded path is ignored; os.stat follows the
    /mnt/hot links), must have the recorded size and sha256 (mtime_ns when no sha256 was recorded), and a file absent
    then must be absent now."""
    run_dir = os.path.abspath(run_dir)
    pool = _json(os.path.join(run_dir, "clusters", "work", "pool.json"))
    if not isinstance(pool, dict):
        return ["clusters/work/pool.json is missing or unreadable"]
    probs = []
    for rel, rec in sorted(((pool.get("params") or {}).get("inputs") or {}).items()):
        p = os.path.join(run_dir, rel)
        if rec is None:
            if os.path.exists(p):
                probs.append(f"{rel} exists now but did not when step 8 pooled")
            continue
        if not os.path.isfile(p):
            probs.append(f"{rel} is missing (step 8 pooled from it)")
            continue
        st = os.stat(p)
        if rec.get("size") is not None and st.st_size != rec["size"]:
            probs.append(f"{rel} changed since step 8 pooled (size {st.st_size:,}, was {rec['size']:,})")
        elif rec.get("sha256"):
            if C.sha256_file(p) != rec["sha256"]:
                probs.append(f"{rel} changed since step 8 pooled (sha256)")
        elif rec.get("mtime_ns") is not None and st.st_mtime_ns != rec["mtime_ns"]:
            probs.append(f"{rel} changed since step 8 pooled (mtime)")
    return probs


def step8_kinds(run_dir):
    """Problems when step 8 did not map both kinds. Taxfold's chain, which the stage runs unchanged, reads both query
    files (cpg_prod map-mags) and both step-8 PAFs (hits), and setup_prod reads pool.npz read_ordinal, so a
    contigs-only step 8 (complete for cluster) is refused here, before anything runs."""
    mp = _json(os.path.join(os.path.abspath(run_dir), "clusters", "work", "map.json")) or {}
    missing = [k for k in ("contigs", "reads") if not isinstance(mp.get(k), dict)]
    if missing:
        return [f"{KINDS} {' or '.join(missing)}: the greedy stage (taxfold's chain) needs step 8's contig and "
                "read-pair maps"]
    return []


def step8_problems(run_dir, proc="/proc"):
    """step8_consistent (a running step 8 first, alone), then step8_fresh, then step8_kinds: what
    pipeline.gate_check refuses greedy for."""
    return step8_consistent(run_dir, proc) or step8_fresh(run_dir) or step8_kinds(run_dir)


# ------------------------------------------------------------------------------------------------------ lineages
def lineage_digest(lineages_tsv, gids):
    """sha256 of the GTDB species, genus and family of the given gids in REFDB's lineages.tsv (absent or unnamed gids
    as null), sorted by gid. Keys what the fold can read, not the shared table, which grows with REFDB."""
    from . import taxfold as TF
    lin = TF.gtdb_lineages(lineages_tsv)
    rows = {g: lin.get(g) for g in sorted(set(gids))}
    return hashlib.sha256(json.dumps(rows, sort_keys=True, default=str).encode()).hexdigest()


# --------------------------------------------------------------------------------------- placement and publishing
def stage_dir(run_dir):
    """The physical greedy/ directory: placed beside a symlinked clusters/, else <run>/greedy."""
    run_dir = os.path.abspath(run_dir)
    placed = RU.place_beside_clusters(run_dir, STAGE)
    if placed is None:
        d = os.path.join(run_dir, STAGE)
        C.check_writable(os.path.join(d, "x"))
        os.makedirs(d, exist_ok=True)
        placed = os.path.realpath(d)
    return placed


def sweep_tmp(gdir):
    """Remove temporaries a crashed run left in the stage directory (and its stage/ and build/)."""
    for d in (gdir, os.path.join(gdir, "stage"), os.path.join(gdir, "build")):
        if not os.path.isdir(d):
            continue
        for n in os.listdir(d):
            if n.startswith(TMP_PREFIX) or ".tmp." in n:
                p = os.path.join(d, n)
                shutil.rmtree(p) if os.path.isdir(p) and not os.path.islink(p) else os.remove(p)
                C.log(f"removed a stale temporary {p}", STAGE)


def tmp_dir(gdir, sub):
    import tempfile
    return tempfile.mkdtemp(prefix=f"{TMP_PREFIX}{sub}-{os.getpid()}-", dir=gdir)


def publish(tmp, dest):
    """os.replace tmp onto dest, both on one filesystem (asserted, so a misplaced temporary fails before work is
    lost rather than with EXDEV after it). A directory dest is replaced whole."""
    parent = os.path.dirname(dest) or "."
    if os.stat(tmp).st_dev != os.stat(parent).st_dev:
        raise OSError(f"{tmp} and {dest} are on different filesystems")
    C.check_writable(dest)
    if os.path.isdir(dest) and not os.path.islink(dest):
        old = os.path.join(parent, f"{TMP_PREFIX}old-{os.path.basename(dest)}-{os.getpid()}")   # swept if left
        os.replace(dest, old)
        os.replace(tmp, dest)
        shutil.rmtree(old)
    else:
        os.replace(tmp, dest)


# ---------------------------------------------------------------------------------------------- sub-stage records
def record_path(gdir, sub):
    if sub == "build":
        return os.path.join(gdir, "build", "build.json")
    if sub == "format":
        return os.path.join(gdir, "summary.json")
    return os.path.join(gdir, "stage", f"{sub}.json")


def outputs(gdir, sub):
    """The files a finished sub-stage leaves (besides its record)."""
    st = os.path.join(gdir, "stage")
    return {"targets": [os.path.join(st, "mag_targets.fa"), os.path.join(st, "mag_targets.json")],
            "map": [os.path.join(st, "mags_contigs.paf.gz"), os.path.join(st, "mags_reads.paf.gz")],
            "hits": [os.path.join(st, "hits.npz")],
            "build": [os.path.join(gdir, "build", n) for n in
                      ("assignment.parquet", "cover.tsv", "genomes.tsv", "fold_genus.tsv", "fold_check.tsv",
                       "trajectory.tsv", "metrics.json")],
            "format": [os.path.join(gdir, n) for n in
                       ("clusters.tsv", "fragment_clusters.parquet", "greedy_map.tsv", "synth/manifest.json",
                        "mag_credit.tsv", "a1_fragments.parquet", "b1_fragments.parquet")],
            }[sub]


def remove_from(gdir, sub):
    """--redo sub: remove sub's record and outputs and those of every later sub-stage, the last sub-stage first and
    each record before its outputs, so an interruption never leaves a later sub-stage looking done (summary.json, the
    driver's sign that greedy finished, goes first). run() resumes an interrupted removal (REDO_MARK)."""
    for s in reversed(SUBSTAGES[SUBSTAGES.index(sub):]):
        for p in [record_path(gdir, s)] + outputs(gdir, s):
            if os.path.lexists(p):
                os.remove(p)
        if s == "build" and os.path.isdir(os.path.join(gdir, "build")):
            shutil.rmtree(os.path.join(gdir, "build"))
        if s == "format" and os.path.isdir(os.path.join(gdir, "synth")):
            shutil.rmtree(os.path.join(gdir, "synth"))
        if s == "map":
            for n in os.listdir(os.path.join(gdir, "stage")) if os.path.isdir(os.path.join(gdir, "stage")) else ():
                if n.startswith("mags_") and n.endswith((".paf.gz", ".paf.gz.log")):
                    os.remove(os.path.join(gdir, "stage", n))
    C.log(f"--redo {sub}: removed {', '.join(SUBSTAGES[SUBSTAGES.index(sub):])}", STAGE)


CODE_MODULES = ("cpg_prod", "cpg_assign", "cpg_algos", "taxfold", "cpg_pool", "greedy")


def code_hashes():
    """Whole-file sha256 of the modules behind the stage: recorded, not keyed."""
    out = {}
    for m in CODE_MODULES:
        p = os.path.join(C.PKG, f"{m}.py")
        out[m] = C.sha256_file(p) if os.path.isfile(p) else None
    return out


def finished_state(gdir, sub, key):
    """'done' (same key, outputs present), 'run' (no record, or outputs missing), or raise StaleStage. Writes
    nothing."""
    rec = _json(record_path(gdir, sub))
    if not isinstance(rec, dict):
        return "run", None
    if rec.get("key") != key:
        raise StaleStage(f"{sub} was made from other inputs, parameters or versions (key {rec.get('key')}, now "
                         f"{key}): rerun with --redo {sub}")
    if not all(os.path.exists(p) for p in outputs(gdir, sub)):
        return "run", rec
    return "done", rec


def note_code(gdir, sub, rec):
    """Log a module changed under an unchanged version and append it to the record's code_seen, once per new hash:
    a module is changed when its hash is none of those recorded for it (rec['code'] and code_seen; None, a module
    not hashed then, is not a hash). A module first hashed now is appended as a baseline, unlogged."""
    now = code_hashes()
    known = {}
    for snap in [rec.get("code") or {}] + [e.get("code") or {} for e in rec.get("code_seen") or []]:
        for m, h in snap.items():
            if h is not None:
                known.setdefault(m, set()).add(h)
    changed = sorted(m for m in now if now[m] is not None and m in known and now[m] not in known[m])
    appeared = sorted(m for m in now if now[m] is not None and m not in known)
    if changed:
        C.log(f"code changed since {sub} ({', '.join(changed)}); kept under version {VERSIONS[sub]}; --redo {sub} "
              "to rebuild", STAGE)
    if changed or appeared:
        entry = {"seen": C.now_ct(), "changed": changed, "code": now}
        if appeared:
            entry["appeared"] = appeared
        rec.setdefault("code_seen", []).append(entry)
        C.write_json(record_path(gdir, sub), rec)


def check_finished(gdir, sub, key):
    """finished_state, then note_code for a finished sub-stage."""
    state, rec = finished_state(gdir, sub, key)
    if state == "done":
        note_code(gdir, sub, rec)
    return state, rec


def write_record(gdir, sub, key, inputs, params, extra=None):
    rec = {"stage": f"{STAGE}:{sub}", "key": key, "version": VERSIONS[sub], "inputs": inputs, "params": params,
           "code": code_hashes(), "provenance": C.code_provenance(), "finished": C.now_ct()}
    rec.update(extra or {})
    path = record_path(gdir, sub)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    C.write_json(path, rec)
    return rec


# ------------------------------------------------------------------------------------------------------- memory
def wait_for_memory(need, *, keep_free=None, wait_h=WAIT_MEM_H, poll_s=MEM_POLL_S, what="build", clock=time.time,
                    sleep=time.sleep):
    """Wait until MemAvailable covers need + KEEP_FREE_GB + the lane's step-8 reserve (runs.lane_state, re-read at
    each poll); MemoryRefused after wait_h. Returns {'available_gib', 'need_gib', 'keep_free_gib', 'reserve_gib',
    'lane_run', 'lane_status', 'waited_s'}, recorded in build.json."""
    from . import cluster as K
    keep_free = K.KEEP_FREE_GB if keep_free is None else keep_free
    t0, last = clock(), -1e9
    while True:
        lane = RU.lane_state()
        reserve = lane["reserve_gb"]
        why = f" + {reserve:.0f} lane reserve for {lane['lane_run']} ({lane['status']})" if reserve else ""
        avail = K._mem_available_gb()
        want = need + keep_free + reserve
        if avail >= want:
            return {"available_gib": round(avail, 1), "need_gib": round(need, 2), "keep_free_gib": keep_free,
                    "reserve_gib": reserve, "lane_run": lane["lane_run"], "lane_status": lane["status"],
                    "waited_s": round(clock() - t0)}
        if clock() - t0 >= wait_h * 3600:
            raise MemoryRefused(f"{what}: MemAvailable stayed below {want:.0f} GiB ({need:.1f} needed + {keep_free} "
                                f"kept free{why}) for {wait_h} h; last {avail:.0f} GiB")
        if clock() - last >= 1800:
            C.log(f"{what}: waiting for memory ({avail:.0f} GiB available, need {want:.0f}{why})", STAGE)
            last = clock()
        sleep(poll_s)


# ------------------------------------------------------------------------------------------------------ the stage
def run(run_dir, *, threads=8, redo=None, stop_after=None, wait_mem_h=WAIT_MEM_H, mem_guard=True,
        allow_ungated_recruit=False):
    """Run the sub-stages that are not finished (module docstring)."""
    from . import pipeline as PL
    run_dir = os.path.abspath(run_dir)
    gate = PL.gate_check(run_dir, STAGE, allow_ungated=allow_ungated_recruit)
    if not gate["ok"]:
        # gate_check sets 'lane_hold', then 'step8', only once recruit-qc's gate and fragments' pool have passed
        if gate.get("lane_hold"):
            raise LaneHold(gate["reason"])
        if gate.get("step8_running"):
            raise Step8Running(gate["reason"])
        raise (Step8Mismatch if isinstance(gate.get("step8"), list) else GateRefused)(gate["reason"])
    _require_lineages()                  # before greedy/ or its lock exists, and before a --redo removes anything
    gdir = stage_dir(run_dir)
    with _locked(gdir):
        return _run_locked(run_dir, gdir, gate, threads=threads, redo=redo, stop_after=stop_after,
                           wait_mem_h=wait_mem_h, mem_guard=mem_guard)


class _locked:
    """An exclusive, non-blocking flock on <greedy>/.lock for the whole run (Busy when held): a second stage on
    the same run would sweep the first one's temporaries."""

    def __init__(self, gdir):
        self.path = os.path.join(gdir, LOCK_NAME)

    def __enter__(self):
        import fcntl
        self.fh = open(self.path, "a+")
        try:
            fcntl.flock(self.fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            self.fh.close()
            raise Busy(f"another greedy stage is running on {os.path.dirname(self.path)} (flock on {self.path})")
        return self

    def __exit__(self, *exc):
        self.fh.close()          # releases the flock; the file stays (removing it would race a waiting locker)
        return False


def _pending_redo(gdir, redo):
    """The sub-stage of an interrupted --redo (greedy/.redo, written atomically before any removal), or None. A
    mark that names no sub-stage (corrupted by hand or by the disk) is replaced by the --redo given; without one,
    every sub-stage is redone (how far its removal got, and what was asked, are unknown; redoing all converges)."""
    try:
        with open(os.path.join(gdir, REDO_MARK), "rb") as fh:
            sub = fh.read().decode(errors="replace").strip()
    except FileNotFoundError:
        return None
    except OSError:
        sub = None
    if sub in SUBSTAGES:
        return sub
    if redo:
        return None
    C.log(f"{os.path.join(gdir, REDO_MARK)} names no sub-stage ({sub!r}): redoing every sub-stage", STAGE)
    return SUBSTAGES[0]


def _write_mark(gdir, sub):
    tmp = os.path.join(gdir, f"{TMP_PREFIX}redo-{os.getpid()}")
    with open(tmp, "w") as fh:
        fh.write(sub + "\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, os.path.join(gdir, REDO_MARK))


def _check_before(ctx, gdir, upto):
    """Before a --redo removes anything: raise StaleStage for a stale sub-stage before `upto`. The keys after an
    unfinished sub-stage cannot be computed (their SPECs may read its outputs), so when a later one before `upto`
    still has a record the --redo is refused too: run without --redo first (it reruns the unfinished sub-stage and
    checks the rest)."""
    prev = None
    before = SUBSTAGES[:SUBSTAGES.index(upto)]
    for i, sub in enumerate(before):
        spec = SPECS[sub](ctx, prev)
        key = key_of(prev, VERSIONS[sub], spec["inputs"], spec["params"])
        if finished_state(gdir, sub, key)[0] != "done":
            later = [s for s in before[i + 1:] if os.path.lexists(record_path(gdir, s))]
            if later:
                raise StaleStage(f"{sub} is not finished, so {', '.join(later)} cannot be checked before --redo "
                                 f"{upto} removes anything: run greedy without --redo first, then --redo {upto}")
            return
        prev = key


def _run_locked(run_dir, gdir, gate, *, threads, redo, stop_after, wait_mem_h, mem_guard):
    sweep_tmp(gdir)
    ctx = {"run_dir": run_dir, "gdir": gdir, "threads": threads, "wait_mem_h": wait_mem_h, "mem_guard": mem_guard,
           "gate": gate, "stamps": step8_stamps(), "specs": {}}
    pending = _pending_redo(gdir, redo)
    starts = [s for s in (redo, pending) if s]
    if starts:
        start = min(starts, key=SUBSTAGES.index)
        if pending:
            C.log(f"resuming the removal of an interrupted --redo {pending}", STAGE)
        if start != pending:
            # an explicit --redo earlier than any pending one: check before removing. Finishing a pending removal
            # is not checked: it was checked when asked, and refusing it would also refuse every plain run.
            _check_before(ctx, gdir, start)
        _write_mark(gdir, start)
        remove_from(gdir, start)
        os.remove(os.path.join(gdir, REDO_MARK))
    prev = None
    for sub in SUBSTAGES:
        spec = SPECS[sub](ctx, prev)
        ctx["specs"][sub] = spec                 # what this invocation keyed (body_build checks it again)
        key = key_of(prev, VERSIONS[sub], spec["inputs"], spec["params"])
        state, rec = check_finished(gdir, sub, key)
        if state == "done":
            C.log(f"{sub}: done (key {key})", STAGE)
        else:
            if rec is not None:      # outputs missing: a body that fails after publishing must not leave it done
                os.remove(record_path(gdir, sub))
            C.log(f"{sub}: start (key {key})", STAGE)
            extra = BODIES[sub](ctx, spec) or {}
            write_record(gdir, sub, key, spec["inputs"], spec["params"], extra)
            C.log(f"{sub}: finished", STAGE)
        prev = key
        if sub == stop_after:
            break
    return gdir


# ------------------------------------------------------------------------------------------- the sub-stage bodies
# Each SPEC returns {'inputs', 'params'} from stamps and small records (it runs on every invocation, resume included);
# each BODY runs taxfold's own entry point (cpg_prod, cpg_algos, cpg_pool) into a temporary inside greedy/ and
# publishes the outputs, record last (written by _run_locked). Inputs are keyed by run-relative names, never paths.
BUILD = dict(variant="G1m", half="all", uninformative="ignore", censor_n=1000,     # run_chain.sh's build step
             stop_tol=0.001)                                                    # amendment 11 (Andrew 2026-12-16)
OBJECT_STATUS = "deferred"           # the genome objects are an open decision (cpg_pool: object_status deferred)


def _ns(**kw):
    import argparse
    return argparse.Namespace(**kw)


def _w8(ctx):
    return os.path.join(ctx["run_dir"], "clusters", "work")


def _stage_files(ctx):
    return os.path.join(ctx["gdir"], "stage")


def _fingerprint(path):
    rec = _json(path)
    return rec.get("fingerprint") if isinstance(rec, dict) else None


def _lineages_tsv():
    """REFDB's lineage table, at the path cpg_algos.fold_inputs reads it (MAGP_CACHE)."""
    return os.path.join(C.CACHE_ROOT, "refdb", "lineages.tsv")


def _require_lineages():
    """MissingInput when REFDB's lineage table is missing: refused before anything is written (run(), before greedy/
    and its lock, and before a --redo removes anything), and never keyed as absent (spec_targets and spec_build check
    again), so a wrong MAGP_CACHE cannot read as a stale build."""
    if not os.path.isfile(_lineages_tsv()):
        raise MissingInput(f"{_lineages_tsv()} is missing: REFDB's lineage table, which the build's genus fold reads "
                           "(set MAGP_CACHE to the cache that holds refdb/)")


def _reachable_gids(ctx):
    """The gids the build can reach: hits.npz's vocabulary and the MAGs' selected step-1 references (None before
    the hits sub-stage has published hits.npz)."""
    import numpy as np
    from . import cpg_prod as P
    hp = os.path.join(_stage_files(ctx), "hits.npz")
    sel = _json(os.path.join(ctx["run_dir"], "final", "selection.json"))
    if not os.path.isfile(hp) or not isinstance(sel, dict):
        return None
    with np.load(hp, allow_pickle=False) as z:
        vocab = z["vocab"].tolist()
    return sorted(set(vocab) | set(P.selected_step1_refs(sel)))


def _build_lineages(ctx):
    _require_lineages()
    gids = _reachable_gids(ctx)
    return None if gids is None else lineage_digest(_lineages_tsv(), gids)


def spec_targets(ctx, prev):
    from . import cpg_prod as P
    _require_lineages()                  # also checked in run(); here for the build's re-check of its inputs
    rd = ctx["run_dir"]
    sel = _json(os.path.join(rd, "final", "selection.json"))
    refs = P.selected_step1_refs(sel) if isinstance(sel, dict) else []
    bins = os.path.join(rd, "final", "bins")
    rdir = os.path.join(rd, "recruit", "db", "inputs", "refs")
    return {"inputs": {"final/selection.json": stamp(os.path.join(rd, "final", "selection.json")),
                       "final/bins": ({n: stamp(os.path.join(bins, n)) for n in sorted(os.listdir(bins))}
                                      if os.path.isdir(bins) else None),
                       "recruit/db/inputs/refs": {g: stamp(os.path.join(rdir, f"{g}.fna")) for g in refs}},
            "params": {}}


def body_targets(ctx, spec):
    """cpg_prod targets: the final MAGs' bins and their selected step-1 references -> mag_targets.fa/.json."""
    from . import cpg_prod as P
    st = _stage_files(ctx)
    tmp = tmp_dir(ctx["gdir"], "targets")
    try:
        P.cmd_targets(_ns(run_dir=ctx["run_dir"], work=tmp))
        os.makedirs(st, exist_ok=True)
        for n in ("mag_targets.fa", "mag_targets.json"):
            publish(os.path.join(tmp, n), os.path.join(st, n))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    j = C.read_json(os.path.join(st, "mag_targets.json"))
    return {"sequences": j["sequences"], "mags": len(j["mags"]), "step1_refs": len(j["refs"])}


def spec_map(ctx, prev):
    from . import cluster as K
    from . import cpg_prod as P
    w8 = _w8(ctx)
    # the flags the body passes (cpg_prod's, which are cluster's: cpg_prod imports them)
    return {"inputs": {q: stamp(os.path.join(w8, q)) for q in ("queries_contigs.fa", "queries_reads.fa.gz")},
            "params": {"contig": [K.CONTIG_PRESET, *P.CONTIG_EXTRA], "reads": [K.READ_PRESET, *P.READ_EXTRA],
                       "minimap2": C.tool_version(C.MINIMAP2, "--version")}}


MAP_FILES = ("mags_contigs.paf.gz", "mags_contigs.paf.gz.log", "mags_reads.paf.gz", "mags_reads.paf.gz.log")


def body_map(ctx, spec):
    """cpg_prod map-mags: step 8's queries against mag_targets.fa. It runs in a fresh temporary (mag_targets.fa
    linked in), so map-mags' reuse of an existing PAF never applies: an interrupted map never leaves a PAF of other
    queries to be reused."""
    from . import cpg_prod as P
    st = _stage_files(ctx)
    tmp = tmp_dir(ctx["gdir"], "map")
    t0 = time.time()
    try:
        os.symlink(os.path.join(st, "mag_targets.fa"), os.path.join(tmp, "mag_targets.fa"))
        P.cmd_map_mags(_ns(run_dir=ctx["run_dir"], work=tmp, threads=ctx["threads"]))
        for n in MAP_FILES:
            publish(os.path.join(tmp, n), os.path.join(st, n))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return {"threads": ctx["threads"], "seconds": round(time.time() - t0, 1)}


def spec_hits(ctx, prev):
    from . import cluster as K
    from . import cpg_prod as P
    w8 = _w8(ctx)
    return {"inputs": {**{n: stamp(os.path.join(w8, n)) for n in ("contigs.paf.gz", "reads.paf.gz")},
                       **{f"{n}.json": _fingerprint(os.path.join(w8, f"{n}.json")) for n in ("pool", "map", "tophits")}},
            "params": {"step8_source": ctx["stamps"]["step8_source"], "fragsearch": K.fragsearch_sha256(),
                       "c0_min": P.C0_MIN}}


def c0_of(gdir, run_dir):
    """cpg_prod.c0_check on the published hits, with the vocabulary as setup_prod extends it (the final MAGs not in
    it appended)."""
    from . import cpg_assign as A
    from . import cpg_prod as P
    st = os.path.join(gdir, "stage")
    h = A.load_hits(st)
    vocab = h["vocab"].astype(object)
    known = set(vocab.tolist())
    mags = sorted(C.read_json(os.path.join(run_dir, "final", "selection.json")))
    ng = len(vocab) + sum(1 for m in mags if m not in known)
    c0 = P.c0_check(h, vocab, ng, C.read_json(os.path.join(st, "mag_targets.json"))["refs"])
    return c0, int(len(h["f"])), int(len(vocab))


def body_hits(ctx, spec):
    """cpg_prod hits (cpg_assign.build_hits over step 8's PAFs, then the MAG-target PAFs, in the chain's order: the
    vocabulary follows first appearance), then C0, recorded in hits.json. The build refuses a C0 that did not
    pass."""
    from . import cpg_prod as P
    st = _stage_files(ctx)
    tmp = tmp_dir(ctx["gdir"], "hits")
    t0 = time.time()
    try:
        for n in ("mags_contigs.paf.gz", "mags_reads.paf.gz"):
            os.symlink(os.path.join(st, n), os.path.join(tmp, n))
        P.cmd_hits(_ns(run_dir=ctx["run_dir"], work=tmp, step8_work=None))
        publish(os.path.join(tmp, "hits.npz"), os.path.join(st, "hits.npz"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    c0, rows, nvocab = c0_of(ctx["gdir"], ctx["run_dir"])
    C.log(f"hits: {rows:,} rows over {nvocab:,} genomes; C0 {c0}", STAGE)
    return {"c0": c0, "hit_rows": rows, "vocab": nvocab, "seconds": round(time.time() - t0, 1)}


def spec_build(ctx, prev):
    from . import cluster as K
    from . import cpg_algos as AL
    rd, w8 = ctx["run_dir"], _w8(ctx)
    return {"inputs": {"pool.npz": stamp(os.path.join(w8, "pool.npz")),
                       "tophits.npz": stamp(os.path.join(w8, "tophits.npz")),
                       "recruit/plan.json": stamp(os.path.join(rd, "recruit", "plan.json")),
                       "recruit/read_assignments.parquet": stamp(os.path.join(rd, "recruit",
                                                                              "read_assignments.parquet")),
                       "lineages": _build_lineages(ctx)},
            "params": {**BUILD,
                       "eligibility": list(AL.eligibility(_ns(half=BUILD["half"], min_n=None, min_bp=None))),
                       "amb": AL.AMB, "genus_ranks": list(AL.GENUS_RANKS),
                       "em": dict(soft_stop=AL.SOFT_STOP, soft_max=AL.SOFT_MAX, starved=AL.STARVED,
                                  hard_max=AL.HARD_MAX),
                       "cluster": dict(tiers=[list(t) for t in K.TIERS], tier_tol=K.TIER_TOL,
                                       th=[K.TH_OK, K.TH_NO_HIT, K.TH_UNINFORMATIVE],
                                       fragment_status={str(k): v for k, v in K.FRAGMENT_STATUS.items()},
                                       min_members=K.MIN_MEMBERS, min_bp=K.MIN_BP),
                       "tier_of": ctx["stamps"]["tier_of"]}}


def build_argv(params, run_dir, work, out_root):
    """run_chain.sh's build step: cpg_algos run --prod with its arguments (from the build key's params, so the key is
    what runs)."""
    return ["run", "--prod", "--run-dir", run_dir, "--work", work, "--out-root", out_root, "--half", params["half"],
            "--variants", params["variant"], "--uninformative", params["uninformative"],
            "--censor-n", str(params["censor_n"])] + \
        (["--stop-tol", str(params["stop_tol"])] if params.get("stop_tol") is not None else [])


def _changed_inputs(ctx):
    """The inputs keyed by this invocation (ctx['specs'], targets to build) that differ now: '<sub>:<input>' names.
    The build reads step 8's pool and top hits, the stage's hits and targets and the lineages; a step-8 redo, or a
    REFDB lineage change, while the build waits for memory or runs would otherwise publish a build of mixed inputs
    under the old key."""
    changed = []
    for sub in SUBSTAGES[:SUBSTAGES.index("build") + 1]:
        was = ctx["specs"][sub]["inputs"]
        now = SPECS[sub](ctx, None)["inputs"]
        changed += [f"{sub}:{k}" for k in sorted(set(was) | set(now)) if was.get(k) != now.get(k)]
    return changed


def _numpy_hugepage_toggle():
    """numpy's private runtime switch for madvise(MADV_HUGEPAGE) on its large arrays, or None (another numpy)."""
    import numpy as np
    return getattr(getattr(getattr(np, "_core", None), "multiarray", None), "_set_madvise_hugepage", None)


@contextlib.contextmanager
def no_numpy_hugepages():
    """numpy's huge-page madvise off while the build runs, restored after. On FM (THP 'madvise', defrag 'madvise') a
    fragmented memory makes each huge-page fault of a madvised array compact memory synchronously: R2_C_D2's build
    took 3720 s in the stage and, started side by side on 2026-12-15, the chain's own command spent 1160 s of system
    time (79 s user) in 21 min with it and finished in 508 s without it, with identical outputs
    (analysis/greedy_stage/PLAN.md, 'The build's speed'). Yields 'off', or 'unchanged' when numpy has no switch."""
    toggle = _numpy_hugepage_toggle()
    if toggle is None:
        yield "unchanged (numpy has no _set_madvise_hugepage)"
        return
    prev = toggle(False)
    try:
        yield "off"
    finally:
        toggle(prev)


def body_build(ctx, spec):
    """cpg_algos run --prod with run_chain.sh's arguments (build_argv), after C0 and the memory guard. Every input
    keyed by this invocation (targets to build: step 8's files, the stage's own, the REFDB lineages the build can
    reach) is stamped again after the memory wait and after the build: a change (a step-8 redo, a concurrent
    ensure_lineages) refuses before the build or before the publish. numpy's huge-page madvise is off while it runs
    (no_numpy_hugepages)."""
    import resource
    from . import cpg_algos as AL
    from . import cpg_prod as P
    gdir, rd, p = ctx["gdir"], ctx["run_dir"], spec["params"]
    c0 = (_json(record_path(gdir, "hits")) or {}).get("c0")
    if not (c0 or {}).get("passed"):
        raise C0Refused(f"C0 did not pass ({c0}): the step-8 and MAG-target alignments must agree on at least "
                        f"{P.C0_MIN:.0%} of their shared (fragment, step-1 reference) pairs; nothing was built")
    n = nfrag(rd)
    need = need_gib(n)
    if ctx["mem_guard"]:
        mem = wait_for_memory(need, wait_h=ctx["wait_mem_h"])
    else:
        mem = {"guard": "off (--no-mem-guard)", "need_gib": round(need, 2)}
    changed = _changed_inputs(ctx)
    if changed:
        raise StaleStage(f"inputs changed while the build waited for memory ({', '.join(changed)}): nothing was "
                         "built; rerun greedy")
    tmp = tmp_dir(gdir, "build")
    t0 = time.time()
    try:
        with no_numpy_hugepages() as hugepages:
            AL.main(build_argv(p, rd, _stage_files(ctx), tmp))
        changed = _changed_inputs(ctx)
        if changed:
            raise StaleStage(f"inputs changed while it ran ({', '.join(changed)}; for build:lineages, a concurrent "
                             "step-7/8 ensure_lineages?): nothing was published; rerun greedy")
        publish(os.path.join(tmp, f"amend1_{p['variant']}_{p['half']}"), os.path.join(gdir, "build"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    met = _json(os.path.join(gdir, "build", "metrics.json")) or {}
    return {"memory": mem, "nfrag": n, "hit_rows": (_json(record_path(gdir, "hits")) or {}).get("hit_rows"),
            "live_genomes": met.get("live_c"), "seconds": round(time.time() - t0, 1), "numpy_hugepages": hugepages,
            # the process's lifetime peak (every sub-stage of this invocation runs in it), not the build's alone
            "ru_maxrss_gib_process": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20, 2)}


def spec_format(ctx, prev):
    """The format's key: the cluster constants it writes with and the no-hit rules (cpg_pool, format version 3): the
    routes and the A1 bar, read from cpg_pool's constants now (cpg_pool.a1_params), so a flip of one A1 constant re-keys
    the format only (`--redo format`). Step 9's final/refine_summary.tsv (cpg_pool.MAG_QC_TABLE, keep_final, which A1's
    QC gate reads) is stamped always, like step 6's statuses. A1's evidence, stage/hits.npz, is already in the key
    through the chain (format -> build -> hits). Step 6's statuses (cpg_pool.GATE_STATUS_TABLE, the gate-reverted
    exclusion's input) are stamped always, whether the exclusion is on or off: the format reads them either way
    (a1_fragments.parquet's gate_reverted_same_mag, counts a1), and step 8's pool already pins that table (pool.json),
    so the stamp changes only with a step-6 change that makes step 8 stale anyway."""
    from . import cluster as K
    from . import cpg_pool as Q
    rd = ctx["run_dir"]
    run = _json(os.path.join(rd, "run.json")) or {}
    return {"inputs": {Q.GATE_STATUS_TABLE: stamp(os.path.join(rd, Q.GATE_STATUS_TABLE)),
                       Q.MAG_QC_TABLE: stamp(os.path.join(rd, Q.MAG_QC_TABLE))},
            "params": {"sample": run.get("sample"), "calibration": K.UNCALIBRATED, "object_status": OBJECT_STATUS,
                       "cluster": dict(th=[K.TH_OK, K.TH_NO_HIT, K.TH_UNINFORMATIVE],
                                       fragment_status={str(k): v for k, v in K.FRAGMENT_STATUS.items()},
                                       status_unclustered=K.STATUS_UNCLUSTERED, kind_names=list(K.KIND_NAMES),
                                       sep=C.SEP),
                       "nohit_rules": {
                           "route_column": Q.ROUTE_COLUMN, "routes": list(Q.ROUTES),
                           "skip_routes": list(Q.CLEARINGHOUSE_SKIP_ROUTES),
                           "a1": {**Q.a1_params(), "credit_kind": Q.A1_CREDIT_KIND,
                                  "evidence": "stage/hits.npz source-1 m, c summed per (fragment, placed MAG)",
                                  # short tokens (params are keyed; the meaning is in this docstring)
                                  "gate_status_input": {"table": Q.GATE_STATUS_TABLE, "status": Q.GATE_REVERTED,
                                                        "match": "same_contig_same_mag", "stamped": "always"}}}}}


def body_format(ctx, spec):
    """cpg_pool.write_cluster_format (taxfold's shadow format) on the build with the no-hit rules (format version 3: B1,
    nohit_route, A1 from stage/hits.npz with the bar and QC gate the key holds), published into greedy/; summary.json,
    the record _run_locked writes after this, carries the counts, the sample and the calibration label. Refuses before
    anything is written when stage/hits.npz is missing (a sub-stage output removed after the hits sub-stage was
    checked)."""
    from . import cpg_pool as Q
    gdir, p = ctx["gdir"], spec["params"]
    if not p["sample"]:
        raise ValueError(f"{os.path.join(ctx['run_dir'], 'run.json')} names no sample")
    hits = os.path.join(_stage_files(ctx), "hits.npz")
    if not os.path.isfile(hits):
        raise FileNotFoundError(f"{hits} is missing: A1's evidence; rerun greedy (the hits sub-stage remakes it)")
    a1 = {k: p["nohit_rules"]["a1"][k] for k in Q.A1_KEYS}
    tmp = tmp_dir(gdir, "format")
    try:
        counts = Q.write_cluster_format(ctx["run_dir"], os.path.join(gdir, "build"),
                                        os.path.join(_w8(ctx), "tophits.npz"), tmp, p["sample"],
                                        calibration=p["calibration"], hits=hits, nohit_rules=True, a1=a1)
        for n in ("fragment_clusters.parquet", "clusters.tsv", "greedy_map.tsv", "synth", *Q.NOHIT_FORMAT):
            publish(os.path.join(tmp, n), os.path.join(gdir, n))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return {"sample": p["sample"], "calibration": p["calibration"], "object_status": p["object_status"],
            "counts": counts}


SPECS = {"targets": spec_targets, "map": spec_map, "hits": spec_hits, "build": spec_build, "format": spec_format}
BODIES = {"targets": body_targets, "map": body_map, "hits": body_hits, "build": body_build, "format": body_format}


# ---------------------------------------------------------------------------------------------------------- CLI
def _cli(a):
    try:
        run(a.run_dir, threads=a.threads, redo=a.redo, stop_after=a.stop_after, wait_mem_h=a.wait_mem_h,
            mem_guard=not a.no_mem_guard, allow_ungated_recruit=a.allow_ungated_recruit)
    except LaneHold as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_LANE)
    except MissingInput as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_INPUT)
    except GateRefused as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_GATE)
    except Step8Running as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_STEP8_RUNNING)
    except Step8Mismatch as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_STEP8)
    except StaleStage as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_STALE)
    except C0Refused as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_C0)
    except MemoryRefused as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_MEM)
    except Busy as exc:
        print(f"greedy refused: {exc}", file=sys.stderr)
        sys.exit(EXIT_BUSY)


def add_cli(sub):
    p = sub.add_parser(STAGE, help="greedy cover and genus fold of step 8's top hits (taxfold's G1m/FG), in step 8's "
                                   "cluster format under greedy/")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--redo", choices=SUBSTAGES, help="rerun this sub-stage and every later one")
    p.add_argument("--stop-after", choices=SUBSTAGES[:-1])
    p.add_argument("--wait-mem-h", type=float, default=WAIT_MEM_H,
                   help="wait this long for memory before the build, then refuse (exit 8)")
    p.add_argument("--no-mem-guard", action="store_true")
    p.add_argument("--allow-ungated-recruit", action="store_true",
                   help="as pipeline run: read step 6's output when recruit-qc has not run on it (recorded)")
    p.set_defaults(fn=_cli)
