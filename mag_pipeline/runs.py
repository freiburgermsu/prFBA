"""mag_pipeline.runs: run directories, input staging and iteration bookkeeping
(DESIGN.md sections 2 and 3.1).

A run is one sample's bins taken through the pipeline:

    runs/<run_id>/run.json            inputs, stamps, settings, code provenance
    runs/<run_id>/iter<k>/bins/*.fa   the MAGs as they stand at iteration k (all MAGs)
    runs/<run_id>/iter<k>/membership.tsv
    runs/<run_id>/final/ ...           written by refine.py when the loop stops

init_run() stages the source bins into iter0/bins, renaming every contig '<mag>|<contig>'.
"""
from __future__ import annotations

import os
import re
import shutil

from . import common as C

MEMBERSHIP_COLUMNS = ("mag", "contig", "original_contig", "length")
BIG_FILE = 500 * 1024 * 1024   # inputs above this are stamped by size/mtime only (no sha256)
RUN_STATE = "refine_state.json"  # refine.STATE (refine imports this module, not the reverse)
PIPELINE_JSON = "pipeline.json"  # pipeline.PIPELINE_JSON: the driver's stage records
LATER_STAGE_DIRS = ("recruit", "fragments", "clusters", "greedy", "pool",
                    "clearinghouse")   # steps 6-9 and after (pipeline.OUTPUTS of the driver's STAGES)
# later-stage directories of stages the driver no longer runs (later_stages still counts them): cluster-merge's V3
# needs k-means output, retired by Andrew on 2026-12-09
RETIRED_STAGE_DIRS = ("clusters_v3",)
#: Stage directories placed beside the physical home of a symlinked clusters/ (place_beside_clusters)
PLACED_STAGE_DIRS = ("greedy", "pool", "clearinghouse")
# The lane's step-8 memory reserve (lane_state): on by default, read from LANE_STATUS_DEFAULT; MAGP_LANE_STATUS names
# another status file, and MAGP_LANE_STATUS= (empty) turns the reserve off
LANE_STATUS_ENV = "MAGP_LANE_STATUS"
LANE_STATUS_DEFAULT = "/mnt/hot/magp_s78/lane.status"
LANE_STEP8_GB_ENV = "MAGP_LANE_STEP8_GB"
LANE_STEP8_GB = 50.0          # the taxfold owner's estimate (12-11 ~2:55 PM CST): SF2_A_H2O's read map at -p 0.2
LANE_STEP8_MARK = "step 8 to top hits"
# the lane's current run holds the reserve once its .out shows either: in step 8, or waiting for memory to start it
# (s78_one.sh waits for NEED_GB before step 8; the owner's 12-14 rule in cpg_pool/run_sample.sh: "a pool step must not
# take it first"). The same regex as run_sample.sh's grep -qE.
LANE_RESERVE_MARKS = re.compile(r"step 8 to top hits|waiting for memory")
#: a line of the lane's .out that fails the run for the greedy stage (taxfold's chain rule: run_chain.sh, run_sample.sh)
LANE_VERIFY_FAILED = "verify: FAILED"
#: run.json inputs that are names, not paths: synth's init CLI keeps them as given (every other --input value is made
#: absolute). own_library made absolute named no depth library, and the audit's coverage evidence came out empty.
NON_PATH_INPUTS = frozenset({"sample", "own_library", "read_platform"})
# directory inputs: their other files are stamped too, at most DIR_STAMP_DEPTH levels below
# the directory and at most DIR_STAMP_MAX_FILES of them (then 'truncated'); sha256 up to
# DIR_HASH_MAX, size and mtime only above (pilot: 120 files, 0.46 GB hashed in 0.4-0.7 s)
DIR_STAMP_DEPTH = 2
DIR_STAMP_MAX_FILES = 20_000
DIR_HASH_MAX = 256 * 1024 * 1024


def salterns_inputs(sample, rollout=C.ROLLOUT):
    """Input paths of one sample of the local salterns rollout (read-only)."""
    s = sample
    return {
        "sample": s,
        "bins_src": f"{rollout}/{s}/dastool/out/{s}_DASTool_bins",
        "contig2bin": f"{rollout}/{s}/dastool/out/{s}_DASTool_contig2bin.tsv",
        "assembly": f"{rollout}/{s}/asm/contigs.fa",
        "assembly_sub1kb": f"{rollout}/{s}/asm/spades/scaffolds.fasta",
        "depth_dir": f"{rollout}/{s}/depth",
        "depth_table": f"{rollout}/{s}/depth/metabat_depth.txt",
        "own_library": s,
        "reads1": f"{rollout}/reads/{s}/map_1.fq.gz",
        "reads2": f"{rollout}/reads/{s}/map_2.fq.gz",
        "read_platform": "illumina_pe151",
        "campaign_dir": f"{C.DOCS}/unassembled_nt_lca/salterns/runs/{s}",
        "baseline_bins_tsv": f"{rollout}/{s}/keep/bins.tsv",
        "baseline_qc_dir": f"{rollout}/qc/new/{s}",
    }


def _stamp(path):
    """Stamp of an input path: a file -> common.file_stamp (size and mtime only above BIG_FILE);
    a directory -> {path, n_files, files: {name: sha256}} of its top-level bin FASTAs plus
    _other_files_stamp() of everything else in it (e.g. depth_dir/<lib>.d1000.txt,
    baseline_qc_dir/checkm1/qa.tsv)."""
    if not path or not os.path.exists(path):
        return None
    if os.path.isdir(path):
        files = C.list_fastas(path)
        out = {"path": os.path.abspath(path), "n_files": len(files),
               "files": {os.path.basename(f): C.sha256_file(f) for f in files}}
        out.update(_other_files_stamp(path, skip={os.path.basename(f) for f in files}))
        return out
    st = os.stat(path)
    if st.st_size > BIG_FILE:
        return {"path": os.path.abspath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}
    return C.file_stamp(path)


def _other_files_stamp(top, skip=()):
    """{n_other_files, other_files: {relative path: {size, mtime_ns, sha256}}, truncated}: every
    regular file under `top` but the top-level names in `skip`, at most DIR_STAMP_DEPTH
    directory levels down (symlinked directories are not entered), walked in sorted order and
    stopped after DIR_STAMP_MAX_FILES files (truncated: true). sha256 is None above
    DIR_HASH_MAX; a file that cannot be read gets 'error' instead."""
    other, truncated = {}, False
    for d, dirs, names in os.walk(top):
        rel = os.path.relpath(d, top)
        depth = 0 if rel == os.curdir else rel.count(os.sep) + 1
        dirs[:] = sorted(dirs) if depth < DIR_STAMP_DEPTH else []
        for n in sorted(names):
            p = os.path.join(d, n)
            if (depth == 0 and n in skip) or not os.path.isfile(p):
                continue
            if len(other) >= DIR_STAMP_MAX_FILES:
                truncated = True
                break
            key = os.path.relpath(p, top)
            try:
                st = os.stat(p)
                other[key] = {"size": st.st_size, "mtime_ns": st.st_mtime_ns,
                              "sha256": C.sha256_file(p) if st.st_size <= DIR_HASH_MAX else None}
            except OSError as exc:
                other[key] = {"error": f"{type(exc).__name__}: {exc}"}
        if truncated:
            break
    return {"n_other_files": len(other), "other_files": other, "truncated": truncated}


def iter_dir(run_dir, k):
    return os.path.join(os.path.abspath(run_dir), f"iter{k}")


def bins_dir(run_dir, k):
    return os.path.join(iter_dir(run_dir, k), "bins")


def list_mags(bins):
    return [C.fasta_stem(p) for p in C.list_fastas(bins)]


def load_run(run_dir):
    return C.read_json(os.path.join(run_dir, "run.json"))


def write_membership(bins, path):
    """membership.tsv for a bins directory: one row per contig (frozen columns)."""
    rows = []
    for f in C.list_fastas(bins):
        mag = C.fasta_stem(f)
        for name, _, seq in C.read_fasta(f):
            m, contig = C.split_contig_name(name)
            if m != mag:
                raise ValueError(f"{f}: contig {name} does not carry the MAG id {mag}")
            rows.append({"mag": mag, "contig": name, "original_contig": contig,
                         "length": len(seq)})
    C.write_tsv(path, rows, MEMBERSHIP_COLUMNS)
    return rows


def _bin_fastas(src_dir, sample):
    """src_dir's bin FASTAs (C.list_fastas) after the source checks stage_bins makes before it
    creates anything: a missing directory (os.listdir's error), none there (FileNotFoundError),
    two that map to one MAG id (ValueError: b1.fa and b1.fna, or b1.fa and b1.fa.gz; the second
    would overwrite the first). init_run makes them before a reset deletes anything."""
    fastas = C.list_fastas(src_dir)
    if not fastas:
        raise FileNotFoundError(f"no bin FASTAs under {src_dir}")
    by_mag = {}
    for f in fastas:
        by_mag.setdefault(C.mag_id(sample, C.fasta_stem(f)), []).append(os.path.basename(f))
    clash = {m: names for m, names in by_mag.items() if len(names) > 1}
    if clash:
        raise ValueError(f"{src_dir}: FASTAs that map to one MAG id: {clash}")
    return fastas


def stage_bins(src_dir, sample, out_bins):
    """Copy every bin FASTA of src_dir to out_bins/<sample>__<bin>.fa with contigs renamed
    '<mag>|<first word of the source header>'. Returns {mag: (n_contigs, bp)}. Before anything
    is created it refuses a source without FASTAs, two FASTAs that map to one MAG id
    (_bin_fastas) and a target under a forbidden root."""
    fastas = _bin_fastas(src_dir, sample)
    C.check_writable(os.path.join(out_bins, "x"))
    os.makedirs(out_bins, exist_ok=True)
    staged = {}
    for f in fastas:
        mag = C.mag_id(sample, C.fasta_stem(f))
        recs, seen = [], set()
        for name, _, seq in C.read_fasta(f):
            if name in seen:
                raise ValueError(f"{f}: duplicate contig {name}")
            seen.add(name)
            recs.append((C.contig_name(mag, name), seq))
        C.write_fasta(os.path.join(out_bins, f"{mag}.fa"), recs)
        staged[mag] = (len(recs), sum(len(s) for _, s in recs))
    return staged


def loop_state(run_dir):
    """What a refine loop leaves in run_dir: refine_state.json, iter<k> for k >= 1 and final/
    (names present, in that order)."""
    if not os.path.isdir(run_dir):
        return []
    names = os.listdir(run_dir)
    iters = sorted((int(n[4:]), n) for n in names
                   if n.startswith("iter") and n[4:].isdecimal() and int(n[4:]) >= 1)
    return ([n for n in (RUN_STATE, "final") if n in names]
            + [n for _, n in iters])


def later_stages(run_dir):
    """What the stages after the refine loop leave in run_dir: recruit/, fragments/, clusters/, greedy/, pool/,
    clearinghouse/ (and a retired stage's clusters_v3/),
    and a pipeline.json whose records of stages other than init say 'done' (the driver skips
    those). Descriptions of those present (an unreadable pipeline.json counts too); init_run
    refuses them, reset or not, because a reset deletes only loop_state()."""
    if not os.path.isdir(run_dir):
        return []
    out = [f"{d}/" for d in LATER_STAGE_DIRS + RETIRED_STAGE_DIRS if os.path.lexists(os.path.join(run_dir, d))]
    pj = os.path.join(run_dir, PIPELINE_JSON)
    if os.path.lexists(pj):
        try:
            done = sorted(s for s, r in (C.read_json(pj).get("stages") or {}).items()
                          if s != "init" and isinstance(r, dict) and r.get("status") == "done")
        except (OSError, ValueError, TypeError, AttributeError) as exc:
            out.append(f"{PIPELINE_JSON} (unreadable: {type(exc).__name__}: {exc})")
        else:
            if done:
                out.append(f"{PIPELINE_JSON} (stages done: {', '.join(done)})")
    return out


class PlacementError(RuntimeError):
    """A stage directory cannot be placed beside clusters/ (place_beside_clusters)."""


def place_beside_clusters(run_dir, name):
    """Put <run>/<name> on the disk that holds clusters/ (revision 2 of analysis/greedy_stage/PLAN.md).

    When <run>/clusters is a symlink (the step-7/8 lane puts it on /mnt/hot) and <run>/<name> does not exist, make
    <dirname(realpath(clusters))>/<name> and link <run>/<name> to it, so the stage's output does not land on the run's
    own disk (FM's root disk). Nothing is done when clusters/ is a real directory or missing, or when <run>/<name>
    already exists (a directory or a link). Refused (PlacementError) when the physical target exists but the link does
    not: an orphan left by _remove, which unlinks a stage link and keeps its target; linking it again would bring its
    old outputs back. Returns the physical directory the stage writes to (realpath of <run>/<name>), or None when
    <run>/<name> does not exist and nothing was placed."""
    if name not in PLACED_STAGE_DIRS:
        raise ValueError(f"place_beside_clusters: {name!r} is not one of {PLACED_STAGE_DIRS}")
    run_dir = os.path.abspath(run_dir)
    link = os.path.join(run_dir, name)
    clusters = os.path.join(run_dir, "clusters")
    if os.path.lexists(link):
        if os.path.islink(link) and not os.path.exists(link):
            raise PlacementError(f"{link} is a dangling link (to {os.readlink(link)}); remove it or restore its "
                                 "target")
        return os.path.realpath(link)
    if not os.path.islink(clusters):
        return None
    if not os.path.isdir(clusters):
        raise PlacementError(f"{clusters} is a dangling link (to {os.readlink(clusters)})")
    target = os.path.join(os.path.dirname(os.path.realpath(clusters)), name)
    if os.path.lexists(target):
        raise PlacementError(
            f"{target} exists but {link} does not: an orphan of an earlier {name}/ (a redo or reset unlinks the run's "
            f"link and keeps its target). Move it aside or delete it before {name} runs again")
    C.check_writable(os.path.join(target, "x"))
    C.check_writable(link)
    os.makedirs(target)
    os.symlink(target, link)
    C.log(f"{name}/ placed beside clusters/: {link} -> {target}", "runs")
    return target


_LANE_START = re.compile(r"^\[[^\]]*\] ([A-Za-z0-9_]+): start\b")


def _lane_run_alive(sample):
    """False only when /proc was read and no process runs s78_one.sh for `sample` (whatever unit started the lane);
    True when one does, or on any error (fails closed: the reserve stays)."""
    want = sample.encode()
    try:
        pids = [p for p in os.listdir("/proc") if p.isdigit()]
    except OSError:
        return True
    for pid in pids:
        try:
            with open(f"/proc/{pid}/cmdline", "rb") as fh:
                argv = fh.read().split(b"\0")
        except OSError:
            continue
        if any(os.path.basename(a) == b"s78_one.sh" and argv[i + 1] == want for i, a in enumerate(argv[:-1])):
            return True
    return False


def lane_state(status_path=None):
    """The step-7/8 lane's memory reserve, beyond KEEP_FREE_GB (revision 2 of analysis/greedy_stage/PLAN.md; the taxfold
    owner's rule in cpg_pool/run_sample.sh): {'reserve_gb', 'lane_run', 'in_step8', 'status'}.

    The status file is status_path, else MAGP_LANE_STATUS, else LANE_STATUS_DEFAULT; an empty MAGP_LANE_STATUS turns
    the reserve off. The reserve is MAGP_LANE_STEP8_GB (default 50) when the file exists, its last '<S>: start' run has
    no '<S>: rc=' line after that start, <dir of the file>/<S>.out contains 'step 8 to top hits' or 'waiting for
    memory' (LANE_RESERVE_MARKS: in step 8, or waiting to start it), and a process still runs s78_one.sh for <S>
    (_lane_run_alive; a lane killed mid-run leaves no rc= line); else 0. 'in_step8' is True from that .out match on.
    Read afresh at each call, so a memory wait sees the lane move."""
    path = status_path if status_path is not None else os.environ.get(LANE_STATUS_ENV, LANE_STATUS_DEFAULT)
    out = {"reserve_gb": 0.0, "lane_run": None, "in_step8": False, "status": path or "off"}
    if not path or not os.path.isfile(path):
        return out
    try:
        with open(path, errors="replace") as fh:
            lines = fh.read().splitlines()
    except OSError:
        return out
    cur, start_i = None, None
    for i, ln in enumerate(lines):
        m = _LANE_START.match(ln)
        if m:
            cur, start_i = m.group(1), i
    if cur is None or any(f"{cur}: rc=" in ln for ln in lines[start_i + 1:]):
        return out
    out["lane_run"] = cur
    try:
        with open(os.path.join(os.path.dirname(path), f"{cur}.out"), errors="replace") as fh:
            out["in_step8"] = LANE_RESERVE_MARKS.search(fh.read()) is not None
    except OSError:
        return out
    if not out["in_step8"] or not _lane_run_alive(cur):
        return out
    try:
        out["reserve_gb"] = float(os.environ.get(LANE_STEP8_GB_ENV, "") or LANE_STEP8_GB)
    except ValueError:
        out["reserve_gb"] = LANE_STEP8_GB
    return out


def lane_reserve_gb(status_path=None):
    """lane_state(status_path)['reserve_gb']."""
    return lane_state(status_path)["reserve_gb"]


def lane_sample(run_dir):
    """The run's sample as the lane names it: run.json 'sample', else the run directory's name up to its first '.'
    (run_sample.sh's rule: R2_C_D2.combined_031 -> R2_C_D2)."""
    try:
        s = (C.read_json(os.path.join(run_dir, "run.json")) or {}).get("sample")
    except (OSError, ValueError, AttributeError):
        s = None
    return s or os.path.basename(os.path.abspath(run_dir)).split(".")[0]


LANE_OUTD_DEFAULT = "/mnt/hot/magp_s78"   # lane.sh's OUTD (MAGP_LANE_OUTD), where it writes lane.status


def _lane_lists(status_path):
    """The run lists of the lane.sh processes that write status_path (argv 'lane.sh TAG LIST [T8]', OUTD from the
    process's MAGP_LANE_OUTD, else LANE_OUTD_DEFAULT; LIST relative to the process's cwd): a list of sample lists, or
    None when /proc or a list file could not be read (unknown)."""
    try:
        want = os.path.realpath(status_path)
        pids = [p for p in os.listdir("/proc") if p.isdigit()]
    except OSError:
        return None
    out = []
    for pid in pids:
        try:
            with open(f"/proc/{pid}/cmdline", "rb") as fh:
                argv = [a.decode(errors="replace") for a in fh.read().split(b"\0")]
        except OSError:
            continue
        i = next((k for k, a in enumerate(argv) if os.path.basename(a) == "lane.sh"), None)
        if i is None or len(argv) < i + 3 or not argv[i + 2]:
            continue
        try:
            with open(f"/proc/{pid}/environ", "rb") as fh:
                env = dict(e.split(b"=", 1) for e in fh.read().split(b"\0") if b"=" in e)
            outd = env.get(b"MAGP_LANE_OUTD", b"").decode() or LANE_OUTD_DEFAULT
            cwd = os.readlink(f"/proc/{pid}/cwd")
            if os.path.realpath(os.path.join(cwd, outd, "lane.status")) != want:
                continue
            with open(os.path.join(cwd, argv[i + 2]), errors="replace") as fh:
                out.append([ln.strip() for ln in fh if ln.strip()])
        except FileNotFoundError:
            continue                                                # the process ended meanwhile
        except (OSError, ValueError):
            return None
    return out


def _lane_will_reach(sample, all_lines, lists):
    """Whether a running lane will run the sample again: 'retry' when a lane over this status file is in the sample
    itself and a 'lane: <S> hit a full disk ... run again' line follows its last '<S>: ' line (lane.sh's full-disk
    retry, which reruns it whatever it left), 'list' when a lane's list holds the sample after its current run (the
    last '<X>: start' line's sample; lane.sh skips it there if its top hits exist), False when no running lane will,
    None when unknown (lists is None)."""
    if lists is None:
        return None
    if not lists:
        return False
    cur = None
    for ln in all_lines:
        m = _LANE_START.match(ln)
        if m:
            cur = m.group(1)
    mine = re.compile(rf"(^|\] ){re.escape(sample)}: ")
    last = max((i for i, ln in enumerate(all_lines) if mine.search(ln)), default=-1)
    retry = any(f"lane: {sample} hit a full disk" in ln for ln in all_lines[last + 1:])
    if cur == sample and retry and any(sample in runs_ for runs_ in lists):
        return "retry"
    if any(cur in runs_ and sample in runs_[runs_.index(cur) + 1:] for runs_ in lists):
        return "list"
    return False


def lane_release(run_dir, status_path=None):
    """None when the step-7/8 lane has released the run, else why not, with the remedy for that state: taxfold's chain
    rule (run_sample.sh, run_chain.sh), which the greedy stage replaces. The status file is chosen as in lane_state (an
    empty MAGP_LANE_STATUS turns the check off; a missing file passes). When the file has lines for the run's sample
    ('[time] <S>: ...'), the last must carry '<S>: rc=0'; a run with no lines is not a lane run and passes. The
    remedy follows the lane (lane.sh): a process running the sample (_lane_run_alive), the lane's full-disk retry of it,
    or a running lane whose list holds it after its current run (_lane_will_reach) means wait; a lane's list skips a
    run whose clusters/work/tophits.npz exists, so such a run is checked by hand and released with an
    '<S>: rc=0 (cleared by hand: <reason>)' line, as a held run ('rc=held') is; a run without top hits that no lane
    will reach is rerun through the lane (one lane at a time). In every case <dir of the file>/<S>.out must not
    contain 'verify: FAILED' (the chain reads the log itself, so no status line releases it: the run is checked by
    hand and the log moved aside)."""
    path = status_path if status_path is not None else os.environ.get(LANE_STATUS_ENV, LANE_STATUS_DEFAULT)
    if not path or not os.path.isfile(path):
        return None
    sample = lane_sample(run_dir)
    mine = re.compile(rf"(^|\] ){re.escape(sample)}: ")
    try:
        with open(path, errors="replace") as fh:
            all_lines = [ln.rstrip("\n") for ln in fh]
    except OSError as exc:
        return f"the lane status {path} is unreadable ({exc})"
    lines = [ln for ln in all_lines if mine.search(ln)]
    clear = (f"check the run by hand (verify_run.py), then append '[<time>] {sample}: rc=0 (cleared by hand: <reason>)'"
             f" to {path} (taxfold's chain reads the same line)")
    if lines and f"{sample}: rc=0" not in lines[-1]:
        last = lines[-1]
        rc = re.search(rf"{re.escape(sample)}: rc=(\S+)", last)
        head = f"the step-7/8 lane has not released {sample}: its last line in {path} is {last!r}, not '{sample}: rc=0'"
        if rc is not None and rc.group(1).startswith("held"):
            return f"{head}. The lane held the run for a check by hand (lane.sh's header): {clear}"
        if rc is None and _lane_run_alive(sample):
            return f"{head}. The lane is in the run now (s78_one.sh runs it): wait for it"
        tophits = os.path.isfile(os.path.join(run_dir, "clusters", "work", "tophits.npz"))
        reach = _lane_will_reach(sample, all_lines, _lane_lists(path))
        if reach == "retry":
            return f"{head}. The lane will run it again (lane.sh's full-disk retry, once the disks have room): wait for it"
        if reach == "list" and not tophits:
            return f"{head}. A running lane will reach it again (its run list holds it after its current run): wait for it"
        if tophits:
            why = ("no process runs it (the lane stopped after step 8 wrote its top hits)" if rc is None else
                   f"the lane's run ended rc={rc.group(1)} after step 8 wrote its top hits")
            return (f"{head}. {why[0].upper() + why[1:]}, and a relaunched lane skips a run whose top hits exist "
                    f"(lane.sh): {clear}")
        what = ("no process runs it (the lane was stopped mid-run)" if rc is None else
                f"the lane failed the run (rc={rc.group(1)})")
        if reach is None:
            return (f"{head}. {what[0].upper() + what[1:]}, before step 8's top hits; whether a running lane will "
                    "reach it again is unknown (/proc or its run list unreadable): if a running lane lists it after its"
                    " current run, wait; otherwise fix the cause and rerun it through the lane, never beside a running "
                    "lane")
        return (f"{head}. {what[0].upper() + what[1:]}, before step 8's top hits, and no running lane will reach it "
                "again: fix the cause and rerun it through the lane (one lane at a time, never beside a running lane)")
    out = os.path.join(os.path.dirname(path), f"{sample}.out")
    try:
        with open(out, errors="replace") as fh:
            failed = LANE_VERIFY_FAILED in fh.read()
    except FileNotFoundError:
        failed = False
    except OSError as exc:
        return f"the lane's log {out} is unreadable ({exc})"
    if failed:
        return (f"the lane's verify FAILED for {sample} ({out} holds '{LANE_VERIFY_FAILED}'). No status line releases "
                f"it (taxfold's chain reads this log too): check the run by hand (verify_run.py), and only if it is "
                f"fine move the log aside (e.g. to {sample}.out.verify_failed), which releases it for both")
    return None

def _remove(path):
    """Delete a file, a directory tree, or a symlink (the link itself, never its target)."""
    C.check_writable(path)
    if os.path.isdir(path) and not os.path.islink(path):
        shutil.rmtree(path)
    else:
        os.remove(path)


def _inside(path, top):
    return path == top or path.startswith(top.rstrip(os.sep) + os.sep)


def _deleted_source(src, doomed):
    """The entry of `doomed` (paths init_run is about to remove) that bins_src lies in, else
    None: src or one of its ancestors is that entry (compared by physical_path, so another
    spelling of the run dir counts), or src resolves (realpath) into a doomed real directory,
    which rmtree empties. A doomed symlink is only unlinked; what it points to survives."""
    chain, p = set(), os.path.abspath(src)
    while True:
        chain.add(C.physical_path(p))
        if os.path.dirname(p) == p:
            break
        p = os.path.dirname(p)
    real = os.path.realpath(src)
    for d in doomed:
        if C.physical_path(d) in chain or (not os.path.islink(d)
                                           and _inside(real, os.path.realpath(d))):
            return d
    return None


def check_own_library(inputs):
    """Refuse (ValueError) an own read library (inputs['own_library'], else inputs['sample']) that has no
    <lib>.d1000.txt table in inputs['depth_dir'] when that directory holds some: the contig audit would find no depth
    of the sample's own library, and its coverage evidence (cov_own, cov_z) would be empty for every contig with
    nothing to say so. A run without depth tables is not refused: no coverage evidence is expected of it."""
    from . import contig_audit as CA         # lazy: contig_audit is the one reader of the depth tables
    libs = [os.path.basename(p)[:-len(CA.DEPTH_SUFFIX)] for p in CA.depth_files(inputs.get("depth_dir"))]
    own = inputs.get("own_library") or inputs["sample"]
    if libs and own not in libs:
        shown = ", ".join(libs[:8]) + (f", ... ({len(libs)} in all)" if len(libs) > 8 else "")
        raise ValueError(
            f"own_library {own!r} has no {CA.DEPTH_SUFFIX} table in {inputs['depth_dir']} (libraries: {shown}): "
            "the contig audit's coverage evidence would be empty for every contig; give own_library as one of "
            "those library names (a name, not a path)")


def init_run(run_dir, inputs, *, settings=None, force=False, reset=False):
    """Create run_dir/run.json and iter0 (staged bins + membership). `inputs` is a dict like
    salterns_inputs(); 'sample' and 'bins_src' are required, the rest are optional and only
    the stages that need them read them. Nothing is created under a forbidden root.

    Refused (FileExistsError, ValueError, PermissionError) before anything changes:
      * an existing run.json without force (force re-initialises: iter0 is replaced);
      * later_stages() (recruit/, fragments/, clusters/, stages done in pipeline.json), reset
        or not: the run went past the loop, the driver would skip those stages, and a reset
        deletes only the loop's state; use a new run dir or clone-run;
      * loop_state() (refine_state.json, iter<k> with k >= 1, final/) without reset: the new
        iter0 would sit under the old loop's state and refine would resume it. reset=True
        deletes exactly those leftovers and replaces iter0; it does not imply force (an
        existing run.json still needs it);
      * a bins_src that stage_bins refuses (missing, no FASTAs, two FASTAs of one MAG id) or
        that lies in what this call deletes (a leftover, or the iter0 it replaces);
      * an own read library (inputs['own_library'], else the sample) with no depth table in a
        depth_dir that holds some (check_own_library).
    The new iter0 (bins and membership.tsv) is staged into a temporary sibling, and run.json's
    record built, before anything is deleted: a failure there (a duplicate contig, an I/O
    error, an interrupt) leaves the run dir as it was. Then the leftovers go, refine_state.json
    last; the old iter0 is moved aside, run.json written, the new iter0 moved in and the old
    one removed. An error in between removes the temporary directory and, while run.json is
    still the old one, moves the old iter0 back; a crash leaves the previous run or no iter0
    (refine fails loudly), never new bins under an old run.json or an old loop's state. An
    existing iter0 without force or reset (no run.json, no loop state) is staged where it is,
    as before."""
    for key in ("sample", "bins_src"):
        if not inputs.get(key):
            raise ValueError(f"inputs need {key!r}")
    run_dir = os.path.abspath(run_dir)
    rj = os.path.join(run_dir, "run.json")
    C.check_writable(rj)
    if os.path.exists(rj) and not force:
        # the remedy as the init CLI takes it (synth.add_cli), for what run_dir holds: none
        # re-initialises a run that went past the loop (refused below, force and reset or not)
        later = later_stages(run_dir)
        if later:
            raise FileExistsError(
                f"{rj} exists and {run_dir} holds outputs of the stages after the refine loop "
                f"({'; '.join(later)}), which no init replaces: use a new run dir or "
                "`clone-run` (iteration 0 into a new run dir)")
        remedy = ("`init --force --reset` (runs.init_run(..., force=True, reset=True))"
                  if loop_state(run_dir) else "`init --force` (runs.init_run(..., force=True))")
        raise FileExistsError(f"{rj} exists (use {remedy} to re-initialise)")
    later = later_stages(run_dir)
    if later:
        raise FileExistsError(
            f"{run_dir} holds outputs of the stages after the refine loop ({'; '.join(later)}); "
            "re-staging iter0 under them would mix two runs (the driver skips a stage that "
            "pipeline.json records as done) and a reset deletes only the loop's state. Use a "
            "new run dir or `clone-run` (iteration 0 into a new run dir)")
    left = loop_state(run_dir)
    if left and not reset:
        # the remedy as the init CLI takes it (synth.add_cli): --force only when run.json exists
        remedy = ("`init --force --reset` (runs.init_run(..., force=True, reset=True))"
                  if os.path.exists(rj) else "`init --reset` (runs.init_run(..., reset=True))")
        raise FileExistsError(
            f"{run_dir} holds a refine loop's state ({', '.join(left)}); re-staging iter0 under "
            "it would mix two runs (refine resumes refine_state.json). Use a new run dir, "
            f"`clone-run` (iteration 0 into a new run dir), or {remedy} to delete them first")
    src, sample = inputs["bins_src"], inputs["sample"]
    _bin_fastas(src, sample)
    check_own_library(inputs)
    it0 = iter_dir(run_dir, 0)
    replace = (force or reset) and os.path.lexists(it0)
    hit = _deleted_source(src, [os.path.join(run_dir, n) for n in left]
                          + ([it0] if replace else []))
    if hit:
        raise ValueError(f"bins_src {src} lies in {hit}, which this init deletes; copy the bins "
                         "out of the run dir first")
    in_place = os.path.lexists(it0) and not replace
    stage = it0 if in_place else os.path.join(run_dir, f".iter0.new.{os.getpid()}")
    C.check_writable(os.path.join(stage, "bins", "x"))
    if not in_place and os.path.lexists(stage):        # left by a crashed init with this pid
        _remove(stage)
    try:
        staged = stage_bins(src, sample, os.path.join(stage, "bins"))
        write_membership(os.path.join(stage, "bins"), os.path.join(stage, "membership.tsv"))
        run = {
            "run_id": os.path.basename(os.path.normpath(run_dir)),
            "sample": sample,
            "created": C.now_ct(),
            "inputs": inputs,
            "input_stamps": {k: _stamp(v) for k, v in inputs.items()
                             if isinstance(v, str) and os.path.exists(v)},
            "n_mags": len(staged),
            "mags": {m: {"n_contigs": n, "bp": bp} for m, (n, bp) in sorted(staged.items())},
            "settings": settings or {},
            "code": C.code_provenance(),
        }
    except BaseException:
        if not in_place:
            shutil.rmtree(stage, ignore_errors=True)
        raise
    old, aside = os.path.join(run_dir, f".iter0.old.{os.getpid()}"), False
    try:
        for name in reversed(left):    # refine_state.json last: midway, the old loop resumes
            _remove(os.path.join(run_dir, name))
        if replace:
            if os.path.lexists(old):
                _remove(old)
            os.rename(it0, old)
            aside = True
        C.write_json(rj, run)
        aside = False                  # from here run.json describes the new iter0
        if not in_place:
            os.rename(stage, it0)
    except BaseException:
        if aside:                      # run.json is still the old one: so is iter0
            os.rename(old, it0)
        if not in_place:
            shutil.rmtree(stage, ignore_errors=True)
        raise
    if left:
        C.log(f"reset {run_dir}: deleted {', '.join(left)}", "init")
    if replace:
        _remove(old)
    C.log(f"initialised {run_dir}: {len(staged)} MAGs", "init")
    return run


def carry_forward(prev_bins, new_bins, mags):
    """Hard-link (or copy) the given MAGs' FASTAs from prev_bins into new_bins unchanged. new_bins
    is checked before it is created (also when mags is empty). Each destination is replaced
    atomically: linked (or copied) to '<dst>.tmp.<pid>', then os.replace'd onto dst, so a
    failure (e.g. a missing source) leaves an existing destination untouched, and a symlink at
    dst (dangling or not) is replaced, never written through."""
    C.check_writable(os.path.join(new_bins, "x"))
    os.makedirs(new_bins, exist_ok=True)
    for m in mags:
        src, dst = os.path.join(prev_bins, f"{m}.fa"), os.path.join(new_bins, f"{m}.fa")
        C.check_writable(dst)
        tmp = f"{dst}.tmp.{os.getpid()}"
        if os.path.lexists(tmp):          # left by a crashed carry of a process with this pid
            os.remove(tmp)
        try:
            try:
                os.link(src, tmp)
            except OSError:
                shutil.copy2(src, tmp)
            os.replace(tmp, dst)
        finally:
            # os.replace is a no-op when tmp and dst are already links to one file (a repeated
            # carry) and leaves tmp behind; after a failure tmp may hold a partial copy
            if os.path.lexists(tmp):
                os.remove(tmp)


def write_pruned(prev_bins, new_bins, mag, remove):
    """new_bins/<mag>.fa = prev_bins/<mag>.fa without the contigs in `remove` (pipeline names).
    Returns (n_kept, bp_kept, n_removed, bp_removed)."""
    remove = set(remove)
    keep, seen, nr, bpr = [], set(), 0, 0
    for name, _, seq in C.read_fasta(os.path.join(prev_bins, f"{mag}.fa")):
        seen.add(name)
        if name in remove:
            nr += 1
            bpr += len(seq)
        else:
            keep.append((name, seq))
    missing = remove - seen
    if missing:
        raise KeyError(f"{mag}: contigs to remove not in the MAG: {sorted(missing)[:5]}")
    if not keep:
        raise ValueError(f"{mag}: refusing to write an empty MAG")
    C.write_fasta(os.path.join(new_bins, f"{mag}.fa"), keep)
    return len(keep), sum(len(s) for _, s in keep), nr, bpr
