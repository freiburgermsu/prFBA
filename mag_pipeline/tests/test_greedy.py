"""Tests for the greedy stage as far as it is implemented (analysis/greedy_stage/PLAN.md, revision 2): placement of
greedy/, pool/ and clearinghouse/ beside a symlinked clusters/ (runs.place_beside_clusters), the lane's step-8 memory
reserve (runs.lane_state), greedy.py's stamps and keys, its step-8 checks, its memory wait and its sub-stage
framework (with fake SPECS and BODIES: the real bodies are not ported yet), and the --clusters-subdir greedy readers
(clearinghouse export, cluster-pool).

Everything is written under pytest's tmp_path, except the cross-device cases, which use a fresh directory under
/dev/shm and remove it.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_greedy.py -p no:cacheprovider
"""
import argparse
import gzip
import hashlib
import json
import os
import shutil
import tempfile
import types

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from mag_pipeline import clearinghouse as CH
from mag_pipeline import cluster as K
from mag_pipeline import cluster_pool as CP
from mag_pipeline import common as C
from mag_pipeline import greedy as G
from mag_pipeline import pipeline as PL
from mag_pipeline import qc as Q
from mag_pipeline import runs as RU

from conftest import lane_of

# the toy runs of the clearinghouse and cluster-pool tests, as fixtures under other names (tests/ is not a package:
# pytest puts this directory on sys.path)
from test_clearinghouse import fake_run as ch_run  # noqa: F401  (a fixture)
from test_cluster_pool import _tsv, fake_run as cp_run  # noqa: F401  (a fixture)


@pytest.fixture(autouse=True)
def _hermetic(monkeypatch):
    """No git calls for provenance (conftest keeps the production lane out: MAGP_LANE_STATUS '', a missing default
    status file, and runs._lane_run_alive True for a test's own status file)."""
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"stub": True})


def test_imports_the_worktree_package():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    assert os.path.dirname(os.path.abspath(G.__file__)) == here
    assert os.path.dirname(os.path.abspath(RU.__file__)) == here


def _hot_clusters(tmp_path, run, root=None):
    """Make <run>/clusters a symlink to <root>/R/clusters (as the step-7/8 lane does on /mnt/hot), moving an existing
    clusters/ there. Returns the physical directory that holds clusters/."""
    base = os.path.join(str(root or tmp_path / "hot"), "R")
    os.makedirs(base, exist_ok=True)
    phys = os.path.join(base, "clusters")
    if os.path.isdir(os.path.join(run, "clusters")):
        shutil.move(os.path.join(run, "clusters"), phys)
    else:
        os.makedirs(phys)
    os.symlink(phys, os.path.join(run, "clusters"))
    return os.path.realpath(base)


@pytest.fixture
def shm_dir(tmp_path):
    """A fresh directory on /dev/shm, on another device than tmp_path; removed afterwards."""
    if not os.path.isdir("/dev/shm") or os.stat("/dev/shm").st_dev == os.stat(tmp_path).st_dev:
        pytest.skip("/dev/shm is missing or on the test directory's device")
    d = tempfile.mkdtemp(prefix="magp-test-greedy-", dir="/dev/shm")
    yield d
    shutil.rmtree(d, ignore_errors=True)


# ============================================================================== 1. runs.place_beside_clusters
@pytest.mark.parametrize("clusters", ["real", "missing"])
def test_place_does_nothing_without_a_clusters_link(tmp_path, clusters):
    run = tmp_path / "run"
    run.mkdir()
    if clusters == "real":
        (run / "clusters").mkdir()
    for name in RU.PLACED_STAGE_DIRS:
        assert RU.place_beside_clusters(str(run), name) is None
        assert not os.path.lexists(run / name)
    assert sorted(os.listdir(run)) == (["clusters"] if clusters == "real" else [])
    assert sorted(os.listdir(tmp_path)) == ["run"]
    (run / "pool").mkdir()                                     # an existing stage directory is returned as it is
    assert RU.place_beside_clusters(str(run), "pool") == os.path.realpath(run / "pool")


@pytest.mark.parametrize("name", RU.PLACED_STAGE_DIRS)
def test_place_beside_a_linked_clusters(tmp_path, name):
    run = tmp_path / "run"
    run.mkdir()
    base = _hot_clusters(tmp_path, str(run))
    want = os.path.join(base, name)
    got = RU.place_beside_clusters(str(run), name)
    assert got == want
    assert os.path.islink(run / name) and os.readlink(run / name) == want
    assert os.path.isdir(want) and os.listdir(want) == []
    assert sorted(os.listdir(base)) == sorted(["clusters", name])
    lst = os.lstat(run / name)
    assert RU.place_beside_clusters(str(run), name) == want   # again: the same, nothing changed
    assert os.lstat(run / name).st_mtime_ns == lst.st_mtime_ns and os.readlink(run / name) == want
    assert sorted(os.listdir(base)) == sorted(["clusters", name])
    assert sorted(os.listdir(run)) == sorted(["clusters", name])


def test_place_refuses_an_orphan_target(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    base = _hot_clusters(tmp_path, str(run))
    orphan = os.path.join(base, "pool")
    os.makedirs(orphan)
    with open(os.path.join(orphan, "manifest.json"), "w") as fh:
        fh.write("{}")
    with pytest.raises(RU.PlacementError, match="orphan"):
        RU.place_beside_clusters(str(run), "pool")
    assert not os.path.lexists(run / "pool")
    assert open(os.path.join(orphan, "manifest.json")).read() == "{}"


def test_place_refuses_dangling_links(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    _hot_clusters(tmp_path, str(run))
    os.symlink(tmp_path / "gone", run / "greedy")
    with pytest.raises(RU.PlacementError, match="dangling"):
        RU.place_beside_clusters(str(run), "greedy")
    assert os.readlink(run / "greedy") == str(tmp_path / "gone") and not os.path.exists(tmp_path / "gone")
    # a dangling clusters/ link: nothing is placed
    run2 = tmp_path / "run2"
    run2.mkdir()
    os.symlink(tmp_path / "gone_clusters", run2 / "clusters")
    with pytest.raises(RU.PlacementError, match="dangling"):
        RU.place_beside_clusters(str(run2), "pool")
    assert sorted(os.listdir(run2)) == ["clusters"]


@pytest.mark.parametrize("name", ["clusters", "recruit", "fragments", "clusters_v3", "../greedy", "greedy/x"])
def test_place_refuses_other_names(tmp_path, name):
    run = tmp_path / "run"
    run.mkdir()
    _hot_clusters(tmp_path, str(run))
    with pytest.raises(ValueError):
        RU.place_beside_clusters(str(run), name)
    assert sorted(os.listdir(run)) == ["clusters"]


def test_place_across_devices(tmp_path, shm_dir):
    """clusters/ on another filesystem (as /mnt/hot is from FM's root disk): the stage directory lands there, and so
    do the stage's temporaries; publishing a temporary from the run's own disk is refused."""
    run = tmp_path / "run"
    run.mkdir()
    base = _hot_clusters(tmp_path, str(run), root=shm_dir)
    got = RU.place_beside_clusters(str(run), "greedy")
    assert got == os.path.join(base, "greedy") and got.startswith(os.path.realpath(shm_dir))
    assert os.stat(run / "greedy").st_dev == os.stat(shm_dir).st_dev != os.stat(run).st_dev
    gdir = G.stage_dir(str(run))
    assert gdir == got
    t = G.tmp_dir(gdir, "build")
    assert os.path.dirname(t) == gdir and os.path.basename(t).startswith(f"{G.TMP_PREFIX}build-")
    with open(os.path.join(t, "x"), "w") as fh:
        fh.write("1")
    G.publish(t, os.path.join(gdir, "build"))
    assert open(os.path.join(gdir, "build", "x")).read() == "1" and not os.path.exists(t)
    far = tmp_path / ".tmp-far"
    far.mkdir()
    with pytest.raises(OSError, match="different filesystems"):
        G.publish(str(far), os.path.join(gdir, "synth"))
    assert far.is_dir() and not os.path.exists(os.path.join(gdir, "synth"))


# ============================================================================= 2. runs.lane_state / lane_reserve_gb
TS = "[2026-12-11 14:19:36 CST]"
LANE = [f"{TS} gate: first run S1 (snapshot s78_test)",
        f"{TS} S1: start (fragments -> /h/S1/fragments, clusters -> /h/S1/clusters)",
        f"{TS} S1: rc=0 {TS} done: 0 fragments/, 3.2G clusters/work",
        f"{TS} gate: S1 passed; the rest with NEED_GB=67",
        f"{TS} S2: start (fragments -> /h/S2/fragments, clusters -> /h/S2/clusters)"]
OUT_STEP7 = f"{TS} step 7: fragments\n{TS} E1 done\n"
OUT_STEP8 = OUT_STEP7 + f"{TS} {RU.LANE_STEP8_MARK}: reads r1 r2, 16 threads, temp /t/mm2split (80 GB available)\n"


def _lane(tmp_path, lines, outs, sub="lane"):
    d = tmp_path / sub
    d.mkdir()
    (d / "lane.status").write_text("".join(ln + "\n" for ln in lines))
    for s, text in outs.items():
        (d / f"{s}.out").write_text(text)
    return str(d / "lane.status")


def test_lane_reserve_without_a_lane(tmp_path, monkeypatch):
    assert RU.lane_reserve_gb() == 0.0
    monkeypatch.setenv(RU.LANE_STATUS_ENV, "")
    assert RU.lane_reserve_gb() == 0.0
    monkeypatch.setenv(RU.LANE_STATUS_ENV, str(tmp_path / "no_such.status"))
    assert RU.lane_reserve_gb() == 0.0


def test_lane_reserve_while_the_current_run_is_in_step8(tmp_path, monkeypatch):
    st = _lane(tmp_path, LANE, {"S1": OUT_STEP8, "S2": OUT_STEP8})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    assert RU.lane_reserve_gb() == RU.LANE_STEP8_GB == 50.0
    monkeypatch.setenv(RU.LANE_STEP8_GB_ENV, "33")
    assert RU.lane_reserve_gb() == 33.0
    monkeypatch.setenv(RU.LANE_STEP8_GB_ENV, "lots")
    assert RU.lane_reserve_gb() == 50.0


def test_lane_reserve_reads_afresh_and_ends_with_rc(tmp_path, monkeypatch):
    st = _lane(tmp_path, LANE, {"S2": OUT_STEP7})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    assert RU.lane_reserve_gb() == 0.0                              # S2 is still in step 7
    with open(os.path.join(os.path.dirname(st), "S2.out"), "a") as fh:
        fh.write(OUT_STEP8)
    assert RU.lane_reserve_gb() == 50.0                             # read again at each call
    with open(st, "a") as fh:
        fh.write(f"{TS} S2: rc=0 {TS} verify: ok\n")
    assert RU.lane_reserve_gb() == 0.0                              # S2 finished
    with open(st, "a") as fh:
        fh.write(f"{TS} lane done\n")
    assert RU.lane_reserve_gb() == 0.0


def test_lane_reserve_needs_the_marker_and_the_out_file(tmp_path, monkeypatch):
    st = _lane(tmp_path, LANE, {"S1": OUT_STEP8})                  # S2.out missing; S1's is not read
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    assert RU.lane_reserve_gb() == 0.0
    st2 = _lane(tmp_path, LANE, {"S2": OUT_STEP7}, sub="lane2")
    assert RU.lane_reserve_gb(st2) == 0.0


def test_lane_reserve_follows_a_relaunch(tmp_path):
    lines = LANE + [f"{TS} S2: rc=1 ", f"{TS} S3: start (fragments -> a, clusters -> b)",
                    f"{TS} lane relaunched: S2's step 8 was refused by the read-map memory guard",
                    f"{TS} S2: start (fragments -> a, clusters -> b)"]
    st = _lane(tmp_path, lines, {"S2": OUT_STEP8, "S3": OUT_STEP7})
    assert RU.lane_reserve_gb(st) == 50.0                           # S2 again, in step 8
    st3 = _lane(tmp_path, lines[:-2], {"S2": OUT_STEP8, "S3": OUT_STEP7}, sub="lane3")
    assert RU.lane_reserve_gb(st3) == 0.0                           # S3 current, in step 7


def test_lane_state_default_path_and_liveness(tmp_path, monkeypatch):
    """Unset MAGP_LANE_STATUS reads LANE_STATUS_DEFAULT (the production lane's file); the reserve needs a live
    s78_one.sh for the current run (a lane killed mid-run leaves no rc= line)."""
    st = _lane(tmp_path, LANE, {"S2": OUT_STEP8})
    monkeypatch.delenv(RU.LANE_STATUS_ENV)
    monkeypatch.setattr(RU, "LANE_STATUS_DEFAULT", st)
    assert RU.lane_state() == {"reserve_gb": 50.0, "lane_run": "S2", "in_step8": True, "status": st}
    monkeypatch.setattr(RU, "_lane_run_alive", lambda sample: False)
    assert RU.lane_state() == {"reserve_gb": 0.0, "lane_run": "S2", "in_step8": True, "status": st}
    monkeypatch.setenv(RU.LANE_STATUS_ENV, "")
    assert RU.lane_state() == {"reserve_gb": 0.0, "lane_run": None, "in_step8": False, "status": "off"}


def test_lane_run_alive_scans_proc(tmp_path, monkeypatch):
    """The real _lane_run_alive (conftest stubs it): this pytest is not s78_one.sh for any sample."""
    monkeypatch.undo()
    assert RU._lane_run_alive("no-such-sample-xyz") is False


def test_lane_reserve_status_path_argument(tmp_path, monkeypatch):
    st = _lane(tmp_path, LANE, {"S2": OUT_STEP8})
    assert RU.lane_reserve_gb(st) == 50.0                           # no environment needed
    done = _lane(tmp_path, LANE + [f"{TS} S2: rc=0 "], {"S2": OUT_STEP8}, sub="done")
    monkeypatch.setenv(RU.LANE_STATUS_ENV, done)
    assert RU.lane_reserve_gb() == 0.0
    assert RU.lane_reserve_gb(st) == 50.0                           # the argument wins over the environment


# =========================================================================================== 3. stamps and keys
def test_stamp(tmp_path, monkeypatch):
    p = tmp_path / "a.txt"
    p.write_bytes(b"hello")
    small = G.stamp(str(p))
    assert small == {"sha256": hashlib.sha256(b"hello").hexdigest(), "size": 5}
    q = tmp_path / "sub" / "b.txt"                                  # content, never the path
    q.parent.mkdir()
    q.write_bytes(b"hello")
    assert G.stamp(str(q)) == small
    monkeypatch.setattr(G, "BIG_FILE", 5)                           # at BIG_FILE: size and mtime_ns
    assert G.stamp(str(p)) == {"size": 5, "mtime_ns": os.stat(p).st_mtime_ns}
    os.utime(p, ns=(1_700_000_000_123_456_789, 1_700_000_000_123_456_789))
    assert G.stamp(str(p)) == {"size": 5, "mtime_ns": 1_700_000_000_123_456_789}
    monkeypatch.setattr(G, "BIG_FILE", 6)
    assert G.stamp(str(p)) == small
    assert G.stamp(str(tmp_path / "missing")) is None


def test_key_of():
    a = G.key_of("prev", 1, {"x": 1, "y": [1, 2]}, {"p": "v"})
    assert len(a) == 16 and int(a, 16) >= 0
    assert a == G.key_of("prev", 1, {"y": [1, 2], "x": 1}, {"p": "v"})       # dict order does not matter
    for other in (("prev2", 1, {"x": 1, "y": [1, 2]}, {"p": "v"}), (None, 1, {"x": 1, "y": [1, 2]}, {"p": "v"}),
                  ("prev", 2, {"x": 1, "y": [1, 2]}, {"p": "v"}), ("prev", 1, {"x": 2, "y": [1, 2]}, {"p": "v"}),
                  ("prev", 1, {"x": 1, "y": [2, 1]}, {"p": "v"}), ("prev", 1, {"x": 1, "y": [1, 2]}, {"p": "w"}),
                  ("prev", 1, {"x": 1, "y": [1, 2]}, {"p": "v", "q": None})):
        assert G.key_of(*other) != a, other


def _probe(which):
    """Two functions with one module and qualname (_probe.<locals>.f) and different source."""
    if which == 1:
        def f():
            return 1
    else:
        def f():
            return 2
    return f


def test_source_stamp():
    f1, f1b, f2 = _probe(1), _probe(1), _probe(2)
    assert f1.__qualname__ == f2.__qualname__ and f1.__module__ == f2.__module__
    s1 = G.source_stamp(f1)
    assert len(s1) == 64 and s1 == G.source_stamp(f1b)
    assert G.source_stamp(f2) != s1
    assert G.source_stamp(f1, f2) != G.source_stamp(f2, f1) != s1
    assert G.source_stamp(f1, f2) == G.source_stamp(f1b, f2)


def test_npz_len_and_nfrag(tmp_path):
    run = tmp_path / "run"
    w = run / "clusters" / "work"
    w.mkdir(parents=True)
    p = w / "pool.npz"
    np.savez(p, contig_names=np.array(["S__unbinned|a", "S__unbinned|b", "S__unbinned|c"]),
             contig_len=np.array([4, 6, 2]), read_ordinal=np.arange(5, dtype=np.int64), read_len=np.full(5, 300))
    assert G.npz_len(str(p), "contig_names") == 3 and G.npz_len(str(p), "read_ordinal") == 5
    assert G.nfrag(str(run)) == 8
    np.savez(p, contig_names=np.array(["S__unbinned|a", "S__unbinned|b", "S__unbinned|c"]),
             contig_len=np.array([4, 6, 2]))
    assert G.nfrag(str(run)) == 3                                   # no read_ordinal
    np.savez_compressed(p, contig_names=np.array(["S__unbinned|a"]), read_ordinal=np.zeros(0, np.int64))
    assert G.nfrag(str(run)) == 1                                   # an empty read pool (--no-reads), compressed
    np.savez(p, contig_names=np.zeros((4, 2)), scalar=np.float64(3.0))
    assert G.npz_len(str(p), "contig_names") == 4 and G.npz_len(str(p), "scalar") == 1


def test_need_gib():
    assert G.need_gib(0) == G.MEM_FLOOR_GIB == 14.7
    assert G.need_gib(12.15e6) == 14.7                               # R2_C_D2 (8.39 GiB measured): the floor
    assert G.need_gib(28.12e6) == pytest.approx(6 + 0.35 * 28.12)    # SF2_A_H2O's point, above the floor
    assert G.need_gib(40e6) == pytest.approx(20.0)
    assert G.need_gib(50e6) - G.need_gib(40e6) == pytest.approx(3.5)
    floor_at = (G.MEM_FLOOR_GIB - G.MEM_BASE_GIB) / G.MEM_PER_M_GIB * 1e6
    assert G.need_gib(floor_at - 1e5) == 14.7 and G.need_gib(floor_at + 1e5) > 14.7


# ============================================================================================ 4. step-8 checks
T0 = 1_790_000_000
INPUTS = ("fragments/routing.tsv", "recruit/contig_assignments.tsv", "recruit/read_assignments.parquet")
# the order step 8 writes its files in (seconds after T0)
ORDER = {"queries_contigs.fa": 0, "queries_reads.fa.gz": 0, "pool.npz": 0, "pool.json": 10, "contigs.paf.gz": 20,
         "contigs.paf.gz.log": 20, "reads.paf.gz": 25, "reads.paf.gz.log": 25, "map.json": 30, "tophits.npz": 40,
         "tophits.json": 50}


def _cmd_log(path, flags):
    """A minimap2 log as step 8 leaves it (C.run's command line, minimap2's own CMD line)."""
    with open(path, "w") as fh:
        fh.write(f"{TS} minimap2 -x {' '.join(flags)} -t 4 -I 4G - queries.fa\n")
        fh.write("[M::mm_idx_gen::1.0*1.00] collected minimizers\n")
        fh.write(f"[M::main] CMD: minimap2 -x {' '.join(flags)} -t 4 -I 4G --split-prefix part - queries.fa\n")
        fh.write("[M::main] Real time: 1.0 sec; CPU: 1.0 sec; Peak RSS: 0.1 GB\n")


def _set_order(w, override=None):
    for f, dt in {**ORDER, **(override or {})}.items():
        p = os.path.join(w, f)
        if os.path.exists(p):
            t = int((T0 + dt) * 1e9)
            os.utime(p, ns=(t, t))


def _edit(path, fn):
    rec = json.loads(open(path).read())
    fn(rec)
    with open(path, "w") as fh:
        json.dump(rec, fh)


def make_step8(run, reads=True, reads_params=None):
    """A finished step 8 in <run>/clusters/work with the real records' shapes (cluster.run's pool/map/tophits.json,
    fingerprints by cluster._fingerprint) and tiny files. reads=False: a pool without read pairs; reads_params says
    whether map.json params still carry the reads flags (cluster.run always writes them)."""
    run = str(run)
    w = os.path.join(run, "clusters", "work")
    os.makedirs(w)
    elsewhere = os.path.join(os.path.dirname(run), "old_snapshot", os.path.basename(run))
    inputs = {}
    for rel in INPUTS:
        p = os.path.join(run, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as fh:
            fh.write("contig\tmag\tstatus\nS__unbinned|a\tS__bin.1\tRECRUITED\n" if rel.endswith("assignments.tsv")
                     else f"{rel} rows\n")
        # the recorded path is another snapshot's: step8_fresh judges the file under this run
        inputs[rel] = {"path": os.path.join(elsewhere, rel), "sha256": C.sha256_file(p), "size": os.path.getsize(p)}
    flags = G.step8_flags()
    p_pool = dict(contigs_fasta=None, credited=["CLUSTER_CREDIT", "RECRUITED"], inputs=inputs, max_read_pairs=None,
                  own_routes=["own_genome"], reads1=None, reads2=None, require_step7=True, seed=1729, use_reads=reads)
    nr = 3 if reads else 0
    C.write_json(os.path.join(w, "pool.json"),
                 dict(stage="pool", params=p_pool, fingerprint=K._fingerprint(p_pool),
                      finished="2026-12-11 12:57:32 CST",
                      sample="S", n_contigs=2, contig_bp=6, n_read_pairs=nr, contigs={"n_pool": 2},
                      reads={"n_pool": nr} if reads else None,
                      queries={"contigs": os.path.join(w, "queries_contigs.fa"),
                               "reads": os.path.join(w, "queries_reads.fa.gz") if reads else None}))
    np.savez(os.path.join(w, "pool.npz"), contig_names=np.array(["S__unbinned|a", "S__unbinned|b"]),
             contig_len=np.array([4, 2]), read_ordinal=np.arange(nr, dtype=np.int64), read_len=np.full(nr, 8))
    C.write_fasta(os.path.join(w, "queries_contigs.fa"), [("c0", "ACGT"), ("c1", "GG")])
    with gzip.open(os.path.join(w, "contigs.paf.gz"), "wt") as fh:
        fh.write("c0\t4\t0\t4\t+\tg1|x\t100\t0\t4\t4\t4\t60\tAS:i:8\n")
    _cmd_log(os.path.join(w, "contigs.paf.gz.log"), flags["contig"])
    p_map = dict(pool=K._fingerprint(p_pool), targets={"n": 2, "bytes": 200, "sha256": "0" * 64},
                 contig=flags["contig"])
    if reads if reads_params is None else reads_params:
        p_map["reads"] = flags["reads"]
    mrec = dict(stage="map", params=p_map, fingerprint=K._fingerprint(p_map), finished="2026-12-11 14:03:23 CST",
                targets={"n": 2}, split_index="4G", threads=4,
                contigs=dict(preset=flags["contig"][0], extra=flags["contig"][1:], paf_lines=1))
    if reads:
        with gzip.open(os.path.join(w, "queries_reads.fa.gz"), "wt") as fh:
            for j in range(nr):
                fh.write(f">r{j}/1\nAAAA\n>r{j}/2\nCCCC\n")
        with gzip.open(os.path.join(w, "reads.paf.gz"), "wt") as fh:
            fh.write("r0/1\t4\t0\t4\t+\tg1|x\t100\t0\t4\t4\t4\t60\tAS:i:8\n")
        _cmd_log(os.path.join(w, "reads.paf.gz.log"), flags["reads"])
        mrec["reads"] = dict(preset=flags["reads"][0], extra=flags["reads"][1:], paf_lines=1)
    C.write_json(os.path.join(w, "map.json"), mrec)
    np.savez(os.path.join(w, "tophits.npz"), status=np.array([0, 1, 2]))
    p_th = dict(cap_rule="bound-2026-12-03", map=mrec["fingerprint"], max_tophits=50, ratio=0.9)
    C.write_json(os.path.join(w, "tophits.json"),
                 dict(stage="tophits", params=p_th, fingerprint=K._fingerprint(p_th),
                      finished="2026-12-11 14:16:25 CST", counts={"contig": {"clustered": 1}}))
    _set_order(w)
    return w


@pytest.fixture
def s8(tmp_path):
    run = tmp_path / "run"
    w = make_step8(run)
    return types.SimpleNamespace(run=str(run), w=w)


def test_step8_fine(s8):
    assert G.step8_consistent(s8.run) == []
    assert G.step8_fresh(s8.run) == []
    assert G.step8_problems(s8.run) == []


def test_step8_order_is_judged_in_whole_seconds(s8):
    """mtimes are floored to seconds: pool.json and a PAF written in the same second, in either order, are fine."""
    _set_order(s8.w, {"pool.json": 10.9, "contigs.paf.gz": 10.1, "reads.paf.gz": 10.5})
    assert G.step8_consistent(s8.run) == []


def test_step8_pool_fingerprint_chain(s8):
    _edit(os.path.join(s8.w, "map.json"), lambda r: r["params"].update(pool="0" * 16))
    _set_order(s8.w)
    probs = G.step8_consistent(s8.run)
    assert len(probs) == 1 and probs[0].startswith("map.json was made from pool 0000000000000000")


def test_step8_map_fingerprint_chain(s8):
    _edit(os.path.join(s8.w, "tophits.json"), lambda r: r["params"].update(map="feedfacefeedface"))
    _set_order(s8.w)
    probs = G.step8_consistent(s8.run)
    assert len(probs) == 1 and probs[0].startswith("tophits.json was made from map feedfacefeedface")


def test_step8_old_flags_in_map_json(s8):
    _edit(os.path.join(s8.w, "map.json"),
          lambda r: r["params"].update(contig=["map-ont", "-c", "-N", "50", "-p", "0.5"]))
    _set_order(s8.w)
    probs = G.step8_consistent(s8.run)
    assert probs == [f"step 8 mapped contigs with map-ont -c -N 50 -p 0.5; today's flags are "
                     f"{' '.join(G.step8_flags()['contig'])}"]


@pytest.mark.parametrize("log,flags", [
    ("contigs.paf.gz.log", ["map-ont", "-c", "-N", "50", "-p", "0.5"]),
    ("reads.paf.gz.log", ["sr", "-c", "-N", "1000", "-p", "0.2", "--secondary=yes"]),     # --frag=no missing
    ("contigs.paf.gz.log", None),                                                          # no CMD line
])
def test_step8_paf_log_without_the_flags(s8, log, flags):
    p = os.path.join(s8.w, log)
    if flags is None:
        with open(p, "w") as fh:
            fh.write(f"{TS} minimap2 started\n")
    else:
        _cmd_log(p, flags)
    _set_order(s8.w)
    probs = G.step8_consistent(s8.run)
    assert len(probs) == 1 and probs[0].startswith(f"clusters/work/{log}'s minimap2 command carries")


def test_step8_paf_log_last_cmd_counts(s8):
    """C.run appends to the log: a redo's CMD line, the last, is the one judged."""
    p = os.path.join(s8.w, "contigs.paf.gz.log")
    good = open(p).read()
    _cmd_log(p, ["map-ont", "-c", "-N", "50", "-p", "0.5"])
    with open(p, "a") as fh:
        fh.write(good)
    _set_order(s8.w)
    assert G.step8_consistent(s8.run) == []
    with open(p, "a") as fh:
        fh.write("[M::main] CMD: minimap2 -x map-ont -c -N 50 -p 0.5 -t 4 - q.fa\n")
    assert len(G.step8_consistent(s8.run)) == 1


@pytest.mark.parametrize("override,msg", [
    ({"contigs.paf.gz": 35}, "clusters/work/contigs.paf.gz is newer than map.json"),   # a failed redo's new PAF
    ({"reads.paf.gz": 5}, "clusters/work/pool.json is newer than reads.paf.gz"),
    ({"tophits.npz": 55}, "clusters/work/tophits.npz is newer than tophits.json"),
    ({"queries_reads.fa.gz": 15}, "clusters/work/queries_reads.fa.gz is newer than pool.json"),
    ({"pool.npz": 11}, "clusters/work/pool.npz is newer than pool.json"),
])
def test_step8_file_order(s8, override, msg):
    _set_order(s8.w, override)
    probs = G.step8_consistent(s8.run)
    assert len(probs) == 1 and probs[0].startswith(msg)


@pytest.mark.parametrize("name,pid", [("contigs.paf.gz.tmp.4242", 4242), ("reads.paf.gz.tmp.17", 17),
                                      (".mm2split.part0", None), (".mm2split.88", 88), (".map.json.part3131", 3131),
                                      ("tophits.npz.tmp.5", 5)])
def test_step8_running(s8, name, pid, tmp_path):
    """A temporary of a live writer (a fake /proc holds its pid) is a running step 8, reported alone; one whose
    writer is dead is an orphan, ignored by the check and listed by step8_temporaries; one with no pid in its name
    counts as live."""
    assert G._temp_pid(name) == pid
    open(os.path.join(s8.w, name), "w").close()
    proc = tmp_path / "proc"
    proc.mkdir()
    if pid is not None:
        (proc / str(pid)).mkdir()
    os.remove(os.path.join(s8.w, "map.json"))                      # a running step 8 is reported before the rest
    assert G.step8_consistent(s8.run, proc=str(proc)) == [
        f"{G.RUNNING} (temporaries of a live writer in clusters/work: {name})"]
    assert G.step8_temporaries(s8.run, proc=str(proc)) == ([name], [])
    if pid is not None:
        (proc / str(pid)).rmdir()
        assert G.step8_temporaries(s8.run, proc=str(proc)) == ([], [name])
        assert G.step8_consistent(s8.run, proc=str(proc)) == ["clusters/work/map.json is missing or unreadable"]


def _proc(root, pid, argv, cwd):
    d = root / str(pid)
    d.mkdir(parents=True)
    (d / "cmdline").write_bytes(b"\0".join(a.encode() for a in argv) + b"\0")
    os.symlink(cwd, d / "cwd")


def test_step8_running_scans_processes(tmp_path):
    """A 'mag_pipeline cluster' process (or /usr/bin/time around it) on the same physical clusters/ counts as a
    running step 8, by an absolute or a relative --run-dir and through a clusters/ symlink; other subcommands, other
    runs and the driver ('pipeline run', the greedy stage's own parent) do not."""
    run = tmp_path / "run"
    hot = _hot_clusters(tmp_path, str(run.mkdir() or run))
    other = tmp_path / "other"
    (other / "clusters").mkdir(parents=True)
    alias = tmp_path / "alias"                                      # another run dir with the same clusters/
    alias.mkdir()
    os.symlink(os.path.join(hot, "clusters"), alias / "clusters")
    proc = tmp_path / "proc"
    py = "/home/x/py_venv/bin/python"
    _proc(proc, 11, ["/usr/bin/time", "-v", py, "-m", "mag_pipeline", "cluster", "--run-dir", str(run), "--threads",
                     "16", "--tmp-dir", "/elsewhere/mm2split"], "/")
    _proc(proc, 12, [py, "-m", "mag_pipeline", "cluster", "--run-dir", "run", "--stop-after", "tophits"],
          str(tmp_path))
    _proc(proc, 13, [py, "-m", "mag_pipeline", "cluster", f"--run-dir={alias}"], "/")
    _proc(proc, 14, [py, "-m", "mag_pipeline", "pipeline", "run", "--run-dir", str(run)], "/")
    _proc(proc, 15, [py, "-m", "mag_pipeline", "greedy", "--run-dir", str(run)], "/")
    _proc(proc, 16, [py, "-m", "mag_pipeline", "cluster", "--run-dir", str(other)], "/")
    _proc(proc, 17, ["bash", "s78_one.sh", "S", str(run)], "/")
    (proc / "18").mkdir()                                           # a process that ended mid-scan
    (proc / "self").mkdir()
    assert G.step8_running(str(run), proc=str(proc)) == [11, 12, 13]
    assert G.step8_running(str(alias), proc=str(proc)) == [11, 12, 13]
    assert G.step8_running(str(other), proc=str(proc)) == [16]
    assert G.step8_running(str(run), proc=str(tmp_path / "no_proc")) == []


def test_step8_temporary_of_a_reused_pid_is_an_orphan(s8):
    """A temporary named with a live pid that started after the temporary last changed (the pid reused by another
    process) is an orphan; with the real /proc."""
    t = os.path.join(s8.w, f"reads.paf.gz.tmp.{os.getpid()}")
    open(t, "w").close()
    assert G.step8_temporaries(s8.run) == ([os.path.basename(t)], [])     # this process wrote it just now
    os.utime(t, (1e9, 1e9))                                         # last changed in 2001: not this process's
    assert G.step8_temporaries(s8.run) == ([], [os.path.basename(t)])
    assert G.step8_consistent(s8.run) == []


def test_writer_alive_reads_the_start_time(tmp_path):
    proc = tmp_path / "proc"
    (proc / "7").mkdir(parents=True)
    assert G._writer_alive(str(proc), 7, 0.0)                       # no stat: unknown, counts as the writer
    (proc / "stat").write_text("cpu 1 2 3\nbtime 1000\n")
    fields = ["S"] + ["0"] * 18 + [str(500 * os.sysconf("SC_CLK_TCK"))] + ["0"] * 10
    (proc / "7" / "stat").write_text("7 (a (b) c) " + " ".join(fields) + "\n")   # started at 1500
    assert G._writer_alive(str(proc), 7, 1500.0) and G._writer_alive(str(proc), 7, 1499.0)
    assert not G._writer_alive(str(proc), 7, 1400.0)
    assert not G._writer_alive(str(proc), 8, 2000.0)


def test_step8_consistent_reports_a_live_step8(s8, monkeypatch):
    monkeypatch.setattr(G, "step8_running", lambda run_dir, proc="/proc": [4242, 4243])
    assert G.step8_consistent(s8.run) == [f"{G.RUNNING} on this clusters/ (pid 4242, 4243)"]


@pytest.mark.parametrize("const,rec,key,value", [
    ("TOPHIT_RATIO", "top hits", "ratio", 0.8), ("MAX_TOPHITS", "top hits", "max_tophits", 40),
    ("CAP_RULE", "top hits", "cap_rule", "bound-2026-12-20"),
    ("CREDITED", "the pool", "credited", frozenset({"RECRUITED"})),
    ("OWN_GENOME_ROUTES", "the pool", "own_routes", frozenset({"own_genome", "other"})),
    ("SEED", "the pool", "seed", 7)])
def test_step8_made_under_other_cluster_constants(s8, monkeypatch, const, rec, key, value):
    """Top hits or a pool made under cluster constants other than today's are refused (cluster.run's resume would
    refuse them; the driver skips a cluster stage it recorded as done)."""
    old = getattr(K, const)
    monkeypatch.setattr(K, const, value)
    probs = G.step8_consistent(s8.run)
    assert len(probs) == 1 and probs[0].startswith(f"step 8 made {rec} with {key}=")
    monkeypatch.setattr(K, const, old)
    assert G.step8_consistent(s8.run) == []


def test_step8_kinds_must_agree_with_the_pool(tmp_path):
    """map.json's result keys say which kinds were mapped; pool.npz must hold queries for exactly those."""
    run = tmp_path / "run"
    w = make_step8(run, reads=False, reads_params=True)
    np.savez(os.path.join(w, "pool.npz"), contig_names=np.array(["S__unbinned|a", "S__unbinned|b"]),
             contig_len=np.array([4, 2]), read_ordinal=np.arange(3, dtype=np.int64), read_len=np.full(3, 8))
    _set_order(w)
    assert G.step8_consistent(str(run)) == ["map.json does not map reads, but pool.npz holds some"]
    _edit(os.path.join(w, "map.json"), lambda r: r.pop("contigs"))
    np.savez(os.path.join(w, "pool.npz"), contig_names=np.zeros(0, "<U3"), contig_len=np.zeros(0, int))
    _set_order(w)
    assert G.step8_consistent(str(run)) == ["map.json maps neither contigs nor reads"]


def test_step8_imports(s8):
    _edit(os.path.join(s8.w, "map.json"),
          lambda r: r["params"].update(imports={"reads": {"stamp": {"size": 1}, "cmd": "minimap2 -x sr",
                                                          "targets": "listing"}}))
    _set_order(s8.w)
    probs = G.step8_consistent(s8.run)
    assert len(probs) == 1 and "imported PAFs" in probs[0]
    _edit(os.path.join(s8.w, "map.json"), lambda r: (r["params"].pop("imports"),
                                                     r.update(reads={"imported": {"path": "x.paf.gz"}})))
    _set_order(s8.w)
    probs = G.step8_consistent(s8.run)
    assert len(probs) == 1 and "imported PAFs" in probs[0]


@pytest.mark.parametrize("missing,msg", [
    ("tophits.npz", ["clusters/work/tophits.npz is missing"]),
    ("pool.npz", ["clusters/work/pool.npz is missing"]),
    ("pool.json", ["clusters/work/pool.json is missing or unreadable"]),
    ("tophits.json", ["clusters/work/tophits.json is missing or unreadable"]),
    ("reads.paf.gz", ["clusters/work/reads.paf.gz is missing"]),
    ("queries_contigs.fa", ["clusters/work/queries_contigs.fa is missing"]),
])
def test_step8_missing_files(s8, missing, msg):
    os.remove(os.path.join(s8.w, missing))
    assert G.step8_consistent(s8.run) == msg


def test_step8_unreadable_record(s8):
    with open(os.path.join(s8.w, "map.json"), "w") as fh:
        fh.write("{not json")
    assert G.step8_consistent(s8.run) == ["clusters/work/map.json is missing or unreadable"]


def test_step8_contigs_only_without_reads_params(tmp_path):
    """A step 8 with no reads kind in map.json params and no reads files is complete."""
    run = tmp_path / "run"
    w = make_step8(run, reads=False, reads_params=False)
    assert not os.path.exists(os.path.join(w, "reads.paf.gz"))
    assert G.step8_consistent(str(run)) == [] and G.step8_problems(str(run)) == []


def test_step8_contigs_only_as_cluster_writes_it(tmp_path):
    run = tmp_path / "run"
    w = make_step8(run, reads=False, reads_params=True)
    assert C.read_json(os.path.join(w, "map.json"))["params"]["reads"] == G.step8_flags()["reads"]
    assert C.read_json(os.path.join(w, "pool.json"))["n_read_pairs"] == 0
    assert len(np.load(os.path.join(w, "pool.npz"))["read_ordinal"]) == 0
    assert G.step8_consistent(str(run)) == []


def test_step8_fresh_follows_links_and_ignores_the_recorded_path(s8, tmp_path):
    hot = tmp_path / "hot_recruit"
    shutil.move(os.path.join(s8.run, "recruit"), hot)
    os.symlink(hot, os.path.join(s8.run, "recruit"))
    assert G.step8_fresh(s8.run) == []


def test_step8_fresh_size_and_content(s8):
    p = os.path.join(s8.run, "recruit", "contig_assignments.tsv")
    with open(p, "a") as fh:
        fh.write("S__unbinned|b\tS__bin.2\tRECRUITED\n")
    probs = G.step8_fresh(s8.run)
    assert len(probs) == 1 and probs[0].startswith("recruit/contig_assignments.tsv changed since step 8 pooled (size")
    assert G.step8_problems(s8.run) == probs
    p2 = os.path.join(s8.run, "fragments", "routing.tsv")
    data = open(p2).read()
    with open(p2, "w") as fh:                                       # the same size, other bytes
        fh.write(data.upper())
    probs = G.step8_fresh(s8.run)
    assert len(probs) == 2 and "fragments/routing.tsv changed since step 8 pooled (sha256)" in probs


def test_step8_fresh_missing_and_appeared(s8):
    os.remove(os.path.join(s8.run, "recruit", "read_assignments.parquet"))
    assert G.step8_fresh(s8.run) == ["recruit/read_assignments.parquet is missing (step 8 pooled from it)"]
    pj = os.path.join(s8.w, "pool.json")
    _edit(pj, lambda r: r["params"]["inputs"].update({"recruit/read_assignments.parquet": None}))
    assert G.step8_fresh(s8.run) == []                              # absent then, absent now
    _edit(pj, lambda r: r["params"]["inputs"].update({"fragments/routing.tsv": None}))
    assert G.step8_fresh(s8.run) == ["fragments/routing.tsv exists now but did not when step 8 pooled"]


def test_step8_fresh_big_input_by_mtime(s8):
    p = os.path.join(s8.run, "recruit", "read_assignments.parquet")
    st = os.stat(p)
    _edit(os.path.join(s8.w, "pool.json"), lambda r: r["params"]["inputs"].update(
        {"recruit/read_assignments.parquet": {"path": "/elsewhere/x", "size": st.st_size, "mtime_ns": st.st_mtime_ns}}))
    assert G.step8_fresh(s8.run) == []
    os.utime(p, ns=(st.st_mtime_ns + 10**9, st.st_mtime_ns + 10**9))
    assert G.step8_fresh(s8.run) == ["recruit/read_assignments.parquet changed since step 8 pooled (mtime)"]


def test_step8_problems_order(s8):
    """step8_problems: the consistency problems first, the freshness check only when step 8 is consistent."""
    tmp = os.path.join(s8.w, f"contigs.paf.gz.tmp.{os.getpid()}")    # a live writer
    open(tmp, "w").close()
    os.remove(os.path.join(s8.run, "fragments", "routing.tsv"))
    probs = G.step8_problems(s8.run)
    assert len(probs) == 1 and probs[0].startswith(G.RUNNING)
    os.remove(tmp)
    assert G.step8_problems(s8.run) == ["fragments/routing.tsv is missing (step 8 pooled from it)"]
    os.remove(os.path.join(s8.w, "pool.json"))
    assert G.step8_fresh(s8.run) == ["clusters/work/pool.json is missing or unreadable"]


def test_gate_check_greedy_checks_step8(s8):
    """pipeline.gate_check for greedy: recruit's gate (absent here, allowed), then step8_problems."""
    g = PL.gate_check(s8.run, "greedy", allow_ungated=True)
    assert g["ok"] and g["step8"] == "ok"
    assert not PL.gate_check(s8.run, "greedy")["ok"]               # an absent gate still refuses unless allowed
    _set_order(s8.w, {"contigs.paf.gz": 35})
    g = PL.gate_check(s8.run, "greedy", allow_ungated=True)
    assert not g["ok"] and g["reason"].startswith("step 8 is not ready for the greedy stage: clusters/work/contigs")
    assert PL.gate_check(s8.run, "greedy", allow_ungated=True, check_step8=False)["ok"]
    assert "step8" not in PL.gate_check(s8.run, "cluster", allow_ungated=True)


# ========================================================================================= 5. wait_for_memory
class FakeClock:
    def __init__(self):
        self.t, self.sleeps = 1000.0, []

    def clock(self):
        return self.t

    def sleep(self, s):
        self.sleeps.append(s)
        self.t += s


def _feed(monkeypatch, avail, reserve=(0.0,)):
    """MemAvailable and the lane reserve, one value per poll (the last repeats)."""
    a, r = list(avail), list(reserve)
    monkeypatch.setattr(K, "_mem_available_gb", lambda: a.pop(0) if len(a) > 1 else a[0])
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: r.pop(0) if len(r) > 1 else r[0]))


def test_wait_for_memory_enough_at_once(monkeypatch):
    _feed(monkeypatch, [100.0])
    fc = FakeClock()
    res = G.wait_for_memory(10.0, clock=fc.clock, sleep=fc.sleep)
    assert res == {"available_gib": 100.0, "need_gib": 10.0, "keep_free_gib": K.KEEP_FREE_GB, "reserve_gib": 0.0,
                   "lane_run": None, "lane_status": "test", "waited_s": 0}
    assert fc.sleeps == []


def test_wait_for_memory_waits_until_memory_frees(monkeypatch):
    _feed(monkeypatch, [25.0, 29.9, 30.0])
    fc = FakeClock()
    res = G.wait_for_memory(10.0, poll_s=300, clock=fc.clock, sleep=fc.sleep)
    assert fc.sleeps == [300, 300] and res["available_gib"] == 30.0 and res["waited_s"] == 600


def test_wait_for_memory_refuses_after_wait_h(monkeypatch):
    _feed(monkeypatch, [5.0])
    fc = FakeClock()
    with pytest.raises(G.MemoryRefused, match=r"build: MemAvailable stayed below 30 GiB .* for 1\.0 h; last 5 GiB"):
        G.wait_for_memory(10.0, wait_h=1.0, poll_s=300, clock=fc.clock, sleep=fc.sleep)
    assert len(fc.sleeps) == 12 and fc.t - 1000.0 == 3600


def test_wait_for_memory_includes_the_lane_reserve(monkeypatch):
    _feed(monkeypatch, [85.0], [50.0])
    fc = FakeClock()
    res = G.wait_for_memory(10.0, keep_free=20, clock=fc.clock, sleep=fc.sleep)
    assert res["reserve_gib"] == 50.0 and fc.sleeps == []          # 85 >= 10 + 20 + 50
    _feed(monkeypatch, [75.0], [50.0, 50.0, 0.0])                   # 75 < 80 until the lane leaves step 8
    fc = FakeClock()
    res = G.wait_for_memory(10.0, keep_free=20, poll_s=60, clock=fc.clock, sleep=fc.sleep)
    assert fc.sleeps == [60, 60] and res["reserve_gib"] == 0.0 and res["available_gib"] == 75.0
    _feed(monkeypatch, [75.0], [50.0])
    fc = FakeClock()
    with pytest.raises(G.MemoryRefused, match=r"below 80 GiB \(10\.0 needed \+ 20 kept free \+ 50 lane reserve for S "
                                              r"\(test\)\)"):
        G.wait_for_memory(10.0, keep_free=20, wait_h=0.5, poll_s=60, clock=fc.clock, sleep=fc.sleep)


def test_wait_for_memory_reads_the_lane(tmp_path, monkeypatch):
    """The real lane_state, from MAGP_LANE_STATUS, at each poll."""
    st = _lane(tmp_path, LANE, {"S2": OUT_STEP8})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    monkeypatch.setattr(K, "_mem_available_gb", lambda: 75.0)
    fc = FakeClock()

    def sleep(s):
        fc.sleep(s)
        with open(st, "a") as fh:                                   # the lane's run finishes while we wait
            fh.write(f"{TS} S2: rc=0 \n")

    res = G.wait_for_memory(10.0, keep_free=20, poll_s=60, clock=fc.clock, sleep=sleep)
    assert fc.sleeps == [60] and res["reserve_gib"] == 0.0


def test_pipeline_wait_for_memory_adds_the_reserve(monkeypatch):
    fc = FakeClock()
    monkeypatch.setattr(PL, "time", types.SimpleNamespace(time=fc.clock, sleep=fc.sleep))
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 75.0)
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: 0.0))
    assert PL.wait_for_memory("cluster-pool", 16, 20, 1) == 75.0 and fc.sleeps == []
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: 50.0))
    with pytest.raises(RuntimeError, match=r"below 86 GB \(16 expected \+ 20 kept free \+ 50 lane reserve for S"):
        PL.wait_for_memory("cluster-pool", 16, 20, 1, poll_s=60)
    assert fc.sleeps and PL.wait_for_memory("greedy", None, 20, 1) == 75.0


# ================================================================================ 6. the sub-stage framework
@pytest.fixture
def fake_stage(monkeypatch):
    """Fake SPECS (params from a mutable dict) and BODIES (write the sub-stage's outputs, log the call), a stub code
    hash, and an open gate."""
    params = {s: {"v": 1} for s in G.SUBSTAGES}
    calls = []
    code = {"greedy": "h1", "cpg_algos": None}

    def spec(s):
        return lambda ctx, prev: {"inputs": {"sub": s}, "params": dict(params[s])}

    def body(s):
        def run_body(ctx, sp):
            calls.append(s)
            for p in G.outputs(ctx["gdir"], s):
                os.makedirs(os.path.dirname(p), exist_ok=True)
                with open(p, "w") as fh:
                    fh.write(f"{s} {sp['params']}\n")
            return {"body_wrote": s}
        return run_body

    monkeypatch.setattr(G, "SPECS", {s: spec(s) for s in G.SUBSTAGES})
    monkeypatch.setattr(G, "BODIES", {s: body(s) for s in G.SUBSTAGES})
    monkeypatch.setattr(G, "code_hashes", lambda: dict(code))
    gates = []

    def gate(run_dir, stage, **kw):
        gates.append((stage, kw))
        return {"ok": True, "stage": stage, "reason": "test gate"}

    monkeypatch.setattr(PL, "gate_check", gate)
    return types.SimpleNamespace(params=params, calls=calls, code=code, gates=gates)


@pytest.fixture
def run_dir(tmp_path):
    rd = tmp_path / "run"
    (rd / "clusters").mkdir(parents=True)
    C.write_json(str(rd / "run.json"), {"sample": "S"})
    return str(rd)


def _records(gdir):
    return {s: open(G.record_path(gdir, s)).read() for s in G.SUBSTAGES if os.path.isfile(G.record_path(gdir, s))}


def test_stage_full_run_then_resume(run_dir, fake_stage):
    gdir = G.run(run_dir)
    assert gdir == os.path.realpath(os.path.join(run_dir, "greedy")) and not os.path.islink(gdir)
    assert fake_stage.calls == list(G.SUBSTAGES)
    assert fake_stage.gates == [("greedy", {"allow_ungated": False})]
    prev = None
    for s in G.SUBSTAGES:
        rec = C.read_json(G.record_path(gdir, s))
        assert rec["stage"] == f"greedy:{s}" and rec["version"] == G.VERSIONS[s] and rec["body_wrote"] == s
        assert rec["inputs"] == {"sub": s} and rec["params"] == {"v": 1}
        assert rec["code"] == {"greedy": "h1", "cpg_algos": None} and rec["provenance"] == {"stub": True}
        assert rec["key"] == G.key_of(prev, G.VERSIONS[s], {"sub": s}, {"v": 1})       # keys chain
        assert all(os.path.isfile(p) for p in G.outputs(gdir, s))
        prev = rec["key"]
    assert G.record_path(gdir, "format") == os.path.join(gdir, "summary.json")
    before = _records(gdir)
    assert G.run(run_dir) == gdir                                   # resume: no body runs, nothing is rewritten
    assert fake_stage.calls == list(G.SUBSTAGES) and _records(gdir) == before


@pytest.mark.parametrize("sub", G.SUBSTAGES)
def test_stage_changed_spec_is_stale_and_names_its_substage(run_dir, fake_stage, sub):
    gdir = G.run(run_dir)
    before = _records(gdir)
    fake_stage.params[sub]["v"] = 2
    with pytest.raises(G.StaleStage, match=rf"rerun with --redo {sub}$"):
        G.run(run_dir)
    assert fake_stage.calls == list(G.SUBSTAGES) and _records(gdir) == before      # nothing ran, nothing removed
    i = G.SUBSTAGES.index(sub)
    G.run(run_dir, redo=sub)
    assert fake_stage.calls[len(G.SUBSTAGES):] == list(G.SUBSTAGES[i:])
    after = _records(gdir)
    assert all(after[s] == before[s] for s in G.SUBSTAGES[:i])
    assert all(after[s] != before[s] for s in G.SUBSTAGES[i:])
    n = len(fake_stage.calls)
    G.run(run_dir)
    assert len(fake_stage.calls) == n


def test_stage_version_bump_is_stale(run_dir, fake_stage, monkeypatch):
    G.run(run_dir)
    monkeypatch.setitem(G.VERSIONS, "build", 2)
    with pytest.raises(G.StaleStage, match=r"--redo build$"):
        G.run(run_dir)
    G.run(run_dir, redo="build")
    assert C.read_json(G.record_path(G.stage_dir(run_dir), "build"))["version"] == 2


def test_stage_redo_build(run_dir, fake_stage):
    gdir = G.run(run_dir)
    before = _records(gdir)
    for p in (os.path.join(gdir, "build", "extra.tsv"), os.path.join(gdir, "synth", "old_genome.json"),
              os.path.join(gdir, "stage", "keep.txt")):
        with open(p, "w") as fh:
            fh.write("x")
    G.run(run_dir, redo="build")
    assert fake_stage.calls == list(G.SUBSTAGES) + ["build", "format"]
    after = _records(gdir)
    assert all(after[s] == before[s] for s in ("targets", "map", "hits"))
    assert not os.path.exists(os.path.join(gdir, "build", "extra.tsv"))
    assert not os.path.exists(os.path.join(gdir, "synth", "old_genome.json"))
    assert os.path.exists(os.path.join(gdir, "stage", "keep.txt"))


def test_stage_redo_map_removes_its_pafs(run_dir, fake_stage):
    gdir = G.run(run_dir)
    st = os.path.join(gdir, "stage")
    for n in ("mags_reads.paf.gz", "mags_reads.paf.gz.log", "mags_contigs.paf.gz.log"):
        open(os.path.join(st, n), "w").close()
    G.run(run_dir, redo="map")
    assert fake_stage.calls[len(G.SUBSTAGES):] == ["map", "hits", "build", "format"]
    assert sorted(n for n in os.listdir(st) if n.startswith("mags_")) == ["mags_contigs.paf.gz"]
    assert os.path.isfile(os.path.join(st, "mag_targets.fa"))


def test_stage_redo_on_a_fresh_run(run_dir, fake_stage):
    G.run(run_dir, redo="map")
    assert fake_stage.calls == list(G.SUBSTAGES)


def test_stage_stop_after(run_dir, fake_stage):
    gdir = G.run(run_dir, stop_after="hits")
    assert fake_stage.calls == ["targets", "map", "hits"]
    assert not os.path.exists(G.record_path(gdir, "build")) and not os.path.exists(G.record_path(gdir, "format"))
    G.run(run_dir)
    assert fake_stage.calls == list(G.SUBSTAGES)


def test_stage_missing_output_reruns_that_body(run_dir, fake_stage):
    gdir = G.run(run_dir)
    os.remove(G.outputs(gdir, "hits")[0])
    G.run(run_dir)
    assert fake_stage.calls[len(G.SUBSTAGES):] == ["hits"]          # the same key: later sub-stages stay done


def test_stage_code_change_logs_and_does_not_raise(run_dir, fake_stage, capsys):
    G.run(run_dir)
    capsys.readouterr()
    fake_stage.code["greedy"] = "h2"
    G.run(run_dir)
    err = capsys.readouterr().err
    assert fake_stage.calls == list(G.SUBSTAGES)
    for s in G.SUBSTAGES:
        assert (f"code changed since {s} (greedy); kept under version {G.VERSIONS[s]}; --redo {s} to rebuild"
                in err)
    fake_stage.code["cpg_algos"] = "new"                            # a module the record did not have: no log
    capsys.readouterr()
    fake_stage.code["greedy"] = "h1"                                # back to a recorded hash: no log
    G.run(run_dir)
    assert "code changed" not in capsys.readouterr().err
    fake_stage.code["cpg_algos"] = "newer"                          # changed after its first appearance: logged
    G.run(run_dir)
    assert "code changed since build (cpg_algos)" in capsys.readouterr().err


def test_stage_code_change_is_appended_to_code_seen(run_dir, fake_stage):
    gdir = G.run(run_dir)
    fake_stage.code["greedy"] = "h2"
    G.run(run_dir)
    rec = C.read_json(G.record_path(gdir, "build"))
    assert "h2" in json.dumps(rec.get("code_seen"))


def test_stage_gate_refusal_writes_nothing(run_dir, fake_stage, monkeypatch):
    """A refusal by recruit-qc's gate (no 'step8' in the answer) is GateRefused (exit 4, as the driver's gate); one
    by the step-8 check is Step8Mismatch (exit 5). Neither writes anything."""
    monkeypatch.setattr(PL, "gate_check", lambda run_dir, stage, **kw: {"ok": False, "reason": "gate is 'stale'"})
    with pytest.raises(G.GateRefused, match="gate is 'stale'"):
        G.run(run_dir)
    monkeypatch.setattr(PL, "gate_check", lambda run_dir, stage, **kw: {"ok": False, "reason": "step 8 is not ready",
                                                                        "step8": ["x"]})
    with pytest.raises(G.Step8Mismatch, match="step 8 is not ready"):
        G.run(run_dir)
    assert fake_stage.calls == [] and sorted(os.listdir(run_dir)) == ["clusters", "run.json"]


def test_stage_with_the_real_gate(tmp_path, monkeypatch):
    """greedy.run through the real pipeline.gate_check: a finished step 8 passes (recruit-qc's gate absent, allowed),
    a step 8 that is running refuses before anything is written; the real bodies are not ported yet."""
    import subprocess
    run = tmp_path / "run"
    w = make_step8(run)
    tmp = w + f"/contigs.paf.gz.tmp.{os.getpid()}"                   # a live writer
    open(tmp, "w").close()
    with pytest.raises(G.Step8Running, match=r"step 8 is not ready for the greedy stage: step 8 is running .*Wait "
                                             r"for it to finish, then rerun greedy"):
        G.run(str(run), allow_ungated_recruit=True)
    g = PL.gate_check(str(run), "greedy", allow_ungated=True)
    assert g["step8_running"] and "Redo step 8" not in g["reason"]
    assert not os.path.lexists(run / "greedy")
    os.remove(tmp)
    dead = subprocess.Popen(["true"])
    dead.wait()                                                     # reaped: its /proc entry is gone
    orphan = w + f"/reads.paf.gz.tmp.{dead.pid}"                    # a killed step 8's leftover: not refused
    open(orphan, "w").close()
    g = PL.gate_check(str(run), "greedy", allow_ungated=True)
    assert g["ok"] and g["step8"] == "ok" and g["step8_orphans"] == [os.path.basename(orphan)]
    os.remove(orphan)
    with pytest.raises(G.GateRefused, match="recruit/qc/gate.json is missing"):
        G.run(str(run))
    calls = []
    monkeypatch.setattr(G, "SPECS", {s: (lambda ctx, prev: {"inputs": {}, "params": {}}) for s in G.SUBSTAGES})

    def body(ctx, sp):
        calls.append(ctx["gate"]["step8"])
        sub = G.SUBSTAGES[len(calls) - 1]
        for p in G.outputs(ctx["gdir"], sub):
            os.makedirs(os.path.dirname(p), exist_ok=True)
            open(p, "w").close()

    monkeypatch.setattr(G, "BODIES", {s: body for s in G.SUBSTAGES})
    G.run(str(run), allow_ungated_recruit=True)
    assert calls == ["ok"] * len(G.SUBSTAGES)


def test_stage_bodies_are_not_ported_yet(tmp_path, monkeypatch):
    """Until taxfold's production path is merged every body raises NotImplementedError (this test changes with the
    port); a gate that passes still gets that far, with no record written."""
    monkeypatch.setattr(PL, "gate_check", lambda run_dir, stage, **kw: {"ok": True, "stage": stage})
    run = tmp_path / "run"
    (run / "clusters").mkdir(parents=True)
    assert set(G.BODIES) == set(G.SPECS) == set(G.SUBSTAGES)
    with pytest.raises(NotImplementedError):
        G.run(str(run))
    assert not os.path.exists(G.record_path(os.path.join(str(run), "greedy"), "targets"))


def test_stage_dir_placed_beside_a_linked_clusters(run_dir, fake_stage, tmp_path):
    shutil.rmtree(os.path.join(run_dir, "clusters"))
    base = _hot_clusters(tmp_path, run_dir)
    gdir = G.run(run_dir)
    assert gdir == os.path.join(base, "greedy") and os.path.islink(os.path.join(run_dir, "greedy"))
    assert os.path.isfile(os.path.join(base, "greedy", "summary.json"))
    assert G.stage_dir(run_dir) == gdir
    assert not [n for n in os.listdir(gdir) if n.startswith(G.TMP_PREFIX)]


def test_stage_dir_without_a_link(run_dir):
    gdir = G.stage_dir(run_dir)
    assert gdir == os.path.realpath(os.path.join(run_dir, "greedy")) and os.path.isdir(gdir)
    assert not os.path.islink(os.path.join(run_dir, "greedy"))
    assert G.stage_dir(run_dir) == gdir


def test_sweep_tmp(tmp_path):
    gdir = tmp_path / "greedy"
    for d in ("stage", "build"):
        (gdir / d).mkdir(parents=True)
    (gdir / ".tmp-build-77-abc").mkdir()
    (gdir / ".tmp-build-77-abc" / "genomes.tsv").write_text("x")
    (gdir / "stage" / "hits.json.tmp.4242").write_text("x")
    (gdir / "build" / ".tmp-x").write_text("x")
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "keep").write_text("x")
    os.symlink(outside, gdir / ".tmp-link")
    for keep in ("summary.json", "stage/hits.npz", "build/genomes.tsv"):
        (gdir / keep).write_text("x")
    G.sweep_tmp(str(gdir))
    left = sorted(os.path.relpath(os.path.join(dp, f), gdir) for dp, ds, fs in os.walk(gdir) for f in fs + ds)
    assert left == ["build", "build/genomes.tsv", "stage", "stage/hits.npz", "summary.json"]
    assert (outside / "keep").read_text() == "x"                    # a link is removed, never its target
    G.sweep_tmp(str(tmp_path / "missing"))                          # nothing to sweep


def test_sweep_tmp_removes_a_publish_leftover(tmp_path, monkeypatch):
    """publish parks the replaced directory under a swept name, so a crash before its removal leaves nothing that a
    later run keeps."""
    gdir = tmp_path / "greedy"
    (gdir / "build").mkdir(parents=True)
    (gdir / "build" / "genomes.tsv").write_text("old")
    new = gdir / f"{G.TMP_PREFIX}build-1"
    new.mkdir()
    (new / "genomes.tsv").write_text("new")

    def crash(path, *a, **kw):
        raise KeyboardInterrupt("killed while removing the old build")
    monkeypatch.setattr(G.shutil, "rmtree", crash)
    with pytest.raises(KeyboardInterrupt):
        G.publish(str(new), str(gdir / "build"))
    monkeypatch.undo()
    left = [n for n in os.listdir(gdir) if n != "build"]
    assert len(left) == 1 and left[0].startswith(G.TMP_PREFIX + "old-build-")
    assert (gdir / "build" / "genomes.tsv").read_text() == "new"
    G.sweep_tmp(str(gdir))
    assert sorted(os.listdir(gdir)) == ["build"]


def test_publish_file_and_directory(tmp_path):
    gdir = tmp_path / "greedy"
    (gdir / "stage").mkdir(parents=True)
    t = tmp_path / "greedy" / "stage" / ".tmp-hits.npz"
    t.write_text("new")
    (gdir / "stage" / "hits.npz").write_text("old")
    G.publish(str(t), str(gdir / "stage" / "hits.npz"))
    assert (gdir / "stage" / "hits.npz").read_text() == "new" and not t.exists()
    G.publish(str(gdir / "stage" / "hits.npz"), str(gdir / "stage" / "hits2.npz"))     # onto nothing
    assert (gdir / "stage" / "hits2.npz").read_text() == "new"
    (gdir / "build").mkdir()                                        # a directory is replaced whole
    (gdir / "build" / "old_only.tsv").write_text("old")
    (gdir / "build" / "genomes.tsv").write_text("old")
    td = G.tmp_dir(str(gdir), "build")
    with open(os.path.join(td, "genomes.tsv"), "w") as fh:
        fh.write("new")
    G.publish(td, str(gdir / "build"))
    assert sorted(os.listdir(gdir / "build")) == ["genomes.tsv"]
    assert (gdir / "build" / "genomes.tsv").read_text() == "new"
    assert sorted(os.listdir(gdir)) == ["build", "stage"]          # no temporary and no old copy left


def test_publish_refuses_across_devices(tmp_path, monkeypatch):
    """A temporary on another st_dev than its destination's parent is refused before anything moves (os.stat patched
    for the temporary only, so this runs everywhere)."""
    gdir = tmp_path / "greedy"
    gdir.mkdir()
    (gdir / "build").mkdir()
    (gdir / "build" / "genomes.tsv").write_text("old")
    td = G.tmp_dir(str(gdir), "build")
    real_stat = os.stat

    def fake_stat(p, *a, **kw):
        st = real_stat(p, *a, **kw)
        if os.path.abspath(os.fspath(p)) == td:
            return types.SimpleNamespace(st_dev=st.st_dev + 1, st_size=st.st_size, st_mode=st.st_mode)
        return st

    with monkeypatch.context() as m:
        m.setattr(os, "stat", fake_stat)
        with pytest.raises(OSError, match="different filesystems"):
            G.publish(td, str(gdir / "build"))
    assert os.path.isdir(td) and (gdir / "build" / "genomes.tsv").read_text() == "old"


def test_remove_from_and_outputs(tmp_path):
    gdir = str(tmp_path / "greedy")
    for s in G.SUBSTAGES:
        for p in G.outputs(gdir, s) + [G.record_path(gdir, s)]:
            os.makedirs(os.path.dirname(p), exist_ok=True)
            open(p, "w").close()
    G.remove_from(gdir, "hits")
    for s in G.SUBSTAGES:
        there = [os.path.exists(p) for p in G.outputs(gdir, s) + [G.record_path(gdir, s)]]
        assert all(there) if s in ("targets", "map") else not any(there), s
    assert not os.path.exists(os.path.join(gdir, "build")) and not os.path.exists(os.path.join(gdir, "synth"))


@pytest.mark.parametrize("exc,code", [(G.GateRefused, PL.GATE_EXIT), (G.Step8Mismatch, G.EXIT_STEP8),
                                      (G.Step8Running, G.EXIT_STEP8_RUNNING),
                                      (G.StaleStage, G.EXIT_STALE), (G.C0Refused, G.EXIT_C0),
                                      (G.MemoryRefused, G.EXIT_MEM), (G.Busy, G.EXIT_BUSY)])
def test_cli_exit_codes(monkeypatch, exc, code, capsys):
    def boom(*a, **kw):
        raise exc("why")

    monkeypatch.setattr(G, "run", boom)
    a = argparse.Namespace(run_dir="R", threads=1, redo=None, stop_after=None, wait_mem_h=1.0, no_mem_guard=False,
                           allow_ungated_recruit=False)
    with pytest.raises(SystemExit) as ei:
        G._cli(a)
    assert ei.value.code == code and "greedy refused: why" in capsys.readouterr().err
    assert G.EXIT_GATE == PL.GATE_EXIT
    assert len({G.EXIT_STEP8, G.EXIT_STALE, G.EXIT_C0, G.EXIT_MEM, G.EXIT_BUSY, G.EXIT_STEP8_RUNNING,
                PL.GATE_EXIT}) == 7


def test_stage_lock_refuses_a_second_run(run_dir, fake_stage):
    """A second greedy stage on the same run is Busy while the first holds greedy/.lock; the lock file is not a
    temporary (never swept) and is free again after the run."""
    import fcntl
    gdir = G.run(run_dir, stop_after="targets")
    lock = os.path.join(gdir, G.LOCK_NAME)
    with open(lock) as fh:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with pytest.raises(G.Busy, match="another greedy stage is running"):
            G.run(run_dir)
        assert os.path.exists(lock)
    G.run(run_dir)
    assert fake_stage.calls == list(G.SUBSTAGES)


def test_stage_code_seen_follows_a_module_first_hashed_late(run_dir, fake_stage, capsys):
    """A module hashed None when the record was written (absent then) gets a baseline when it first appears; every
    later new hash is logged and recorded."""
    gdir = G.run(run_dir)
    capsys.readouterr()
    for h in ("a", "b", "c"):
        fake_stage.code["cpg_algos"] = h
        G.run(run_dir)
    err = capsys.readouterr().err
    rec = C.read_json(G.record_path(gdir, "build"))
    assert [(e["changed"], e.get("appeared")) for e in rec["code_seen"]] == [
        ([], ["cpg_algos"]), (["cpg_algos"], None), (["cpg_algos"], None)]
    assert err.count("code changed since build (cpg_algos)") == 2


def test_redo_removes_the_last_sub_stage_first_and_resumes(run_dir, fake_stage, monkeypatch):
    """--redo removes from format back to the sub-stage asked for, each record before its outputs: interrupted
    while removing build/, summary.json (the driver's sign of a finished greedy) is already gone, and the next run
    finishes the removal (greedy/.redo) and reruns every sub-stage from the one asked for."""
    gdir = G.run(run_dir)
    fake_stage.calls.clear()
    real = G.shutil.rmtree

    def killed(path, *a, **kw):
        raise KeyboardInterrupt("killed while removing build/")
    monkeypatch.setattr(G.shutil, "rmtree", killed)
    with pytest.raises(KeyboardInterrupt):
        G.run(run_dir, redo="targets")
    monkeypatch.setattr(G.shutil, "rmtree", real)
    assert not os.path.exists(os.path.join(gdir, "summary.json"))
    assert not PL._outputs_exist(run_dir, "greedy")
    assert open(os.path.join(gdir, G.REDO_MARK)).read().strip() == "targets"
    assert os.path.exists(G.record_path(gdir, "targets"))           # not reached yet
    G.run(run_dir)
    assert fake_stage.calls == list(G.SUBSTAGES) and not os.path.exists(os.path.join(gdir, G.REDO_MARK))


def test_redo_mark_is_written_atomically(run_dir, fake_stage, monkeypatch):
    """A run killed while writing greedy/.redo leaves no mark and removes nothing; a corrupted mark refuses a plain
    run and is replaced by the --redo given."""
    gdir = G.run(run_dir)
    fake_stage.calls.clear()
    real = G.os.replace

    def killed(src, dst):
        if dst.endswith(G.REDO_MARK):
            raise KeyboardInterrupt("killed before the mark was in place")
        return real(src, dst)
    monkeypatch.setattr(G.os, "replace", killed)
    with pytest.raises(KeyboardInterrupt):
        G.run(run_dir, redo="format")
    monkeypatch.setattr(G.os, "replace", real)
    assert not os.path.exists(os.path.join(gdir, G.REDO_MARK)) and os.path.exists(G.record_path(gdir, "format"))
    G.run(run_dir)
    assert fake_stage.calls == []                                   # nothing was removed; the temporary is swept
    assert not [n for n in os.listdir(gdir) if n.startswith(G.TMP_PREFIX)]
    with open(os.path.join(gdir, G.REDO_MARK), "wb") as fh:
        fh.write(b"\xff\xfe")
    G.run(run_dir, redo="format")                                   # a corrupted mark is replaced by the --redo
    assert fake_stage.calls == ["format"] and not os.path.exists(os.path.join(gdir, G.REDO_MARK))
    with open(os.path.join(gdir, G.REDO_MARK), "wb") as fh:
        fh.write(b"\xff\xfe")
    fake_stage.calls.clear()
    G.run(run_dir)                                                  # ... else every sub-stage is redone
    assert fake_stage.calls == list(G.SUBSTAGES) and not os.path.exists(os.path.join(gdir, G.REDO_MARK))


def test_a_pending_redo_finishes_although_an_earlier_output_is_missing(run_dir, fake_stage, monkeypatch):
    """An interrupted --redo build is finished by the next plain run (the driver's) even when an earlier output went
    missing meanwhile: the removal is not re-checked, the earlier sub-stage reruns, and nothing loops."""
    gdir = G.run(run_dir)
    real = G.remove_from

    def killed(gdir_, sub):
        raise KeyboardInterrupt("killed before removing")
    monkeypatch.setattr(G, "remove_from", killed)
    with pytest.raises(KeyboardInterrupt):
        G.run(run_dir, redo="build")
    monkeypatch.setattr(G, "remove_from", real)
    os.remove(G.outputs(gdir, "map")[0])
    fake_stage.calls.clear()
    G.run(run_dir)
    assert fake_stage.calls == ["map", "build", "format"] and not os.path.exists(os.path.join(gdir, G.REDO_MARK))


def test_split_index_dir_rewritten_in_place_reads_live(s8, monkeypatch):
    """A .mm2split.<pid> directory whose part file was rewritten after the writer started is live even when the
    directory's own mtime is old (fragsearch adopts an existing directory)."""
    d = os.path.join(s8.w, f".mm2split.{os.getpid()}")
    os.makedirs(d)
    part = os.path.join(d, "part.0000.tmp")
    open(part, "w").close()
    os.utime(d, (1e9, 1e9))
    assert G.step8_temporaries(s8.run) == ([os.path.basename(d)], [])
    os.utime(part, (1e9, 1e9))
    assert G.step8_temporaries(s8.run) == ([], [os.path.basename(d)])


def test_redo_refuses_when_an_unfinished_sub_stage_hides_later_records(run_dir, fake_stage):
    """targets unfinished (an output gone) while map keeps a record: --redo hits cannot check map's key before
    removing, so it refuses and removes nothing; a first run given --redo (no records at all) just runs."""
    gdir = G.run(run_dir)
    os.remove(G.outputs(gdir, "targets")[0])
    fake_stage.params["map"]["v"] = 2
    before = sorted(os.listdir(gdir))
    with pytest.raises(G.StaleStage, match="targets is not finished, so map cannot be checked before --redo hits"):
        G.run(run_dir, redo="hits")
    assert sorted(os.listdir(gdir)) == before and os.path.exists(G.record_path(gdir, "hits"))
    shutil.rmtree(gdir)
    fake_stage.calls.clear()
    G.run(run_dir, redo="build")
    assert fake_stage.calls == list(G.SUBSTAGES)


def test_redo_checks_earlier_sub_stages_before_removing(run_dir, fake_stage):
    """A --redo build while targets is stale refuses (StaleStage naming targets) before anything is removed."""
    gdir = G.run(run_dir)
    before = sorted(os.path.relpath(os.path.join(dp, f), gdir) for dp, ds, fs in os.walk(gdir) for f in fs)
    fake_stage.params["targets"]["v"] = 2
    with pytest.raises(G.StaleStage, match="--redo targets"):
        G.run(run_dir, redo="build")
    after = sorted(os.path.relpath(os.path.join(dp, f), gdir) for dp, ds, fs in os.walk(gdir) for f in fs)
    assert after == before and not os.path.exists(os.path.join(gdir, G.REDO_MARK))


def test_failed_rerun_of_a_sub_stage_leaves_it_unfinished(run_dir, fake_stage, monkeypatch):
    """A sub-stage rerun because an output went missing loses its record before its body runs: a body that fails
    after publishing (the hits body's C0 refusal) leaves it to run again, not done on the old record."""
    gdir = G.run(run_dir)
    os.remove(G.outputs(gdir, "hits")[0])
    good = G.BODIES["hits"]

    def fails_after_publishing(ctx, sp):
        good(ctx, sp)
        raise G.C0Refused("C0 0.97 < 0.99")
    monkeypatch.setitem(G.BODIES, "hits", fails_after_publishing)
    with pytest.raises(G.C0Refused):
        G.run(run_dir)
    assert not os.path.exists(G.record_path(gdir, "hits"))
    monkeypatch.setitem(G.BODIES, "hits", good)
    fake_stage.calls.clear()
    G.run(run_dir)
    assert fake_stage.calls == ["hits"]


def test_stage_code_seen_is_not_repeated(run_dir, fake_stage):
    gdir = G.run(run_dir)
    fake_stage.code["greedy"] = "h2"
    G.run(run_dir)
    G.run(run_dir)
    rec = C.read_json(G.record_path(gdir, "build"))
    assert [e["changed"] for e in rec["code_seen"]] == [["greedy"]] and rec["code"]["greedy"] == "h1"


def test_cli_arguments(monkeypatch):
    got = {}
    monkeypatch.setattr(G, "run", lambda run_dir, **kw: got.update(kw, run_dir=run_dir))
    ap = argparse.ArgumentParser()
    G.add_cli(ap.add_subparsers(dest="cmd"))
    a = ap.parse_args(["greedy", "--run-dir", "R", "--redo", "build", "--stop-after", "hits", "--no-mem-guard"])
    a.fn(a)
    assert got == dict(run_dir="R", threads=8, redo="build", stop_after="hits", wait_mem_h=G.WAIT_MEM_H,
                       mem_guard=False, allow_ungated_recruit=False)
    with pytest.raises(SystemExit):
        ap.parse_args(["greedy", "--run-dir", "R", "--stop-after", "format"])


def test_greedy_is_a_cli_stage():
    from mag_pipeline import __main__ as M
    assert "greedy" in M.STAGE_MODULES


# ========================================================================================== 7. clearinghouse
def test_clearinghouse_export_reads_the_greedy_table(ch_run):
    run = str(ch_run)
    default = CH.export(run)
    assert default["clusters_subdir"] == "clusters"
    os.makedirs(os.path.join(run, "greedy"))
    os.replace(os.path.join(run, "clusters", "fragment_clusters.parquet"),
               os.path.join(run, "greedy", "fragment_clusters.parquet"))
    with pytest.raises(FileNotFoundError):
        CH.export(run)                                              # the default reads clusters/ only
    g = CH.export(run, clusters_subdir="greedy")
    assert (g["contigs_sha256"], g["reads_sha256"]) == (default["contigs_sha256"], default["reads_sha256"])
    assert (g["contigs"], g["read_pairs"]) == (default["contigs"], default["read_pairs"])
    assert g["clusters_subdir"] == "greedy"
    assert sorted(g["inputs"]) == ["clusters/work/pool.npz", "greedy/fragment_clusters.parquet"]
    assert g["inputs"]["greedy/fragment_clusters.parquet"]["sha256"] == \
        C.sha256_file(os.path.join(run, "greedy", "fragment_clusters.parquet"))
    assert C.read_json(os.path.join(run, "clearinghouse", "export.json"))["clusters_subdir"] == "greedy"
    assert not os.path.exists(os.path.join(run, "greedy", "work"))  # pool.npz and queries: clusters/work
    # clusters/ now holds another table (every fragment no_hit): the greedy export does not read it, the default does
    t = pq.read_table(os.path.join(run, "greedy", "fragment_clusters.parquet")).to_pydict()
    t["status"] = ["no_hit"] * len(t["status"])
    pq.write_table(pa.table(t), os.path.join(run, "clusters", "fragment_clusters.parquet"))
    assert CH.export(run, clusters_subdir="greedy")["contigs_sha256"] == default["contigs_sha256"]
    other = CH.export(run)
    assert other["contigs_sha256"] != default["contigs_sha256"] and other["read_pairs"]["n"] == 2


@pytest.mark.parametrize("bad", ["../x", "greedy/../../x", "/abs/greedy", ".."])
def test_clearinghouse_subdir_must_be_inside_the_run(ch_run, bad):
    with pytest.raises(ValueError, match="inside the run"):
        CH.export(str(ch_run), clusters_subdir=bad)
    assert not os.path.lexists(ch_run / "clearinghouse")


def test_clearinghouse_placed_beside_a_linked_clusters(ch_run, tmp_path):
    run = str(ch_run)
    base = _hot_clusters(tmp_path, run)
    gd = RU.place_beside_clusters(run, "greedy")
    os.replace(os.path.join(run, "clusters", "fragment_clusters.parquet"),
               os.path.join(gd, "fragment_clusters.parquet"))
    info = CH.export(run, clusters_subdir="greedy")
    assert info["contigs"]["n"] == 2 and info["read_pairs"]["n"] == 1
    assert os.path.islink(os.path.join(run, "clearinghouse"))
    assert os.path.realpath(os.path.join(run, "clearinghouse")) == os.path.join(base, "clearinghouse")
    assert os.path.isfile(os.path.join(base, "clearinghouse", "contigs", "queries.fa"))
    assert os.path.isfile(os.path.join(base, "clearinghouse", "export.json"))
    assert sorted(os.listdir(run)) == ["clearinghouse", "clusters", "greedy", "run.json"]


def test_clearinghouse_cli_passes_the_subdir(monkeypatch):
    got = []
    monkeypatch.setattr(CH, "export",
                        lambda run_dir, clusters_subdir="clusters": got.append(("export", clusters_subdir)))
    monkeypatch.setattr(CH, "reads", lambda *a, **kw: got.append(("reads",)))
    monkeypatch.setattr(CH, "summarize", lambda *a, **kw: got.append(("summarize",)))
    ap = argparse.ArgumentParser()
    CH.add_cli(ap.add_subparsers(dest="cmd"))
    for argv in (["clearinghouse", "export", "--run-dir", "R", "--clusters-subdir", "greedy"],
                 ["clearinghouse", "local", "--run-dir", "R", "--clusters-subdir", "greedy"],
                 ["clearinghouse", "export", "--run-dir", "R"]):
        a = ap.parse_args(argv)
        a.fn(a)
    assert got == [("export", "greedy"), ("export", "greedy"), ("reads",), ("summarize",), ("export", "clusters")]


# =========================================================================================== 8. cluster-pool
def _greedy_layout(run):
    """Move the cluster-format files from clusters/ to greedy/ (where the greedy stage writes them)."""
    g = os.path.join(run, "greedy")
    os.makedirs(g, exist_ok=True)
    for n in ("clusters.tsv", "fragment_clusters.parquet", "synth"):
        shutil.move(os.path.join(run, "clusters", n), os.path.join(g, n))


def test_cluster_pool_dry_run_reads_greedy(cp_run):
    run = str(cp_run)
    want = CP.run(run, dry_run=True)
    _greedy_layout(run)
    with pytest.raises(FileNotFoundError):
        CP.run(run, dry_run=True)                                   # clusters/ holds no cluster format now
    by_key = CP.run(run, dry_run=True, clusters_subdir="greedy")
    assert by_key == want
    assert sorted(by_key) == ["S__cluster.0000", "S__cluster.0001", "S__cluster.0002"]
    assert (by_key["S__cluster.0000"]["n_contigs"], by_key["S__cluster.0000"]["n_read_pairs"]) == (2, 1)
    assert not os.path.lexists(os.path.join(run, "pool"))


def _fake_qc(monkeypatch, calls):
    """CheckM2 and GUNC replaced by fakes that write their report files (as test_cluster_pool's)."""
    def fake_checkm2(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        calls.append(names)
        res = {"S__cluster.0000": ("55.0", "40.0", "Gradient Boost (General Model)", "3.0"),
               "S__cluster.0001": ("20.0", "18.0", "Gradient Boost (General Model)", "0.5")}
        _tsv(os.path.join(out, "out", "quality_report.tsv"),
             [dict(Name=n, Completeness_General=res[n][0], Completeness_Specific=res[n][1],
                   Completeness_Model_Used=res[n][2], Contamination=res[n][3]) for n in names],
             ["Name", "Completeness_General", "Completeness_Specific", "Completeness_Model_Used", "Contamination"])

    def fake_gunc(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        _tsv(os.path.join(out, "GUNC.progenomes_2.1.maxCSS_level.tsv"),
             [{"genome": n, "pass.GUNC": "True", "clade_separation_score": "0.1", "contamination_portion": "0",
               "reference_representation_score": "0.9", "taxonomic_level": "kingdom"} for n in names],
             ["genome", "pass.GUNC", "clade_separation_score", "contamination_portion",
              "reference_representation_score", "taxonomic_level"])

    monkeypatch.setattr(Q, "run_checkm2", fake_checkm2)
    monkeypatch.setattr(Q, "run_gunc", fake_gunc)


def test_cluster_pool_placed_beside_a_linked_clusters(cp_run, tmp_path, monkeypatch):
    run = str(cp_run)
    _greedy_layout(run)
    base = _hot_clusters(tmp_path, run)
    CP.run(run, dry_run=True, clusters_subdir="greedy")             # a dry run places nothing
    assert not os.path.lexists(os.path.join(run, "pool")) and not os.path.lexists(os.path.join(base, "pool"))
    calls = []
    _fake_qc(monkeypatch, calls)
    s = CP.run(run, threads=1, clusters_subdir="greedy")
    assert calls == [["S__cluster.0000", "S__cluster.0001"]]
    assert os.path.islink(os.path.join(run, "pool"))
    assert os.path.realpath(os.path.join(run, "pool")) == os.path.join(base, "pool")
    for f in ("manifest.json", "cluster_qc.tsv", "REPORT.md", "qc/DONE.json", "cluster_bins/S__cluster.0000.fa"):
        assert os.path.isfile(os.path.join(base, "pool", f)), f
    man = C.read_json(os.path.join(base, "pool", "manifest.json"))
    assert man["_meta"]["clusters_subdir"] == "greedy" == PL.POOL_CLUSTERS_SUBDIR
    assert s["outcomes"] == {"POOLED_HQ": 0, "POOLED_MQ": 1, "FAILED_QC": 1, "NOT_ASSESSABLE": 1}
    assert PL._adoptable(run, "cluster-pool")                       # pooled from greedy/: --adopt takes it
    CP.run(run, threads=1, clusters_subdir="greedy")                # again: the same link, QC reused
    assert calls == [["S__cluster.0000", "S__cluster.0001"]] and sorted(os.listdir(base)) == ["clusters", "pool"]
