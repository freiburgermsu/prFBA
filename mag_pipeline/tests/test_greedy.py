"""Tests for the greedy stage (analysis/greedy_stage/PLAN.md, revision 2): placement of
greedy/, pool/ and clearinghouse/ beside a symlinked clusters/ (runs.place_beside_clusters), the lane's step-8 memory
reserve (runs.lane_state), greedy.py's stamps and keys, its step-8 checks, its memory wait and its sub-stage
framework (with fake SPECS and BODIES), the real sub-stage bodies on a toy run through the real step 8 (its outputs
equal to taxfold's chain run on the same toy, golden digests per VERSIONS), and the --clusters-subdir greedy readers
(clearinghouse export, cluster-pool).

Everything is written under pytest's tmp_path, except the cross-device cases, which use a fresh directory under
/dev/shm and remove it.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_greedy.py -p no:cacheprovider
"""
import argparse
import collections
import gzip
import hashlib
import inspect
import json
import os
import shutil
import sys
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
from mag_pipeline import cpg_pool as CPG
from mag_pipeline import greedy as G
from mag_pipeline import pipeline as PL
from mag_pipeline import qc as Q
from mag_pipeline import runs as RU

# lane_of from THIS folder's conftest, loaded by path: tests/conftest.py is also a top-level
# "conftest" module, and in a run that lists both folders the bare import could get that one.
import importlib.util as _ilu  # noqa: E402
_cf_spec = _ilu.spec_from_file_location(
    "_magp_tests_conftest", os.path.join(os.path.dirname(os.path.abspath(__file__)), "conftest.py"))
_cf = _ilu.module_from_spec(_cf_spec)
_cf_spec.loader.exec_module(_cf)
lane_of = _cf.lane_of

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



def test_lane_reserve_while_the_lane_waits_to_start_step8(tmp_path, monkeypatch):
    """s78_one.sh's wait for NEED_GB before step 8 ('waiting for memory') holds the reserve too (the owner's 12-14 rule
    in run_sample.sh: a pool step must not take that memory first); a finished run's does not."""
    wait = OUT_STEP7 + f"{TS} waiting for memory: 55 GB available, need 67 GB\n"
    st = _lane(tmp_path, LANE, {"S2": wait})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    assert RU.lane_state() == {"reserve_gb": 50.0, "lane_run": "S2", "in_step8": True, "status": st}
    with open(st, "a") as fh:
        fh.write(f"{TS} S2: rc=4 \n")
    assert RU.lane_reserve_gb() == 0.0


def _lane_run(tmp_path, sample="S2", name=None):
    rd = tmp_path / (name or f"{sample}.combined_031")
    rd.mkdir()
    C.write_json(str(rd / "run.json"), {"sample": sample})
    return str(rd)


def test_lane_sample(tmp_path):
    assert RU.lane_sample(_lane_run(tmp_path, "S2", "other.name")) == "S2"
    bare = tmp_path / "R2_C_D2.combined_031"
    bare.mkdir()
    assert RU.lane_sample(str(bare)) == "R2_C_D2"                   # run_sample.sh's rule without run.json


RETRY = f"{TS} lane: S2 hit a full disk (No space left on device); run again (1 of 3) once the disks have room"


@pytest.mark.parametrize("tail,alive,lists,tophits,state", [
    ([], True, [], False, "The lane is in the run now (s78_one.sh runs it): wait for it"),
    ([], False, [], False, "No process runs it (the lane was stopped mid-run), before step 8's top hits, and no running "
                           "lane will reach it again: fix the cause and rerun it through the lane"),
    ([], False, [], True, "No process runs it (the lane stopped after step 8 wrote its top hits), and a relaunched lane "
                          "skips a run whose top hits exist"),
    ([], False, [["S1", "S2"]], False, "no running lane will reach it again"),     # the lane is past S2 in its list
    ([f"{TS} S2: rc=1 "], True, [], False, "The lane failed the run (rc=1), before step 8's top hits, and no running "
                                           "lane will reach it again"),
    ([f"{TS} S2: rc=1 ", f"{TS} S3: start (x)"], True, [["S1", "S3", "S2"]], False,
     "A running lane will reach it again (its run list holds it after its current run): wait for it"),
    ([f"{TS} S2: rc=1 ", f"{TS} S3: start (x)"], True, [["S1", "S3", "S2"]], True,      # ... but skips it there
     "The lane's run ended rc=1 after step 8 wrote its top hits, and a relaunched lane skips"),
    ([f"{TS} S2: rc=3 ", RETRY], True, [["S1", "S2"]], False, "The lane will run it again (lane.sh's full-disk retry"),
    ([f"{TS} S2: rc=3 ", RETRY], True, [["S1", "S2"]], True, "The lane will run it again (lane.sh's full-disk retry"),
    ([f"{TS} S2: rc=3 ", RETRY], True, [], False, "no running lane will reach it again"),   # that lane is gone
    ([f"{TS} S2: rc=1 "], True, None, False, "whether a running lane will reach it again is unknown"),
    ([f"{TS} S2: rc=held (disk full during the run: check by hand)"], True, [], False,
     "held the run for a check by hand"),
    ([f"{TS} S2: rc=0 {TS} verify: ok"], True, [], False, None),
    ([f"{TS} S2: rc=held (disk full)", f"{TS} S2: rc=0 (cleared by hand: refs complete)"], True, [], False, None),
    ([f"{TS} S2: rc=3 ", f"{TS} S2: rc=0 (cleared by hand: step 8 finished by hand)"], True, [], False, None),
    ([f"{TS} S2: rc=0 ", f"{TS} S2: start (relaunched)"], True, [], False, "in the run now"),   # the last line counts
    ([f"{TS} S2: rc=0 ", f"{TS} XS2: rc=1 ", f"{TS} S2_b: start (x)", f"{TS} lane: S2 note"], True, [], False, None),
])
def test_lane_release(tmp_path, monkeypatch, tail, alive, lists, tophits, state):
    """Each state's reason carries the remedy the lane allows: wait while a process runs the sample or a running lane
    will run it again; a run with top hits (a relaunched lane skips it) or held is checked and cleared by hand with an
    rc=0 line; a run without top hits that no lane will reach is rerun through the lane, never beside a running one."""
    st = _lane(tmp_path, LANE + tail, {"S2": OUT_STEP8})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    monkeypatch.setattr(RU, "_lane_run_alive", lambda sample: alive)
    monkeypatch.setattr(RU, "_lane_lists", lambda path: lists)
    run = _lane_run(tmp_path)
    if tophits:
        os.makedirs(os.path.join(run, "clusters", "work"))
        open(os.path.join(run, "clusters", "work", "tophits.npz"), "w").close()
    why = RU.lane_release(run)
    if state is None:
        assert why is None
        return
    assert why.startswith("the step-7/8 lane has not released S2: its last line") and "'S2: rc=0'" in why
    assert state in why
    cleared = "S2: rc=0 (cleared by hand: <reason>)" in why
    assert cleared == ((tophits and "retry" not in state) or "held" in state), why   # only where the lane allows it
    if "rerun it through the lane" in why:
        assert "never beside a running lane" in why


def test_lane_lists_reads_the_running_lanes(tmp_path, monkeypatch):
    """The real _lane_lists (conftest stubs it): a lane.sh process whose OUTD holds the status file gives its run
    list (LIST relative to its cwd); another status file gives none."""
    import subprocess
    monkeypatch.undo()
    lane_dir = tmp_path / "lane"
    lane_dir.mkdir()
    (lane_dir / "lane.status").write_text("")
    (tmp_path / "list.txt").write_text("S1\n\nS2\n")
    sh = tmp_path / "lane.sh"
    sh.write_text("sleep 60\n")
    other = tmp_path / "other.status"
    other.write_text("")
    p = subprocess.Popen(["bash", str(sh), "TAG", "list.txt", "16"], cwd=str(tmp_path),
                         env={**os.environ, "MAGP_LANE_OUTD": str(lane_dir)})
    try:
        import time
        for _ in range(100):
            got = RU._lane_lists(str(lane_dir / "lane.status"))
            if got:
                break
            time.sleep(0.05)
        assert got == [["S1", "S2"]]
        assert RU._lane_lists(str(other)) == []
    finally:
        p.kill()
        p.wait()


def test_lane_release_verify_and_scope(tmp_path, monkeypatch):
    run = _lane_run(tmp_path)
    st = _lane(tmp_path, LANE + [f"{TS} S2: rc=0 {TS} verify: FAILED (placement)",
                                  f"{TS} S2: rc=0 (cleared by hand: placement checked)"],
               {"S2": OUT_STEP8 + f"{TS} verify: FAILED (placement)\n"})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    why = RU.lane_release(run)                                      # no status line releases a failed verify
    assert "the lane's verify FAILED for S2" in why and "No status line releases it" in why
    os.rename(os.path.join(os.path.dirname(st), "S2.out"), os.path.join(os.path.dirname(st), "S2.out.verify_failed"))
    assert RU.lane_release(run) is None                             # the log moved aside after the check
    os.rename(os.path.join(os.path.dirname(st), "S2.out.verify_failed"), os.path.join(os.path.dirname(st), "S2.out"))
    other = _lane_run(tmp_path, "S9")                               # no lane lines: not a lane run, passes
    assert RU.lane_release(other) is None
    with open(os.path.join(os.path.dirname(st), "S9.out"), "w") as fh:
        fh.write("verify: FAILED\n")                                # ... unless its lane log failed verify
    assert "verify FAILED for S9" in RU.lane_release(other)
    monkeypatch.setenv(RU.LANE_STATUS_ENV, "")                     # off
    assert RU.lane_release(run) is None
    monkeypatch.setenv(RU.LANE_STATUS_ENV, str(tmp_path / "missing.status"))
    assert RU.lane_release(run) is None
    assert "verify FAILED" in RU.lane_release(run, status_path=st)  # the argument wins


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


def test_loaded_source_refuses_a_module_edited_since_the_import(tmp_path):
    """inspect reads the file on disk at the loaded line numbers: an edit since the import that moved the function
    refuses (SourceChanged, a StaleStage: exit 6, nothing to redo) instead of keying another function's text."""
    import importlib.util
    import linecache
    mod_path = tmp_path / "edited_mod.py"
    text = ("import functools\n\n\n@functools.lru_cache(maxsize=None)\ndef f(x):\n    return x + 1\n\n\n"
            "def g(x):\n    y = [x, 2]\n    return y\n")
    mod_path.write_text(text)
    spec = importlib.util.spec_from_file_location("edited_mod", str(mod_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    f, g = mod.f.__wrapped__, mod.g
    assert G.loaded_source(f).startswith("@functools.lru_cache") and G.loaded_source(g).startswith("def g(x)")
    stamps = G.source_stamp(f), G.source_stamp(g)

    def edit(new, t):
        mod_path.write_text(new)
        os.utime(mod_path, ns=(t, t))
        linecache.checkcache(str(mod_path))
    edit("import functools\n\n\ndef h():\n    return 0\n\n\n" + text.split("\n\n\n", 1)[1], 1)    # lines above f
    with pytest.raises(G.SourceChanged, match=r"edited_mod.f: the source on disk .* is not the code this process "
                                              r"loaded"):
        G.source_stamp(f)
    with pytest.raises(G.SourceChanged, match="edited_mod.g"):
        G.source_stamp(g)
    edit(text.replace("    y = [x, 2]\n    return y\n", "    return [x, 2]\n"), 2)            # g shorter than its code
    assert G.source_stamp(f) == stamps[0]
    with pytest.raises(G.SourceChanged, match="edited_mod.g"):
        G.source_stamp(g)
    edit(text, 3)                                                    # restored: the same stamps
    assert (G.source_stamp(f), G.source_stamp(g)) == stamps


def test_step8_stamps_are_the_keyed_functions():
    st = G.step8_stamps()
    assert st == {"step8_source": G.source_stamp(K._paf_block, K.iter_paf_runs, K.genome_hits, K.merge_mates),
                  "tier_of": G.source_stamp(K.tier_of)}
    real = K.merge_mates

    def closure(*mates):                                            # a closure is not checked, only stamped
        return real(*mates)
    assert G.loaded_source(closure).lstrip().startswith("def closure")


def test_loaded_source_of_decorated_functions_and_methods(tmp_path):
    """A decorator over several lines, a functools.wraps wrapper, an lru_cache object and a method: loaded_source
    unwraps to the function itself and returns its source with the decorators; the stamp is that of the unwrapped
    function."""
    import importlib.util
    mod_path = tmp_path / "deco_mod.py"
    mod_path.write_text(
        "import functools\n\n\ndef deco(fn):\n    @functools.wraps(fn)\n    def inner(*a):\n        return fn(*a)\n"
        "    return inner\n\n\n@functools.lru_cache(\n    maxsize=None,\n)\ndef f(x):\n    return x + 1\n\n\n"
        "@deco\ndef g(x):\n    return x * 2\n\n\nclass A:\n    @staticmethod\n    def m(x):\n"
        "        return [x,\n                3]\n")
    spec = importlib.util.spec_from_file_location("deco_mod", str(mod_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert G.loaded_source(mod.f).startswith("@functools.lru_cache(\n    maxsize=None,\n)\ndef f(x):")
    assert G.loaded_source(mod.g).startswith("@deco\ndef g(x):")
    assert G.loaded_source(mod.A.m).startswith("    @staticmethod\n    def m(x):")
    assert G.source_stamp(mod.f) == G.source_stamp(mod.f.__wrapped__)
    assert G.source_stamp(mod.g) == G.source_stamp(inspect.unwrap(mod.g))
    assert len({G.source_stamp(mod.f), G.source_stamp(mod.g), G.source_stamp(mod.A.m)}) == 3


def test_loaded_source_of_indented_blocks_continued_at_column_0(tmp_path):
    """A method or nested def whose block continues a line at column 0 (a docstring, a backslash, brackets) is its
    own unedited block, not an edit (the block is parsed under 'if 1:', not dedented)."""
    import importlib.util
    mod_path = tmp_path / "col0_mod.py"
    mod_path.write_text(
        'class A:\n    def doc0(self):\n        """Summary.\n\nDetails at column 0."""\n        return 1\n\n'
        '    def backslash(self):\n        x = 1 + \\\n2\n        return x\n\n'
        '    def paren0(self):\n        return [1,\n2]\n\n\n'
        'def outer():\n    def inner():\n        return """a\nb"""\n    return inner\n')
    spec = importlib.util.spec_from_file_location("col0_mod", str(mod_path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for f, head in ((mod.A.doc0, "    def doc0"), (mod.A.backslash, "    def backslash"), (mod.A.paren0, "    def paren0"),
                    (mod.outer(), "    def inner")):
        assert G.loaded_source(f).startswith(head)
    assert len({G.source_stamp(f) for f in (mod.A.doc0, mod.A.backslash, mod.A.paren0, mod.outer())}) == 4


def test_step8_stamps_refuse_a_keyed_function_behind_a_wrapper_without_wraps(monkeypatch):
    """A decorator without functools.wraps would key its wrapper, whose source does not change with the step-8 code:
    refused. A functools.wraps wrapper stamps as the function itself."""
    import functools
    real = K.merge_mates

    def plain(fn):
        def inner(*a, **k):
            return fn(*a, **k)
        return inner
    monkeypatch.setattr(K, "merge_mates", plain(real))
    with pytest.raises(RuntimeError, match=r"cluster.merge_mates is a wrapper \(.*inner\) that is not functools.wraps"):
        G.step8_stamps()
    monkeypatch.undo()
    st = G.step8_stamps()
    monkeypatch.setattr(K, "merge_mates", functools.wraps(real)(lambda *a, **k: real(*a, **k)))
    assert G.step8_stamps() == st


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
    assert G.step8_consistent(str(run)) == [] and G.step8_fresh(str(run)) == []
    # complete, but the greedy stage (taxfold's chain) reads both kinds: refused before anything runs
    assert G.step8_problems(str(run)) == G.step8_kinds(str(run)) == [
        "step 8 did not map reads: the greedy stage (taxfold's chain) needs step 8's contig and read-pair maps"]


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


def test_gate_check_greedy_lane_hold_comes_before_step8(s8, tmp_path, monkeypatch):
    """A run the lane has not released is refused with the lane's remedy, before step 8 is judged (a run the lane is
    still in has no finished step 8; 'Redo step 8' would start a second one beside the lane's)."""
    from mag_pipeline import greedy as GR
    sample = RU.lane_sample(s8.run)
    st = _lane(tmp_path, [f"{TS} {sample}: start (x)"], {sample: OUT_STEP7})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    monkeypatch.setattr(GR, "step8_problems", lambda *a, **k: pytest.fail("step 8 judged before the lane"))
    g = PL.gate_check(s8.run, "greedy", allow_ungated=True)
    assert not g["ok"] and "step8" not in g and g["lane_hold"].startswith("the step-7/8 lane has not released")
    assert "Never redo step 8 for this" in g["reason"] and "Redo step 8" not in g["reason"]
    assert "The lane is in the run now (s78_one.sh runs it): wait for it" in g["reason"]
    with pytest.raises(G.LaneHold, match="has not released"):
        G.run(s8.run, allow_ungated_recruit=True)
    assert not os.path.lexists(os.path.join(s8.run, "greedy"))     # nothing written
    assert PL.gate_check(s8.run, "greedy", allow_ungated=True, check_step8=False)["ok"]   # the plan defers it too


def test_plan_refuses_greedy_on_a_run_the_lane_holds_whatever_runs_before(s8, tmp_path, monkeypatch):
    """check_gate_plan judges the lane for greedy even when cluster (or recruit, recruit-qc, fragments) runs before it
    in the plan: no stage changes the lane's files, and a plan running cluster on a run the lane is in would start a
    second step 8. A plan without greedy (the lane's own --until fragments) is not judged by the lane."""
    sample = RU.lane_sample(s8.run)
    st = _lane(tmp_path, [f"{TS} {sample}: start (x)"], {sample: OUT_STEP8})
    monkeypatch.setenv(RU.LANE_STATUS_ENV, st)
    a = argparse.Namespace(run_dir=s8.run, salterns_sample=None, init=None, rule="competitive", threads=8,
                           no_reads=False, stage_args={}, allow_ungated_recruit=True)
    state = {"stages": {}}
    for steps in ([("cluster", "run"), ("greedy", "run")], [("recruit", "run"), ("recruit-qc", "run"),
                                                          ("fragments", "run"), ("cluster", "run"), ("greedy", "run")],
                  [("greedy", "run")]):
        with pytest.raises(PL.PlanRefused, match=f"^greedy: the step-7/8 lane has not released {sample}"):
            PL.check_gate_plan(s8.run, state, a, steps)
    monkeypatch.setattr(PL, "gate_check", lambda *x, **k: {"ok": True, "reason": "stub"})
    assert PL.check_gate_plan(s8.run, state, a, [("fragments", "run"), ("cluster", "run")])   # no greedy: not judged
    with open(st, "a") as fh:
        fh.write(f"{TS} {sample}: rc=0 \n")
    assert PL.check_gate_plan(s8.run, state, a, [("cluster", "run"), ("greedy", "run")])


def test_gate_check_contigs_only_step8_names_the_reads_remedy(tmp_path):
    run = tmp_path / "run"
    make_step8(run, reads=False)
    g = PL.gate_check(str(run), "greedy", allow_ungated=True)
    assert not g["ok"] and g["step8"] == G.step8_kinds(str(run)) and g["step8"][0].startswith(G.KINDS)
    assert "recruit --reads" in g["reason"] and "--until cluster" in g["reason"] and "--redo map" not in g["reason"]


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
    monkeypatch.setattr(G, "_require_lineages", lambda: None)         # no REFDB here (the toy tests it)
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
    bumped = G.VERSIONS["build"] + 1
    monkeypatch.setitem(G.VERSIONS, "build", bumped)
    with pytest.raises(G.StaleStage, match=r"--redo build$"):
        G.run(run_dir)
    G.run(run_dir, redo="build")
    assert C.read_json(G.record_path(G.stage_dir(run_dir), "build"))["version"] == bumped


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
    for n in ("mags_reads.paf.gz.log", "mags_contigs.paf.gz.log"):
        open(os.path.join(st, n), "w").close()
    G.run(run_dir, redo="map")
    assert fake_stage.calls[len(G.SUBSTAGES):] == ["map", "hits", "build", "format"]
    # the fake body writes the outputs only: the logs written before were removed by --redo map
    assert sorted(n for n in os.listdir(st) if n.startswith("mags_")) == ["mags_contigs.paf.gz", "mags_reads.paf.gz"]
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
    monkeypatch.setattr(G, "_require_lineages", lambda: None)         # no REFDB here (the toy tests it)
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
                                      (G.StaleStage, G.EXIT_STALE), (G.SourceChanged, G.EXIT_STALE),
                                      (G.C0Refused, G.EXIT_C0), (G.MemoryRefused, G.EXIT_MEM),
                                      (G.Busy, G.EXIT_BUSY), (G.LaneHold, G.EXIT_LANE),
                                      (G.MissingInput, G.EXIT_INPUT)])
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
                G.EXIT_LANE, G.EXIT_INPUT, PL.GATE_EXIT}) == 9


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
def _greedy_format_v2(gdir):
    """Make gdir's fragment table the greedy format's (version G.VERSIONS['format']): the nohit_route column
    (residual on every no-hit row, none credited) and summary.json's version. The clearinghouse export refuses a
    greedy table without them (landing 2)."""
    from mag_pipeline import cpg_pool as P
    p = os.path.join(gdir, "fragment_clusters.parquet")
    t = pq.read_table(p)
    route = pa.array([P.ROUTE_RESIDUAL if st == "no_hit" else None for st in t["status"].to_pylist()], pa.string())
    pq.write_table(t.append_column(P.ROUTE_COLUMN, route), p)
    C.write_json(os.path.join(gdir, "summary.json"), {"stage": "greedy:format", "version": G.VERSIONS["format"]})


def test_clearinghouse_export_reads_the_greedy_table(ch_run):
    run = str(ch_run)
    default = CH.export(run)
    assert default["clusters_subdir"] == "clusters"
    os.makedirs(os.path.join(run, "greedy"))
    os.replace(os.path.join(run, "clusters", "fragment_clusters.parquet"),
               os.path.join(run, "greedy", "fragment_clusters.parquet"))
    with pytest.raises(FileNotFoundError):
        CH.export(run)                                              # the default reads clusters/ only
    with pytest.raises(ValueError, match="--redo format"):
        CH.export(run, clusters_subdir="greedy")                    # no route column, no format version
    _greedy_format_v2(os.path.join(run, "greedy"))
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
    t = pq.read_table(os.path.join(run, "greedy", "fragment_clusters.parquet")).drop(["nohit_route"]).to_pydict()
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
    _greedy_format_v2(gd)
    info = CH.export(run, clusters_subdir="greedy")
    assert info["contigs"]["n"] == 2 and info["read_pairs"]["n"] == 1
    assert os.path.islink(os.path.join(run, "clearinghouse"))
    assert os.path.realpath(os.path.join(run, "clearinghouse")) == os.path.join(base, "clearinghouse")
    assert os.path.isfile(os.path.join(base, "clearinghouse", "contigs", "queries.fa"))
    assert os.path.isfile(os.path.join(base, "clearinghouse", "export.json"))
    assert sorted(os.listdir(run)) == ["clearinghouse", "clusters", "greedy", "run.json"]


def test_clearinghouse_cli_passes_the_subdir(monkeypatch):
    got = []
    monkeypatch.setattr(CH, "export",                   # local passes a preflight (the reads' inputs, before any write)
                        lambda run_dir, clusters_subdir="clusters", preflight=None:
                        got.append(("export", clusters_subdir) + (("preflight",) if preflight else ())))
    monkeypatch.setattr(CH, "reads", lambda *a, **kw: got.append(("reads",)))
    monkeypatch.setattr(CH, "summarize", lambda *a, **kw: got.append(("summarize",)))
    ap = argparse.ArgumentParser()
    CH.add_cli(ap.add_subparsers(dest="cmd"))
    for argv in (["clearinghouse", "export", "--run-dir", "R", "--clusters-subdir", "greedy"],
                 ["clearinghouse", "local", "--run-dir", "R", "--clusters-subdir", "greedy"],
                 ["clearinghouse", "export", "--run-dir", "R"]):
        a = ap.parse_args(argv)
        a.fn(a)
    assert got == [("export", "greedy"), ("export", "greedy", "preflight"), ("reads",), ("summarize",),
                   ("export", "clusters")]


def test_compare_chain_refuses_a_run_off_the_chains_versions(tmp_path):
    """analysis/greedy_stage/compare_chain.py compares with the chain (build version 1, tol None; format version 1):
    a run rebuilt under amendment 11 (build 2) or formatted under landing 2 (format 2), or missing a record, is
    refused as not comparable (exit 3, nothing written)."""
    import subprocess
    script = os.path.join(os.path.dirname(G.__file__), "analysis", "greedy_stage", "compare_chain.py")
    g = tmp_path / "runs" / "S.combined_031" / "greedy"
    (g / "build").mkdir(parents=True)
    out = tmp_path / "out.json"
    env = dict(os.environ, MAGP_COMPARE_RUNS=str(tmp_path / "runs"), MAGP_COMPARE_CHAIN=str(tmp_path / "chain"))
    for build, fmt in ((2, 1), (1, 2), (2, 2), (None, 1)):
        for rel, v in (("build/build.json", build), ("summary.json", fmt)):
            if v is None:
                if (g / rel).exists():
                    os.remove(g / rel)
            else:
                C.write_json(str(g / rel), {"version": v})
        p = subprocess.run([sys.executable, script, "S", str(out)], env=env, capture_output=True, text=True,
                           timeout=60)
        assert p.returncode == 3 and "S: not comparable" in p.stderr, (build, fmt, p.stderr)
        assert not out.exists()


# =========================================================================================== 8. cluster-pool
def _greedy_layout(run, **kw):
    """Move the cluster-format files from clusters/ to greedy/ (where the greedy stage writes them), as the greedy
    format (version G.VERSIONS['format']) leaves them: the route column, summary.json's version and key, and
    greedy_map.tsv (test_cluster_pool.make_greedy_layout)."""
    from test_cluster_pool import make_greedy_layout
    return make_greedy_layout(run, **kw)


def test_cluster_pool_dry_run_reads_greedy(cp_run):
    run = str(cp_run)
    want = CP.run(run, dry_run=True)
    _greedy_layout(run)
    with pytest.raises(FileNotFoundError):
        CP.run(run, dry_run=True)                                   # clusters/ holds no cluster format now
    _greedy_layout(run, version=1)
    with pytest.raises(ValueError, match="--redo format"):
        CP.run(run, dry_run=True, clusters_subdir="greedy")         # a format-version-1 table (before landing 2)
    _greedy_layout(run)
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
        C.write_json(os.path.join(out, Q.CHECKM2_RECIPE_FILE), {"recipe": Q.CHECKM2_RECIPE})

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
    for f in ("manifest.json", "cluster_qc.tsv", "REPORT.md", "qc/DONE.json", "cluster_bins/S__cluster.0000.fa",
              "greedy_fold.tsv", "greedy_fold.json"):
        assert os.path.isfile(os.path.join(base, "pool", f)), f
    man = C.read_json(os.path.join(base, "pool", "manifest.json"))
    assert man["_meta"]["clusters_subdir"] == "greedy" == PL.POOL_CLUSTERS_SUBDIR
    assert man["_meta"]["greedy_key"] == C.read_json(os.path.join(run, "greedy", "summary.json"))["key"]
    assert s["outcomes"] == {"POOLED_HQ": 0, "POOLED_MQ": 1, "FAILED_QC": 1, "NOT_ASSESSABLE": 1}
    assert PL._adoptable(run, "cluster-pool")                       # pooled from greedy/: --adopt takes it
    CP.run(run, threads=1, clusters_subdir="greedy")                # again: the same link, QC reused
    assert calls == [["S__cluster.0000", "S__cluster.0001"]] and sorted(os.listdir(base)) == ["clusters", "pool"]


# ======================================================================== the real bodies on a toy run
# A toy run with a real step 8 (cluster.run --stop-after tophits through minimap2, as test_cluster's toy_run), one
# final MAG (organism 101's genome, selecting 101.1 as its step-1 reference) and REFDB lineages under a cache of its
# own. Targets: 101.1, 103.1, 105.1, their variants 102.1, 104.1 (4%) and 106.1 (15%), and 51 copies of one genome.
# Organisms: near 101.1 and 103.1; a mosaic of 105.1 and 106.1 and one near 106.1 (their seeds end in a subset merge
# after three EM rounds that move fragments); one with no target (no_hit); one near the 51 copies (uninformative,
# ignored by the cover). The build's censoring at -N 1000 cannot occur in a toy: RUN_CHAIN_BUILD pins its argument.
TOY_SAMPLE = "S"
TOY_MAG = "S__mag.1"
# 201.1-251.1: 51 copies of one genome, so its fragments have more than cluster.MAX_TOPHITS (50) top-hit genomes
# (uninformative); 999.1: a row no build can reach
TOY_SHARED = [f"{200 + i}.1" for i in range(1, 52)]
TOY_LINEAGES = {"101.1": ("F1", "G1", "G1 a"), "102.1": ("F1", "G1", "G1 b"), "103.1": ("F1", "G2", "G2 a"),
                "104.1": ("F1", "G2", "G2 b"), "105.1": ("F1", "G1", "G1 c"), "106.1": ("F1", "G1", "G1 d"),
                **{g: ("F5", "G5", "G5 a") for g in TOY_SHARED}, "999.1": ("F9", "G9", "G9 a")}
GOLDEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "greedy_golden.json")
# run_chain.sh's build step, as taxfold's chain ran it (/mnt/hot/prfba_taxfold_runs/_cpg_prod/<S>/run_chain.sh: cpg_algos
# run --prod --run-dir $R --work $W --out-root $W/build --half all --variants G1m --uninformative ignore --censor-n 1000),
# plus amendment 11's --stop-tol 0.001 (Andrew 2026-12-16; build version 2). run_chain.sh is retired.
RUN_CHAIN_BUILD = ["run", "--prod", "--run-dir", "{R}", "--work", "{W}", "--out-root", "{O}", "--half", "all",
                   "--variants", "G1m", "--uninformative", "ignore", "--censor-n", "1000", "--stop-tol", "0.001"]


def _chain_build_argv(R, W, O):
    return [x.format(R=R, W=W, O=O) for x in RUN_CHAIN_BUILD]


def _write_lineages(cache, rows):
    os.makedirs(os.path.join(cache, "refdb"), exist_ok=True)
    C.write_tsv(os.path.join(cache, "refdb", "lineages.tsv"),
                [dict(gid=g, gtdb_Family=f"f__{f}", gtdb_Genus=f"g__{ge}", gtdb_Species=f"s__{sp}")
                 for g, (f, ge, sp) in sorted(rows.items())], ("gid", "gtdb_Family", "gtdb_Genus", "gtdb_Species"))


def _build_toy(root):
    """The toy run under root/run with step 8 done to its top hits; root/cache holds its lineages."""
    from mag_pipeline import cluster as CL
    from mag_pipeline.validation.cluster_sim import simulate as SIM
    rng = np.random.default_rng(11)

    def genome(n):
        return "".join(rng.choice(list("ACGT"), size=n))

    def mutate(seq, rate):
        a = np.frombuffer(seq.encode(), dtype=np.uint8).copy()
        SIM.substitute(a.reshape(1, -1), rng, rate)
        return a.tobytes().decode()

    tdir = os.path.join(root, "targets")
    os.makedirs(tdir)
    base = {101: genome(30000), 103: genome(30000), 105: genome(30000)}
    genomes = {}
    for b, sq in base.items():
        genomes[f"{b}.1"] = sq
        genomes[f"{b + 1}.1"] = mutate(sq, 0.15 if b == 105 else 0.04)
    shared = genome(6000)
    for g in TOY_SHARED:
        genomes[g] = shared
    targets = []
    for g, sq in genomes.items():
        p = os.path.join(tdir, f"{g}.fna")
        C.write_fasta(p, [(f"{g}|ctg1", sq)])
        targets.append(p)
    rd = os.path.join(root, "run")
    os.makedirs(os.path.join(rd, "inputs"))
    contigs, ca_rows, rt_rows, r1, r2, org_of = [], [], [], [], [], {}
    # the sample's organisms: one near each base target; 107 with no target (no_hit); 201 near the 51 shared copies
    # (uninformative); 115, a mosaic of 105.1 and 106.1 (half its sites from each), whose fragments sit between the two
    org_of = {b: mutate(base[b], 0.02) for b in base if b != 105}
    org_of[107] = genome(30000)
    org_of[201] = mutate(shared, 0.01)
    pick = rng.random(30000) < 0.5
    org_of[115] = "".join(x if k else y for x, y, k in zip(genomes["105.1"], genomes["106.1"], pick))
    org_of[116] = mutate(genomes["106.1"], 0.01)
    for b, org in org_of.items():
        for i in range(8):
            L = 1500
            st = int(rng.integers(0, len(org) - L))
            name = f"o{b}_f{i}"
            contigs.append((name, org[st:st + L]))
            full = f"{TOY_SAMPLE}__unbinned|{name}"
            status = "RECRUITED" if i == 0 else "CLUSTER_CREDIT" if i == 1 else "UNCLASSIFIED"
            ca_rows.append(dict(contig=full, length=L, mag=TOY_MAG if (i == 0 and b == 101) else "",
                                status=status, reason="toy"))
            rt_rows.append(dict(fragment=full, length=L, engine="e1", resolved=1, tier="species", n_selected=1,
                                genome_key=(f"{TOY_SAMPLE}__frag.x" if i == 2 else ""),
                                route=("own_genome" if i == 2 else "pool"), reason="toy"))
        a, bb, _ = SIM.simulate_pairs([("c", org)], 120, rng)
        r1 += a
        r2 += bb
    names = [f"p{j}" for j in range(len(r1))]
    SIM.write_fastq_pairs(os.path.join(rd, "inputs", "r1.fq.gz"), os.path.join(rd, "inputs", "r2.fq.gz"), r1, r2,
                          names)
    C.write_fasta(os.path.join(rd, "inputs", "assembly.fa"), contigs)
    C.write_json(os.path.join(rd, "run.json"), {"sample": TOY_SAMPLE, "inputs": {
        "sample": TOY_SAMPLE, "assembly": os.path.join(rd, "inputs", "assembly.fa"),
        "reads1": os.path.join(rd, "inputs", "r1.fq.gz"), "reads2": os.path.join(rd, "inputs", "r2.fq.gz")}})
    C.write_tsv(os.path.join(rd, "recruit", "contig_assignments.tsv"), ca_rows,
                ("contig", "length", "mag", "identity", "aln_frac", "runner_up_identity", "tnf_z", "cov_z",
                 "status", "reason"))
    C.write_tsv(os.path.join(rd, "fragments", "routing.tsv"), rt_rows,
                ("fragment", "length", "engine", "resolved", "tier", "n_selected", "genome_key", "route", "reason"))
    n = len(r1)
    st = ["RECRUITED" if j % 50 == 0 else "UNCLASSIFIED" for j in range(n)]
    pq.write_table(pa.table({"read_ordinal": pa.array(np.arange(n), pa.int64()),
                             "mag": pa.array([TOY_MAG if (s_ == "RECRUITED" and j < 240) else "" for j, s_ in
                                              enumerate(st)]),
                             "identity": pa.array([None] * n, pa.float64()), "tier": pa.array([""] * n),
                             "status": pa.array(st)}),
                   os.path.join(rd, "recruit", "read_assignments.parquet"))
    # the final MAG: organism 101's genome as one bin, selecting 101.1 (also a step-8 target, so C0 has pairs)
    C.write_fasta(os.path.join(rd, "final", "bins", f"{TOY_MAG}.fa"), [(f"{TOY_MAG}|c1", org_of[101])])
    C.write_json(os.path.join(rd, "final", "selection.json"), {TOY_MAG: {
        "tier": "species", "decisions": [{"genome_id": "101.1", "disposition": "selected"},
                                         {"genome_id": "102.1", "disposition": "rejected"}]}})
    # step 9's table for the toy's one MAG (KEEP): A1's QC gate reads keep_final (format version 3)
    _tsv(os.path.join(rd, "final", "refine_summary.tsv"),
         [dict(mag=TOY_MAG, status="CONVERGED", keep_final="1", hq_final="0", checkm2_completeness_final="70",
               checkm2_contamination_final="2", gunc_pass_final="1")],
         ["mag", "status", "keep_final", "hq_final", "checkm2_completeness_final", "checkm2_contamination_final",
          "gunc_pass_final"])
    C.write_fasta(os.path.join(rd, "recruit", "db", "inputs", "refs", "101.1.fna"), [("101.1|ctg1", genomes["101.1"])])
    C.write_json(os.path.join(rd, "recruit", "plan.json"), {"groups": {"101.1": TOY_MAG}})
    lin = {g: {"Family": f, "Genus": ge, "Species": sp} for g, (f, ge, sp) in TOY_LINEAGES.items()}
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(C, "code_provenance", lambda extra=(): {"stub": True})
        CL.run(rd, targets=targets, lineage_fn=lin.get, threads=2, split_index="40k", stop_after="tophits",
               mem_guard=False)
    _write_lineages(os.path.join(root, "cache"), TOY_LINEAGES)
    return rd


# the toy's A1 bar, pinned (the 2026-12-16 decisions): the bar is a keyed format parameter (greedy.spec_format), not
# code, so a production flip of an a1_bar.py constant (`greedy --redo format` on the runs) leaves every toy test and
# the golden digests as they are; the golden file records this bar as a toy input of the format (_input_digests)
TOY_A1 = dict(A1_CONTIG_MIN_COLS=500, A1_CONTIG_MIN_IDENTITY=None, A1_EXCLUDE_GATE_REVERTED=False,
              A1_PAIR_BAR=(0.0, 0.92), A1_REQUIRE_MAG_QC=True,      # Andrew's 2026-12-20 bar, QC gate and move
              A1_MOVE_TO_PASSING_MAG=True)


def _toy_env(mp, root):
    """The toy's lineages; no provenance git calls, no lane; MemAvailable ample (the toy never waits on the host);
    the A1 bar TOY_A1 (a test that flips one sets it after this)."""
    for name, value in TOY_A1.items():
        mp.setattr(CPG, name, value)
    mp.setattr(C, "CACHE_ROOT", os.path.join(root, "cache"))
    mp.setattr(K, "_mem_available_gb", lambda: 1000.0)
    mp.setattr(C, "code_provenance", lambda extra=(): {"stub": True})
    mp.setenv(RU.LANE_STATUS_ENV, "")


@pytest.fixture(scope="module")
def toy_base(tmp_path_factory):
    """A toy run with step 8 done and no greedy/ (built once per module; tests copy it)."""
    root = str(tmp_path_factory.mktemp("greedy_toy"))
    _build_toy(root)
    return root


@pytest.fixture(scope="module")
def toy_done(toy_base, tmp_path_factory):
    """toy_base with the greedy stage run to the end (once per module; tests copy it)."""
    root = str(tmp_path_factory.mktemp("greedy_toy_done"))
    shutil.copytree(toy_base, root, dirs_exist_ok=True)
    with pytest.MonkeyPatch.context() as mp:
        _toy_env(mp, root)
        mp.setattr(RU, "LANE_STATUS_DEFAULT", os.path.join(root, "no_lane.status"))
        G.run(os.path.join(root, "run"), threads=2, allow_ungated_recruit=True)
    return root


def _copy_toy(src, tmp_path, monkeypatch, name="toy"):
    root = str(tmp_path / name)
    shutil.copytree(src, root)
    _toy_env(monkeypatch, root)
    return root, os.path.join(root, "run")


@pytest.fixture
def toy(toy_base, tmp_path, monkeypatch):
    return _copy_toy(toy_base, tmp_path, monkeypatch)


@pytest.fixture
def done(toy_done, tmp_path, monkeypatch):
    return _copy_toy(toy_done, tmp_path, monkeypatch)


def _no_bodies(monkeypatch):
    calls = []

    def refuse(sub):
        def body(ctx, spec):
            calls.append(sub)
            raise AssertionError(f"{sub} ran on a resume")
        return body
    monkeypatch.setattr(G, "BODIES", {s: refuse(s) for s in G.SUBSTAGES})
    return calls


def test_toy_stage_end_to_end(done):
    root, rd = done
    gdir = os.path.join(rd, "greedy")
    for s in G.SUBSTAGES:
        rec = C.read_json(G.record_path(gdir, s))
        assert rec["stage"] == f"greedy:{s}" and rec["version"] == G.VERSIONS[s]
        assert all(os.path.isfile(p) for p in G.outputs(gdir, s))
    hits = C.read_json(G.record_path(gdir, "hits"))
    assert hits["c0"]["passed"] and hits["c0"]["pairs_both"] > 0
    build = C.read_json(G.record_path(gdir, "build"))
    assert build["memory"]["need_gib"] == G.MEM_FLOOR_GIB and build["nfrag"] == G.nfrag(rd)
    assert build["live_genomes"] >= 1 and build["ru_maxrss_gib_process"] > 0
    summ = C.read_json(os.path.join(gdir, "summary.json"))
    assert summ["sample"] == TOY_SAMPLE and summ["calibration"] == "uncalibrated" and summ["object_status"] == "deferred"
    assert summ["counts"]["genomes"] >= 1
    # the toy reaches the production paths the golden digests are meant to cover (a regenerated toy must too):
    # fragments without hits and uninformative ones, ignored by the build; EM rounds that move read pairs; a
    # genome dissolved into another by the subset merge
    with np.load(os.path.join(rd, "clusters", "work", "tophits.npz"), allow_pickle=False) as z:
        status = np.asarray(z["status"])
    assert (status == K.TH_NO_HIT).sum() > 0 and (status == K.TH_UNINFORMATIVE).sum() > 0
    met = C.read_json(os.path.join(gdir, "build", "metrics.json"))
    assert met["ignored_uninformative"]["build_read_pair"]["n"] > 0 and met["ignored_uninformative"]["build_contig"]["n"] > 0
    assert met["iterations"] >= 2 and met["dissolved"].get("subset_merged", 0) >= 1
    traj = [ln.rstrip("\n").split("\t") for ln in open(os.path.join(gdir, "build", "trajectory.tsv"))]
    moved = [float(r[traj[0].index("build_read_pair_moved")] or 0) for r in traj[1:]]
    assert sum(m > 0 for m in moved) >= 2
    man = C.read_json(os.path.join(gdir, "synth", "manifest.json"))
    assert man and all(k.startswith(f"{TOY_SAMPLE}__greedy.") and e["calibration"] == "uncalibrated" and
                       e["object_status"] == "deferred" for k, e in man.items())
    assert not [n for n in os.listdir(gdir) if n.startswith(G.TMP_PREFIX)]
    assert sorted(os.listdir(os.path.join(gdir, "stage"))) == sorted(
        ["targets.json", "map.json", "hits.json", "mag_targets.fa", "mag_targets.json", "hits.npz", *G.MAP_FILES])
    # format version 2: the route column and the no-hit counts are there; the toy reaches neither A1 nor B1 (no no_hit
    # fragment is placed on a MAG target or a greedy genome), so their counts are zero and mag_credit.tsv has one
    # all-zero row for the MAG
    assert "nohit_route" in pq.read_schema(os.path.join(gdir, "fragment_clusters.parquet")).names
    cnt = summ["counts"]
    assert cnt["a1"]["contigs_credited"] == cnt["a1"]["read_pairs_credited"] == 0
    assert cnt["nohit_removed_from_genomes"]["contigs"] == cnt["nohit_removed_from_genomes"]["read_pairs"] == 0
    ft = pq.read_table(os.path.join(gdir, "fragment_clusters.parquet"), columns=["kind", "status", "nohit_route"])
    ft = ft.to_pydict()
    assert cnt["nohit_route"] == {f"residual:{k}": v for k, v in collections.Counter(
        k for k, st in zip(ft["kind"], ft["status"]) if st == "no_hit").items()}
    assert all((r is None) == (st != "no_hit") for st, r in zip(ft["status"], ft["nohit_route"]))
    mc = C.read_tsv(os.path.join(gdir, "mag_credit.tsv"))
    assert [r["mag"] for r in mc] == [TOY_MAG] and mc[0]["contigs_credited"] == mc[0]["read_pairs_credited"] == "0"
    assert pq.read_table(os.path.join(gdir, "a1_fragments.parquet")).num_rows == 0
    assert summ["params"]["nohit_rules"]["a1"]["pair_bar"] == list(TOY_A1["A1_PAIR_BAR"])
    assert cnt["a1"]["read_pair_scale"] == {"pool_json": True, "max_read_pairs": None,
                                            "n_read_pairs": cnt["read_pairs"]}       # the whole pool
    assert set(summ["inputs"]) == {"recruit/contig_assignments.tsv", "final/refine_summary.tsv"}
    assert summ["inputs"]["recruit/contig_assignments.tsv"] and summ["inputs"]["final/refine_summary.tsv"]
    assert pq.read_table(os.path.join(gdir, "b1_fragments.parquet")).column_names == list(CPG.B1_FRAGMENT_COLUMNS)



def test_toy_matches_taxfold_chain(done):
    """Verification 2 on the toy: taxfold's chain, run as run_chain.sh runs it (cpg_prod targets, map-mags, hits;
    cpg_algos run --prod; cpg_pool shadow) on the same run, gives the stage's outputs: identical files, the PAFs
    decompressed, hits.npz arrays, metrics.json without 'seconds', the manifest without the stage's calibration, and
    equal counts."""
    from mag_pipeline import cpg_algos as AL
    from mag_pipeline import cpg_pool as Q
    from mag_pipeline import cpg_prod as P
    root, rd = done
    W, SH = os.path.join(root, "prod"), os.path.join(root, "shadow")
    for cmd in ("targets", "map-mags", "hits"):
        P.main([cmd, "--run-dir", rd, "--work", W, "--threads", "2"])
    AL.main(_chain_build_argv(rd, W, os.path.join(W, "build")))
    B = os.path.join(W, "build", "amend1_G1m_all")
    TH = os.path.join(rd, "clusters", "work", "tophits.npz")
    # format version 2 on both sides: the chain's shadow with the no-hit rules and the chain's own hits.npz
    Q.shadow(rd, B, TH, SH, nohit_rules=True, hits=os.path.join(W, "hits.npz"))
    g = os.path.join(rd, "greedy")
    st, gb, sc = os.path.join(g, "stage"), os.path.join(g, "build"), os.path.join(SH, "clusters")

    def same(a, b):
        assert open(a, "rb").read() == open(b, "rb").read(), (a, b)
    for n in ("mag_targets.fa", "mag_targets.json"):
        same(os.path.join(W, n), os.path.join(st, n))
    for n in ("mags_contigs.paf.gz", "mags_reads.paf.gz"):
        assert gzip.open(os.path.join(W, n)).read() == gzip.open(os.path.join(st, n)).read(), n
    with np.load(os.path.join(W, "hits.npz")) as a, np.load(os.path.join(st, "hits.npz")) as b:
        assert sorted(a.files) == sorted(b.files)
        for k in a.files:
            assert a[k].dtype == b[k].dtype and np.array_equal(a[k], b[k]), k
    for n in ("genomes.tsv", "fold_genus.tsv", "fold_check.tsv", "cover.tsv", "trajectory.tsv"):
        same(os.path.join(B, n), os.path.join(gb, n))
    assert pq.read_table(os.path.join(B, "assignment.parquet")).equals(pq.read_table(os.path.join(gb,
                                                                                                "assignment.parquet")))
    ma, mb = (C.read_json(os.path.join(d, "metrics.json")) for d in (B, gb))
    ma.pop("seconds"), mb.pop("seconds")
    assert ma == mb
    for n in ("clusters.tsv", "greedy_map.tsv", "fragment_clusters.parquet", "mag_credit.tsv", "a1_fragments.parquet"):
        same(os.path.join(sc, n), os.path.join(g, n))
    man = C.read_json(os.path.join(g, "synth", "manifest.json"))
    assert {k: {f: v for f, v in e.items() if f != "calibration"} for k, e in man.items()} == \
        C.read_json(os.path.join(sc, "synth", "manifest.json"))
    assert C.read_json(os.path.join(g, "summary.json"))["counts"] == C.read_json(os.path.join(sc, "summary.json"))["counts"]
    assert C.read_json(os.path.join(sc, "summary.json"))["nohit_rules"]["a1"] == \
        {k: v for k, v in C.read_json(os.path.join(g, "summary.json"))["params"]["nohit_rules"]["a1"].items()
         if k in Q.A1_KEYS}
    # shadow()'s default stays format version 1 (taxfold's run_sample.sh): no route column, no new greedy_map columns
    # or counts, no A1 outputs; its membership files equal the version-2 ones wherever B1 removes nothing (the toy)
    V1 = os.path.join(root, "shadow_v1")
    counts1 = Q.shadow(rd, B, TH, V1)
    s1 = os.path.join(V1, "clusters")
    assert pq.read_schema(os.path.join(s1, "fragment_clusters.parquet")).names == \
        ["fragment", "kind", "length", "cluster", "n_tophits", "best_gid", "best_identity", "status"]
    assert C.read_tsv(os.path.join(s1, "greedy_map.tsv"))[0].keys() == {
        "cluster", "genome_key", "greedy_genome", "refs", "n_contigs", "n_read_pairs", "contigs_tie_decided",
        "fold_outcome", "fold_rank", "fold_targets"}
    assert not any(os.path.exists(os.path.join(s1, n)) for n in Q.NOHIT_FORMAT)
    assert not {"a1", "nohit_route", "nohit_removed_from_genomes"} & set(counts1)
    assert "nohit_rules" not in C.read_json(os.path.join(s1, "summary.json"))
    v2 = C.read_json(os.path.join(g, "summary.json"))["counts"]
    assert counts1 == {k: v for k, v in v2.items() if k not in ("a1", "nohit_route", "nohit_removed_from_genomes")}
    same(os.path.join(s1, "clusters.tsv"), os.path.join(g, "clusters.tsv"))
    t1 = pq.read_table(os.path.join(s1, "fragment_clusters.parquet"))
    assert t1.equals(pq.read_table(os.path.join(g, "fragment_clusters.parquet")).drop(["nohit_route"]))


def test_toy_resume_of_a_moved_run_is_a_no_op(done, monkeypatch):
    """done is a copy of the finished toy at another path (copytree keeps contents and mtimes): every key still
    matches, no body runs, and no record changes."""
    root, rd = done
    gdir = os.path.join(rd, "greedy")
    before = _records(gdir)
    calls = _no_bodies(monkeypatch)
    G.run(rd, threads=2, allow_ungated_recruit=True)
    assert calls == [] and _records(gdir) == before


def test_toy_changed_bin_is_stale_at_targets(done):
    root, rd = done
    gdir = os.path.join(rd, "greedy")
    with open(os.path.join(rd, "final", "bins", f"{TOY_MAG}.fa"), "a") as fh:
        fh.write(f">{TOY_MAG}|c2\nACGTACGTACGT\n")
    with pytest.raises(G.StaleStage, match=r"^targets .*--redo targets"):
        G.run(rd, threads=2, allow_ungated_recruit=True)
    old = {s: C.read_json(G.record_path(gdir, s))["key"] for s in G.SUBSTAGES}
    G.run(rd, threads=2, allow_ungated_recruit=True, redo="targets")
    new = {s: C.read_json(G.record_path(gdir, s))["key"] for s in G.SUBSTAGES}
    assert all(old[s] != new[s] for s in G.SUBSTAGES)            # keys chain
    assert C.read_json(os.path.join(gdir, "stage", "mag_targets.json"))["sequences"] == 3


def test_toy_changed_step8_source_names_hits(done, monkeypatch):
    """A changed step-8 PAF reader (a source stamp of the hits key) names --redo hits, not build."""
    root, rd = done
    real = K.merge_mates

    def merge_mates(*mates):                       # same behaviour, other source
        return real(*mates)
    monkeypatch.setattr(K, "merge_mates", merge_mates)
    with pytest.raises(G.StaleStage, match=r"^hits .*--redo hits"):
        G.run(rd, threads=2, allow_ungated_recruit=True)


def test_toy_lineages_key_only_reachable_genomes(done, monkeypatch):
    root, rd = done
    gdir = os.path.join(rd, "greedy")
    before = _records(gdir)
    calls = _no_bodies(monkeypatch)
    _write_lineages(os.path.join(root, "cache"), {**TOY_LINEAGES, "888.1": ("F8", "G8", "G8 a")})   # unreachable
    G.run(rd, threads=2, allow_ungated_recruit=True)
    assert calls == [] and _records(gdir) == before
    _write_lineages(os.path.join(root, "cache"), {**TOY_LINEAGES, "103.1": ("F1", "G1", "G1 e")})   # reachable
    with pytest.raises(G.StaleStage, match=r"^build .*--redo build"):
        G.run(rd, threads=2, allow_ungated_recruit=True)


def test_toy_lineages_changed_during_the_build_refuse_the_publish(toy, monkeypatch):
    from mag_pipeline import cpg_algos as AL
    root, rd = toy
    real = AL.main
    seen = []

    def main_then_rewrite(argv):
        seen.append(list(argv))
        real(argv)
        _write_lineages(os.path.join(root, "cache"), {**TOY_LINEAGES, "103.1": ("F1", "G1", "G1 e")})
    monkeypatch.setattr(AL, "main", main_then_rewrite)
    with pytest.raises(G.StaleStage, match=r"changed while it ran \(build:lineages;"):
        G.run(rd, threads=2, allow_ungated_recruit=True)
    gdir = os.path.join(rd, "greedy")
    out_root = seen[0][seen[0].index("--out-root") + 1]
    assert os.path.dirname(out_root) == os.path.realpath(gdir) and os.path.basename(out_root).startswith(G.TMP_PREFIX)
    assert seen == [_chain_build_argv(rd, os.path.join(os.path.realpath(gdir), "stage"), out_root)]   # run_chain.sh's
    assert not os.path.exists(os.path.join(gdir, "build")) and not os.path.exists(os.path.join(gdir, "summary.json"))
    assert not [n for n in os.listdir(gdir) if n.startswith(G.TMP_PREFIX)]
    monkeypatch.setattr(AL, "main", real)
    G.run(rd, threads=2, allow_ungated_recruit=True)              # the build reruns under the new lineages
    assert os.path.isfile(os.path.join(gdir, "summary.json"))


def test_no_numpy_hugepages_is_restored(monkeypatch):
    t = G._numpy_hugepage_toggle()
    assert t is not None                                            # this numpy has the switch (2.x)
    before = t(True)
    try:
        with G.no_numpy_hugepages() as state:
            assert state == "off" and t(False) is False             # off inside (t returns the previous value)
        assert t(True) is True                                      # restored
        with pytest.raises(ValueError):
            with G.no_numpy_hugepages():
                raise ValueError("x")
        assert t(True) is True                                      # restored after an error too
    finally:
        t(before)
    monkeypatch.setattr(G, "_numpy_hugepage_toggle", lambda: None)
    with G.no_numpy_hugepages() as state:
        assert state.startswith("unchanged")


def test_toy_build_runs_without_numpy_hugepages(toy, monkeypatch):
    """The build runs with numpy's huge-page madvise off (on FM's fragmented memory it cost R2_C_D2's build 3720 s
    against 475 s, identical outputs) and records it."""
    from mag_pipeline import cpg_algos as AL
    root, rd = toy
    t = G._numpy_hugepage_toggle()
    seen = []
    real = AL.main

    def main(argv):
        prev = t(False)
        t(prev)
        seen.append(prev)
        return real(argv)
    monkeypatch.setattr(AL, "main", main)
    before = t(True)
    try:
        G.run(rd, threads=2, allow_ungated_recruit=True)
        assert seen == [False] and t(True) is True                  # off during the build, restored after
    finally:
        t(before)
    assert C.read_json(G.record_path(os.path.join(rd, "greedy"), "build"))["numpy_hugepages"] == "off"


def test_toy_c0_refuses_before_the_build(toy, monkeypatch):
    from mag_pipeline import cpg_prod as P
    root, rd = toy
    gdir = os.path.join(rd, "greedy")
    failed = dict(pairs_both=10, equal=5, share_equal=0.5, passed=False)
    monkeypatch.setattr(P, "c0_check", lambda *a, **k: dict(failed))
    with pytest.raises(G.C0Refused, match="C0 did not pass"):
        G.run(rd, threads=2, allow_ungated_recruit=True)
    assert C.read_json(G.record_path(gdir, "hits"))["c0"] == failed
    assert not os.path.exists(os.path.join(gdir, "build"))
    real = dict(G.BODIES)                           # a rerun refuses again without redoing hits
    calls = _no_bodies(monkeypatch)
    monkeypatch.setitem(G.BODIES, "build", real["build"])
    with pytest.raises(G.C0Refused):
        G.run(rd, threads=2, allow_ungated_recruit=True)
    assert calls == []


def test_toy_memory_refusal_and_no_guard(toy, monkeypatch):
    root, rd = toy
    gdir = os.path.join(rd, "greedy")
    seen = []

    def refuse(need, **kw):
        seen.append((need, kw["wait_h"]))
        raise G.MemoryRefused("test")
    monkeypatch.setattr(G, "wait_for_memory", refuse)
    with pytest.raises(G.MemoryRefused):
        G.run(rd, threads=2, allow_ungated_recruit=True, wait_mem_h=0.5)
    assert seen == [(G.MEM_FLOOR_GIB, 0.5)]
    assert os.path.isfile(G.record_path(gdir, "hits")) and not os.path.exists(os.path.join(gdir, "build"))
    G.run(rd, threads=2, allow_ungated_recruit=True, mem_guard=False)
    assert C.read_json(G.record_path(gdir, "build"))["memory"] == {"guard": "off (--no-mem-guard)",
                                                                    "need_gib": G.MEM_FLOOR_GIB}


def test_toy_missing_lineages_refuse_before_anything(toy):
    """A missing REFDB lineage table (MAGP_CACHE unset or wrong) is refused before any sub-stage runs (exit 12), not
    after targets, map and hits."""
    root, rd = toy
    os.remove(os.path.join(root, "cache", "refdb", "lineages.tsv"))
    with pytest.raises(G.MissingInput, match="lineages.tsv is missing.*set MAGP_CACHE"):
        G.run(rd, threads=2, allow_ungated_recruit=True)
    assert not os.path.lexists(os.path.join(rd, "greedy"))         # not even the stage's directory


def test_toy_missing_lineages_on_a_finished_run_is_not_stale(done, monkeypatch):
    """... and on a finished run it is the same refusal, never a stale build whose advised --redo build would delete
    the build and its format."""
    root, rd = done
    gdir = os.path.join(rd, "greedy")
    before = _records(gdir)
    os.remove(os.path.join(root, "cache", "refdb", "lineages.tsv"))
    for redo in (None, "targets", "build"):                         # a redo deletes nothing before the check
        with pytest.raises(G.MissingInput):
            G.run(rd, threads=2, allow_ungated_recruit=True, redo=redo)
    assert _records(gdir) == before and os.path.isfile(os.path.join(gdir, "build", "genomes.tsv"))


@pytest.mark.parametrize("what,changed,stale", [
    ("recruit/plan.json", "build:recruit/plan.json", "build"),           # a build input
    ("clusters/work/contigs.paf.gz", "hits:contigs.paf.gz", "hits"),     # a step-8 redo: the hits are of other PAFs
])
def test_toy_inputs_changed_while_the_build_waits_for_memory(toy, monkeypatch, what, changed, stale):
    """A keyed input that changes while the build waits for memory refuses before the build (nothing built or
    published; exit 6); the rerun then names the sub-stage the change makes stale."""
    root, rd = toy
    gdir = os.path.join(rd, "greedy")
    p = os.path.join(rd, what)

    def wait(need, **kw):
        if what.endswith(".gz"):
            st = os.stat(p)
            data = gzip.open(p).read()
            with gzip.GzipFile(p, "wb", mtime=12345) as fh:             # the same content, another file
                fh.write(data)
            os.utime(p, ns=(st.st_atime_ns, st.st_mtime_ns))            # in step 8's write order: the gate passes
        else:
            C.write_json(p, {**C.read_json(p), "edited": True})
        return {"need_gib": need}
    monkeypatch.setattr(G, "wait_for_memory", wait)
    with pytest.raises(G.StaleStage, match=rf"inputs changed while the build waited for memory \({changed}\)"):
        G.run(rd, threads=2, allow_ungated_recruit=True)
    assert not os.path.exists(os.path.join(gdir, "build")) and not os.path.exists(os.path.join(gdir, "summary.json"))
    assert not [n for n in os.listdir(gdir) if n.startswith(G.TMP_PREFIX)]
    monkeypatch.setattr(G, "wait_for_memory", lambda need, **kw: {"need_gib": need})
    if stale == "build":                                            # not recorded: the build runs on the new input
        G.run(rd, threads=2, allow_ungated_recruit=True)
        assert os.path.isfile(os.path.join(gdir, "summary.json"))
    else:
        with pytest.raises(G.StaleStage, match=r"^hits .*--redo hits"):
            G.run(rd, threads=2, allow_ungated_recruit=True)


def test_toy_stamps_are_computed_once_per_run(done, monkeypatch):
    """The source stamps are computed once, at the start of a run (step8_stamps), and reused by every key and by the
    build's input checks."""
    root, rd = done
    calls = []
    real = G.source_stamp

    def counting(*funcs):
        calls.append([f.__name__ for f in funcs])
        return real(*funcs)
    monkeypatch.setattr(G, "source_stamp", counting)
    G.run(rd, threads=2, allow_ungated_recruit=True)
    assert calls == [["_paf_block", "iter_paf_runs", "genome_hits", "merge_mates"], ["tier_of"]]


def test_toy_map_never_reuses_a_paf(toy):
    """A MAG-target PAF left in stage/ without a map record (an interrupted map, then a step-8 redo) is never reused,
    whatever its log says: map-mags runs in a fresh temporary."""
    from mag_pipeline import cpg_prod as P
    root, rd = toy
    G.run(rd, threads=2, allow_ungated_recruit=True, stop_after="targets")
    st = os.path.join(rd, "greedy", "stage")
    for kind, preset, extra in (("contigs", K.CONTIG_PRESET, P.CONTIG_EXTRA), ("reads", K.READ_PRESET, P.READ_EXTRA)):
        with gzip.open(os.path.join(st, f"mags_{kind}.paf.gz"), "wt") as fh:
            fh.write("stale\n")
        with open(os.path.join(st, f"mags_{kind}.paf.gz.log"), "w") as fh:
            fh.write(f"[M::main] CMD: minimap2 -x {preset} {' '.join(extra)} -t 2 x y\n")
    G.run(rd, threads=2, allow_ungated_recruit=True, stop_after="map")
    for kind in ("contigs", "reads"):
        text = gzip.open(os.path.join(st, f"mags_{kind}.paf.gz"), "rt").read()
        assert "stale" not in text and text.count("\n") > 0


# ------------------------------------------------------------------ format version 2: the no-hit rules (cpg_pool)
def test_format_outputs_include_the_a1_files(tmp_path):
    gdir = str(tmp_path / "greedy")
    outs = G.outputs(gdir, "format")
    assert [os.path.basename(p) for p in outs[-3:]] == ["mag_credit.tsv", "a1_fragments.parquet",
                                                        "b1_fragments.parquet"]
    from mag_pipeline import cpg_pool as Q
    assert {os.path.basename(p) for p in outs} >= set(Q.NOHIT_FORMAT)
    for p in outs + [G.record_path(gdir, "format")]:
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "w").close()
    G.remove_from(gdir, "format")
    assert not any(os.path.exists(p) for p in outs + [G.record_path(gdir, "format")])


@pytest.mark.parametrize("const,value,param", [("A1_PAIR_BAR", (0.80, 0.97), ("pair_bar", [0.8, 0.97])),
                                               ("A1_PAIR_BAR", None, ("pair_bar", None)),
                                               ("A1_CONTIG_MIN_IDENTITY", 0.95, ("contig_min_identity", 0.95)),
                                               ("A1_EXCLUDE_GATE_REVERTED", True, ("exclude_gate_reverted", True)),
                                               ("A1_CONTIG_MIN_COLS", 400, ("contig_min_cols", 400)),
                                               ("A1_MOVE_TO_PASSING_MAG", False, ("move_to_passing_mag", False))])
def test_toy_a1_flip_rekeys_format_only(done, monkeypatch, const, value, param):
    """A flip of one A1 constant (cpg_pool) changes the format key only: a finished run is stale at format, naming
    --redo format; the earlier records are untouched; --redo format writes the new bar into the record and outputs."""
    from mag_pipeline import cpg_pool as Q
    root, rd = done
    gdir = os.path.join(rd, "greedy")
    before = _records(gdir)
    monkeypatch.setattr(Q, const, value)
    with pytest.raises(G.StaleStage, match=r"^format .*--redo format"):
        G.run(rd, threads=2, allow_ungated_recruit=True)
    assert _records(gdir) == before
    calls = []
    real = dict(G.BODIES)
    monkeypatch.setattr(G, "BODIES", {s: (lambda s: lambda ctx, spec: (calls.append(s), real[s](ctx, spec))[1])(s)
                                      for s in G.SUBSTAGES})
    G.run(rd, threads=2, allow_ungated_recruit=True, redo="format")
    assert calls == ["format"]
    after = _records(gdir)
    assert all(after[s] == before[s] for s in G.SUBSTAGES if s != "format") and after["format"] != before["format"]
    summ = C.read_json(os.path.join(gdir, "summary.json"))
    assert summ["params"]["nohit_rules"]["a1"][param[0]] == param[1] and summ["counts"]["a1"][param[0]] == param[1]
    mc = C.read_tsv(os.path.join(gdir, "mag_credit.tsv"))[0]
    if param[0] == "pair_bar":
        assert (mc["pair_min_coverage"], mc["pair_min_identity"]) == \
            (("", "") if value is None else (C._cell(value[0]), C._cell(value[1])))
    else:
        assert mc[param[0]] == C._cell(param[1])


def test_toy_format_keys_step6s_statuses(done):
    """spec_format stamps recruit/contig_assignments.tsv (the gate-reverted exclusion's input) and
    final/refine_summary.tsv (A1's QC gate's input) always; its params carry the routes and the A1 bar."""
    from mag_pipeline import cpg_pool as Q
    root, rd = done
    ctx = {"run_dir": rd, "gdir": os.path.join(rd, "greedy")}
    sp = G.spec_format(ctx, None)
    table = os.path.join(rd, "recruit", "contig_assignments.tsv")
    qc_table = os.path.join(rd, "final", "refine_summary.tsv")
    assert sp["inputs"] == {"recruit/contig_assignments.tsv": G.stamp(table),
                            "final/refine_summary.tsv": G.stamp(qc_table)}
    assert G.stamp(table)["sha256"] and G.stamp(qc_table)["sha256"]
    nr = sp["params"]["nohit_rules"]
    assert nr["routes"] == list(Q.ROUTES) and nr["skip_routes"] == ["a1_credited"] and nr["route_column"] == "nohit_route"
    assert {k: nr["a1"][k] for k in Q.a1_params()} == Q.a1_params()
    assert nr["a1"]["gate_status_input"]["table"] == "recruit/contig_assignments.tsv"
    json.dumps(sp)                                                       # the record is JSON
    os.remove(table)
    assert G.spec_format(ctx, None)["inputs"] == {"recruit/contig_assignments.tsv": None,
                                                  "final/refine_summary.tsv": G.stamp(qc_table)}


def test_toy_format_refuses_without_the_build_hits(done):
    """body_format refuses, before it writes anything, when stage/hits.npz is gone (through run() the hits sub-stage
    would remake it first: a missing output reruns that sub-stage)."""
    root, rd = done
    gdir = os.path.join(rd, "greedy")
    os.remove(os.path.join(gdir, "stage", "hits.npz"))
    ctx = {"run_dir": rd, "gdir": gdir}
    with pytest.raises(FileNotFoundError, match="hits.npz is missing"):
        G.body_format(ctx, G.spec_format(ctx, None))
    assert not [n for n in os.listdir(gdir) if n.startswith(G.TMP_PREFIX)]


def _landing2_gate():
    import importlib.util
    path = os.path.join(os.path.dirname(G.__file__), "analysis", "greedy_stage", "landing2_gate.py")
    spec = importlib.util.spec_from_file_location("landing2_gate", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _toy_fake_qc(monkeypatch):
    """CheckM2 and GUNC fakes for any genome names (the toy's genomes are not test_cluster_pool's)."""
    def fake_checkm2(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        _tsv(os.path.join(out, "out", "quality_report.tsv"),
             [dict(Name=n, Completeness_General="60.0", Completeness_Specific="55.0",
                   Completeness_Model_Used="Gradient Boost (General Model)", Contamination="2.0") for n in names],
             ["Name", "Completeness_General", "Completeness_Specific", "Completeness_Model_Used", "Contamination"])
        C.write_json(os.path.join(out, Q.CHECKM2_RECIPE_FILE), {"recipe": Q.CHECKM2_RECIPE})

    def fake_gunc(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        _tsv(os.path.join(out, "GUNC.progenomes_2.1.maxCSS_level.tsv"),
             [{"genome": n, "pass.GUNC": "True", "clade_separation_score": "0.1", "contamination_portion": "0",
               "reference_representation_score": "0.9", "taxonomic_level": "kingdom"} for n in names],
             ["genome", "pass.GUNC", "clade_separation_score", "contamination_portion",
              "reference_representation_score", "taxonomic_level"])

    monkeypatch.setattr(Q, "run_checkm2", fake_checkm2)
    monkeypatch.setattr(Q, "run_gunc", fake_gunc)


def test_toy_landing2_gate(done, monkeypatch, tmp_path):
    """analysis/greedy_stage/landing2_gate.py (import-free recount of A1 and B1) passes on the toy's greedy format,
    cluster-pool and clearinghouse export (the toy reaches neither rule: its counts are zeros, recounted the same);
    a tampered count fails (exit 3, the check named); a missing input is exit 2. Read-only on the run."""
    root, rd = done
    gate = _landing2_gate()
    out = str(tmp_path / "gate.json")
    assert gate.main(["--run-dir", rd, "--out", out]) == 0
    res = C.read_json(out)
    assert res["ok"] and res["checks"]["pool"] == {"ok": True, "absent": "no pool/cluster_qc.tsv"}
    assert res["checks"]["export"] == {"ok": True, "absent": "no clearinghouse/export.json"}
    summ = C.read_json(os.path.join(rd, "greedy", "summary.json"))
    assert {k: summ["counts"]["a1"][k] for k in res["evidence"]["recount"] if k in summ["counts"]["a1"]} == \
        {k: v for k, v in res["evidence"]["recount"].items() if k in summ["counts"]["a1"]}
    _toy_fake_qc(monkeypatch)
    _tsv(os.path.join(rd, "final", "refine_summary.tsv"),        # step 9's table for the toy's one MAG (KEEP)
         [dict(mag=TOY_MAG, status="CONVERGED", keep_final="1", hq_final="0", checkm2_completeness_final="70",
               checkm2_contamination_final="2", gunc_pass_final="1")],
         ["mag", "status", "keep_final", "hq_final", "checkm2_completeness_final", "checkm2_contamination_final",
          "gunc_pass_final"])
    C.write_json(os.path.join(rd, "final", "manifest.json"), {"_meta": {}, TOY_MAG: {"genomes": ["101.1"]}})
    CP.run(rd, threads=1, clusters_subdir="greedy")
    CH.export(rd, clusters_subdir="greedy")
    before = {os.path.join(d, f): os.path.getmtime(os.path.join(d, f))
              for d, _, fs in os.walk(rd) for f in fs}
    assert gate.main(["--run-dir", rd, "--out", out]) == 0
    res = C.read_json(out)
    assert res["ok"] and not res["failed"]
    assert {"pool.join_keys", "pool.join_fields", "pool.manifest_greedy_key", "pool.labels_greedy_key",
            "export.version", "export.queries_gone_eq_a1_contigs", "export.contig_counts",
            "export.read_pair_counts", "export.read_pairs_eq_nohit_minus_credited"} <= set(res["checks"])
    assert {os.path.join(d, f): os.path.getmtime(os.path.join(d, f)) for d, _, fs in os.walk(rd) for f in fs} == before
    # the gate recounts under the bar the format recorded (summary.json params.nohit_rules.a1), not one of its own: a
    # run formatted after an a1_bar.py flip passes with that bar (the toy's counts are zeros under any bar)
    sp = os.path.join(rd, "greedy", "summary.json")
    flipped = json.loads(json.dumps(summ))
    new_bar = dict(contig_min_cols=700, contig_min_identity=0.95, exclude_gate_reverted=True, pair_bar=[0.8, 0.97],
                   require_mag_qc=True, move_to_passing_mag=True)
    for rec in (flipped["params"]["nohit_rules"]["a1"], flipped["counts"]["a1"]):
        rec.update(new_bar)
    C.write_json(sp, flipped)
    assert gate.main(["--run-dir", rd, "--out", out]) == 0
    assert C.read_json(out)["evidence"]["a1_bar"] == new_bar
    flipped["counts"]["a1"]["pair_bar"] = [0.8, 0.96]                   # counts naming another bar than params: fails
    C.write_json(sp, flipped)
    assert gate.main(["--run-dir", rd, "--out", out]) == 3
    assert C.read_json(out)["failed"] == ["versions.a1_bar_recorded"]
    C.write_json(sp, summ)
    # tampered: the summary's A1 count, then the build version; a missing input
    summ["counts"]["a1"]["contigs_credited"] += 1
    C.write_json(sp, summ)
    assert gate.main(["--run-dir", rd, "--out", out]) == 3
    assert C.read_json(out)["failed"] == ["format.a1_counts"]
    bp = os.path.join(rd, "greedy", "build", "build.json")
    C.write_json(bp, dict(C.read_json(bp), version=1))
    assert gate.main(["--run-dir", rd, "--out", out]) == 3
    assert C.read_json(out)["failed"] == ["format.a1_counts", "versions"]
    os.remove(os.path.join(rd, "greedy", "mag_credit.tsv"))
    assert gate.main(["--run-dir", rd]) == 2


def test_landing2_gate_control_profile(tmp_path):
    """Plan G2's control: the run's GTDB-only profile equals the chain's without column 1 (Sample_file, each run's own
    path) and in any row order when no pair was credited (a check); with credited pairs only the share shift is
    reported; a missing profile is 'absent'."""
    gate = _landing2_gate()
    head = "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tContig_name\n"

    def prof(path, sample, rows):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            fh.write(head + "".join(f"{sample}\t{g}\t1.0\t{ab}\t97.0\tc\n" for g, ab in rows))
    run = tmp_path / "run"
    mine = str(run / "clearinghouse" / "reads" / "profile_gtdb_r232.tsv")
    chain = str(tmp_path / "shadow" / "profile_gtdb_r232.tsv")
    prof(mine, "/runs/S/clearinghouse/reads/nohit_1.fa.gz", [("g1", 2.5), ("g2", 1.25)])
    prof(chain, "/shadows/S/shadow/clearinghouse/reads/nohit_1.fa.gz", [("g2", 1.25), ("g1", 2.5)])
    G_ = gate.Gate()
    gate.check_control_profile(G_, str(run), chain, 0)
    assert G_.checks["control_profile.equal_without_sample_file"]["ok"]
    ev = G_.evidence["control_profile"]
    assert ev["rows_equal"] and not ev["row_order_equal"] and ev["share_shift_pct"] == 0.0
    assert open(mine).read() != open(chain).read()                     # the raw files differ (Sample_file, order)
    prof(mine, "/runs/S/x", [("g1", 2.4), ("g2", 1.25)])
    G_ = gate.Gate()
    gate.check_control_profile(G_, str(run), chain, 0)
    assert not G_.checks["control_profile.equal_without_sample_file"]["ok"]
    G_ = gate.Gate()
    gate.check_control_profile(G_, str(run), chain, 12)                  # credited pairs: evidence only
    assert G_.checks == {} and G_.evidence["control_profile"]["share_shift_pct"] == -0.1
    G_ = gate.Gate()
    gate.check_control_profile(G_, str(run), str(tmp_path / "missing.tsv"), 0)
    assert G_.checks["control_profile"]["absent"].startswith("the control profile is missing: ")


def _sha(b):
    return hashlib.sha256(b).hexdigest()


def _table(p):
    t = pq.read_table(p)
    return _sha(json.dumps({c: t.column(c).to_pylist() for c in t.column_names}, default=str).encode())


def _npz(p):
    with np.load(p, allow_pickle=False) as z:
        return {k: _sha(np.ascontiguousarray(z[k]).tobytes()) for k in sorted(z.files)}


def _digests(gdir):
    """Content digests of every sub-stage's outputs: parquet as table content (the writer's version is in the
    file), the PAFs decompressed, metrics.json without 'seconds', the summary's counts; the hits sub-stage's C0, rows
    and vocabulary as recorded in hits.json (the gate the build reads)."""
    def f(p):
        return _sha(open(p, "rb").read())
    st, b = os.path.join(gdir, "stage"), os.path.join(gdir, "build")
    met = C.read_json(os.path.join(b, "metrics.json"))
    met.pop("seconds")
    hj = C.read_json(G.record_path(gdir, "hits"))
    return {"targets": {n: f(os.path.join(st, n)) for n in ("mag_targets.fa", "mag_targets.json")},
            "map": {n: _sha(gzip.open(os.path.join(st, n)).read()) for n in ("mags_contigs.paf.gz",
                                                                             "mags_reads.paf.gz")},
            "hits": {**_npz(os.path.join(st, "hits.npz")),
                     "hits.json": _sha(json.dumps({k: hj[k] for k in ("c0", "hit_rows", "vocab")},
                                                  sort_keys=True).encode())},
            "build": {**{n: f(os.path.join(b, n)) for n in ("genomes.tsv", "cover.tsv", "fold_genus.tsv",
                                                             "fold_check.tsv", "trajectory.tsv")},
                      "assignment.parquet": _table(os.path.join(b, "assignment.parquet")),
                      "metrics.json": _sha(json.dumps(met, sort_keys=True).encode())},
            "format": {**{n: f(os.path.join(gdir, n)) for n in ("clusters.tsv", "greedy_map.tsv",
                                                                 "synth/manifest.json", "mag_credit.tsv")},
                       "fragment_clusters.parquet": _table(os.path.join(gdir, "fragment_clusters.parquet")),
                       "a1_fragments.parquet": _table(os.path.join(gdir, "a1_fragments.parquet")),
                       "b1_fragments.parquet": _table(os.path.join(gdir, "b1_fragments.parquet")),
                       "counts": _sha(json.dumps(C.read_json(os.path.join(gdir, "summary.json"))["counts"],
                                                 sort_keys=True).encode())}}


def _input_digests(root):
    """Content digests of the toy's inputs, by the sub-stage that first reads them (gzip decompressed, parquet and
    npz by content): a change here is the toy's (numpy's streams, the simulator, step 8, its A1 bar TOY_A1, read while
    _toy_env's patch is on), not the stage's."""
    rd = os.path.join(root, "run")
    w8 = os.path.join(rd, "clusters", "work")

    def f(p):
        return _sha(open(p, "rb").read())
    bins = os.path.join(rd, "final", "bins")
    refs = os.path.join(rd, "recruit", "db", "inputs", "refs")
    return {"targets": {"final/selection.json": f(os.path.join(rd, "final", "selection.json")),
                        **{f"final/bins/{n}": f(os.path.join(bins, n)) for n in sorted(os.listdir(bins))},
                        **{f"refs/{n}": f(os.path.join(refs, n)) for n in sorted(os.listdir(refs))}},
            "map": {"queries_contigs.fa": f(os.path.join(w8, "queries_contigs.fa")),
                    "queries_reads.fa.gz": _sha(gzip.open(os.path.join(w8, "queries_reads.fa.gz")).read())},
            "hits": {n: _sha(gzip.open(os.path.join(w8, n)).read()) for n in ("contigs.paf.gz", "reads.paf.gz")},
            "build": {**{f"pool.npz:{k}": v for k, v in _npz(os.path.join(w8, "pool.npz")).items()},
                      **{f"tophits.npz:{k}": v for k, v in _npz(os.path.join(w8, "tophits.npz")).items()},
                      "recruit/plan.json": f(os.path.join(rd, "recruit", "plan.json")),
                      "read_assignments.parquet": _table(os.path.join(rd, "recruit", "read_assignments.parquet")),
                      "lineages.tsv": f(os.path.join(root, "cache", "refdb", "lineages.tsv"))},
            "format": {"run.json:sample": _sha(json.dumps(C.read_json(os.path.join(rd, "run.json"))["sample"]).encode()),
                       # the toy's A1 bar (TOY_A1, keyed by value): a change of it is the toy's, not a missed bump
                       "a1_bar": _sha(json.dumps(CPG.a1_params(), sort_keys=True).encode()),
                       # step 9's keep_final, A1's QC gate's input (format version 3)
                       "final/refine_summary.tsv": f(os.path.join(rd, "final", "refine_summary.tsv"))}}


# the code on each sub-stage's production path: taxfold's modules whole (every helper counts, also those the toy cannot
# reach: censoring at -N 1000, ties), the stage's own spec and body functions by source
_CODE_MODULES = {"targets": ("cpg_prod",), "map": ("cpg_prod",), "hits": ("cpg_prod", "cpg_assign"),
                 "build": ("cpg_prod", "cpg_assign", "cpg_algos", "taxfold"), "format": ("cpg_pool",)}
_CODE_FUNCS = {"targets": ("spec_targets", "body_targets", "_require_lineages"),
               "map": ("spec_map", "body_map"),
               "hits": ("spec_hits", "body_hits", "c0_of"),
               "build": ("spec_build", "body_build", "build_argv", "_build_lineages", "_reachable_gids",
                         "lineage_digest", "need_gib", "nfrag"),
               "format": ("spec_format", "body_format")}


def _code_digests():
    return {sub: {**{f"{m}.py": C.sha256_file(os.path.join(C.PKG, f"{m}.py")) for m in _CODE_MODULES[sub]},
                  **{f"greedy.{fn}": G.source_stamp(getattr(G, fn)) for fn in _CODE_FUNCS[sub]}}
            for sub in G.SUBSTAGES}


def _changed(got, gold):
    return sorted(k for k in set(got) | set(gold) if got.get(k) != gold.get(k))


REGEN = "regenerate the golden file (GREEDY_GOLDEN_WRITE=1)"
MINIMAP2_FREE = ("targets",)        # sub-stages whose outputs do not depend on minimap2 (cpg_prod.cmd_targets)


def _golden_verdict(got, inputs, code, gold, versions, mm2):
    """What the golden test says, by weight (test_toy_golden_digests). Walks SUBSTAGES comparing the toy's inputs and
    outputs with the golden file's, and stops at the first sub-stage it cannot judge or whose outputs changed. Returns
    a dict:
    must_bump [(sub, changed outputs, changed code)]: the sub-stage whose outputs changed under its golden version
        while its inputs and every earlier sub-stage's inputs and outputs did not: a missed bump, whatever else
        changed (another sub-stage's bump does not excuse it);
    judged [sub]: the sub-stages whose outputs were compared (equal, except a last one that changed);
    stop {'at', 'why'} or None: where the walk stopped: 'toy inputs' (the toy's inputs changed: numpy's streams, the
        simulator, step 8; not the stage's), 'minimap2' (another minimap2: only MINIMAP2_FREE sub-stages are
        compared), 'bumped' (a bumped sub-stage changed: the later ones follow through the chained keys) or 'must bump';
    advisory [(sub, changed code, judged)]: code on a sub-stage's path changed under its golden version, its outputs
        unchanged (judged True: the toy may not reach the edited branch) or not judged;
    unattributed [sub]: advisory sub-stages not judged because the toy's inputs changed or minimap2 differs: a missed
        bump there cannot be told from the toy's change, so the golden file is not rewritten over them (unless forced);
    bumped [sub]: versions changed since the golden file;
    toy_inputs (sub, changed inputs) or None."""
    bumped = [sub for sub in G.SUBSTAGES if gold["versions"][sub] != versions[sub]]
    must, judged, stop, toy_inputs = [], [], None, None
    for sub in G.SUBSTAGES:
        if inputs[sub] != gold["inputs"][sub]:
            toy_inputs = (sub, _changed(inputs[sub], gold["inputs"][sub]))
            stop = {"at": sub, "why": "toy inputs"}
            break
        if gold["minimap2"] != mm2 and sub not in MINIMAP2_FREE:
            stop = {"at": sub, "why": "minimap2"}
            break
        judged.append(sub)
        if got[sub] != gold["digests"][sub]:
            if sub in bumped:
                stop = {"at": sub, "why": "bumped"}
            else:
                must.append((sub, _changed(got[sub], gold["digests"][sub]), _changed(code[sub], gold["code"][sub])))
                stop = {"at": sub, "why": "must bump"}
            break
    done = {m[0] for m in must}
    advisory = [(sub, _changed(code[sub], gold["code"][sub]), sub in judged) for sub in G.SUBSTAGES
                if sub not in bumped and sub not in done and code[sub] != gold["code"][sub]]
    unattributed = [sub for sub, _, j in advisory if not j and stop and stop["why"] in ("toy inputs", "minimap2")]
    return {"must_bump": must, "judged": judged, "stop": stop, "advisory": advisory, "unattributed": unattributed,
            "bumped": bumped, "toy_inputs": toy_inputs}


def _golden_message(v, versions):
    """The failure text of a verdict (None: nothing to say), mandatory bumps first."""
    out = []
    for sub, outs, code in v["must_bump"]:
        out.append(f"{sub}'s outputs changed ({', '.join(outs)}) under version {versions[sub]}, its inputs and every "
                   "earlier sub-stage's unchanged" + (f" (its code changed: {', '.join(code)})" if code else "")
                   + f": bump VERSIONS['{sub}'] (finished runs keep the old {sub} as done otherwise), then {REGEN}")
    for sub, code, judged in v["advisory"]:
        st = v["stop"]
        state = ("its toy outputs are unchanged (the toy may not reach the edited branch)" if judged else
                 f"its toy outputs were not judged (the walk stopped at {st['at']}: {st['why']})")
        out.append(f"code on {sub}'s path changed under version {versions[sub]} ({', '.join(code)}) and {state}: bump "
                   f"VERSIONS['{sub}'] if its output can change; then {REGEN}")
    if v["bumped"]:
        out.append(f"VERSIONS changed for {', '.join(v['bumped'])} since the golden file: {REGEN}")
    if v["toy_inputs"]:
        sub, c = v["toy_inputs"]
        out.append(f"the toy's inputs for {sub} changed ({', '.join(c)}): the toy, not the stage; no bump for that: "
                   f"{REGEN} (outputs from {sub} on are not judged)")
    return " | ".join(out) or None


def _golden_write_refusal(v, same_minimap2, force):
    """Why GREEDY_GOLDEN_WRITE may not rewrite the golden file (None: it may). A missed bump always refuses. Without
    force (GREEDY_GOLDEN_WRITE=force): another minimap2 refuses (the file would move off the reference machine's
    minimap2, whose digests would then go unchecked there), and so does a code change on a sub-stage whose outputs the
    toy's own change kept from being judged (regenerate in two steps: the toy's change first, then the stage's edit)."""
    if v and v["must_bump"]:
        return "a missed bump: " + _golden_message({**v, "advisory": [], "bumped": [], "toy_inputs": None}, {
            sub: "(unchanged)" for sub in G.SUBSTAGES})
    if force or v is None:
        return None
    if not same_minimap2:
        return ("the golden file was made with another minimap2: rewriting it here moves its digests off the reference "
                "machine's minimap2 (GREEDY_GOLDEN_WRITE=force to do so)")
    if v["unattributed"]:
        return (f"code changed on {', '.join(v['unattributed'])}, whose outputs the toy's own change kept from being "
                "judged: regenerate in two steps, the toy's change first (without the stage's edit), then the edit "
                "(GREEDY_GOLDEN_WRITE=force to write anyway)")
    return None


def test_toy_golden_digests(done):
    """A missed VERSIONS bump: the toy's outputs are digested and compared with tests/greedy_golden.json
    (_golden_verdict). A sub-stage whose outputs changed under its version, its inputs and the earlier sub-stages'
    unchanged, fails with a mandatory bump; code on a sub-stage's path that changed under its version (also in
    branches the toy never reaches) fails with an advisory bump that says whether its outputs were judged; bumped
    versions and changed toy inputs ask for new digests. Under another minimap2 the versions, the code and the
    targets digests (which do not depend on minimap2) are still checked; the other digests are not. GREEDY_GOLDEN_WRITE
    =1 regenerates (refusals: _golden_write_refusal); =force overrides all but a missed bump."""
    root, rd = done
    mm2 = C.tool_version(C.MINIMAP2, "--version")
    code, inputs = _code_digests(), _input_digests(root)
    got = _digests(os.path.join(rd, "greedy"))
    gold = json.load(open(GOLDEN)) if os.path.exists(GOLDEN) else None
    same = gold is not None and gold["minimap2"] == mm2
    v = _golden_verdict(got, inputs, code, gold, G.VERSIONS, mm2) if gold else None
    write = os.environ.get("GREEDY_GOLDEN_WRITE", "")
    if write in ("1", "force"):
        why = _golden_write_refusal(v, same, write == "force")
        if why:
            pytest.fail(f"refusing to write {GOLDEN}: {why}")
        C.write_json(GOLDEN, {"made": C.now_ct(), "versions": dict(G.VERSIONS), "minimap2": mm2, "code": code,
                              "inputs": inputs, "digests": got})
        pytest.skip(f"wrote {GOLDEN}")
    if gold is None:
        pytest.fail(f"{GOLDEN} is missing: {REGEN}")
    msg = _golden_message(v, G.VERSIONS)
    if msg:
        pytest.fail(msg)
    if not same:
        pytest.skip(f"versions, code and the targets digests checked; the other digests were made with minimap2 "
                    f"{gold['minimap2']}, this one is {mm2}")


def _gv_case():
    """A synthetic golden file and an identical checkout (the verdict's tests)."""
    def d(tag):
        return {sub: {f"{sub}.x": f"{tag}-{sub}"} for sub in G.SUBSTAGES}
    gold = {"minimap2": "mm", "versions": {sub: 1 for sub in G.SUBSTAGES}, "code": d("c"), "inputs": d("i"),
            "digests": d("o")}
    now = {"got": d("o"), "inputs": d("i"), "code": d("c"), "versions": {sub: 1 for sub in G.SUBSTAGES}}
    return gold, now


def _gv(gold, now, mm2="mm"):
    return _golden_verdict(now["got"], now["inputs"], now["code"], gold, now["versions"], mm2)


def test_golden_verdict_a_bump_elsewhere_does_not_excuse_a_missed_one():
    """hits' outputs changed with build bumped (the review's case): hits must bump, build's bump only asks to
    regenerate, and the walk stops at hits; the write refuses."""
    gold, now = _gv_case()
    v = _gv(gold, now)
    assert v == {"must_bump": [], "judged": list(G.SUBSTAGES), "stop": None, "advisory": [], "unattributed": [],
                 "bumped": [], "toy_inputs": None}
    assert _golden_message(v, now["versions"]) is None and _golden_write_refusal(v, True, False) is None
    now["got"]["hits"] = {"hits.x": "new"}
    now["got"]["build"] = {"build.x": "new"}
    now["versions"]["build"] = 2
    v = _gv(gold, now)
    assert v["must_bump"] == [("hits", ["hits.x"], [])] and v["bumped"] == ["build"]
    assert v["judged"] == ["targets", "map", "hits"] and v["stop"] == {"at": "hits", "why": "must bump"}
    msg = _golden_message(v, now["versions"])
    assert msg.startswith("hits's outputs changed (hits.x) under version 1") and "bump VERSIONS['hits']" in msg
    for force in (False, True):
        assert _golden_write_refusal(v, True, force).startswith("a missed bump: hits's outputs changed")


def test_golden_verdict_changed_code_and_changed_outputs_is_a_mandatory_bump():
    """An edit that changes the toy's build outputs is a mandatory bump, not an advisory; an edit whose outputs were
    judged unchanged is advisory and says so; a bumped sub-stage's code is not flagged."""
    gold, now = _gv_case()
    now["code"]["build"] = {"build.x": "edited"}
    now["got"]["build"] = {"build.x": "new"}
    v = _gv(gold, now)
    assert v["must_bump"] == [("build", ["build.x"], ["build.x"])] and v["advisory"] == []
    now["got"]["build"] = dict(gold["digests"]["build"])
    now["code"]["hits"] = {"hits.x": "edited"}
    v = _gv(gold, now)
    assert v["must_bump"] == [] and v["advisory"] == [("hits", ["hits.x"], True), ("build", ["build.x"], True)]
    msg = _golden_message(v, now["versions"])
    assert "code on hits's path changed under version 1 (hits.x) and its toy outputs are unchanged" in msg
    assert _golden_write_refusal(v, True, False) is None                        # judged: a refactor may regenerate
    now["versions"]["build"] = 2
    assert _gv(gold, now)["advisory"] == [("hits", ["hits.x"], True)]


def test_golden_verdict_a_bumped_sub_stage_carries_the_later_ones():
    """hits bumped and changed: build's changed outputs follow through the chained keys (no bump asked), and build's
    code change is advisory, 'not judged', without refusing the write."""
    gold, now = _gv_case()
    now["versions"]["hits"] = 2
    now["got"]["hits"] = {"hits.x": "new"}
    now["got"]["build"] = {"build.x": "new"}
    now["code"]["build"] = {"build.x": "edited"}
    v = _gv(gold, now)
    assert v["must_bump"] == [] and v["bumped"] == ["hits"] and v["judged"] == ["targets", "map", "hits"]
    assert v["stop"] == {"at": "hits", "why": "bumped"} and v["advisory"] == [("build", ["build.x"], False)]
    assert "its toy outputs were not judged (the walk stopped at hits: bumped)" in _golden_message(v, now["versions"])
    assert v["unattributed"] == [] and _golden_write_refusal(v, True, False) is None


def test_golden_verdict_toy_inputs_stop_the_walk_and_hold_the_write():
    """Changed toy inputs for map: targets is still judged; build's code change (its outputs changed too) is not
    attributable, so its advisory says 'not judged' and the write refuses unless forced (two-step regeneration)."""
    gold, now = _gv_case()
    now["inputs"]["map"] = {"map.x": "new toy"}
    now["got"]["build"] = {"build.x": "new"}
    now["code"]["build"] = {"build.x": "edited"}
    v = _gv(gold, now)
    assert v["must_bump"] == [] and v["toy_inputs"] == ("map", ["map.x"]) and v["judged"] == ["targets"]
    assert v["stop"] == {"at": "map", "why": "toy inputs"} and v["unattributed"] == ["build"]
    msg = _golden_message(v, now["versions"])
    assert "its toy outputs were not judged (the walk stopped at map: toy inputs)" in msg and "unchanged" not in msg
    assert "regenerate in two steps" in _golden_write_refusal(v, True, False)
    assert _golden_write_refusal(v, True, True) is None
    now["got"]["targets"] = {"targets.x": "new"}                                 # earlier sub-stages are still judged
    assert _gv(gold, now)["must_bump"] == [("targets", ["targets.x"], [])]


def test_golden_verdict_another_minimap2_judges_targets_and_holds_the_write():
    """Another minimap2: versions, code and targets are still checked (targets' outputs do not depend on minimap2: a
    missed targets bump is mandatory), the rest is not judged; the write refuses unless forced."""
    gold, now = _gv_case()
    now["got"] = {sub: {f"{sub}.x": "other minimap2"} if sub not in MINIMAP2_FREE else now["got"][sub]
                  for sub in G.SUBSTAGES}
    v = _gv(gold, now, mm2="other")
    assert v["judged"] == ["targets"] and v["stop"] == {"at": "map", "why": "minimap2"} and v["must_bump"] == []
    assert _golden_message(v, now["versions"]) is None                         # then the test skips
    assert "another minimap2" in _golden_write_refusal(v, False, False) and _golden_write_refusal(v, False, True) is None
    now["code"]["build"] = {"build.x": "edited"}
    v = _gv(gold, now, mm2="other")
    assert v["advisory"] == [("build", ["build.x"], False)] and v["unattributed"] == ["build"]
    assert "the walk stopped at map: minimap2" in _golden_message(v, now["versions"])
    now["got"]["targets"] = {"targets.x": "new"}
    v = _gv(gold, now, mm2="other")
    assert v["must_bump"] == [("targets", ["targets.x"], [])]
    assert _golden_write_refusal(v, False, True).startswith("a missed bump")
    now["versions"]["targets"] = 2
    assert "VERSIONS changed for targets" in _golden_message(_gv(gold, now, mm2="other"), now["versions"])


def test_golden_test_without_a_golden_file_names_it(done, monkeypatch, tmp_path):
    monkeypatch.setattr(sys.modules[__name__], "GOLDEN", str(tmp_path / "missing.json"))
    monkeypatch.delenv("GREEDY_GOLDEN_WRITE", raising=False)
    with pytest.raises(pytest.fail.Exception, match=r"missing\.json is missing: regenerate the golden file"):
        test_toy_golden_digests(done)
