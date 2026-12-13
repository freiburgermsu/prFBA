"""analysis/step78_launch/lane.sh: the full-disk guard and retry (2026-12-13), run against a sandbox.

The sandbox package holds run dirs with recruit/ and a stub s78_one.sh whose behaviour per sample and attempt is
scripted in <pkg>/script/<S>: one line per attempt, "<rc> <where>" with where in
  ok      (prints "verify: ok" as its last .out line),
  err     ("OSError: [Errno 28] No space left on device" on stderr),
  log     (the same line appended to the run's logs/fragments.log),
  other   (a failure that is not a full disk).
The stub counts its calls in <pkg>/calls/<S>.
"""
import os
import shutil
import subprocess

import pytest

LANE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "analysis", "step78_launch", "lane.sh")

STUB = r"""#!/usr/bin/env bash
S=$1
PKG=$(cd "$(dirname "$0")/../.." && pwd)
R=$PKG/runs/salterns_all/$S.combined_031
n=$(( $(cat "$PKG/calls/$S" 2>/dev/null || echo 0) + 1 )); echo $n > "$PKG/calls/$S"
line=$(sed -n "${n}p" "$PKG/script/$S"); rc=${line%% *}; where=${line#* }
mkdir -p "$R/logs"
case "$where" in
  ok) echo "[x] verify: ok";;
  err) echo "OSError: [Errno 28] No space left on device" >&2;;
  log) echo "[magp] genome 1.1: OSError: [Errno 28] No space left on device" >> "$R/logs/fragments.log";;
  other) echo "ValueError: something else" >&2;;
esac
exit "$rc"
"""


@pytest.fixture
def sandbox(tmp_path):
    pkg = tmp_path / "pkg"
    (pkg / "analysis" / "step78_launch").mkdir(parents=True)
    (pkg / "script").mkdir()
    (pkg / "calls").mkdir()
    stub = pkg / "analysis" / "step78_launch" / "s78_one.sh"
    stub.write_text(STUB)
    stub.chmod(0o755)
    shutil.copy(LANE, pkg / "analysis" / "step78_launch" / "lane.sh")
    out, hot = tmp_path / "out", tmp_path / "hot"

    def run(scripts, *, env=None, old_logs=None, fake_df=None):
        for s, lines in scripts.items():
            (pkg / "runs" / "salterns_all" / f"{s}.combined_031" / "recruit").mkdir(parents=True, exist_ok=True)
            (pkg / "script" / s).write_text("".join(f"{x}\n" for x in lines))
        for s, text in (old_logs or {}).items():
            logs = pkg / "runs" / "salterns_all" / f"{s}.combined_031" / "logs"
            logs.mkdir(parents=True, exist_ok=True)
            (logs / "fragments.log").write_text(text)
        lst = tmp_path / "list.txt"
        lst.write_text("".join(f"{s}\n" for s in scripts))
        e = dict(os.environ, MAGP_LANE_PKG=str(pkg), MAGP_LANE_OUTD=str(out), MAGP_LANE_HOT=str(hot),
                 MIN_HOT_GB="0", ROOT_MIN_GB="0")
        e.update(env or {})
        if fake_df is not None:                     # a df that prints fake_df and exits 0, or fails when None-like ""
            b = tmp_path / "bin"
            b.mkdir(exist_ok=True)
            (b / "df").write_text(f"#!/bin/sh\n{fake_df}\n")
            (b / "df").chmod(0o755)
            e["PATH"] = f"{b}:{e['PATH']}"
        p = subprocess.run(["bash", str(pkg / "analysis" / "step78_launch" / "lane.sh"), "TAG", str(lst), "4"],
                           env=e, capture_output=True, text=True, timeout=60)
        status = (out / "lane.status").read_text().splitlines() if (out / "lane.status").exists() else []
        calls = {s: int((pkg / "calls" / s).read_text()) if (pkg / "calls" / s).exists() else 0 for s in scripts}
        return p, status, calls

    run.out = out
    return run


def _body(lines):
    return [ln.split("] ", 1)[1] for ln in lines]


def test_full_disk_in_err_is_retried_then_lane_goes_on(sandbox):
    p, status, calls = sandbox({"A": ["3 err", "0 ok"], "B": ["0 ok"]})
    assert p.returncode == 0, p.stderr
    assert calls == {"A": 2, "B": 1}
    body = _body(status)
    assert body[0].startswith("A: start") and body[1] == "A: rc=3 "
    assert body[2].startswith("lane: A hit a full disk (No space left on device); run again (1 of 3)")
    assert body[3].startswith("A: start") and body[4] == "A: rc=0 [x] verify: ok"
    assert body[5].startswith("B: start") and body[6] == "B: rc=0 [x] verify: ok" and body[7] == "lane done"
    # the failed attempt's output is kept; the last attempt's is the run's .out/.err
    assert "No space left" in (sandbox.out / "A.enospc1.err").read_text()
    assert (sandbox.out / "A.err").read_text() == ""
    assert not list(sandbox.out.glob(".lane_logsizes.*"))


def test_full_disk_logged_by_a_stage_is_retried(sandbox):
    p, status, calls = sandbox({"A": ["3 log", "0 ok"]})
    assert calls == {"A": 2}
    assert _body(status)[-2] == "A: rc=0 [x] verify: ok"


def test_full_disk_in_an_earlier_attempts_log_is_not_retried(sandbox):
    # the log already holds a full-disk line from before this attempt; this attempt fails for another reason
    p, status, calls = sandbox({"A": ["3 other", "0 ok"], "B": ["0 ok"]},
                               old_logs={"A": "[magp] OSError: [Errno 28] No space left on device\n"})
    assert calls == {"A": 1, "B": 1}
    assert "A: rc=3 " in _body(status)
    assert not any("full disk" in ln for ln in status)


def test_other_failure_is_not_retried(sandbox):
    p, status, calls = sandbox({"A": ["3 other"], "B": ["0 ok"]})
    assert calls == {"A": 1, "B": 1}


def test_retries_are_bounded(sandbox):
    p, status, calls = sandbox({"A": ["3 err"] * 5, "B": ["0 ok"]}, env={"ENOSPC_TRIES": "2"})
    assert calls == {"A": 3, "B": 1}
    assert sum("hit a full disk" in ln for ln in status) == 2
    assert _body(status)[-1] == "lane done"


def test_last_line_per_sample_is_its_final_rc(sandbox):
    # taxfold's queue runner and run_chain.sh start a run's chain only when the LAST lane.status line for the
    # sample is "<S>: rc=0"; a retry must not leave a later non-rc line for a finished run
    p, status, calls = sandbox({"A": ["3 err", "0 ok"]})
    last_a = [ln for ln in status if "] A: " in ln][-1]
    assert "A: rc=0" in last_a


def test_root_disk_wait_gives_up_with_stop(sandbox):
    p, status, calls = sandbox({"A": ["0 ok"]}, env={"ROOT_MIN_GB": "999999999", "ROOT_WAIT_H": "0"})
    assert p.returncode == 7
    assert calls == {"A": 0}
    assert _body(status)[-1].startswith("STOP: the run dirs' disk had < 999999999 GB free")


def test_finished_runs_are_skipped(sandbox, tmp_path):
    r = tmp_path / "pkg" / "runs" / "salterns_all" / "A.combined_031" / "clusters" / "work"
    r.mkdir(parents=True)
    (r / "tophits.npz").write_bytes(b"x")
    p, status, calls = sandbox({"A": ["0 ok"], "B": ["0 ok"]})
    assert calls == {"A": 0, "B": 1}
    assert _body(status)[0] == "lane: skipped A (top hits exist)"
    # a finished run's LAST line must stay its "<S>: rc=0" (taxfold's chains start only then): no line for A at all here
    assert not any("] A: " in ln for ln in status)


def _last_line_for(status, s):
    # taxfold's queue_runner/run_chain: LAST=$(grep -E "\\] $S: " lane.status | tail -1); chain only on "$S: rc=0"
    m = [ln for ln in status if f"] {s}: " in ln]
    return m[-1] if m else None


def test_exit_0_after_a_full_disk_is_held_not_rc0(sandbox):
    # step 7 logged a full-disk error, built without that reference and went on; the run exits 0
    p, status, calls = sandbox({"A": ["0 log"], "B": ["0 ok"]})
    assert calls == {"A": 1, "B": 1}
    last = _last_line_for(status, "A")
    assert "A: rc=held (exit 0, but 'No space left on device'" in last
    assert "A: rc=0" not in last and not any("A: rc=0" in ln for ln in status)
    assert ": rc=" in last                  # run_sample/resume_pool: the run is over, no step-8 reserve
    assert _last_line_for(status, "B").endswith("B: rc=0 [x] verify: ok")


def test_retry_keeps_the_runs_last_line_an_rc_line(sandbox):
    # between attempts the run's last line is its rc=3 (no chain, no step-8 memory reserve); after, its rc=0
    p, status, calls = sandbox({"A": ["3 err", "0 ok"]})
    body = _body(status)
    i = next(k for k, ln in enumerate(body) if ln.startswith("lane: A hit a full disk"))
    assert _last_line_for(status[:i + 1], "A").endswith("A: rc=3 ")
    assert _last_line_for(status, "A").endswith("A: rc=0 [x] verify: ok")


def test_df_failure_counts_as_a_full_disk(sandbox):
    p, status, calls = sandbox({"A": ["0 ok"]}, env={"ROOT_MIN_GB": "1", "ROOT_WAIT_H": "0"}, fake_df="exit 1")
    assert p.returncode == 7 and calls == {"A": 0}


def test_hot_disk_is_checked_after_the_root_wait(sandbox):
    # root fine, /mnt/hot low: STOP 5 before the run starts
    df = 'echo Avail; case "$*" in *hot*) echo 10G;; *) echo 500G;; esac'
    p, status, calls = sandbox({"A": ["0 ok"]}, env={"MIN_HOT_GB": "150", "ROOT_MIN_GB": "10"}, fake_df=df)
    assert p.returncode == 5 and calls == {"A": 0}
    assert _body(status)[-1] == "STOP: /mnt/hot has 10 GB free (< 150)"


@pytest.mark.parametrize("var,val", [("ROOT_WAIT_H", "0.5"), ("ROOT_MIN_GB", "ten"), ("ENOSPC_TRIES", "x"), ("MIN_HOT_GB", "-1")])
def test_bad_numbers_stop_the_lane(sandbox, var, val):
    p, status, calls = sandbox({"A": ["0 ok"]}, env={var: val})
    assert p.returncode == 2 and calls == {"A": 0}
    assert _body(status)[-1].startswith(f"STOP: {var}=")
