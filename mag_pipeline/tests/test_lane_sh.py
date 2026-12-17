"""analysis/step78_launch/lane.sh: the full-disk guard and retry (2026-12-13), run against a sandbox.

The sandbox package holds run dirs with recruit/ and a stub s78_one.sh whose behaviour per sample and attempt is
scripted in <pkg>/script/<S>: one line per attempt, "<rc> <where>" with where in
  ok      (prints "verify: ok" as its last .out line),
  err     ("OSError: [Errno 28] No space left on device" on stderr),
  log     (the same line appended to the run's logs/fragments.log),
  other   (a failure that is not a full disk).
The stub counts its calls in <pkg>/calls/<S>.

analysis/greedy_stage/greedy_lane_redo.sh (landing 2, 2026-12-17): admission by taxfold's parity rows (the amendment-11
redo gate, Andrew 2026-12-16: parity_exact true, no parity_failures),
the dry-run plan check, the gate after each run, memory and STOP, against a sandbox whose every path is overridden
(GREEDY_REDO_*): a stub python plays the driver's dry run and run and landing2_gate.py, scripted per sample, and hands
the lane's own `-I -c` checks to the real interpreter.
"""
import csv
import hashlib
import os
import shutil
import sys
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


# ================================================================== analysis/greedy_stage/greedy_lane_redo.sh
REDO = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "analysis", "greedy_stage", "greedy_lane_redo.sh")
REDO_STAGES = ["refine", "checkm1-final", "checkm1-fixed", "recruit", "recruit-qc", "fragments", "cluster", "greedy",
               "cluster-pool", "clearinghouse"]

PY_STUB = r"""#!/usr/bin/env bash
# the driver (dry run and run) and landing2_gate.py, scripted per sample in $SB; anything else is the real python
SB=__SB__
arg_of() { local want=$1 prev=""; shift; for a in "$@"; do [ "$prev" = "$want" ] && { echo "$a"; return; }; prev=$a; done; }
case " $* " in
  *" -m mag_pipeline pipeline run "*)
    S=$(basename "$(arg_of --run-dir "$@")" .combined_031)
    if [[ " $* " == *" --dry-run "* ]]; then
      echo "dry $S $PWD $*" >> "$SB/calls"; cat "$SB/plan/$S"; exit "$(cat "$SB/planrc/$S" 2>/dev/null || echo 0)"
    fi
    echo "run $S $PWD $* bytecode=${PYTHONDONTWRITEBYTECODE:-unset}" >> "$SB/calls"
    exit "$(cat "$SB/rc/$S" 2>/dev/null || echo 0)";;
  *"landing2_gate.py"*)
    S=$(basename "$(arg_of --run-dir "$@")" .combined_031)
    echo "gate $S $PWD $* bytecode=${PYTHONDONTWRITEBYTECODE:-unset}" >> "$SB/calls"; echo '{}' > "$(arg_of --out "$@")"
    echo "{\"sample\": \"$S\", \"ok\": false, \"failed\": [\"format.a1_counts\"]}"
    exit "$(cat "$SB/gaterc/$S" 2>/dev/null || echo 0)";;
esac
exec __REAL__ "$@"
"""


def _redo_plan(run, sub, src, over=None):
    """The driver's dry-run lines (pipeline.run: f'{stage:15s} {action:12s} {argv}') for the redo; over: {stage:
    (action, argv)} replaces a stage, {stage: None} drops it."""
    argv = {"greedy": f"greedy --run-dir {run} --threads 8 --redo {sub}",
            "cluster-pool": f"cluster-pool --run-dir {run} --threads 8 --clusters-subdir greedy",
            "clearinghouse": f"clearinghouse local --run-dir {run} --threads 8 --clusters-subdir greedy --hits-from {src}"}
    rows = [(s, "skip (adopted)" if s == "cluster" else "skip (done)", "") for s in REDO_STAGES[:7]]
    rows += [(s, "run", argv[s]) for s in REDO_STAGES[7:]]
    over = over or {}
    out = []
    for s, a, v in rows:
        if s in over:
            if over[s] is None:
                continue
            a, v = over[s]
        out.append(f"{s:15s} {a:12s} {v}".rstrip())
    return "\n".join(out + ["note: a note line"]) + "\n"


def _parity_row(path, sample, exact="True", failures="", with_cols=True):
    cols = ["sample", "new_fold_outcomes", "status"] + (["parity_exact", "parity_failures"] if with_cols else [])
    row = {"sample": sample, "new_fold_outcomes": '{"fold": 3, "kept": "a\tb"}', "status": "parity (tol None)",
           "parity_exact": exact, "parity_failures": failures}
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerow(row)


@pytest.fixture
def redo(tmp_path):
    sb = tmp_path / "sb"
    for d in ("plan", "planrc", "rc", "gaterc"):
        (sb / d).mkdir(parents=True)
    snap = tmp_path / "snap"
    (snap / "mag_pipeline" / "analysis" / "greedy_stage").mkdir(parents=True)
    (snap / "mag_pipeline" / "analysis" / "greedy_stage" / "landing2_gate.py").write_text("# stub\n")
    pins = tmp_path / "pins" / "SHA256SUMS"                      # the pre-merge prFBA files, copied into the snapshot
    pins.parent.mkdir()
    sums = []
    for f in ("select_references.py", "pfunc_estimator.py"):
        (snap / f).write_text(f"# pinned {f}\n")
        sums.append(f"{hashlib.sha256((snap / f).read_bytes()).hexdigest()}  {f}\n")
    pins.write_text("".join(sums))
    (snap / "reference_maps").mkdir()
    for t in ("clearinghouse_self_derived.tsv.gz", "clearinghouse_r232_twins.tsv.gz"):
        (snap / "reference_maps" / t).write_bytes(b"table")
    py = tmp_path / "bin" / "python"
    py.parent.mkdir()
    py.write_text(PY_STUB.replace("__SB__", str(sb)).replace("__REAL__", sys.executable))
    py.chmod(0o755)
    runs, out, hot = tmp_path / "runs", tmp_path / "out", tmp_path / "hot"
    parity, ovn, shadow, saved = tmp_path / "parity", tmp_path / "ovn", tmp_path / "shadow", tmp_path / "saved"
    for d in (runs, hot, parity, ovn, shadow, saved):
        d.mkdir()
    meminfo = tmp_path / "meminfo"

    def run(samples, *, mode="build", src="shadow", parity_rows=None, ovn_dirs=(), no_src=(), no_done=(),
            no_run_dir=(), plans=None, plan_rc=None, rc=None, gate_rc=None, env=None, mem_gb=100, args=None,
            stop=False):
        for s in samples:
            if s not in no_run_dir:
                (runs / f"{s}.combined_031").mkdir(exist_ok=True)
            sd = shadow / s / "shadow" / "clearinghouse" / "contigs" if src == "shadow" else saved / s
            if s not in no_src:
                sd.mkdir(parents=True, exist_ok=True)
                if src == "saved" and s not in no_done:
                    (sd / "DONE").write_text("")
            (sb / "plan" / s).write_text(_redo_plan(str(runs / f"{s}.combined_031"), mode, str(sd),
                                                    (plans or {}).get(s)))
        for s, row in (parity_rows or {}).items():
            _parity_row(parity / f"old_vs_new_parity_{s}.tsv", s, **row)
        for s in ovn_dirs:
            (ovn / s).mkdir(exist_ok=True)
        for d, vals in (("planrc", plan_rc), ("rc", rc), ("gaterc", gate_rc)):
            for s, v in (vals or {}).items():
                (sb / d / s).write_text(str(v))
        meminfo.write_text(f"MemTotal: 263000000 kB\nMemAvailable: {mem_gb * 1048576} kB\n")
        if stop:
            out.mkdir(exist_ok=True)
            (out / "STOP").write_text("")
        lst = tmp_path / "list.txt"
        lst.write_text("# a comment\n" + "".join(f"{s}\n" for s in samples))
        e = dict(os.environ, GREEDY_REDO_PKG=str(tmp_path / "pkg"), GREEDY_REDO_SNAP=str(snap), GREEDY_REDO_PINS=str(pins),
                 GREEDY_REDO_RUNS=str(runs), GREEDY_REDO_OUTD=str(out), GREEDY_REDO_PY=str(py),
                 GREEDY_REDO_PARITY=str(parity), GREEDY_REDO_OVN=str(ovn), GREEDY_REDO_SHADOW=str(shadow),
                 GREEDY_REDO_SAVED=str(saved), GREEDY_REDO_HOT=str(hot), GREEDY_REDO_MEMINFO=str(meminfo),
                 GREEDY_REDO_BUSY="", NEED_HOT_GB="0", ROOT_MIN_GB="0", POLL_S="1")
        e.pop("PYTHONDONTWRITEBYTECODE", None)                  # the launcher must set it itself
        e.update(env or {})
        argv = ["bash", REDO, "TAG", str(lst), mode, src] if args is None else ["bash", REDO, "TAG", str(lst)] + args
        p = subprocess.run(argv, env=e, capture_output=True, text=True, timeout=120)
        status = (out / "lane.status").read_text().splitlines() if (out / "lane.status").exists() else []
        calls = (sb / "calls").read_text().splitlines() if (sb / "calls").exists() else []
        return p, _body(status), calls

    run.out, run.snap, run.runs, run.shadow, run.saved, run.sb, run.pins = out, snap, runs, shadow, saved, sb, pins
    return run


def _kinds(calls):
    return [" ".join(c.split()[:2]) for c in calls]


EXACT = {"exact": "True", "failures": ""}


def test_redo_admits_by_the_parity_row_and_holds_the_rest(redo):
    """Build mode: a sample enters only with taxfold's parity row (parity_exact true, parity_failures empty);
    R2_restored_H2O and SF2_A_H2O need none while their tol-None copy exists; held samples are printed and logged with
    the reason and never reach the driver."""
    samples = ["A", "B", "C", "D", "E", "R2_restored_H2O", "SF2_A_H2O", "F", "G"]
    rows = {"A": EXACT, "C": {"exact": "False", "failures": ""}, "D": {"exact": "True", "failures": "n_contigs"},
            "E": {"exact": "true", "failures": "[]"}, "SF2_A_H2O": {"with_cols": False}, "F": EXACT, "G": EXACT,
            "R2_restored_H2O": {"with_cols": False}}
    p, status, calls = redo(samples, parity_rows=rows, ovn_dirs=["R2_restored_H2O"], no_src=["F"], no_run_dir=["G"])
    assert p.returncode == 0, p.stderr
    assert _kinds(calls) == ["dry A", "run A", "gate A", "dry E", "run E", "gate E",
                             "dry R2_restored_H2O", "run R2_restored_H2O", "gate R2_restored_H2O"]
    held = {ln.split()[1]: ln for ln in p.stdout.splitlines() if ln.startswith("held: ")}
    assert sorted(held) == ["B", "C", "D", "F", "G", "SF2_A_H2O"]
    assert "no parity row" in held["B"] and "parity_exact is 'False'" in held["C"]
    assert "parity_failures 'n_contigs'" in held["D"] and "exempt from the parity row only while" in held["SF2_A_H2O"]
    assert "no hits source" in held["F"] and "no run dir" in held["G"]
    assert "admitted: 3 of 9 (A E R2_restored_H2O)" in p.stdout
    assert [ln for ln in status if ln.startswith("lane: held ")] == [f"lane: held {s} ({held[s][len(f'held: {s} ('):-1]})"
                                                                     for s in ["B", "C", "D", "SF2_A_H2O", "F", "G"]]
    assert "lane: admitted R2_restored_H2O (no parity row needed" in "\n".join(status)
    assert [ln for ln in status if ln.startswith(("A: ", "E: "))][1].startswith("A: rc=0 (wall")
    assert status[-1] == "lane: done" and "lane: gate ok for A" in status
    # the run: from the snapshot, the redo's arguments, nothing under /mnt/hot
    run_a = next(c for c in calls if c.startswith("run A "))
    assert run_a.split()[2] == str(redo.snap)
    assert (f"--adopt --redo greedy --until clearinghouse --args greedy=--redo build --args clearinghouse=--hits-from "
            f"{redo.shadow}/A/shadow/clearinghouse/contigs --threads 8") in run_a
    assert not any("/mnt/hot" in c for c in calls)
    for f in ("A.plan", "A.redo_build.out", "A.redo_build.time", "A.gate.json", "A.gate.out"):
        assert (redo.out / f).exists(), f


def test_redo_held_sample_without_a_parity_row_file_for_its_name(redo):
    """A parity file holding another sample's row does not admit (one row for S, by its sample column)."""
    p, status, calls = redo(["A"], parity_rows={})
    _parity_row(os.path.join(os.path.dirname(redo.out), "parity", "old_vs_new_parity_A.tsv"), "B")
    p, status, calls = redo(["A"])
    assert calls == [] and "0 parity rows for A" in p.stdout


def test_redo_format_mode_reads_no_parity_row_and_needs_done(redo):
    p, status, calls = redo(["B", "C", "R2_restored_C_black"], mode="format", src="saved", no_done=["C"])
    assert p.returncode == 0, p.stderr
    assert _kinds(calls) == ["dry B", "run B", "gate B", "dry R2_restored_C_black", "run R2_restored_C_black",
                             "gate R2_restored_C_black"]
    assert "held: C (hits source" in p.stdout and "has no DONE" in p.stdout
    run_b = next(c for c in calls if c.startswith("run B "))
    assert f"--args greedy=--redo format --args clearinghouse=--hits-from {redo.saved}/B --threads 8" in run_b


@pytest.mark.parametrize("over,why", [
    ({"cluster": ("run", "cluster --run-dir R --stop-after tophits")}, "would rerun an earlier stage: cluster run"),
    ({"recruit": ("run", "recruit --run-dir R")}, "would rerun an earlier stage: recruit run"),
    ({"clearinghouse": ("skip (done)", "")}, "does not run clearinghouse skip (done)"),
    ({"greedy": ("run", "greedy --run-dir R --threads 8")}, "greedy argv does not end --redo build"),
    ({"clearinghouse": ("run", "clearinghouse local --run-dir R --hits-from /else")}, "clearinghouse argv does not end"),
    ({"refine": None}, "not the ten stages"),
])
def test_redo_refuses_a_plan_other_than_the_redo(redo, over, why):
    """Step 1: a dry-run plan that would rerun an earlier stage, skip a tail stage or lose the sub-stage or hits
    arguments is refused: that sample is skipped (no run, no gate) and the lane goes on."""
    p, status, calls = redo(["A", "B"], parity_rows={"A": EXACT, "B": EXACT}, plans={"A": over})
    assert p.returncode == 0, p.stderr
    assert _kinds(calls) == ["dry A", "dry B", "run B", "gate B"]
    refused = [ln for ln in status if ln.startswith("lane: refused A")]
    assert len(refused) == 1 and why in refused[0], status


def test_redo_refuses_a_failed_dry_run(redo):
    p, status, calls = redo(["A", "B"], parity_rows={"A": EXACT, "B": EXACT}, plan_rc={"A": 4})
    assert _kinds(calls) == ["dry A", "dry B", "run B", "gate B"]
    assert "lane: refused A (dry run exit 4; see A.plan)" in status


def test_redo_dry_run_mode_runs_nothing(redo):
    """DRY_RUN=1: admission and the plan check only; no wait (memory is low here), no run, no gate; only lane.status
    and the plans are written."""
    p, status, calls = redo(["A", "B"], parity_rows={"A": EXACT}, env={"DRY_RUN": "1"}, mem_gb=1)
    assert p.returncode == 0, p.stderr
    assert _kinds(calls) == ["dry A"]
    assert any(ln.startswith("lane: dry run A (plan ok: 7 earlier stages skipped (1 adopted)") for ln in status)
    assert sorted(os.listdir(redo.out)) == ["A.plan", "lane.status"]


def test_redo_gate_failure_stops_the_lane(redo):
    p, status, calls = redo(["A", "B"], parity_rows={"A": EXACT, "B": EXACT}, gate_rc={"A": 3})
    assert p.returncode == 5
    assert _kinds(calls) == ["dry A", "run A", "gate A"]
    assert status[-1].startswith("lane: gate FAILED for A (exit 3: ") and status[-1].endswith("); stopping")
    assert '"failed": ["format.a1_counts"]' in status[-1]


def test_redo_failed_run_gets_no_gate_and_the_lane_goes_on(redo):
    p, status, calls = redo(["A", "B"], parity_rows={"A": EXACT, "B": EXACT}, rc={"A": 6})
    assert p.returncode == 0
    assert _kinds(calls) == ["dry A", "run A", "dry B", "run B", "gate B"]
    assert any(ln.startswith("A: rc=6 (wall") for ln in status)


def test_redo_waits_for_the_memory_floor_and_gives_up(redo):
    p, status, calls = redo(["A"], parity_rows={"A": EXACT}, mem_gb=10, env={"MEM_FLOOR_GB": "20", "WAIT_H": "0"})
    assert p.returncode == 7
    assert _kinds(calls) == ["dry A"]
    assert any(ln.startswith("lane: waiting for room before A (") and "MemAvailable 10 GB" in ln for ln in status)
    assert status[-1] == "lane: no room after 0 h; exit"


def test_redo_waits_while_taxfold_compares(redo):
    """No run starts while a process matches GREEDY_REDO_BUSY (taxfold's compare_old_new by default: its
    parity_watch2.sh defers only while a greedy_lane.sh runs, which this launcher is not); exit 7 after WAIT_H."""
    tag = f"l2wf_busy_{os.getpid()}"
    sleeper = subprocess.Popen(["bash", "-c", f"exec -a {tag} sleep 60"])
    try:
        p, status, calls = redo(["A"], parity_rows={"A": EXACT}, env={"GREEDY_REDO_BUSY": tag, "WAIT_H": "0"})
    finally:
        sleeper.kill()
        sleeper.wait()
    assert p.returncode == 7 and _kinds(calls) == ["dry A"]
    assert any(ln.startswith("lane: waiting for room before A (") and "taxfold comparison busy" in ln for ln in status)
    n = len(calls)                                      # the sandbox's call log accumulates across runs
    p, status, calls = redo(["A"], parity_rows={"A": EXACT}, env={"GREEDY_REDO_BUSY": tag, "WAIT_H": "0"})
    assert p.returncode == 0 and _kinds(calls[n:]) == ["dry A", "run A", "gate A"]     # nothing matches now


def test_redo_writes_no_bytecode_and_passes_the_control_profile(redo):
    """Every python call runs with PYTHONDONTWRITEBYTECODE=1 (the snapshot stays as checksummed); in shadow mode the
    gate gets the chain shadow's GTDB-only profile as --control-profile when it exists (plan G2), never otherwise."""
    prof = redo.shadow / "A" / "shadow" / "clearinghouse" / "reads" / "profile_gtdb_r232.tsv"
    prof.parent.mkdir(parents=True)
    prof.write_text("Sample_file\n")
    p, status, calls = redo(["A", "B"], parity_rows={"A": EXACT, "B": EXACT})
    assert p.returncode == 0, p.stderr
    assert all(c.endswith("bytecode=1") for c in calls if c.startswith(("run ", "gate ")))
    gates = {c.split()[1]: c for c in calls if c.startswith("gate ")}
    assert f"--control-profile {prof} " in gates["A"] and "--control-profile" not in gates["B"]
    assert not list(redo.snap.rglob("__pycache__"))
    n = len(calls)                                      # the sandbox's call log accumulates across runs
    profc = redo.shadow / "C" / "shadow" / "clearinghouse" / "reads" / "profile_gtdb_r232.tsv"
    profc.parent.mkdir(parents=True)
    profc.write_text("Sample_file\n")                  # present, but saved hits have no chain shadow to compare
    p, status, calls = redo(["C"], mode="format", src="saved")
    assert p.returncode == 0 and _kinds(calls[n:]) == ["dry C", "run C", "gate C"]
    assert "--control-profile" not in calls[-1] and calls[-1].endswith("bytecode=1")


def test_redo_stop_file(redo):
    p, status, calls = redo(["A"], parity_rows={"A": EXACT}, stop=True)
    assert p.returncode == 0 and calls == []
    assert status[-1] == "lane: STOP file; stopping before A"


@pytest.mark.parametrize("args,env,msg", [
    (["both", "shadow"], None, "mode must be build or format"),
    (["build", "elsewhere"], None, "hits source must be shadow or saved"),
    (["build", "shadow", "0"], None, "threads must be at least 1"),
    (["build", "shadow", "x"], None, "T must be a whole number"),
    (["build", "shadow"], {"NEED_HOT_GB": "-1"}, "NEED must be a whole number"),
    (["build", "shadow"], {"MEM_FLOOR_GB": "2.5"}, "FLOOR must be a whole number"),
    (["build", "shadow"], {"DRY_RUN": "yes"}, "DRY_RUN must be 0 or 1"),
])
def test_redo_bad_arguments(redo, args, env, msg):
    p, status, calls = redo(["A"], parity_rows={"A": EXACT}, args=args, env=env)
    assert p.returncode == 2 and msg in p.stderr and calls == [] and status == []


def test_redo_needs_a_snapshot_with_the_gate(redo):
    os.remove(redo.snap / "mag_pipeline" / "analysis" / "greedy_stage" / "landing2_gate.py")
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 2 and "has no mag_pipeline/analysis/greedy_stage/landing2_gate.py" in p.stderr


def test_redo_needs_the_pinned_files_as_real_matching_copies(redo):
    """The snapshot must hold each pinned pre-merge prFBA file as a copy (a symlink would follow the live tree, which
    the vote port changes) with the pinned sha256, and the two clearinghouse tables; the start logs both."""
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 0, p.stderr
    pins_ok = [ln for ln in status if ln.startswith("lane: snapshot pins ok (2, ")]
    assert len(pins_ok) == 1 and "clearinghouse_self_derived.tsv.gz " in pins_ok[0] \
        and "clearinghouse_r232_twins.tsv.gz " in pins_ok[0]
    os.remove(redo.sb / "calls")                                    # the stub's call log of the run above
    sel = redo.snap / "select_references.py"
    os.rename(sel, redo.snap / "real.py")
    os.symlink(redo.snap / "real.py", sel)                          # same bytes, but a link
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 2 and "snapshot pin select_references.py is a symlink" in p.stderr and calls == []
    os.remove(sel)
    sel.write_text("# the post-merge file\n")
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 2 and "snapshot pin select_references.py has sha256 " in p.stderr and calls == []
    os.remove(sel)
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 2 and "has no pinned select_references.py" in p.stderr and calls == []


def test_redo_needs_the_clearinghouse_tables(redo):
    os.remove(redo.snap / "reference_maps" / "clearinghouse_r232_twins.tsv.gz")
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 2 and "has no reference_maps/clearinghouse_r232_twins.tsv.gz" in p.stderr and calls == []


def test_redo_needs_a_pin_list(redo):
    redo.pins.write_text("")
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 2 and "lists no file" in p.stderr
    os.remove(redo.pins)
    p, status, calls = redo(["A"], parity_rows={"A": EXACT})
    assert p.returncode == 2 and "no pin list" in p.stderr


def test_redo_defaults_are_the_production_paths():
    """The defaults the tests override: its own status dir (not magp_greedyB/lane.status, which ch_poplar_lane.sh
    reads), taxfold's parity rows and tol-None copies, the chain shadows and hits_saved."""
    text = open(REDO).read()
    for line in ("OUTD=${GREEDY_REDO_OUTD:-/mnt/hot/magp_greedyB/redo_L2}",
                 "PINS=${GREEDY_REDO_PINS:-$PKG/runs/code_snapshots/premerge_prfba_pins_2026-12-16/SHA256SUMS}",
                 "PARITY=${GREEDY_REDO_PARITY:-/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/cpg_pool/"
                 "old_vs_new/parity}",
                 "OVN=${GREEDY_REDO_OVN:-/mnt/hot/prfba_taxfold_runs/_ovn_tolnone}",
                 "SHADOW=${GREEDY_REDO_SHADOW:-/mnt/hot/prfba_taxfold_runs/_cpg_pool}",
                 "SAVED=${GREEDY_REDO_SAVED:-/mnt/hot/magp_greedyB/hits_saved}",
                 "NEED=${NEED_HOT_GB:-40}; ROOT_MIN=${ROOT_MIN_GB:-10}; FLOOR=${MEM_FLOOR_GB:-20}; WAIT_H=${WAIT_H:-48}",
                 'EXEMPT="R2_restored_H2O SF2_A_H2O"',
                 "BUSY=${GREEDY_REDO_BUSY-mag_pipeline.analysis.cpg_pool.old_vs_new.compare_old_new}",
                 "export PYTHONDONTWRITEBYTECODE=1"):
        assert line in text, line
    assert os.path.basename(REDO) != "lane.sh"            # runs._lane_lists reads processes named lane.sh
