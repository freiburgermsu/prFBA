"""Tests of mag_pipeline.pipeline (the end-to-end driver): planning, argv, bookkeeping, the
memory wait and the report. Stages are never really spawned: _spawn is replaced by a fake that
writes each stage's outputs."""
import argparse
import json
import os

import pytest

from mag_pipeline import common as C
from mag_pipeline import pipeline as PL


def args(run_dir, **kw):
    a = argparse.Namespace(run_dir=str(run_dir), salterns_sample=None, init=None,
                           rule="competitive", threads=8, no_reads=False, until=None, only=None,
                           redo=None, stage_args={}, min_free_gb=40.0, wait_mem_h=0.0,
                           dry_run=False, adopt=False)
    for k, v in kw.items():
        setattr(a, k, v)
    return a


@pytest.fixture
def run_dir(tmp_path):
    d = tmp_path / "run"
    d.mkdir()
    C.write_json(str(d / "run.json"), {"sample": "S"})
    return d


MAGS = ("S__m1", "S__m2")          # the fake step 6: m1 accepted by recruit-qc's gate, m2 reverted


def _plant_step6(run_dir):
    """What recruit's contig stage leaves, so recruit-qc's gate is real (recruit.apply_gate):
    the gate state of the previous table cleared first, a contig table with one RECRUITED row per
    MAG and an UNCLASSIFIED row, membership.tsv and recruit/bins (final MAG + its recruit);
    final/bins when missing (refine adopted or faked). FakeSpawn adds summary.json with per_mag
    n_recruited. The clearing is this fake's own call to recruit.clear_gate_state, mirroring
    recruit_contigs: these tests pin the driver's reaction to a cleared gate, and test_recruit's
    contig-rerun tests pin that recruit_contigs itself clears it."""
    from mag_pipeline import recruit as RC
    out = os.path.join(run_dir, "recruit")
    fb = os.path.join(run_dir, "final", "bins")
    for d in (out, fb, os.path.join(out, "bins")):
        os.makedirs(d, exist_ok=True)
    RC.clear_gate_state(out)
    ub = C.mag_id("S", C.UNBINNED)
    rows = [{"contig": f"{ub}|u1", "length": 1500, "status": "UNCLASSIFIED", "reason": "none"}]
    mem = []
    for i, m in enumerate(MAGS, 1):
        own, rec = (C.contig_name(m, f"c{i}"), "ACGT" * 300), (C.contig_name(m, f"r{i}"),
                                                               "TTGCA" * 300)
        if not os.path.exists(os.path.join(fb, f"{m}.fa")):
            C.write_fasta(os.path.join(fb, f"{m}.fa"), [own])
        C.write_fasta(os.path.join(out, "bins", f"{m}.fa"), [own, rec])
        rows.append({"contig": f"{ub}|r{i}", "length": 1500, "mag": m, "identity": 0.99,
                     "status": "RECRUITED", "reason": "via own contigs: identity 0.9900"})
        mem += [{"mag": m, "contig": own[0], "original_contig": f"c{i}", "length": 1200,
                 "recruited": "0"},
                {"mag": m, "contig": rec[0], "original_contig": f"r{i}", "length": 1500,
                 "recruited": "1", "recruited_via": "own"}]
    C.write_tsv(os.path.join(out, "contig_assignments.tsv"), rows, RC.CONTIG_COLUMNS)
    C.write_tsv(os.path.join(out, "membership.tsv"), mem, RC.RECRUIT_MEMBERSHIP_COLUMNS)


def _apply_fake_gate(run_dir):
    """recruit-qc's gate over the fake step 6 (CheckM2 / GUNC verdicts given): m2 reverted."""
    from mag_pipeline import recruit as RC
    return RC.apply_gate(os.path.join(run_dir, "recruit"), os.path.join(run_dir, "final", "bins"),
                         {MAGS[0]: {"accepted": True, "reason": "ok"},
                          MAGS[1]: {"accepted": False, "reason": "contamination +2.00 > 1.0"}})


class FakeSpawn:
    """Records each command; writes the stage's OUTPUTS unless the stage is in `fail` (exit 3)
    or `silent` (exit 0 without outputs). recruit also plants a real step-6 output and recruit-qc
    applies a real gate to it (recruit.apply_gate); with legacy_gate, recruit-qc writes a
    gate.json without the contig_table record instead (a recruit-qc from before the table was
    gated, as R2A_B_H2O.v2 at 2:52 AM CST)."""
    def __init__(self, run_dir, fail=(), silent=()):
        self.run_dir, self.fail, self.silent, self.calls = str(run_dir), set(fail), set(silent), []
        self.legacy_gate = False

    def __call__(self, cmd, log_path, cwd):
        stage = cmd[cmd.index("mag_pipeline") + 1]
        self.calls.append((stage, cmd, cwd))
        with open(log_path, "a") as fh:
            fh.write(f"fake {stage}\n")
        if stage in self.fail:
            return 3, None
        if stage not in self.silent:
            if stage == "recruit":
                _plant_step6(self.run_dir)
            if stage == "recruit-qc" and not self.legacy_gate and os.path.exists(
                    os.path.join(self.run_dir, "recruit", "contig_assignments.tsv")):
                _apply_fake_gate(self.run_dir)
                return 0, 1.5
            for o in PL.OUTPUTS.get(stage, ()):
                p = os.path.join(self.run_dir, o)
                os.makedirs(os.path.dirname(p), exist_ok=True)
                if o.endswith(".json"):
                    rec = {"n": 1, "stage": stage, "nested": {"x": 1}}
                    if o == "recruit/summary.json":    # the changed MAGs, as recruit records them
                        rec["per_mag"] = {m: {"n_recruited": 1} for m in MAGS}
                    C.write_json(p, rec)
                elif o.endswith("refine_summary.tsv"):
                    C.write_tsv(p, [
                        {"mag": "a", "status": "CONVERGED", "bp_removed": 1000, "keep_0": 0,
                         "keep_final": 1, "hq_0": 0, "hq_final": 0},
                        {"mag": "b", "status": "FROZEN_QC", "bp_removed": 0, "keep_0": 1,
                         "keep_final": 1, "hq_0": 1, "hq_final": 1}],
                        ["mag", "status", "bp_removed", "keep_0", "keep_final", "hq_0", "hq_final"])
                else:
                    open(p, "w").close()
        return 0, 1.5


@pytest.fixture
def fake(run_dir, monkeypatch):
    f = FakeSpawn(run_dir)
    monkeypatch.setattr(PL, "_spawn", f)
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 500.0)
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"files": {}})
    return f


# ------------------------------------------------------------------------------ argv
def test_stage_argv_carries_rule_threads_reads_and_extra_args(run_dir):
    a = args(run_dir, rule="combined", threads=4,
             stage_args={"recruit": "--reads-max-pairs 1000", "cluster": "--no-build"})
    assert PL.stage_argv("refine", a) == ["refine", "--run-dir", str(run_dir), "--rule",
                                          "combined", "--threads", "4"]
    assert PL.stage_argv("recruit", a)[-3:] == ["--reads", "--reads-max-pairs", "1000"]
    assert PL.stage_argv("cluster", a)[-1] == "--no-build" and "--no-reads" not in \
        PL.stage_argv("cluster", a)
    assert "--skip-reads" in PL.stage_argv("fragments", a)          # reads in use (DESIGN 8.3)
    b = args(run_dir, no_reads=True)
    assert "--reads" not in PL.stage_argv("recruit", b)
    assert "--skip-reads" in PL.stage_argv("fragments", b)
    assert "--no-reads" in PL.stage_argv("cluster", b)


def test_fragments_gets_skip_reads_and_no_floor_by_default(run_dir):
    for no_reads in (False, True):
        a = args(run_dir, no_reads=no_reads)
        argv = PL.stage_argv("fragments", a)
        assert argv == ["fragments", "--run-dir", str(run_dir), "--threads", "8", "--skip-reads"]
        assert not any(t.startswith("--min-len") for t in argv)   # fragments reads the study's L*
        assert set(PL.stage_decisions("fragments", a)) == {"--skip-reads"}
        assert all(PL.stage_decisions(s, a) == {} for s in PL.STAGES if s != "fragments")
    # a floor given by the user still reaches fragments, after the driver's own flags
    a = args(run_dir, stage_args={"fragments": "--min-len-e1 500 --min-len-e2 off"})
    assert PL.stage_argv("fragments", a)[-5:] == ["--skip-reads", "--min-len-e1", "500",
                                                  "--min-len-e2", "off"]


def test_init_argv(run_dir):
    a = args(run_dir, init=["sample=S1", "bins-src=/x/bins", "assembly=/x/asm.fa"])
    assert PL.stage_argv("init", a) == ["init", "--run-dir", str(run_dir), "--sample", "S1",
                                        "--bins-src", "/x/bins", "--input", "assembly=/x/asm.fa"]
    a = args(run_dir, salterns_sample="R2A")
    assert PL.stage_argv("init", a)[-2:] == ["--salterns-sample", "R2A"]


def test_stage_args_parser():
    assert PL._stage_args(["recruit=--reads-max-pairs 5", "recruit=--no-comp-cov"]) == \
        {"recruit": "--reads-max-pairs 5 --no-comp-cov"}
    with pytest.raises(argparse.ArgumentTypeError):
        PL._stage_args(["nosuch=--x"])
    with pytest.raises(argparse.ArgumentTypeError):
        PL._stage_args(["recruit"])


# ------------------------------------------------------------------------------ plan
def test_plan_runs_everything_on_a_new_run_and_skips_done_stages(run_dir):
    st = PL.load(str(run_dir))
    assert PL.plan(str(run_dir), st, args(run_dir)) == [(s, "run") for s in PL.STAGES]
    st["stages"]["refine"] = {"status": "done"}
    st["stages"]["checkm1-final"] = {"status": "failed"}
    got = dict(PL.plan(str(run_dir), st, args(run_dir)))
    assert got["refine"] == "skip (done)" and got["checkm1-final"] == "run"


def test_plan_redo_until_only(run_dir):
    st = PL.load(str(run_dir))
    for s in PL.STAGES:
        st["stages"][s] = {"status": "done"}
    got = PL.plan(str(run_dir), st, args(run_dir, redo="recruit"))
    assert [s for s, act in got if act == "run"] == ["recruit", "recruit-qc", "fragments",
                                                     "cluster", "cluster-merge", "cluster-pool", "clearinghouse"]
    got = PL.plan(str(run_dir), st, args(run_dir, until="checkm1-fixed", redo="refine"))
    assert [s for s, _ in got] == ["refine", "checkm1-final", "checkm1-fixed"]
    assert all(act == "run" for _, act in got)
    assert PL.plan(str(run_dir), st, args(run_dir, only="fragments")) == [("fragments", "run")]


def test_plan_needs_init_arguments_for_a_new_run_dir(tmp_path):
    d = tmp_path / "new"
    st = PL.load(str(d))
    with pytest.raises(ValueError, match="run.json is missing"):
        PL.plan(str(d), st, args(d))
    got = PL.plan(str(d), st, args(d, salterns_sample="R2A"))
    assert got[0] == ("init", "run") and len(got) == len(PL.STAGES) + 1


# ------------------------------------------------------------------------------- run
def test_run_records_every_stage_and_writes_the_report(run_dir, fake):
    assert PL.run(args(run_dir)) == 0
    assert [c[0] for c in fake.calls] == list(PL.STAGES)
    assert all(c[2] == C.PRFBA for c in fake.calls)
    st = json.load(open(run_dir / "pipeline.json"))
    for s in PL.STAGES:
        r = st["stages"][s]
        assert (r["status"], r["exit"], r["max_rss_gb"]) == ("done", 0, 1.5)
        assert os.path.exists(r["log"]) and r["log"].endswith(f"logs/{s}.log")
    assert [x["stage"] for x in st["attempts"]] == list(PL.STAGES)
    assert len(st["runs"]) == 1
    rep = open(run_dir / "PIPELINE_REPORT.md").read()
    assert "2 MAGs; KEEP 1 -> 2, HQ 1 -> 1; 0.00 Mbp removed" in rep
    assert "* `n`: 1" in rep and "nested" not in rep
    # a second run skips everything
    assert PL.run(args(run_dir)) == 0
    assert len(fake.calls) == len(PL.STAGES)


def test_run_stops_at_the_first_failure(run_dir, fake):
    fake.fail = {"recruit"}
    assert PL.run(args(run_dir)) == 3
    assert [c[0] for c in fake.calls] == ["refine", "checkm1-final", "checkm1-fixed", "recruit"]
    st = PL.load(str(run_dir))
    assert st["stages"]["recruit"]["status"] == "failed"
    assert "recruit-qc" not in st["stages"]
    rep = open(run_dir / "PIPELINE_REPORT.md").read()
    assert "| recruit | failed | 3 |" in rep and "| cluster | not run |" in rep
    # the rerun resumes at the failed stage
    fake.fail = set()
    assert PL.run(args(run_dir)) == 0
    assert [c[0] for c in fake.calls][4:] == ["recruit", "recruit-qc", "fragments", "cluster",
                                              "cluster-merge", "cluster-pool", "clearinghouse"]


def test_exit_zero_without_the_stage_outputs_is_a_failure(run_dir, fake):
    fake.silent = {"refine"}
    assert PL.run(args(run_dir)) == 1
    r = PL.load(str(run_dir))["stages"]["refine"]
    assert r["status"] == "failed" and r["missing_outputs"] == ["final/REPORT.md",
                                                                "final/refine_summary.tsv"]


def test_run_stage_refuses_a_symlinked_stage_log_before_anything_runs(run_dir, fake, tmp_path):
    """_spawn appends to logs/<stage>.log, so run_stage checks it in place: a symlink there is
    refused before the stage is recorded or spawned, and the link's target keeps its bytes."""
    target = tmp_path / "elsewhere.log"
    target.write_text("keep\n")
    (run_dir / "logs").mkdir()
    os.symlink(target, run_dir / "logs" / "refine.log")
    with pytest.raises(PermissionError, match="symlink"):
        PL.run(args(run_dir))
    assert fake.calls == [] and target.read_text() == "keep\n"
    assert "refine" not in PL.load(str(run_dir))["stages"]


def test_run_stage_makes_no_log_dir_under_a_forbidden_root(run_dir, fake, monkeypatch):
    """The stage log is checked before logs/ is made: a refused stage leaves no logs/ behind."""
    logs = os.path.join(os.path.realpath(str(run_dir)), "logs")
    monkeypatch.setattr(C, "FORBIDDEN_WRITE_ROOTS", C.FORBIDDEN_WRITE_ROOTS + (logs,))
    with pytest.raises(PermissionError, match="never writes under"):
        PL.run(args(run_dir))
    assert fake.calls == [] and not os.path.exists(logs)


def test_dry_run_spawns_nothing(run_dir, fake, capsys):
    assert PL.run(args(run_dir, dry_run=True)) == 0
    assert fake.calls == [] and not os.path.exists(run_dir / "pipeline.json")
    assert "refine" in capsys.readouterr().out


def test_skip_reads_decision_is_recorded_in_pipeline_json(run_dir, fake, tmp_path):
    assert PL.run(args(run_dir)) == 0
    frag_cmd = [c[1] for c in fake.calls if c[0] == "fragments"][0]
    assert "--skip-reads" in frag_cmd
    st = json.load(open(run_dir / "pipeline.json"))
    why = st["stages"]["fragments"]["decisions"]["--skip-reads"]
    assert "DESIGN 8.3" in why and "step 8 unrouted" in why and not why.startswith("--no-reads")
    att = [x for x in st["attempts"] if x["stage"] == "fragments"]
    assert att[0]["decisions"] == st["stages"]["fragments"]["decisions"]
    assert all("decisions" not in st["stages"][s] for s in PL.STAGES if s != "fragments")
    # --no-reads: the same flag; no stage uses the reads, so nothing goes to step 8
    d = tmp_path / "run_noreads"
    d.mkdir()
    C.write_json(str(d / "run.json"), {"sample": "S"})
    fake.run_dir = str(d)
    assert PL.run(args(d, no_reads=True, until="fragments")) == 0
    st = json.load(open(d / "pipeline.json"))
    assert "--skip-reads" in st["stages"]["fragments"]["argv"]
    why = st["stages"]["fragments"]["decisions"]["--skip-reads"]
    assert why.startswith("--no-reads: no stage uses the reads") and "step 8" not in why


# ------------------------------------------------- recruit head subsample vs cluster
def test_reads_cap_parsing():
    f = PL._reads_cap
    assert f(["recruit", "--reads"]) is None
    assert f(["--reads", "--reads-max-pairs", "1000"]) == 1000
    assert f(["--reads", "--reads-max-pairs=1000"]) == 1000
    assert f(["--reads", "--reads-max", "7"]) == 7 and f(["--reads-=7"]) == 7   # abbreviations
    assert f(["--reads-max-pairs", "5", "--reads-max-pairs", "0"]) == 0        # last one wins
    assert f(["--reads-max-pairs", "0", "--reads-max-pairs=5"]) == 5
    assert f(["--reads-max-pairs", "x"]) == "x" and f(["--reads-max-pairs"]) == ""
    assert f(["--reads", "1000", "--no-comp-cov"]) is None
    assert f(None) is None


def test_head_subsample_with_cluster_is_refused_before_anything_runs(run_dir, fake, capsys):
    for kw in ({}, {"dry_run": True}, {"until": "cluster"}, {"redo": "refine"}):
        for extra in ("--reads-max-pairs 1000", "--reads-max-pairs=1000", "--reads-max 1000"):
            with pytest.raises(PL.PlanRefused, match=r"read_assignments\.head1000\.parquet"):
                PL.run(args(run_dir, stage_args={"recruit": extra}, **kw))
    assert fake.calls == [] and not os.path.exists(run_dir / "pipeline.json")
    assert not os.path.exists(run_dir / "logs")
    assert capsys.readouterr().out == ""                 # refused before the plan is printed
    # 0 = the whole pool: allowed
    assert PL.run(args(run_dir, dry_run=True, stage_args={"recruit": "--reads-max-pairs 0"})) == 0


def test_head_subsample_is_allowed_when_cluster_reads_no_reads(run_dir, fake):
    cap = {"recruit": "--reads-max-pairs 1000"}
    assert PL.run(args(run_dir, dry_run=True, stage_args=cap, no_reads=True)) == 0
    assert PL.run(args(run_dir, dry_run=True, stage_args=dict(cap, cluster="--no-reads"))) == 0
    # an abbreviation cluster's argparse accepts counts too (test_cluster_no_reads_*)
    assert PL.run(args(run_dir, dry_run=True, stage_args=dict(cap, cluster="--no-read"))) == 0
    assert PL.run(args(run_dir, dry_run=True, stage_args=cap, only="recruit")) == 0
    assert fake.calls == []
    # stop before cluster: runs, and pipeline.json records recruit's argv
    assert PL.run(args(run_dir, stage_args=cap, until="fragments")) == 0
    assert [c[0] for c in fake.calls] == list(PL.STAGES[:PL.STAGES.index("cluster")])
    assert "--reads-max-pairs" in PL.load(str(run_dir))["stages"]["recruit"]["argv"]


def test_a_recorded_head_recruit_refuses_a_later_cluster(run_dir, fake):
    assert PL.run(args(run_dir, stage_args={"recruit": "--reads-max-pairs 1000"},
                       until="fragments")) == 0
    n = len(fake.calls)
    for kw in ({}, {"only": "cluster"}, {"redo": "fragments"}):
        with pytest.raises(PL.PlanRefused, match="recorded in pipeline.json"):
            PL.run(args(run_dir, **kw))
    # --args recruit=... does not apply when recruit is not rerun: the record decides
    with pytest.raises(PL.PlanRefused, match="recorded in pipeline.json"):
        PL.run(args(run_dir, stage_args={"recruit": "--reads-max-pairs 0"}))
    assert len(fake.calls) == n
    # rerunning recruit on the whole pool, or clustering contigs only, is allowed
    assert PL.run(args(run_dir, dry_run=True, redo="recruit")) == 0
    with pytest.raises(PL.PlanRefused, match="this run's recruit stage"):
        PL.run(args(run_dir, dry_run=True, redo="recruit",
                    stage_args={"recruit": "--reads-max-pairs 5"}))
    assert PL.run(args(run_dir, stage_args={"cluster": "--no-reads"})) == 0
    assert [c[0] for c in fake.calls][n:] == ["cluster", "cluster-merge", "cluster-pool", "clearinghouse"]
    assert "--no-reads" in fake.calls[n][1]


def test_an_adopted_recruit_is_not_checked(run_dir):
    st = PL.load(str(run_dir))
    st["stages"]["recruit"] = {"status": "done", "adopted": "x", "argv": None}
    assert PL.check_plan(st, args(run_dir), [("recruit", "skip (done)"), ("cluster", "run")]) == []
    assert PL.check_plan(st, args(run_dir), [("cluster", "run")]) == []   # no record at all


def test_a_noop_resume_after_a_head_pilot_is_not_refused(run_dir, fake):
    """cluster is 'skip (done)': nothing reads the reads, so nothing is checked (the fake
    recruit leaves no valid whole-pool section, so a check would refuse)."""
    assert PL.run(args(run_dir)) == 0
    assert PL.run(args(run_dir, only="recruit",
                       stage_args={"recruit": "--reads-max-pairs 5"})) == 0
    n = len(fake.calls)
    assert PL.run(args(run_dir)) == 0
    assert len(fake.calls) == n


def _plant_whole_pool(run_dir, db="db0123456789abcdef", *, section_db=None, done_db=None):
    """<run>/recruit as recruit leaves it after a whole-pool read stage (recruit.reads_paths and
    _stamp_fast, so recruit's own _reads_valid judges real files): read_assignments.parquet,
    reads/reads_all.done.json, and summary.json's db_key and 'reads' section."""
    from mag_pipeline import recruit as RC
    out = os.path.join(str(run_dir), "recruit")
    pqp, sec, done = RC.reads_paths(out, None)
    os.makedirs(os.path.dirname(done), exist_ok=True)
    with open(pqp, "wb") as fh:
        fh.write(b"PAR1 whole pool")
    C.write_json(done, {"key": {"db": done_db or db}, "parquet": RC._stamp_fast(pqp)})
    C.write_json(os.path.join(out, "summary.json"),
                 {"db_key": db, sec: {"db_key": section_db or db, "parquet": "x"}})
    return pqp


def test_a_valid_whole_pool_table_lets_cluster_follow_a_recorded_head_pilot(run_dir, fake,
                                                                            capsys):
    """A head pilot (--only recruit with a cap) after a whole-pool run: recruit keeps the
    whole-pool table of the same DB, so a later plan that does not rerun recruit may cluster that
    whole pool (printed and recorded as a note); recruit._reads_valid decides on the files."""
    assert PL.run(args(run_dir)) == 0
    pilot = {"recruit": "--reads-max-pairs 5"}
    assert PL.run(args(run_dir, only="recruit", stage_args=pilot)) == 0
    # the pilot's contig stage cleared recruit-qc's gate: cluster would be refused without it
    assert PL.gate_check(str(run_dir), "cluster")["state"] == "absent"
    assert PL.run(args(run_dir, only="recruit-qc")) == 0
    pqp = _plant_whole_pool(run_dir)          # after the fake recruit, which rewrote summary.json
    assert PL.whole_pool_reads_db(str(run_dir)) == "db0123456789abcdef"
    n = len(fake.calls)
    capsys.readouterr()
    assert PL.run(args(run_dir, only="cluster")) == 0
    assert [c[0] for c in fake.calls[n:]] == ["cluster"]
    out = capsys.readouterr().out
    assert "note: the recruit stage recorded in pipeline.json" in out
    assert "head5.parquet" in out and "clusters the whole pool, not the head subsample" in out
    st = PL.load(str(run_dir))
    notes = st["runs"][-1]["notes"]
    assert len(notes) == 2 and "db0123456789" in notes[0]
    assert notes[1].startswith("cluster: gate applied")              # recruit-qc's gate note
    assert "--reads-max-pairs" in st["stages"]["recruit"]["argv"]       # the record stays
    assert PL.run(args(run_dir, redo="fragments", dry_run=True)) == 0
    assert "note: " in capsys.readouterr().out
    # recruit rerun with a cap in the same plan: refused whatever the files say
    with pytest.raises(PL.PlanRefused, match="this run's recruit stage"):
        PL.run(args(run_dir, redo="recruit", dry_run=True, stage_args=pilot))
    # files recruit's own check rejects: refused
    os.remove(pqp)                                                        # parquet missing
    with pytest.raises(PL.PlanRefused, match="no whole-pool 'reads' section"):
        PL.run(args(run_dir, only="cluster", dry_run=True))
    pqp = _plant_whole_pool(run_dir)
    with open(pqp, "ab") as fh:                                           # stamp stale
        fh.write(b"rewritten")
    with pytest.raises(PL.PlanRefused, match="no whole-pool 'reads' section"):
        PL.run(args(run_dir, only="cluster", dry_run=True))
    for kw in ({"done_db": "otherdb"}, {"section_db": "otherdb"}):       # another DB
        _plant_whole_pool(run_dir, **kw)
        with pytest.raises(PL.PlanRefused, match="no whole-pool 'reads' section"):
            PL.run(args(run_dir, only="cluster", dry_run=True))
    sp = os.path.join(str(run_dir), "recruit", "summary.json")
    _plant_whole_pool(run_dir)
    summ = C.read_json(sp)
    for bad in ({"db_key": summ["db_key"], "reads_head5": summ["reads"]},   # only a head section
                {"reads": summ["reads"]}):                                   # no db_key
        C.write_json(sp, bad)
        with pytest.raises(PL.PlanRefused, match="no whole-pool 'reads' section"):
            PL.run(args(run_dir, only="cluster", dry_run=True))
    with open(sp, "w") as fh:
        fh.write("{not json")
    assert PL.whole_pool_reads_db(str(run_dir)) is None
    # a valid table again, but the recorded pilot did not finish: refused
    _plant_whole_pool(run_dir)
    assert PL.run(args(run_dir, only="cluster", dry_run=True)) == 0
    st = PL.load(str(run_dir))
    st["stages"]["recruit"]["status"] = "failed"
    PL.save(str(run_dir), st)
    with pytest.raises(PL.PlanRefused, match="'failed', not done"):
        PL.run(args(run_dir, only="cluster", dry_run=True))


# ------------------------------------------------------- recruit-qc's gate before steps 7-8
def test_a_full_run_checks_the_gate_before_fragments_and_cluster(run_dir, fake):
    """recruit-qc runs before them in the plan: both are checked when they start, and the passing
    check (the applied gate: m2 reverted, its one RECRUITED row GATE_REVERTED) is recorded."""
    assert PL.run(args(run_dir)) == 0
    st = PL.load(str(run_dir))
    for s in ("fragments", "cluster"):          # literally: not PL.GATE_STAGES's own word
        g = st["stages"][s]["gate"]
        assert (g["ok"], g["state"], g["reverted"], g["n_gate_reverted"]) == \
            (True, "applied", [MAGS[1]], 1)
        assert [x for x in st["attempts"] if x["stage"] == s][0]["gate"] == g
    assert all("gate" not in st["stages"][s]
               for s in ("refine", "checkm1-final", "checkm1-fixed", "recruit", "recruit-qc"))
    assert st["runs"][0]["notes"] == [
        f"{s}: recruit-qc runs before it in this plan, so recruit-qc's gate is checked when "
        f"{s} starts" for s in ("fragments", "cluster")]
    rows = C.read_tsv(os.path.join(str(run_dir), "recruit", "contig_assignments.tsv"))
    assert [r["status"] for r in rows] == ["UNCLASSIFIED", "RECRUITED", "GATE_REVERTED"]


def test_a_legacy_gate_is_refused_until_recruit_qc_runs_again(run_dir, fake, capsys):
    """R2A_B_H2O.v2's case: recruit-qc recorded done with a gate.json that has no contig_table
    record. Every plan that runs fragments or cluster without recruit-qc is refused before
    anything is printed (--allow-ungated-recruit does not pass it); recruit-qc again regates
    (the dry run of the next plan then shows the applied gate) and fragments runs."""
    fake.legacy_gate = True
    assert PL.run(args(run_dir, until="recruit-qc")) == 0
    n = len(fake.calls)
    capsys.readouterr()
    for kw in ({"until": "fragments"}, {"until": "fragments", "dry_run": True},
               {"only": "fragments"}, {"only": "cluster"}, {},
               {"until": "fragments", "allow_ungated_recruit": True}):
        with pytest.raises(PL.PlanRefused, match="'legacy'.*no contig_table record"):
            PL.run(args(run_dir, **kw))
    assert len(fake.calls) == n and capsys.readouterr().out == ""
    chk = PL.gate_check(str(run_dir), "fragments")
    assert (chk["ok"], chk["state"]) == (False, "legacy")
    assert chk["reason"].endswith("rerun recruit-qc (it reuses the CheckM2/GUNC outputs while "
                                  "qc/input_digest.json matches recruit/bins)")
    fake.legacy_gate = False
    assert PL.run(args(run_dir, redo="recruit-qc", until="fragments", dry_run=True)) == 0
    assert "note: fragments: recruit-qc runs before it" in capsys.readouterr().out
    assert PL.run(args(run_dir, only="recruit-qc")) == 0
    capsys.readouterr()
    assert PL.run(args(run_dir, until="fragments", dry_run=True)) == 0
    out = capsys.readouterr().out
    assert "fragments       run" in out
    assert "note: fragments: gate applied" in out and "1 RECRUITED rows -> GATE_REVERTED" in out
    assert PL.run(args(run_dir, until="fragments")) == 0
    assert [c[0] for c in fake.calls[n:]] == ["recruit-qc", "fragments"]
    assert PL.load(str(run_dir))["stages"]["fragments"]["gate"]["state"] == "applied"


def test_recruit_qc_skipped_on_purpose_needs_allow_ungated_recruit(run_dir, fake, capsys):
    assert PL.run(args(run_dir, until="recruit")) == 0
    n = len(fake.calls)
    for kw in ({"only": "fragments"}, {"only": "cluster"}, {"only": "fragments",
                                                             "dry_run": True}):
        with pytest.raises(PL.PlanRefused, match="recruit-qc has not run on this contig table"):
            PL.run(args(run_dir, **kw))
    assert len(fake.calls) == n
    capsys.readouterr()
    assert PL.run(args(run_dir, only="fragments", allow_ungated_recruit=True)) == 0
    assert "allowed by --allow-ungated-recruit" in capsys.readouterr().out
    g = PL.load(str(run_dir))["stages"]["fragments"]["gate"]
    assert (g["state"], g["allowed_by"]) == ("absent", "--allow-ungated-recruit")
    # the flag passes only an absent gate: a stale one (table edited after the gate) is refused
    assert PL.run(args(run_dir, only="recruit-qc")) == 0
    p = os.path.join(str(run_dir), "recruit", "contig_assignments.tsv")
    with open(p, "a") as fh:
        fh.write("\n")
    with pytest.raises(PL.PlanRefused, match="'stale'.*is not the gated table"):
        PL.run(args(run_dir, only="fragments", allow_ungated_recruit=True))
    # recruit-qc would refuse that table too: the reason names the contig stage as the remedy
    assert "recruit-qc cannot repair this" in PL.gate_check(str(run_dir), "fragments")["reason"]


def test_allow_ungated_recruit_never_passes_an_incomplete_gate(run_dir, fake):
    """--allow-ungated-recruit passes only 'absent': gate.json deleted after an applied gate
    ('incomplete': gate outputs without gate.json) stays refused by gate_check and when the plan
    is made, for fragments and for cluster, flag or not."""
    assert PL.run(args(run_dir, until="recruit-qc")) == 0
    os.remove(os.path.join(str(run_dir), "recruit", "qc", "gate.json"))
    n = len(fake.calls)
    for allow in (False, True):
        for stage in ("fragments", "cluster"):
            chk = PL.gate_check(str(run_dir), stage, allow_ungated=allow)
            assert (chk["ok"], chk["state"]) == (False, "incomplete") and "allowed_by" not in chk
            with pytest.raises(PL.PlanRefused, match=f"{stage}: recruit-qc's gate is "
                                                     "'incomplete'"):
                PL.run(args(run_dir, only=stage, allow_ungated_recruit=allow))
    assert len(fake.calls) == n


def test_a_recruit_rerun_clears_the_gate_so_recruit_qc_must_follow(run_dir, fake):
    """The driver's reaction to a cleared gate. The clearing here is the fake recruit's own
    (_plant_step6); test_recruit pins that recruit_contigs clears the gate state."""
    assert PL.run(args(run_dir)) == 0
    assert PL.run(args(run_dir, only="recruit")) == 0     # the contig stage again: gate cleared
    assert PL.gate_check(str(run_dir), "fragments")["state"] == "absent"
    with pytest.raises(PL.PlanRefused, match="recruit-qc has not run"):
        PL.run(args(run_dir, redo="fragments"))
    # a plan that runs recruit but not recruit-qc before fragments: refused (recruit clears it)
    st = PL.load(str(run_dir))
    st["stages"]["recruit"]["status"] = st["stages"]["fragments"]["status"] = "failed"
    PL.save(str(run_dir), st)
    with pytest.raises(PL.PlanRefused, match="recruit runs in this plan and clears"):
        PL.run(args(run_dir, until="fragments", dry_run=True))
    assert PL.run(args(run_dir, until="fragments", dry_run=True,
                       allow_ungated_recruit=True)) == 0
    # --redo recruit reruns recruit-qc after it: fragments and cluster pass when they start
    n = len(fake.calls)
    assert PL.run(args(run_dir, redo="recruit")) == 0
    assert [c[0] for c in fake.calls[n:]] == ["recruit", "recruit-qc", "fragments", "cluster",
                                           "cluster-merge", "cluster-pool", "clearinghouse"]
    assert PL.load(str(run_dir))["stages"]["cluster"]["gate"]["state"] == "applied"


def test_a_gate_broken_during_the_run_stops_it_before_fragments(run_dir, fake):
    """recruit-qc runs in the plan, so fragments is checked only when it starts: a recruit-qc
    that leaves a legacy gate.json (exit 0) stops the run there with GATE_EXIT; fragments is not
    spawned and the run record holds the refusal."""
    fake.legacy_gate = True
    assert PL.run(args(run_dir)) == PL.GATE_EXIT
    assert [c[0] for c in fake.calls] == list(PL.STAGES[:5])
    st = PL.load(str(run_dir))
    ref = st["runs"][-1]["refused"]
    assert ref["stage"] == "fragments" and ref["gate"]["state"] == "legacy"
    assert "fragments" not in st["stages"] and st["stages"]["recruit-qc"]["status"] == "done"
    assert "| fragments | not run |" in open(run_dir / "PIPELINE_REPORT.md").read()


def test_cluster_is_refused_when_the_gate_breaks_after_fragments(run_dir, monkeypatch):
    """recruit-qc, fragments and cluster in one plan: cluster is checked again right before it
    starts, whether or not fragments left a pool.json. The table rewritten while fragments runs
    (by hand, or an older recruit that does not clear the gate) makes the gate 'stale': the run
    stops with GATE_EXIT before cluster is spawned, and the refusal names the contig stage as
    the remedy (recruit-qc would refuse that table)."""
    table = os.path.join(str(run_dir), "recruit", "contig_assignments.tsv")

    class Breaking(FakeSpawn):
        def __call__(self, cmd, log_path, cwd):
            out = super().__call__(cmd, log_path, cwd)
            if cmd[cmd.index("mag_pipeline") + 1] == "fragments":
                with open(table, "a") as fh:
                    fh.write("\n")
            return out
    f = Breaking(run_dir)
    monkeypatch.setattr(PL, "_spawn", f)
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 500.0)
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"files": {}})
    assert PL.run(args(run_dir)) == PL.GATE_EXIT
    assert [c[0] for c in f.calls] == ["refine", "checkm1-final", "checkm1-fixed", "recruit",
                                       "recruit-qc", "fragments"]
    assert not os.path.exists(os.path.join(str(run_dir), "fragments", "pool.json"))
    st = PL.load(str(run_dir))
    ref = st["runs"][-1]["refused"]
    assert (ref["stage"], ref["gate"]["state"], ref["gate"]["ok"]) == ("cluster", "stale", False)
    assert "recruit-qc cannot repair this" in ref["gate"]["reason"]
    assert st["stages"]["fragments"]["status"] == "done" and "cluster" not in st["stages"]


def test_cluster_needs_a_step7_pool_built_from_the_current_table(run_dir, fake):
    """Before cluster, fragments/pool.json (when present) must record the current contig
    table's sha256: at plan time, and when cluster starts after fragments in the same plan."""
    assert PL.run(args(run_dir)) == 0
    pj = os.path.join(str(run_dir), "fragments", "pool.json")
    sha = PL.gate_check(str(run_dir), "fragments")["table_sha256"]
    C.write_json(pj, {"inputs": {"step6_stamp": {"sha256": "0" * 64}}})
    with pytest.raises(PL.PlanRefused, match="pool.json was built from another contig table"):
        PL.run(args(run_dir, redo="cluster"))
    assert PL.gate_check(str(run_dir), "fragments")["ok"]          # step 7 itself is not judged
    n = len(fake.calls)
    assert PL.run(args(run_dir, redo="fragments")) == PL.GATE_EXIT  # the fake leaves pool.json
    assert [c[0] for c in fake.calls[n:]] == ["fragments"]
    assert PL.load(str(run_dir))["runs"][-1]["refused"]["stage"] == "cluster"
    C.write_json(pj, {"inputs": {"step6_stamp": {"sha256": sha}}})
    assert PL.run(args(run_dir, redo="cluster")) == 0
    g = PL.load(str(run_dir))["stages"]["cluster"]["gate"]
    assert g["fragments_pool_step6_sha256"] == sha == g["table_sha256"]


def test_gate_check_cli(run_dir, fake, capsys):
    from mag_pipeline import __main__ as M
    base = ["pipeline", "gate-check", "--run-dir", str(run_dir)]

    def cli(extra=()):
        with pytest.raises(SystemExit) as exc:
            M.main(base + list(extra))
        return exc.value.code, json.loads(capsys.readouterr().out)

    code, out = cli()
    assert (code, out["state"], out["ok"]) == (0, "no_recruit", True)
    assert PL.run(args(run_dir, until="recruit")) == 0
    capsys.readouterr()
    code, out = cli(["--stage", "cluster"])
    assert (code, out["state"], out["stage"]) == (PL.GATE_EXIT, "absent", "cluster")
    assert cli(["--allow-ungated-recruit"])[0] == 0
    assert PL.run(args(run_dir, only="recruit-qc")) == 0
    capsys.readouterr()
    code, out = cli()
    assert (code, out["state"], out["reverted"]) == (0, "applied", [MAGS[1]])
    assert not os.path.exists(os.path.join(str(run_dir), "fragments"))   # writes nothing


def test_cluster_no_reads_abbreviations_follow_clusters_parser(run_dir):
    """cluster_reads_off reads --no-reads as cluster's own argparse does: every token it accepts
    ('--no-r' .. '--no-reads') parses to no_reads in cluster.add_cli's parser (a new cluster
    option starting with '--no-r' would break this)."""
    from mag_pipeline import cluster as CL
    ap = argparse.ArgumentParser()
    CL.add_cli(ap.add_subparsers(dest="cmd"))
    for tok in ("--no-r", "--no-re", "--no-rea", "--no-read", "--no-reads"):
        assert ap.parse_args(["cluster", "--run-dir", "x", tok]).no_reads is True
        assert PL.cluster_reads_off(args(run_dir, stage_args={"cluster": tok}))
    assert ap.parse_args(["cluster", "--run-dir", "x", "--no-build"]).no_reads is False
    for extra in ("--no-b", "--no-build", "--no-", "--reads1 r1.fq", ""):
        assert not PL.cluster_reads_off(args(run_dir, stage_args={"cluster": extra}))
    assert PL.cluster_reads_off(args(run_dir, no_reads=True))


def test_skip_reads_reason_follows_cluster_no_reads(run_dir, fake, tmp_path):
    """--args 'cluster=--no-reads' (or an abbreviation): the recorded reason says the reads stay
    in step 6, never that they go to step 8."""
    for i, tok in enumerate(("--no-reads", "--no-read")):
        a = args(run_dir, stage_args={"cluster": tok})
        assert PL.stage_decisions("fragments", a) == {
            "--skip-reads": PL.SKIP_READS_WHY_CLUSTER_NO_READS}
        d = tmp_path / f"run_cl{i}"
        d.mkdir()
        C.write_json(str(d / "run.json"), {"sample": "S"})
        fake.run_dir = str(d)
        assert PL.run(args(d, stage_args={"cluster": tok})) == 0
        st = json.load(open(d / "pipeline.json"))
        why = st["stages"]["fragments"]["decisions"]["--skip-reads"]
        assert why == PL.SKIP_READS_WHY_CLUSTER_NO_READS and "step 8" not in why
        assert "--reads" in st["stages"]["recruit"]["argv"]
        assert st["stages"]["cluster"]["argv"][-1] == tok
    assert "step 8" not in PL.SKIP_READS_WHY_NO_READS


def test_cli_exits_with_the_refusal(run_dir, fake):
    from mag_pipeline import __main__ as M
    base = ["pipeline", "run", "--run-dir", str(run_dir), "--dry-run",
            "--args", "recruit=--reads-max-pairs 1000"]
    with pytest.raises(SystemExit) as exc:
        M.main(base)
    assert str(exc.value).startswith("pipeline run refused: this run's recruit stage")
    with pytest.raises(SystemExit) as exc:
        M.main(base + ["--until", "fragments"])
    assert exc.value.code == 0
    assert fake.calls == [] and not os.path.exists(run_dir / "pipeline.json")


# ---------------------------------------------------------------------------- memory
def test_wait_for_memory(monkeypatch):
    seq = iter([10.0, 20.0, 60.0])
    monkeypatch.setattr(PL, "mem_available_gb", lambda: next(seq))
    monkeypatch.setattr(PL.time, "sleep", lambda s: None)
    assert PL.wait_for_memory("refine", 15, 40, max_wait_h=1) == 60.0
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 10.0)
    assert PL.wait_for_memory("cluster", None, 40, max_wait_h=0) == 10.0   # guards itself
    with pytest.raises(RuntimeError, match="stayed below 55 GB"):
        PL.wait_for_memory("refine", 15, 40, max_wait_h=0)


def test_stage_tables_cover_every_stage():
    for s in ("init",) + PL.STAGES:
        assert s in PL.EXPECT_GB and s in PL.OUTPUTS


def test_run_record_code_provenance_covers_refdb(run_dir, monkeypatch):
    """The driver keeps no per-stage module list: its run record hashes every module of the
    package (common.code_provenance), so refdb.py (used by fragments and cluster) is covered."""
    monkeypatch.setattr(PL, "_spawn", FakeSpawn(run_dir))
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 500.0)
    assert PL.run(args(run_dir, until="refine")) == 0
    files = json.load(open(run_dir / "pipeline.json"))["runs"][0]["code"]["files"]
    assert {f"mag_pipeline/{m}.py" for m in ("refdb", "fragsearch", "fragments", "cluster",
                                             "recruit", "pipeline")} <= set(files)
    assert all(len(v["sha256"]) == 64 for v in files.values())


def test_cli_registers_the_pipeline_command():
    from mag_pipeline import __main__ as M
    with pytest.raises(SystemExit):
        M.main(["pipeline", "-h"])


def test_adopt_counts_stages_run_by_hand(run_dir, fake):
    for o in PL.OUTPUTS["refine"] + PL.OUTPUTS["checkm1-final"]:
        p = os.path.join(str(run_dir), o)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "w").close()
    st = PL.load(str(run_dir))
    assert dict(PL.plan(str(run_dir), st, args(run_dir)))["refine"] == "run"
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
    assert got["refine"] == got["checkm1-final"] == "skip (adopted)"
    assert got["checkm1-fixed"] == "run"                 # no outputs to recognise it by
    assert PL.run(args(run_dir, adopt=True)) == 0
    assert [c[0] for c in fake.calls] == list(PL.STAGES[2:])
    assert PL.load(str(run_dir))["stages"]["refine"]["adopted"]
