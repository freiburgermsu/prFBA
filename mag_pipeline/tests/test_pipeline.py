"""Tests of mag_pipeline.pipeline (the end-to-end driver): planning, argv, bookkeeping, the
memory wait and the report. Stages are never really spawned: _spawn is replaced by a fake that
writes each stage's outputs, and greedy's step-8 check by one that accepts the fake step 8."""
import argparse
import importlib
import json
import os

import pytest

from mag_pipeline import clearinghouse as CH
from mag_pipeline import common as C
from mag_pipeline import greedy as GR
from mag_pipeline import pipeline as PL
from mag_pipeline import runs as RU

# lane_of from THIS folder's conftest, loaded by path: tests/conftest.py is also a top-level
# "conftest" module, and in a run that lists both folders the bare import could get that one.
import importlib.util as _ilu  # noqa: E402
_cf_spec = _ilu.spec_from_file_location(
    "_magp_tests_conftest", os.path.join(os.path.dirname(os.path.abspath(__file__)), "conftest.py"))
_cf = _ilu.module_from_spec(_cf_spec)
_cf_spec.loader.exec_module(_cf)
lane_of = _cf.lane_of

#: greedy's own step-8 check (records, flags, file order and step-6/7 stamps of clusters/work)
REAL_STEP8_PROBLEMS = GR.step8_problems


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
            _plant_records(self.run_dir, stage)
        return 0, 1.5


GREEDY_KEY = "gkey-test"


def _plant_records(run_dir, stage):
    """What the greedy tail's real stages leave beside their OUTPUTS and the driver reads (landing 2): greedy's build
    and format records at today's versions (and its key), the pool's _meta.greedy_key, clearinghouse's export.json
    at export version 2 (no no-hit reads)."""
    if stage == "greedy":
        g = os.path.join(run_dir, "greedy")
        rec = C.read_json(os.path.join(g, "summary.json"))
        C.write_json(os.path.join(g, "summary.json"), dict(rec, version=GR.VERSIONS["format"], key=GREEDY_KEY,
                                                           params=_a1_params()))
        C.write_json(os.path.join(g, "build", "build.json"), {"version": GR.VERSIONS["build"], "key": "bkey"})
    elif stage == "cluster-pool":
        p = os.path.join(run_dir, "pool", "manifest.json")
        rec = C.read_json(p)
        key = (C.read_json(os.path.join(run_dir, "greedy", "summary.json")) if os.path.isfile(
            os.path.join(run_dir, "greedy", "summary.json")) else {}).get("key")
        C.write_json(p, dict(rec, _meta={"clusters_subdir": PL.POOL_CLUSTERS_SUBDIR, "greedy_key": key}))
    elif stage == "clearinghouse":
        table = f"{PL.POOL_CLUSTERS_SUBDIR}/fragment_clusters.parquet"
        for rel in (table, "clusters/work/pool.npz"):          # the export's inputs, stamped as export() does
            p = os.path.join(run_dir, rel)
            if not os.path.exists(p):
                os.makedirs(os.path.dirname(p), exist_ok=True)
                with open(p, "wb") as fh:
                    fh.write(rel.encode())
        C.write_json(os.path.join(run_dir, "clearinghouse", "export.json"),
                     {"stage": "clearinghouse export", "export_version": CH.EXPORT_VERSION,
                      "clusters_subdir": PL.POOL_CLUSTERS_SUBDIR, "rule": {"route_column": True},
                      "read_pairs": {"n": 0},
                      "inputs": {rel: C.file_stamp(os.path.join(run_dir, rel)) for rel in (table,
                                                                                         "clusters/work/pool.npz")}})


#: the A1 bar the tests below flip from: Andrew's of 2026-12-16 (a1_bar.py's comments); bar_1216 pins it on cpg_pool,
#: so a flip of an a1_bar.py constant is one line and no test edit (amendment 1)
BAR_1216 = dict(A1_CONTIG_MIN_COLS=500, A1_CONTIG_MIN_IDENTITY=None, A1_EXCLUDE_GATE_REVERTED=False,
                A1_PAIR_BAR=(0.80, 0.96))


@pytest.fixture
def bar_1216(monkeypatch):
    from mag_pipeline import cpg_pool as Q
    for k, v in BAR_1216.items():
        monkeypatch.setattr(Q, k, v)


def _a1_params(**flip):
    """greedy/summary.json's params as the format records the A1 bar (greedy.spec_format: params.nohit_rules.a1),
    today's (cpg_pool.a1_params) unless flip changes keys."""
    from mag_pipeline import cpg_pool as Q
    return {"nohit_rules": {"a1": {**Q.a1_params(), "credit_kind": Q.A1_CREDIT_KIND, **flip}}}


def _fake_step8_problems(run_dir):
    """greedy.step8_problems for FakeSpawn's step 8, which leaves only cluster's OUTPUTS
    (clusters/work/tophits.json), not the records and files the real check reads
    (REAL_STEP8_PROBLEMS refuses it: test_greedy_is_refused_at_start_by_the_real_step8_check):
    ready once that file exists."""
    o = PL.OUTPUTS["cluster"][0]
    return [] if os.path.exists(os.path.join(run_dir, o)) else [f"{o} is missing"]


@pytest.fixture
def fake(run_dir, monkeypatch):
    f = FakeSpawn(run_dir)
    monkeypatch.setattr(PL, "_spawn", f)
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 500.0)
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"files": {}})
    monkeypatch.setattr(GR, "step8_problems", _fake_step8_problems)
    # no lane reserve, whatever MAGP_LANE_STATUS the shell has (the reserve: test_wait_for_memory_*)
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: 0.0))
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


def test_step8_and_later_stage_argv(run_dir):
    """cluster stops at step 8's top hits; greedy clusters them; cluster-pool and clearinghouse
    read greedy/ (POOL_CLUSTERS_SUBDIR); --args still come last."""
    rd = str(run_dir)
    a = args(run_dir)
    assert PL.POOL_CLUSTERS_SUBDIR == "greedy"
    assert PL.stage_argv("cluster", a) == ["cluster", "--run-dir", rd, "--threads", "8",
                                           "--stop-after", "tophits"]
    assert PL.stage_argv("cluster", args(run_dir, no_reads=True))[-3:] == [
        "--stop-after", "tophits", "--no-reads"]
    assert PL.stage_argv("greedy", a) == ["greedy", "--run-dir", rd, "--threads", "8"]
    assert PL.stage_argv("cluster-pool", a) == ["cluster-pool", "--run-dir", rd, "--threads", "8",
                                                "--clusters-subdir", "greedy"]
    assert PL.stage_argv("clearinghouse", a) == ["clearinghouse", "local", "--run-dir", rd,
                                                 "--threads", "8", "--clusters-subdir", "greedy"]
    b = args(run_dir, threads=12, stage_args={"greedy": "--redo build", "cluster": "--redo map"})
    assert PL.stage_argv("greedy", b) == ["greedy", "--run-dir", rd, "--threads", "12", "--redo",
                                          "build"]
    assert PL.stage_argv("cluster", b)[-4:] == ["--stop-after", "tophits", "--redo", "map"]


#: the module whose add_cli registers each stage's command (__main__.main registers them all)
STAGE_CLI_MODULE = {"init": "synth", "refine": "refine", "checkm1-final": "refine",
                    "checkm1-fixed": "refine", "recruit": "recruit", "recruit-qc": "recruit",
                    "fragments": "fragments", "cluster": "cluster", "greedy": "greedy",
                    "cluster-pool": "cluster_pool", "clearinghouse": "clearinghouse"}


def _every_stage_argv(run_dir):
    """[(stage, argv)] the driver can spawn: init both ways, every stage with and without
    --no-reads."""
    out = [("init", PL.stage_argv("init", args(run_dir, init=["sample=S1", "bins-src=/x/bins",
                                                              "assembly=/x/asm.fa"]))),
           ("init", PL.stage_argv("init", args(run_dir, salterns_sample="R2A")))]
    for no_reads in (False, True):
        out += [(s, PL.stage_argv(s, args(run_dir, no_reads=no_reads))) for s in PL.STAGES]
    return out


def test_every_stage_argv_parses_with_its_stage_cli(run_dir, capsys):
    """Each argv the driver spawns parses with its stage module's own add_cli: a flag typo in
    stage_argv, or a flag the stage does not have, fails here, not when the stage starts."""
    assert set(STAGE_CLI_MODULE) == {"init", *PL.STAGES}
    ap = argparse.ArgumentParser(prog="python -m mag_pipeline")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for m in sorted(set(STAGE_CLI_MODULE.values())):
        importlib.import_module(f"mag_pipeline.{m}").add_cli(sub)
    bad = {}
    for s, argv in _every_stage_argv(run_dir):
        assert argv[0] == s
        try:
            ap.parse_args(argv)
        except SystemExit:
            bad[s] = capsys.readouterr().err.strip().splitlines()[-1]
    assert bad == {}

    def parse(stage, **kw):
        return ap.parse_args(PL.stage_argv(stage, args(run_dir, **kw)))
    rd = str(run_dir)
    c = parse("cluster")
    assert (c.run_dir, c.threads, c.stop_after, c.no_reads) == (rd, 8, "tophits", False)
    assert parse("cluster", no_reads=True).no_reads is True
    g = parse("greedy")
    assert (g.cmd, g.run_dir, g.threads, g.redo, g.stop_after) == ("greedy", rd, 8, None, None)
    cp = parse("cluster-pool")
    assert (cp.cmd, cp.run_dir, cp.clusters_subdir, cp.dry_run) == ("cluster-pool", rd, "greedy",
                                                                    False)
    ch = parse("clearinghouse")
    assert (ch.cmd, ch.action, ch.run_dir, ch.threads, ch.clusters_subdir) == (
        "clearinghouse", "local", rd, 8, "greedy")


class _Parsed(Exception):
    """Carries the namespace __main__.main parsed, before it runs the command."""


def _parse_with_main(argv, monkeypatch):
    """argv parsed by `python -m mag_pipeline`'s own parser (__main__.main, with the commands of
    every module in STAGE_MODULES), without running the command; argparse's SystemExit when it
    does not parse."""
    from mag_pipeline import __main__ as M
    real = argparse.ArgumentParser.parse_args

    def grab(self, args=None, namespace=None):
        raise _Parsed(real(self, args, namespace))
    with monkeypatch.context() as m:
        m.setattr(argparse.ArgumentParser, "parse_args", grab)
        try:
            M.main(list(argv))
        except _Parsed as got:
            return got.args[0]
    raise AssertionError("__main__.main returned without parsing its argv")


def test_every_stage_argv_parses_with_python_m_mag_pipeline(run_dir, monkeypatch, capsys):
    """The driver spawns `python -m mag_pipeline <argv>` (run_stage): every stage's command must
    be registered through __main__.STAGE_MODULES (PLAN.md, Design: greedy is), or the stage
    exits 2 before it starts."""
    bad = {}
    for s, argv in _every_stage_argv(run_dir):
        try:
            assert _parse_with_main(argv, monkeypatch).cmd == s
        except SystemExit:
            bad[s] = capsys.readouterr().err.strip().splitlines()[-1]
    assert bad == {}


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
                                                     "cluster", "greedy", "cluster-pool", "clearinghouse"]
    assert "cluster-merge" not in PL.STAGES          # left the driver with k-means (2026-12-11)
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
    # one section per later stage's output; k-means' clusters/summary.json is no longer one
    for o in ("clusters/work/tophits.json", "greedy/summary.json", "pool/manifest.json",
              "clearinghouse/summary.json"):
        assert f"(`{o}`)" in rep
    assert "clusters/summary.json" not in rep and "Steps 8-9" not in rep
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
                                              "greedy", "cluster-pool", "clearinghouse"]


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
    """... and the plan stops at cluster: greedy needs step 8's read-pair map, so a --no-reads plan that runs greedy is
    refused before anything runs (test_no_reads_plan_stops_at_cluster)."""
    cap = {"recruit": "--reads-max-pairs 1000"}
    assert PL.run(args(run_dir, dry_run=True, stage_args=cap, no_reads=True, until="cluster")) == 0
    assert PL.run(args(run_dir, dry_run=True, stage_args=dict(cap, cluster="--no-reads"), until="cluster")) == 0
    # an abbreviation cluster's argparse accepts counts too (test_cluster_no_reads_*)
    assert PL.run(args(run_dir, dry_run=True, stage_args=dict(cap, cluster="--no-read"), until="cluster")) == 0
    with pytest.raises(PL.PlanRefused, match="greedy runs after cluster in this plan, but cluster gets --no-reads"):
        PL.run(args(run_dir, dry_run=True, stage_args=dict(cap, cluster="--no-read")))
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
    # rerunning recruit on the whole pool, or clustering contigs only and stopping there, is allowed
    assert PL.run(args(run_dir, dry_run=True, redo="recruit")) == 0
    with pytest.raises(PL.PlanRefused, match="this run's recruit stage"):
        PL.run(args(run_dir, dry_run=True, redo="recruit",
                    stage_args={"recruit": "--reads-max-pairs 5"}))
    with pytest.raises(PL.PlanRefused, match="greedy runs after cluster"):
        PL.run(args(run_dir, stage_args={"cluster": "--no-reads"}))
    assert len(fake.calls) == n
    assert PL.run(args(run_dir, stage_args={"cluster": "--no-reads"}, until="cluster")) == 0
    assert [c[0] for c in fake.calls][n:] == ["cluster"]
    assert "--no-reads" in fake.calls[n][1]


def test_no_reads_plan_stops_at_cluster(run_dir, fake):
    """greedy runs taxfold's chain unchanged, which reads step 8's contig and read-pair maps: a plan that runs greedy
    after a cluster stage with --no-reads (the driver's, or --args) is refused before anything runs or is printed;
    stopping at cluster is allowed, and so is a plan in which cluster does not run (the gate then judges the recorded
    step 8: greedy.step8_kinds)."""
    for kw in ({"no_reads": True}, {"stage_args": {"cluster": "--no-reads"}}):
        with pytest.raises(PL.PlanRefused, match="Stop at cluster \\(--until cluster\\), or drop --no-reads"):
            PL.run(args(run_dir, dry_run=True, **kw))
        assert PL.run(args(run_dir, dry_run=True, until="cluster", **kw)) == 0
    assert fake.calls == []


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
    """recruit-qc runs before them in the plan: fragments, cluster and greedy are checked when
    they start, and the passing check (the applied gate: m2 reverted, its one RECRUITED row
    GATE_REVERTED; for greedy also step 8, greedy.step8_problems) is recorded."""
    assert PL.run(args(run_dir)) == 0
    st = PL.load(str(run_dir))
    for s in ("fragments", "cluster", "greedy"):          # literally: not PL.GATE_STAGES's own word
        g = st["stages"][s]["gate"]
        assert (g["ok"], g["state"], g["reverted"], g["n_gate_reverted"]) == \
            (True, "applied", [MAGS[1]], 1)
        assert [x for x in st["attempts"] if x["stage"] == s][0]["gate"] == g
        assert g.get("step8") == ("ok" if s == "greedy" else None)
    assert all("gate" not in st["stages"][s]
               for s in ("refine", "checkm1-final", "checkm1-fixed", "recruit", "recruit-qc",
                         "cluster-pool", "clearinghouse"))
    assert st["runs"][0]["notes"] == [
        f"{s}: recruit-qc runs before it in this plan, so recruit-qc's gate is checked when "
        f"{s} starts" for s in ("fragments", "cluster", "greedy")]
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
                                           "greedy", "cluster-pool", "clearinghouse"]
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
    # greedy reads step 8 built from that pool: the same check when it runs without cluster
    with pytest.raises(PL.PlanRefused, match="^greedy: fragments/pool.json was built from "
                                             "another contig table.*greedy would join"):
        PL.run(args(run_dir, only="greedy"))
    assert PL.gate_check(str(run_dir), "fragments")["ok"]          # step 7 itself is not judged
    n = len(fake.calls)
    assert PL.run(args(run_dir, redo="fragments")) == PL.GATE_EXIT  # the fake leaves pool.json
    assert [c[0] for c in fake.calls[n:]] == ["fragments"]
    assert PL.load(str(run_dir))["runs"][-1]["refused"]["stage"] == "cluster"
    C.write_json(pj, {"inputs": {"step6_stamp": {"sha256": sha}}})
    assert PL.run(args(run_dir, redo="cluster")) == 0
    g = PL.load(str(run_dir))["stages"]["cluster"]["gate"]
    assert g["fragments_pool_step6_sha256"] == sha == g["table_sha256"]


def test_gate_check_greedy_also_needs_step8_ready(run_dir, monkeypatch, capsys):
    """gate_check('greedy') passes recruit-qc's gate, then asks greedy.step8_problems: any problem
    refuses (listed under 'step8'; the reason says to redo step 8), none passes (step8 'ok').
    Only greedy asks by default, check_step8=False skips it, and a refused recruit gate is
    reported without asking. The gate-check CLI does the same (exit GATE_EXIT)."""
    from mag_pipeline import __main__ as M
    rd = str(run_dir)
    calls = []
    probs = ["clusters/work/map.json is missing or unreadable", "clusters/work/pool.npz is missing"]
    monkeypatch.setattr(GR, "step8_problems", lambda d: calls.append(d) or list(probs))
    chk = PL.gate_check(rd, "greedy")
    assert (chk["ok"], chk["state"], chk["step8"]) == (False, "no_recruit", probs)
    assert chk["reason"].startswith("step 8 is not ready for the greedy stage: "
                                    + "; ".join(probs) + ". Redo step 8")
    assert "--stop-after tophits" in chk["reason"] and calls == [rd]
    with pytest.raises(SystemExit) as exc:
        M.main(["pipeline", "gate-check", "--run-dir", rd, "--stage", "greedy"])
    out = json.loads(capsys.readouterr().out)
    assert (exc.value.code, out["ok"], out["step8"]) == (PL.GATE_EXIT, False, probs)
    probs.clear()
    chk = PL.gate_check(rd, "greedy")
    assert (chk["ok"], chk["state"], chk["step8"]) == (True, "no_recruit", "ok")
    n = len(calls)
    for chk in (PL.gate_check(rd, "fragments"), PL.gate_check(rd, "cluster"),
                PL.gate_check(rd, "greedy", check_step8=False)):
        assert chk["ok"] and "step8" not in chk
    assert len(calls) == n
    # recruit-qc's gate refused (absent: recruit ran, recruit-qc did not): step 8 is not asked
    _plant_step6(rd)
    probs.append("x")
    chk = PL.gate_check(rd, "greedy")
    assert (chk["ok"], chk["state"]) == (False, "absent") and "step8" not in chk
    assert "recruit-qc has not run" in chk["reason"] and len(calls) == n


def test_check_gate_plan_checks_step8_now_unless_step7_or_8_runs_first(run_dir, monkeypatch):
    """At plan time greedy's step 8 is checked unless fragments or cluster runs before it in the
    plan (then a note says it is checked when greedy starts); a cluster done or adopted does not
    defer it."""
    calls = []
    monkeypatch.setattr(GR, "step8_problems", lambda d: calls.append(d) or ["p"])
    rd, st, a = str(run_dir), PL.load(str(run_dir)), args(run_dir)
    tail = [("greedy", "run"), ("cluster-pool", "run"), ("clearinghouse", "run")]
    for ups in (["cluster"], ["fragments"], ["fragments", "cluster"]):
        steps = [(s, "run" if s in ups else "skip (done)") for s in ("fragments", "cluster")]
        notes = PL.check_gate_plan(rd, st, a, steps + tail)
        assert (f"greedy: {', '.join(sorted(ups))} runs before it in this plan, so step 8 is "
                "checked when greedy starts") in notes
    assert calls == []
    for act in ("skip (done)", "skip (adopted)"):
        with pytest.raises(PL.PlanRefused, match=r"^greedy: step 8 is not ready for the greedy "
                                                 r"stage: p\. Redo step 8"):
            PL.check_gate_plan(rd, st, a, [("fragments", "skip (done)"), ("cluster", act)] + tail)
    assert calls == [rd, rd]
    monkeypatch.setattr(GR, "step8_problems", lambda d: [])
    assert PL.check_gate_plan(rd, st, a, [("cluster", "skip (adopted)")] + tail) == [
        f"greedy: {PL.gate_check(rd, 'greedy')['reason']}"]


def test_greedy_is_checked_when_it_starts_after_step8_runs(run_dir, fake, monkeypatch, capsys):
    """cluster done: greedy's step 8 is checked when the plan is made (refused). cluster in the
    plan: the check is deferred (note) and made when greedy starts, which stops the run with
    GATE_EXIT before greedy is spawned (the refusal recorded); once step 8 has no problems,
    greedy and the later stages run and the passing check is recorded."""
    assert PL.run(args(run_dir, until="cluster")) == 0
    n = len(fake.calls)
    calls, probs = [], ["clusters/work/contigs.paf.gz is newer than map.json"]
    monkeypatch.setattr(GR, "step8_problems", lambda d: calls.append(d) or list(probs))
    with pytest.raises(PL.PlanRefused, match="^greedy: step 8 is not ready"):
        PL.run(args(run_dir))
    assert len(calls) == 1 and len(fake.calls) == n
    capsys.readouterr()
    assert PL.run(args(run_dir, redo="cluster", dry_run=True)) == 0
    assert ("note: greedy: cluster runs before it in this plan, so step 8 is checked when greedy "
            "starts") in capsys.readouterr().out
    assert len(calls) == 1
    assert PL.run(args(run_dir, redo="cluster")) == PL.GATE_EXIT
    assert [c[0] for c in fake.calls[n:]] == ["cluster"] and len(calls) == 2
    st = PL.load(str(run_dir))
    ref = st["runs"][-1]["refused"]
    assert (ref["stage"], ref["gate"]["ok"], ref["gate"]["step8"]) == ("greedy", False, probs)
    assert st["stages"]["cluster"]["status"] == "done" and "greedy" not in st["stages"]
    assert "| greedy | not run |" in open(run_dir / "PIPELINE_REPORT.md").read()
    probs.clear()
    assert PL.run(args(run_dir)) == 0
    assert [c[0] for c in fake.calls[n:]] == ["cluster", "greedy", "cluster-pool", "clearinghouse"]
    assert PL.load(str(run_dir))["stages"]["greedy"]["gate"]["step8"] == "ok"


def test_greedy_is_refused_at_start_by_the_real_step8_check(run_dir, fake, monkeypatch):
    """With greedy's own step-8 check, the fake step 8 (tophits.json only: no pool.json, map.json
    or .npz files) stops a full run before greedy is spawned."""
    monkeypatch.setattr(GR, "step8_problems", REAL_STEP8_PROBLEMS)
    assert PL.run(args(run_dir)) == PL.GATE_EXIT
    assert [c[0] for c in fake.calls] == list(PL.STAGES[:PL.STAGES.index("greedy")])
    st = PL.load(str(run_dir))
    ref = st["runs"][-1]["refused"]
    assert ref["stage"] == "greedy"
    assert "clusters/work/pool.json is missing or unreadable" in ref["gate"]["step8"]
    assert st["stages"]["cluster"]["status"] == "done" and "greedy" not in st["stages"]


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
        assert PL.run(args(d, stage_args={"cluster": tok}, until="cluster")) == 0   # greedy needs reads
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
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: 0.0))   # no lane in step 8
    seq = iter([10.0, 20.0, 60.0])
    monkeypatch.setattr(PL, "mem_available_gb", lambda: next(seq))
    monkeypatch.setattr(PL.time, "sleep", lambda s: None)
    assert PL.wait_for_memory("refine", 15, 40, max_wait_h=1) == 60.0
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 10.0)
    assert PL.wait_for_memory("cluster", None, 40, max_wait_h=0) == 10.0   # guards itself
    with pytest.raises(RuntimeError, match="stayed below 55 GB"):
        PL.wait_for_memory("refine", 15, 40, max_wait_h=0)


def test_wait_for_memory_keeps_the_lane_reserve_free(monkeypatch):
    """The wait keeps need + min_free + runs.lane_reserve_gb() free, the reserve re-read at each
    poll (the lane can leave step 8 while a stage waits); need None (the stage guards itself:
    fragments, cluster, greedy) returns at once without asking for the reserve."""
    sleeps = []
    monkeypatch.setattr(PL.time, "sleep", sleeps.append)
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: 50.0))
    avail = iter([60.0, 104.0, 105.0])
    monkeypatch.setattr(PL, "mem_available_gb", lambda: next(avail))
    assert PL.wait_for_memory("cluster-pool", 15, 40, max_wait_h=1) == 105.0
    assert len(sleeps) == 2                                  # 60 and 104 < 15 + 40 + 50
    reserve = iter([50.0, 50.0, 0.0])
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: next(reserve)))
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 60.0)
    assert PL.wait_for_memory("clearinghouse", 15, 40, max_wait_h=1) == 60.0
    assert len(sleeps) == 4
    monkeypatch.setattr(RU, "lane_state", lane_of(lambda status_path=None: 50.0))
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 100.0)
    with pytest.raises(RuntimeError, match=r"stayed below 105 GB \(15 expected \+ 40 kept free "
                                           r"\+ 50 lane reserve for S"):
        PL.wait_for_memory("cluster-pool", 15, 40, max_wait_h=0)

    def no_reserve(status_path=None):
        raise AssertionError("need_gb None: the stage guards itself")
    monkeypatch.setattr(RU, "lane_state", lane_of(no_reserve))
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 10.0)
    n = len(sleeps)
    for s in ("fragments", "cluster", "greedy"):
        assert PL.EXPECT_GB[s] is None
        assert PL.wait_for_memory(s, PL.EXPECT_GB[s], 40, max_wait_h=0) == 10.0
    assert len(sleeps) == n


def test_wait_for_memory_reads_the_lane_status_named_by_the_environment(tmp_path, monkeypatch):
    """The real runs.lane_reserve_gb behind the wait (status file and .out under tmp_path, in
    s78_one.sh's format): MAGP_LANE_STEP8_GB is kept free only while the lane's current run is
    in step 8 (its .out says 'step 8 to top hits', no rc= line yet)."""
    lane = tmp_path / "lane"
    lane.mkdir()
    status, out = lane / "lane.status", lane / "S1.out"
    status.write_text("[2026-12-12 11:52:00 CST] S0: start (fragments -> x, clusters -> y)\n"
                      "[2026-12-12 14:23:50 CST] S0: rc=0 [2026-12-12 14:23:50 CST] verify: ok\n"
                      "[2026-12-12 14:23:50 CST] S1: start (fragments -> x, clusters -> y)\n")
    out.write_text("[2026-12-12 14:30:00 CST] step 7\n")
    monkeypatch.setenv(RU.LANE_STATUS_ENV, str(status))
    monkeypatch.setenv(RU.LANE_STEP8_GB_ENV, "30")
    monkeypatch.setattr(PL, "mem_available_gb", lambda: 60.0)
    monkeypatch.setattr(PL.time, "sleep", lambda s: None)
    assert PL.wait_for_memory("cluster-pool", 16, 20, max_wait_h=0) == 60.0      # step 7
    with open(out, "a") as fh:
        fh.write("[2026-12-12 15:00:00 CST] step 8 to top hits: reads r1 r2, 12 threads\n")
    with pytest.raises(RuntimeError, match=r"stayed below 66 GB .*\+ 30 lane reserve"):
        PL.wait_for_memory("cluster-pool", 16, 20, max_wait_h=0)
    with open(status, "a") as fh:
        fh.write("[2026-12-12 17:03:38 CST] S1: rc=0 [2026-12-12 17:03:38 CST] verify: ok\n")
    assert PL.wait_for_memory("cluster-pool", 16, 20, max_wait_h=0) == 60.0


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
                                             "greedy", "recruit", "pipeline")} <= set(files)
    assert all(len(v["sha256"]) == 64 for v in files.values())


def test_cli_registers_the_pipeline_command():
    from mag_pipeline import __main__ as M
    with pytest.raises(SystemExit):
        M.main(["pipeline", "-h"])


def _record_done(run_dir, through):
    """pipeline.json with every stage up to and including `through` recorded done (as run_stage
    records one)."""
    st = PL.load(str(run_dir))
    for s in PL.STAGES[:PL.STAGES.index(through) + 1]:
        st["stages"][s] = {"status": "done", "argv": [s], "exit": 0,
                           "log": os.path.join(str(run_dir), "logs", f"{s}.log")}
    PL.save(str(run_dir), st)
    return st


def _plant(run_dir, rel, obj=None):
    """A stage output written by hand (outside the driver)."""
    p = os.path.join(str(run_dir), rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    C.write_json(p, {"n": 1} if obj is None else obj)


def _pool_manifest(run_dir, meta):
    """pool/manifest.json as cluster_pool.run writes it: _meta, then one entry per pooled genome; and the fold labels
    (pool/greedy_fold.tsv) beside it."""
    _plant(run_dir, "pool/manifest.json", {"_meta": meta, "S__m1": {"keep": True}})
    with open(os.path.join(str(run_dir), "pool", "greedy_fold.tsv"), "w") as fh:
        fh.write("genome_key\n")


TAIL = ("greedy", "cluster-pool", "clearinghouse")


def _plant_greedy(run_dir, fmt=None, build=None, key=GREEDY_KEY, a1=None):
    """greedy/ as the greedy stage leaves it: summary.json (the format record: version, key, the A1 bar in
    params.nohit_rules.a1), build/build.json (the build record) and mag_credit.tsv; versions default to today's
    (greedy.VERSIONS), the bar to today's (a1: keys changed, or False for a record without params)."""
    rec = {"stage": "greedy:format", "key": key, "version": GR.VERSIONS["format"] if fmt is None else fmt}
    if a1 is not False:
        rec["params"] = _a1_params(**(a1 or {}))
    _plant(run_dir, "greedy/summary.json", rec)
    _plant(run_dir, "greedy/build/build.json", {"stage": "greedy:build",
                                                "version": GR.VERSIONS["build"] if build is None else build})
    with open(os.path.join(str(run_dir), "greedy", "mag_credit.tsv"), "w") as fh:
        fh.write("mag\n")


def _greedy_pool_meta(**kw):
    return dict({"stage": "mag_pipeline cluster-pool (decision 8)", "clusters_subdir": "greedy",
                 "greedy_key": GREEDY_KEY}, **kw)


def _plant_clearinghouse(run_dir, subdir="greedy", export_version=None, route_column=True):
    """clearinghouse/export.json as clearinghouse.export writes it (export version, the route rule, clusters_subdir,
    file_stamp inputs of the cluster table and step 8's pool.npz, planted here when missing), then summary.json."""
    run_dir = str(run_dir)
    table = f"{subdir}/fragment_clusters.parquet"
    for rel in (table, "clusters/work/pool.npz"):
        p = os.path.join(run_dir, rel)
        if not os.path.exists(p):
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "wb") as fh:
                fh.write(rel.encode())
    _plant(run_dir, "clearinghouse/export.json",
           {"stage": "clearinghouse export", "clusters_subdir": subdir,
            "export_version": CH.EXPORT_VERSION if export_version is None else export_version,
            "rule": {"route_column": route_column},
            "inputs": {rel: C.file_stamp(os.path.join(run_dir, rel)) for rel in (table, "clusters/work/pool.npz")}})
    _plant(run_dir, "clearinghouse/summary.json")


@pytest.fixture
def sylph_dbs(tmp_path, monkeypatch):
    """Two small files standing in for the sylph databases (clearinghouse.SYLPH_DB, SYLPH_NOVEL_DB)."""
    d = tmp_path / "sylph_dbs"
    d.mkdir()
    paths = {"gtdb_r232": str(d / "gtdb.syl2db"), "novel_reps": str(d / "novel.syldb")}
    for k, p in paths.items():
        with open(p, "w") as fh:
            fh.write(k * 3)
    monkeypatch.setattr(CH, "SYLPH_DB", paths["gtdb_r232"])
    monkeypatch.setattr(CH, "SYLPH_NOVEL_DB", paths["novel_reps"])
    return paths


def _plant_profiles(run_dir, paths, **override):
    """reads/profile_<name>.json for every clearinghouse.PROFILES entry, its dbs stamped (path, size) as _profile
    records them; override {db: {path?, size?}} changes one database's record."""
    for name, dbs in CH.PROFILES.items():
        rec = {}
        for db in dbs:
            rec[db] = dict(path=os.path.abspath(paths[db]), size=os.path.getsize(paths[db]))
            rec[db].update(override.get(db) or {})
        _plant(run_dir, f"clearinghouse/reads/profile_{name}.json", {"profile": name, "databases": list(dbs),
                                                                     "dbs": rec})


def test_adopt_counts_stages_run_by_hand(run_dir, fake):
    for o in PL.OUTPUTS["refine"] + PL.OUTPUTS["checkm1-final"]:
        p = os.path.join(str(run_dir), o)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "w").close()
    _plant(run_dir, "recruit/summary.json")               # but checkm1-fixed runs before recruit
    st = PL.load(str(run_dir))
    assert dict(PL.plan(str(run_dir), st, args(run_dir)))["refine"] == "run"
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
    assert got["refine"] == got["checkm1-final"] == "skip (adopted)"
    assert got["checkm1-fixed"] == "run"                 # no outputs to recognise it by
    assert got["recruit"] == "run"           # adopted only before the first stage that runs
    assert PL.run(args(run_dir, adopt=True)) == 0
    assert [c[0] for c in fake.calls] == list(PL.STAGES[2:])
    assert PL.load(str(run_dir))["stages"]["refine"]["adopted"]


def test_adopt_a_lane_run_adopts_step8_and_runs_greedy_on(run_dir, tmp_path, fake, monkeypatch,
                                                          capsys):
    """A run the step-7/8 lane finished (s78_one.sh): pipeline.json done through fragments, step 8
    to top hits in a clusters/ linked to another disk, no cluster record. --adopt counts cluster
    done and runs greedy, cluster-pool and clearinghouse, as the switch-over's dry run must show
    (PLAN.md); without --adopt, cluster runs again."""
    hot = tmp_path / "hot" / "S" / "clusters"
    _plant(hot, "work/tophits.json", {"fingerprint": "f"})
    os.symlink(hot, run_dir / "clusters")
    st = _record_done(run_dir, "fragments")
    i = PL.STAGES.index("cluster")
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
    assert [got[s] for s in PL.STAGES[:i]] == ["skip (done)"] * i
    assert [got[s] for s in PL.STAGES[i:]] == ["skip (adopted)", "run", "run", "run"]
    got = dict(PL.plan(str(run_dir), st, args(run_dir)))
    assert [got[s] for s in PL.STAGES[i:]] == ["run"] * 4
    # the switch-over's dry run: --adopt --until clearinghouse --threads 12 --dry-run
    rd = str(run_dir)
    capsys.readouterr()
    assert PL.run(args(run_dir, adopt=True, until="clearinghouse", threads=12, dry_run=True)) == 0
    lines = capsys.readouterr().out.splitlines()
    assert f"{'fragments':15s} {'skip (done)':12s} " in lines
    assert f"{'cluster':15s} {'skip (adopted)':12s} " in lines
    for s, argv in (("greedy", f"greedy --run-dir {rd} --threads 12"),
                    ("cluster-pool", f"cluster-pool --run-dir {rd} --threads 12 "
                                     "--clusters-subdir greedy"),
                    ("clearinghouse", f"clearinghouse local --run-dir {rd} --threads 12 "
                                      "--clusters-subdir greedy")):
        assert f"{s:15s} {'run':12s} {argv}" in lines
    assert fake.calls == [] and "cluster" not in PL.load(rd)["stages"]
    # greedy is checked when the plan is made (cluster adopted, not run): step 8 not ready refuses
    monkeypatch.setattr(GR, "step8_problems", lambda d: ["clusters/work/map.json is missing"])
    with pytest.raises(PL.PlanRefused, match="^greedy: step 8 is not ready"):
        PL.run(args(run_dir, adopt=True, until="clearinghouse", threads=12, dry_run=True))
    assert capsys.readouterr().out == ""


def test_adopt_reruns_greedy_pool_and_clearinghouse_on_a_kmeans_run(run_dir, fake):
    """R2A_B_H2O.v2's shape: cluster recorded done (k-means, with V3's clusters_v3/), cluster-pool
    and clearinghouse run by hand on k-means clusters (pool/manifest.json's _meta has no
    clusters_subdir, or another one), no greedy/: --adopt runs greedy, cluster-pool and
    clearinghouse. A greedy/ made by hand since is adopted, but that pool is still pooled again
    (and clearinghouse, after it, runs too)."""
    st = _record_done(run_dir, "cluster")
    for o in ("clusters/summary.json", "clusters/work/tophits.json", "clusters_v3/summary.json",
              "clearinghouse/summary.json"):
        _plant(run_dir, o)
    metas = ({"stage": "mag_pipeline cluster-pool (decision 8)"},
             {"clusters_subdir": "clusters_v3"}, {"clusters_subdir": "clusters"})
    for meta in metas:
        _pool_manifest(run_dir, meta)
        got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
        assert got["cluster"] == "skip (done)" and "cluster-merge" not in got
        assert [got[s] for s in TAIL] == ["run"] * 3
    _plant_greedy(run_dir)
    for meta in metas + (_greedy_pool_meta(greedy_key="an older greedy table"), _greedy_pool_meta(greedy_key=None)):
        _pool_manifest(run_dir, meta)
        got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
        assert [got[s] for s in TAIL] == ["skip (adopted)", "run", "run"]
    mf = os.path.join(str(run_dir), "pool", "manifest.json")
    for bad in ("{not json", "[]", '{"S__m1": {"keep": true}}'):     # unreadable, or no _meta
        with open(mf, "w") as fh:
            fh.write(bad)
        got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
        assert [got[s] for s in TAIL] == ["skip (adopted)", "run", "run"]
    assert PL.run(args(run_dir, adopt=True)) == 0
    assert [c[0] for c in fake.calls] == ["cluster-pool", "clearinghouse"]
    assert fake.calls[0][1][-2:] == ["--clusters-subdir", "greedy"]


def test_adopt_counts_greedy_pool_and_clearinghouse_run_by_hand(run_dir, fake):
    """greedy, cluster-pool --clusters-subdir greedy and clearinghouse run by hand after a
    recorded cluster: all three adopted, nothing spawned; without --adopt all three run."""
    st = _record_done(run_dir, "cluster")
    _plant(run_dir, "clusters/work/tophits.json")
    _plant_greedy(run_dir)
    _plant_clearinghouse(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta())
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
    assert [got[s] for s in TAIL] == ["skip (adopted)"] * 3
    got = dict(PL.plan(str(run_dir), st, args(run_dir)))
    assert [got[s] for s in TAIL] == ["run"] * 3
    assert PL.run(args(run_dir, adopt=True)) == 0
    assert fake.calls == []
    st = PL.load(str(run_dir))
    assert all(st["stages"][s]["adopted"] and st["stages"][s]["argv"] is None for s in TAIL)


def test_adopt_clearinghouse_only_from_the_current_greedy_inputs(run_dir, fake):
    """clearinghouse is adopted only when its export names greedy/, its input stamps still describe the cluster
    table and step 8's pool.npz, and its summary is not older than its export: a k-means-era clearinghouse, one made
    before step 8 or greedy was redone, or one whose export was refreshed without a new summary runs again. Since
    landing 2 also an export before version 2, or one whose fragment table had no route column."""
    st = _record_done(run_dir, "cluster-pool")
    _plant_greedy(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta())
    plan = lambda: dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))["clearinghouse"]  # noqa: E731
    _plant_clearinghouse(run_dir, subdir="clusters")                # k-means era (or no clusters_subdir at all)
    assert plan() == "run"
    _plant_clearinghouse(run_dir, export_version=1)                 # before landing 2
    assert plan() == "run"
    _plant_clearinghouse(run_dir, route_column=False)               # a greedy table without the route column
    assert plan() == "run"
    _plant_clearinghouse(run_dir)
    assert plan() == "skip (adopted)"
    pool = os.path.join(str(run_dir), "clusters", "work", "pool.npz")
    with open(pool, "ab") as fh:                                    # step 8 redone since the export
        fh.write(b"more")
    assert plan() == "run"
    _plant_clearinghouse(run_dir)
    st_pool = os.stat(pool)
    os.utime(pool, ns=(st_pool.st_atime_ns, st_pool.st_mtime_ns + 10**9))   # touched, same bytes: still adopted
    assert plan() == "skip (adopted)"
    summary = os.path.join(str(run_dir), "clearinghouse", "summary.json")
    ex = os.stat(os.path.join(str(run_dir), "clearinghouse", "export.json"))
    os.utime(summary, ns=(ex.st_atime_ns, ex.st_mtime_ns - 10**9))  # export newer than the summary
    assert plan() == "run"
    os.remove(os.path.join(str(run_dir), "clearinghouse", "export.json"))
    os.utime(summary)
    assert plan() == "run"


def test_adopt_clearinghouse_needs_the_reads_profile(run_dir, fake, sylph_dbs):
    """An export with no-hit read pairs summarized before the sylph profiles (export and summarize by hand) is not
    what clearinghouse local leaves: run again, not adopted. Since landing 2 the summary must also hold reads.joint
    (not pending), and every profile json must name today's sylph databases (path and size)."""
    st = _record_done(run_dir, "cluster-pool")
    _plant_greedy(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta())
    _plant_clearinghouse(run_dir)
    ex_p = os.path.join(str(run_dir), "clearinghouse", "export.json")
    ex = json.load(open(ex_p))
    ex["read_pairs"] = {"n": 3, "note": "subsample"}
    C.write_json(ex_p, ex)
    plan = lambda: dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))["clearinghouse"]  # noqa: E731
    _plant_profiles(run_dir, sylph_dbs)
    _plant(run_dir, "clearinghouse/summary.json", {"reads": {"n_pairs": 3, "pending": "no sylph profile yet"}})
    assert plan() == "run"
    _plant(run_dir, "clearinghouse/summary.json", {"reads": {"n_pairs": 3, "species_detected": 2}})
    assert plan() == "run"                                          # no joint block
    _plant(run_dir, "clearinghouse/summary.json", {"reads": {"n_pairs": 3, "species_detected": 2,
                                                             "joint": {"n_pairs": 3, "pending": "no joint profile"}}})
    assert plan() == "run"                                          # joint pending
    _plant(run_dir, "clearinghouse/summary.json", {"reads": {"n_pairs": 3, "species_detected": 2,
                                                             "joint": {"n_pairs": 3, "genomes": 2}}})
    assert plan() == "skip (adopted)"
    # a profile made against another database file, or one of another size, or a profile json missing: run
    _plant_profiles(run_dir, sylph_dbs, novel_reps={"path": "/elsewhere/novel.syldb"})
    assert plan() == "run"
    _plant_profiles(run_dir, sylph_dbs, gtdb_r232={"size": 1})
    assert plan() == "run"
    _plant_profiles(run_dir, sylph_dbs)
    assert plan() == "skip (adopted)"
    os.remove(os.path.join(str(run_dir), "clearinghouse", "reads", "profile_joint.json"))
    assert plan() == "run"
    _plant_profiles(run_dir, sylph_dbs)
    os.remove(sylph_dbs["novel_reps"])                              # today's database is gone: not adoptable
    assert plan() == "run"
    ex["read_pairs"] = {"n": 0}
    C.write_json(ex_p, ex)
    _plant(run_dir, "clearinghouse/summary.json", {"reads": {"n_pairs": 0}})
    assert plan() == "skip (adopted)"                              # no reads: no profile is needed


def test_adopt_stops_at_the_first_stage_that_runs(run_dir, fake):
    """Once a stage of the plan runs, every later stage without a record runs too (as --redo):
    a lane run whose step 8 has not reached top hits reruns cluster, so greedy/, pool/ and
    clearinghouse/ outputs present from before are not adopted, a greedy pool included."""
    st = _record_done(run_dir, "fragments")
    _plant_greedy(run_dir)
    _plant_clearinghouse(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta())
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
    assert [got[s] for s in ("cluster",) + TAIL] == ["run"] * 4
    _plant(run_dir, "clusters/work/tophits.json")
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))
    assert [got[s] for s in ("cluster",) + TAIL] == ["skip (adopted)"] * 4
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True, redo="greedy")))
    assert got["cluster"] == "skip (adopted)" and [got[s] for s in TAIL] == ["run"] * 3
    got = dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True, until="greedy")))
    assert list(got) == list(PL.STAGES[:PL.STAGES.index("greedy") + 1])
    assert got["greedy"] == "skip (adopted)"


# ------------------------------------------------------------------- landing 2: versions of the greedy tail
def test_outputs_name_the_landing2_files():
    assert "greedy/mag_credit.tsv" in PL.OUTPUTS["greedy"] and "pool/greedy_fold.tsv" in PL.OUTPUTS["cluster-pool"]


def test_greedy_stale_names_the_sub_stage(run_dir, bar_1216):
    vb, vf = GR.VERSIONS["build"], GR.VERSIONS["format"]
    assert PL.greedy_stale(str(run_dir)) is None                    # no greedy/ at all: it runs from scratch
    _plant_greedy(run_dir)
    assert PL.greedy_stale(str(run_dir)) is None
    _plant_greedy(run_dir, fmt=vf - 1)                              # R2_restored_C_black: build 2, format 1
    assert PL.greedy_stale(str(run_dir)) == "format"
    _plant_greedy(run_dir, fmt=vf - 1, build=vb - 1)                # R2_C_D2 (12-15): build 1, format 1
    assert PL.greedy_stale(str(run_dir)) == "build"
    _plant_greedy(run_dir, build=vb - 1)
    assert PL.greedy_stale(str(run_dir)) == "build"
    os.remove(os.path.join(str(run_dir), "greedy", "build", "build.json"))
    assert PL.greedy_stale(str(run_dir)) == "build"                 # a summary without its build: rebuild
    _plant_greedy(run_dir)
    os.remove(os.path.join(str(run_dir), "greedy", "summary.json"))
    assert PL.greedy_stale(str(run_dir)) is None                    # the format sub-stage simply runs
    with open(os.path.join(str(run_dir), "greedy", "summary.json"), "w") as fh:
        fh.write("{not json")
    assert PL.greedy_stale(str(run_dir)) is None                    # unreadable counts as missing
    # landing 2: an A1 bar other than a1_bar.py's now (a flip since the format ran) is a format redo; so is a format
    # record that names no bar; the build decides first
    _plant_greedy(run_dir, a1={"pair_bar": [0.8, 0.97]})
    assert PL.greedy_stale(str(run_dir)) == "format" and PL.greedy_a1_stale(str(run_dir))
    _plant_greedy(run_dir, a1=False)
    assert PL.greedy_stale(str(run_dir)) == "format"
    _plant_greedy(run_dir, build=vb - 1, a1={"pair_bar": None})
    assert PL.greedy_stale(str(run_dir)) == "build"
    _plant_greedy(run_dir, a1={"credit_kind": "ignored: not a bar key"})
    assert PL.greedy_stale(str(run_dir)) is None and not PL.greedy_a1_stale(str(run_dir))
    assert PL.greedy_redo_hint(str(run_dir)) == "format"            # a refusal elsewhere names format by default
    _plant_greedy(run_dir, fmt=vf - 1, build=vb - 1)
    assert PL.greedy_redo_hint(str(run_dir)) == "build"


@pytest.mark.parametrize("fmt,build,sub", [(1, None, "format"), (1, 1, "build"), (None, 1, "build")])
def test_done_greedy_on_older_versions_is_refused_with_the_remedy(run_dir, fake, capsys, fmt, build, sub):
    """A lane from a post-landing snapshot must not skip a greedy made by older code: refused when the plan is made
    (nothing printed or written), naming --redo greedy --args 'greedy=--redo <sub>'; that remedy (or --only) plans."""
    st = _record_done(run_dir, "clearinghouse")
    _plant_greedy(run_dir, fmt=fmt, build=build)
    with pytest.raises(PL.PlanRefused, match=f"--redo greedy --args 'greedy=--redo {sub}'"):
        PL.plan(str(run_dir), st, args(run_dir))
    before = open(os.path.join(str(run_dir), "pipeline.json")).read()
    with pytest.raises(PL.PlanRefused):
        PL.run(args(run_dir, dry_run=True))
    assert capsys.readouterr().out == "" and fake.calls == []
    assert open(os.path.join(str(run_dir), "pipeline.json")).read() == before
    a = args(run_dir, redo="greedy", stage_args={"greedy": f"--redo {sub}"})
    got = dict(PL.plan(str(run_dir), st, a))
    assert [got[s] for s in TAIL] == ["run"] * 3
    assert got["cluster"] == "skip (done)"
    assert PL.stage_argv("greedy", a)[-2:] == ["--redo", sub]
    assert PL.plan(str(run_dir), st, args(run_dir, only="cluster-pool")) == [("cluster-pool", "run")]
    assert dict(PL.plan(str(run_dir), st, args(run_dir, until="cluster")))["cluster"] == "skip (done)"


def test_done_pool_and_clearinghouse_rerun_on_older_outputs(run_dir, fake):
    """A cluster-pool recorded done but pooled from another greedy key (or before greedy_key existed), and a
    clearinghouse recorded done with an export before version 2 (or without export.json), run again."""
    st = _record_done(run_dir, "clearinghouse")
    _plant_greedy(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta())
    _plant_clearinghouse(run_dir)
    got = dict(PL.plan(str(run_dir), st, args(run_dir)))
    assert [got[s] for s in TAIL] == ["skip (done)"] * 3
    _plant_greedy(run_dir, key="a newer greedy table")
    got = dict(PL.plan(str(run_dir), st, args(run_dir)))
    assert [got[s] for s in TAIL] == ["skip (done)", "run", "skip (done)"]
    _plant_greedy(run_dir)
    _pool_manifest(run_dir, {"clusters_subdir": "greedy"})          # a pool from before landing 2
    assert dict(PL.plan(str(run_dir), st, args(run_dir)))["cluster-pool"] == "run"
    _pool_manifest(run_dir, _greedy_pool_meta())
    _plant_clearinghouse(run_dir, export_version=1)
    got = dict(PL.plan(str(run_dir), st, args(run_dir)))
    assert [got[s] for s in TAIL] == ["skip (done)", "skip (done)", "run"]
    os.remove(os.path.join(str(run_dir), "clearinghouse", "export.json"))
    assert dict(PL.plan(str(run_dir), st, args(run_dir)))["clearinghouse"] == "run"
    _plant_clearinghouse(run_dir)
    assert PL.run(args(run_dir)) == 0 and fake.calls == []


@pytest.mark.parametrize("flip", [{"pair_bar": [0.8, 0.97]}, {"contig_min_identity": 0.95},
                                  {"exclude_gate_reverted": True}, {"pair_bar": None}])
def test_done_greedy_with_another_a1_bar_is_refused_with_the_format_remedy(run_dir, fake, capsys, monkeypatch, flip,
                                                                            bar_1216):
    """A flip of one a1_bar.py constant after greedy finished: the driver does not plan that greedy as done (nor
    --adopt it); it refuses at plan time naming --redo greedy --args 'greedy=--redo format', and that remedy plans the
    three tail stages. The same holds when the constant is flipped in the code and the record holds the old bar."""
    st = _record_done(run_dir, "clearinghouse")
    _plant_greedy(run_dir, a1=flip)
    _pool_manifest(run_dir, _greedy_pool_meta())
    _plant_clearinghouse(run_dir)
    with pytest.raises(PL.PlanRefused, match=r"A1 bar .* is not today's .*--redo greedy --args 'greedy=--redo format'"):
        PL.plan(str(run_dir), st, args(run_dir))
    with pytest.raises(PL.PlanRefused):
        PL.run(args(run_dir, dry_run=True))
    assert capsys.readouterr().out == "" and fake.calls == []
    a = args(run_dir, redo="greedy", stage_args={"greedy": "--redo format"})
    got = dict(PL.plan(str(run_dir), st, a))
    assert [got[s] for s in TAIL] == ["run"] * 3 and got["cluster"] == "skip (done)"
    assert PL.stage_argv("greedy", a)[-2:] == ["--redo", "format"]
    st0 = dict(st, stages={k: v for k, v in st["stages"].items() if k not in TAIL})   # by hand: not adopted
    assert dict(PL.plan(str(run_dir), st0, args(run_dir, adopt=True)))["greedy"] == "run"
    # the code flipped instead: the record holds the old bar
    _plant_greedy(run_dir)
    assert dict(PL.plan(str(run_dir), st, args(run_dir)))["greedy"] == "skip (done)"
    from mag_pipeline import cpg_pool as Q
    name = {"pair_bar": "A1_PAIR_BAR", "contig_min_identity": "A1_CONTIG_MIN_IDENTITY",
            "exclude_gate_reverted": "A1_EXCLUDE_GATE_REVERTED"}[next(iter(flip))]
    value = next(iter(flip.values()))
    monkeypatch.setattr(Q, name, tuple(value) if isinstance(value, list) else value)
    with pytest.raises(PL.PlanRefused, match="--redo greedy --args 'greedy=--redo format'"):
        PL.plan(str(run_dir), st, args(run_dir))


def test_done_clearinghouse_reruns_when_greedy_was_redone_under_it(run_dir, fake):
    """greedy --redo format run by hand after the clearinghouse (the remedy of an A1 flip): cluster-pool runs (another
    greedy key), and so does the clearinghouse, whose export.json no longer describes greedy/fragment_clusters.parquet.
    The same bytes touched stay done; an export.json without its input stamps runs."""
    st = _record_done(run_dir, "clearinghouse")
    _plant_greedy(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta())
    _plant_clearinghouse(run_dir)
    plan = lambda: [dict(PL.plan(str(run_dir), st, args(run_dir)))[s] for s in TAIL]  # noqa: E731
    assert plan() == ["skip (done)"] * 3
    table = os.path.join(str(run_dir), "greedy", "fragment_clusters.parquet")
    stt = os.stat(table)
    os.utime(table, ns=(stt.st_atime_ns, stt.st_mtime_ns + 10**9))  # rewritten with the same bytes
    assert plan() == ["skip (done)"] * 3
    with open(table, "ab") as fh:                                   # the format redone: other routes
        fh.write(b"another route column")
    _plant_greedy(run_dir, key="the format redone")
    assert plan() == ["skip (done)", "run", "run"]
    _plant_clearinghouse(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta(greedy_key="the format redone"))
    assert plan() == ["skip (done)"] * 3
    ex_p = os.path.join(str(run_dir), "clearinghouse", "export.json")
    ex = C.read_json(ex_p)
    ex.pop("inputs")
    C.write_json(ex_p, ex)
    assert plan() == ["skip (done)", "skip (done)", "run"]


def test_adopt_greedy_only_at_todays_versions(run_dir, fake):
    """A greedy/ made by hand is adopted only at today's build and format versions and with mag_credit.tsv; a pool
    only with its fold labels and the greedy key."""
    st = _record_done(run_dir, "cluster")
    _plant(run_dir, "clusters/work/tophits.json")
    for fmt, build in ((GR.VERSIONS["format"] - 1, None), (None, GR.VERSIONS["build"] - 1)):
        _plant_greedy(run_dir, fmt=fmt, build=build)
        assert dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))["greedy"] == "run"
    _plant_greedy(run_dir)
    assert dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))["greedy"] == "skip (adopted)"
    os.remove(os.path.join(str(run_dir), "greedy", "mag_credit.tsv"))
    assert dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))["greedy"] == "run"
    _plant_greedy(run_dir)
    _pool_manifest(run_dir, _greedy_pool_meta())
    assert dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))["cluster-pool"] == "skip (adopted)"
    os.remove(os.path.join(str(run_dir), "pool", "greedy_fold.tsv"))
    assert dict(PL.plan(str(run_dir), st, args(run_dir, adopt=True)))["cluster-pool"] == "run"
