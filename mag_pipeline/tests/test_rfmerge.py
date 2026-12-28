"""rfmerge: plan (ids, withdraw/trim actions, refusals), build (records, iterations, floor, control)."""
import json
import os

import pytest

from mag_pipeline import common as C
from mag_pipeline import pipeline as PL
from mag_pipeline import rfmerge as M

S = "S1"
SUMMARY_COLS = ("mag", "status", "iterations", "checkm1_completeness_0", "checkm1_completeness_final",
                "keep_0", "keep_final", "hq_0", "hq_final", "bp_removed")
REMOVED_COLS = ("mag", "contig", "length", "iteration", "decision", "rule", "reason")


def _seq(i, n=50):
    return ("ACGT" * 40)[i % 4:i % 4 + n]


def _bins(d, mags):
    os.makedirs(d, exist_ok=True)
    for m, contigs in mags.items():
        C.write_fasta(os.path.join(d, f"{m}.fa"), [(C.contig_name(m, c), _seq(i)) for i, c in enumerate(contigs)])


def _run(root, mags, summary, *, iters=(0, 1), accepted=None, removed=()):
    """A finished refine run: final/ (bins, selection, manifest, tables, CheckM1 qa) and iteration records."""
    fin = os.path.join(root, "final")
    _bins(os.path.join(fin, "bins"), mags)
    acc = accepted or {m: iters[-1] for m in mags}
    C.write_json(os.path.join(fin, "selection.json"), {m: {"selected": [], "accepted_iteration": acc[m]}
                                                       for m in mags})
    C.write_json(os.path.join(fin, "manifest.json"), {"_meta": {"stage": "toy"},
                                                      **{m: {"accepted_iteration": acc[m]} for m in mags}})
    C.write_tsv(os.path.join(fin, "refine_summary.tsv"), summary, SUMMARY_COLS)
    C.write_tsv(os.path.join(fin, "membership.tsv"),
                [{"mag": m, "contig": C.contig_name(m, c), "original_contig": c, "length": 50}
                 for m, cs in mags.items() for c in cs], ("mag", "contig", "original_contig", "length"))
    C.write_tsv(os.path.join(fin, "removed_contigs.tsv"), list(removed), REMOVED_COLS)
    os.makedirs(os.path.join(fin, "qc", "checkm1"))
    with open(os.path.join(fin, "qc", "checkm1", "qa.tsv"), "w") as fh:
        fh.write("Bin Id\tCompleteness\n" + "".join(f"{m}\t{r['checkm1_completeness_final']}\n"
                                                  for m, r in zip(mags, summary)))
    for k in iters:
        it = os.path.join(root, f"iter{k}")
        os.makedirs(os.path.join(it, "qc"), exist_ok=True)
        os.makedirs(os.path.join(it, "audit"), exist_ok=True)
        os.makedirs(os.path.join(it, "synth"), exist_ok=True)
        C.write_json(os.path.join(it, "hits_mapped.json"), {m: {"iteration": k} for m in mags})
        C.write_tsv(os.path.join(it, "qc", "qc.tsv"), [{"mag": m} for m in mags], ("mag",))
        C.write_tsv(os.path.join(it, "audit", "panel.tsv"), [{"gid": f"{k}.1"}], ("gid",))
        C.write_tsv(os.path.join(it, "membership.tsv"),
                    [{"mag": m, "contig": C.contig_name(m, c), "original_contig": c, "length": 50}
                     for m, cs in mags.items() for c in cs], ("mag", "contig", "original_contig", "length"))
        for m in mags:
            C.write_json(os.path.join(it, "synth", f"{m}.json"), {"m": m, "k": k})
            C.write_json(os.path.join(it, "synth", f"{m}0.json"), {"other": True})   # a longer id, not m's
    C.write_json(os.path.join(root, "run.json"), {"run_id": os.path.basename(root), "sample": S,
                                                  "inputs": {"sample": S, "assembly": "/x.fa"},
                                                  "mags": {m: {} for m in mags}})
    C.write_json(os.path.join(root, "pipeline.json"),
                 {"stages": {"refine": {"status": "done", "argv": ["refine", "--rule", "combined", "--param",
                                                                   "delta_matches=0.2"]}}})


def _row(m, keep="0", c1="80"):
    return {"mag": m, "status": "CONVERGED", "iterations": "1", "checkm1_completeness_0": c1,
            "checkm1_completeness_final": c1, "keep_0": keep, "keep_final": keep, "hq_0": "0", "hq_final": "0"}


@pytest.fixture
def world(tmp_path, monkeypatch):
    """Production run (kept A, failing B, failing D, kept-but-low-CheckM1 E), a refine-first area with two added
    genomes: rf1 = B's c1..c3 plus new n1 (B held 3/4 -> withdraw), rf2 = D's d1 plus n2 (D held 1/3 -> trim)."""
    prod_root = tmp_path / "prod"
    prun = prod_root / f"{S}{M.PROD_SUFFIX}"
    A, B, D, E = (C.mag_id(S, x) for x in ("bin.A", "bin.B", "bin.D", "bin.E"))
    _run(str(prun), {A: ["a1", "a2"], B: ["c1", "c2", "c3", "c4"], D: ["d1", "d2", "d3"], E: ["e1"]},
         [_row(A, "1"), _row(B), _row(D), _row(E, "1", c1="20")],
         removed=[{"mag": A, "contig": C.contig_name(A, "ax"), "length": 50, "iteration": 0,
                   "decision": "REMOVE", "rule": "combined", "reason": "toy"}])
    rf = tmp_path / "rf"
    fa = rf / "out" / S / "eval" / "fa"
    os.makedirs(fa)
    C.write_fasta(str(fa / "h1.fa"), [(c, _seq(i)) for i, c in enumerate(["c1", "c2", "c3", "n1"])])
    C.write_fasta(str(fa / "h2.fa"), [(c, _seq(i)) for i, c in enumerate(["d1", "n2"])])
    arm = rf / "out" / S / "run" / "F1.x"
    arm1, arm2 = C.mag_id(S, "x.1"), C.mag_id(S, "x.2")
    _run(str(arm), {arm1: ["c1", "c2", "c3", "n1"], arm2: ["d1", "n2", "n3"]},
         [_row(arm1, "1"), _row(arm2, "1")],
         removed=[{"mag": arm1, "contig": C.contig_name(arm1, "z9"), "length": 50, "iteration": 1,
                   "decision": "REMOVE", "rule": "combined", "reason": "arm"}])
    table = tmp_path / "keep.tsv"
    C.write_tsv(str(table), [{"sample": S, "bin": "x.1", "hash": "h1", "keep": "True", "cls": "rescued"},
                             {"sample": S, "bin": "x.2_sub", "hash": "h2", "keep": "True", "cls": "new"},
                             {"sample": S, "bin": "x.9", "hash": "h9", "keep": "False", "cls": "new"}],
                ("sample", "bin", "hash", "keep", "cls"))
    monkeypatch.setattr(M, "PROD_ROOT", str(prod_root))
    monkeypatch.setattr(M, "RF_BASES", (str(rf / "out"),))
    monkeypatch.setattr(M, "RF_ROOT", str(rf))
    monkeypatch.setattr(M, "NO_WRITE", (str(prod_root), str(rf)))
    monkeypatch.setattr(M, "SWAPS", {})
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"toy": True})
    return {"tmp": tmp_path, "prun": str(prun), "table": str(table), "A": A, "B": B, "D": D, "E": E,
            "rf1": C.mag_id(S, "rf.x.1"), "rf2": C.mag_id(S, "rf.x.2_sub")}


def _plan(w, **kw):
    return M.plan(S, str(w["tmp"] / "plan"), table=w["table"], **kw)


def test_plan_prefixes_ids_and_proposes_withdraw_or_trim(world):
    p = _plan(world)
    assert sorted(p["added"]) == [world["rf1"], world["rf2"]]
    assert p["added"][world["rf1"]]["arm_relation"] == "identical"
    assert p["added"][world["rf2"]]["arm_relation"] == "das_subset"
    assert p["actions"] == {world["B"]: "withdraw", world["D"]: "trim"}
    trimmed = {n for n, _, _ in C.read_fasta(str(world["tmp"] / "plan" / "bins_src" / "bin.D.fa"))}
    assert trimmed == {"d2", "d3"}
    assert sorted(os.listdir(world["tmp"] / "plan" / "bins_src")) == ["bin.D.fa", "rf.x.1.fa", "rf.x.2_sub.fa"]
    assert p["actions_approval"] == M.ACTIONS_APPROVAL                       # the rule Andrew approved
    with pytest.raises(FileExistsError):
        _plan(world)


def test_plan_names_the_arm_bin_when_two_hold_a_trimmed_genome(world):
    """R2_A_H2O 2026-12-28: a second arm's larger bin also holds every contig of x.2_sub; DAS Tool's name decides."""
    arm = world["tmp"] / "rf" / "out" / S / "run" / "F1.y"
    big = C.mag_id(S, "y.7")
    _run(str(arm), {big: ["d1", "n2", "n3", "q1", "q2"]}, [_row(big, "1")])
    p = _plan(world)
    a = p["added"][world["rf2"]]
    assert (a["arm_mag"], a["arm_relation"]) == (C.mag_id(S, "x.2"), "das_subset")
    assert a["arm_run"].endswith(os.path.join("run", "F1.x"))
    C.write_tsv(world["table"], [{"sample": S, "bin": "x.2_sub", "hash": "h2", "keep": "True", "cls": "new"}],
                ("sample", "bin", "hash", "keep", "cls"))
    os.rename(arm / "final" / "bins" / f"{big}.fa", arm / "final" / "bins" / f"{C.mag_id(S, 'x.2')}.fa")
    with pytest.raises(LookupError, match="or one named after x.2_sub"):  # two bins named x.2: refused
        M.plan(S, str(world["tmp"] / "plan2"), table=world["table"])


def test_plan_takes_given_actions_and_refuses_partial_ones(world):
    acts = world["tmp"] / "acts.tsv"
    C.write_tsv(str(acts), [{"sample": S, "mag": world["B"], "action": "trim"},
                            {"sample": S, "mag": world["D"], "action": "withdraw"}], ("sample", "mag", "action"))
    p = _plan(world, actions=str(acts))
    assert p["actions"] == {world["B"]: "trim", world["D"]: "withdraw"}
    assert p["actions_approval"] is None                                    # given actions: not the rule
    C.write_tsv(str(acts), [{"sample": S, "mag": world["B"], "action": "trim"}], ("sample", "mag", "action"))
    with pytest.raises(ValueError, match="exactly the touched"):
        M.plan(S, str(world["tmp"] / "plan2"), table=world["table"], actions=str(acts))


def test_plan_refuses_an_added_genome_sharing_a_kept_mag(world):
    fa = world["tmp"] / "rf" / "out" / S / "eval" / "fa" / "h2.fa"
    C.write_fasta(str(fa), [("d1", _seq(0)), ("n2", _seq(1)), ("a1", _seq(2))])
    arm2 = C.mag_id(S, "x.2")
    C.write_fasta(str(world["tmp"] / "rf" / "out" / S / "run" / "F1.x" / "final" / "bins" / f"{arm2}.fa"),
                  [(C.contig_name(arm2, c), _seq(i)) for i, c in enumerate(["d1", "n2", "n3", "a1"])])
    with pytest.raises(ValueError, match="which production keeps"):
        _plan(world)


def test_plan_refuses_a_taken_id(world, monkeypatch):
    monkeypatch.setattr(M, "RF_PREFIX", "")
    C.write_tsv(world["table"], [{"sample": S, "bin": "bin.A", "hash": "h1", "keep": "True", "cls": "x"}],
                ("sample", "bin", "hash", "keep", "cls"))
    with pytest.raises(ValueError, match="taken"):
        _plan(world)


def _prep(w, p):
    """A finished prep run: the plan's bins_src as final bins, iteration 0 only."""
    prep = w["tmp"] / "prep"
    src = w["tmp"] / "plan" / "bins_src"
    mags = {C.mag_id(S, C.fasta_stem(f)): [n for n, _, _ in C.read_fasta(str(src / f))] for f in os.listdir(src)}
    _run(str(prep), mags, [_row(m, "1") for m in mags], iters=(0,))
    _bins(str(prep / "iter0" / "bins"), mags)              # --max-iter 0: iteration 0 = the final bins
    C.write_json(str(prep / "pipeline.json"), {"stages": {"refine": {"status": "done"},
                                                         "checkm1-final": {"status": "done"},
                                                         "checkm1-fixed": {"status": "failed"}}})
    return str(prep)


def test_build_merges_records_iterations_and_removals(world):
    p = _plan(world)
    prep = _prep(world, p)
    out = world["tmp"] / "merged"
    rec = M.build(str(world["tmp"] / "plan"), prep, str(out))
    assert C.read_json(str(out / "merge.json"))["actions_approval"] == M.ACTIONS_APPROVAL
    assert rec["final_mags"] == {world["A"]: "production", world["E"]: "production", world["D"]: "trimmed",
                                 world["rf1"]: "added", world["rf2"]: "added"}
    fin = out / "final"
    assert sorted(C.fasta_stem(f) for f in os.listdir(fin / "bins")) == sorted(rec["final_mags"])
    sel = C.read_json(str(fin / "selection.json"))
    assert sel[world["A"]]["accepted_iteration"] == 1
    for m in (world["D"], world["rf1"], world["rf2"]):
        assert sel[m]["accepted_iteration"] == M.PREP_ITER
    it = out / f"iter{M.PREP_ITER}"
    assert set(C.read_json(str(it / "hits_mapped.json"))) >= {world["rf1"], world["D"]}
    assert (it / "qc" / "qc.tsv").is_file() and (it / "audit" / "panel.tsv").is_file()
    assert (it / "synth" / f"{world['rf1']}.json").is_file()
    assert not (it / "synth" / f"{world['rf1']}0.json").exists()          # exact MAG match only
    assert (out / "iter1" / "synth" / f"{world['A']}.json").is_file()
    assert not (out / "iter1" / "synth" / f"{world['B']}.json").exists()   # withdrawn: not copied
    summ = {r["mag"]: r for r in C.read_tsv(str(fin / "refine_summary.tsv"))}
    assert summ[world["E"]]["keep_final"] == "0" and rec["floored"] == [world["E"]]    # CheckM1 floor
    assert world["B"] not in summ
    rem = C.read_tsv(str(fin / "removed_contigs.tsv"))
    assert {(r["mag"], C.split_contig_name(r["contig"])[1]) for r in rem} == {
        (world["A"], "ax"), (world["rf1"], "z9")}                          # arm removal renamed; none for rf2
    st = C.read_json(str(out / "pipeline.json"))["stages"]
    assert all(st[s]["status"] == "done" for s in ("refine", "checkm1-final", "checkm1-fixed"))
    assert all(os.path.isfile(st[s]["log"]) for s in ("refine", "checkm1-final", "checkm1-fixed"))
    PL.write_report(str(out))                                               # the stage table needs a log path
    owners = [C.split_contig_name(n)[1] for f in os.listdir(fin / "bins") for n, _, _ in C.read_fasta(str(fin / "bins" / f))]
    assert len(owners) == len(set(owners))
    with pytest.raises(FileExistsError):
        M.build(str(world["tmp"] / "plan"), prep, str(out))


def test_prep_runs_its_command_and_does_not_init_twice(world, monkeypatch):
    _plan(world)
    plan_dir, prep_run = str(world["tmp"] / "plan"), str(world["tmp"] / "prep")
    calls, inits = [], []
    monkeypatch.setattr("subprocess.call", lambda argv: calls.append(argv) or 0)
    real_init = M.RU.init_run
    monkeypatch.setattr(M.RU, "init_run", lambda run, inputs: inits.append(run) or real_init(run, inputs))
    cmd = M.prep(plan_dir, prep_run, run=True)
    assert inits == [prep_run] and calls[-1][-len(cmd):] == cmd and calls[-1][1:3] == ["-m", "mag_pipeline"]
    assert cmd[cmd.index("--until") + 1] == "checkm1-final" and "--max-iter 0" in cmd[cmd.index("--args") + 1]
    assert M.prep(plan_dir, prep_run, run=True) == cmd and inits == [prep_run]   # a rerun: no second init
    monkeypatch.setattr("subprocess.call", lambda argv: 3)
    with pytest.raises(RuntimeError, match="exited 3"):
        M.prep(plan_dir, prep_run, run=True)


def test_build_refuses_a_prep_bin_that_changed(world):
    p = _plan(world)
    prep = _prep(world, p)
    f = os.path.join(prep, "final", "bins", f"{world['rf1']}.fa")
    C.write_fasta(f, [(C.contig_name(world["rf1"], "c1"), _seq(0))])
    with pytest.raises(ValueError, match="differ"):
        M.build(str(world["tmp"] / "plan"), prep, str(world["tmp"] / "merged"))
    assert not (world["tmp"] / "merged").exists()


def test_control_build_is_production(world):
    _plan(world)
    out = world["tmp"] / "control"
    M.build(str(world["tmp"] / "plan"), str(world["tmp"] / "none"), str(out), control=True)
    for rel in ("final/selection.json", "final/refine_summary.tsv", "final/removed_contigs.tsv",
                "final/membership.tsv", "final/qc/checkm1/qa.tsv", "iter1/hits_mapped.json", "iter0/membership.tsv"):
        assert open(os.path.join(world["prun"], rel)).read() == open(out / rel).read(), rel


def test_never_writes_into_production(world):
    with pytest.raises(PermissionError):
        M.plan(S, os.path.join(world["prun"], "plan"), table=world["table"])
