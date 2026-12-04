"""Pre-launch fixes of the planted benchmark chain (2026-12-04 CST; mag_pipeline DESIGN.md
section 6), on toy data and in a sandbox (no tool, no network, no real wait):
  * checkm2_subset refuses a criterion.json chosen on another panel scope and restages a subset
    staged for the other scope; full_run.sh's checkm2 stage stages scope `sample`; its own
    memory check before CheckM2 polls like need_free (exit 3 on a stop);
  * score_planted refuses evidence that records panel genomes without reference DNA, or that
    was made from step-1 records in another hit order;
  * the fidelity gate (score_planted --check-fidelity; an unreadable report fails it, named)
    and full_run.sh's fidelity stage, which runs both scopes and fails on any mismatch or
    missing report;
  * the genome features the fidelity mini runs build from (score_planted --fidelity-genomes,
    full_run.sh fidelity-genomes): which genomes, fetched with retries, exit 2 when missing;
  * full_run.sh step1 keeps only a sample step 1 that run_planted accepts;
  * need_free in full_run.sh and panel_gate.sh polls when NEED_FREE_WAIT_MIN is set, and lets
    a step run at exactly its threshold;
  * postmerge_chain.sh prefetches the reference DNA and the fidelity genomes before the stages
    (and stops when that fails), exports NEED_FREE_WAIT_MIN and checks its own numbers.
The bash scripts run as copies in a sandbox prFBA whose mag_pipeline holds stub modules that
record their calls (score_planted --check-fidelity runs the real module on the sandbox's
reports), with fake `free` and `sleep` first on PATH. refs.ensure_genomes is always a fake.

Run: ~/Documents/py_venv/bin/python -m pytest mag_pipeline/tests/test_planted_chain.py (from prFBA/)
"""
import json
import os
import random
import shutil
import subprocess

import pytest

import mag_pipeline
from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline.validation.planted import checkm2_subset as CS
from mag_pipeline.validation.planted import make_chimeras as MC
from mag_pipeline.validation.planted import plib as P
from mag_pipeline.validation.planted import run_planted as RP
from mag_pipeline.validation.planted import score_planted as SP

S = "S"
FID = "R2_A_H2O"                     # full_run.sh's default FIDELITY_SAMPLE
REAL_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(mag_pipeline.__file__)))
RUN_DIR = os.path.join(P.HERE, "run")          # the scripts of the package under test
SAMPLES13 = ("R2A_A_D1 R2A_A_D2 R2A_B_D2 R2A_B_H2O R2A_C_D1 R2A_C_D2 R2_A_H2O R2_B_D1 R2_B_H2O "
             "R2_C_D1 R2_C_D2 R2_C_H2O R2_restored_C_black").split()


def _arg(argv, flag, default=None):
    return argv[argv.index(flag) + 1] if flag in argv else default


def _args(argv, flag):
    out = []
    if flag in argv:
        for x in argv[argv.index(flag) + 1:]:
            if x.startswith("--"):
                break
            out.append(x)
    return out


# ------------------------------------------------------------------------- toy evidence
def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _row(cid, orig, L, *, own=0.9, own_id=0.99, comp=None, comp_frac=0.0, comp_id=0.0, rank=""):
    di = (comp_id - own_id) if comp else None
    dm = (comp_frac * comp_id - own * own_id) if comp else None
    return {"iteration": 0, "mag": cid, "contig": C.contig_name(cid, orig), "length": L,
            "mag_status": "built", "anchor_gid": "A1", "own_gid": "A1", "own_aln_frac": own,
            "own_identity": own_id if own else None, "own_matches": own * own_id * L,
            "comp_gid": comp or "", "comp_aln_frac": comp_frac if comp else None,
            "comp_identity": comp_id if comp else None, "comp_shared_rank": rank,
            "delta_identity": di, "delta_matches_frac": dm}


FAR = {"own": 0.0, "comp": "Z9", "comp_frac": 0.9, "comp_id": 0.99, "rank": "phylum"}


def _chimera(dose, spec):
    cid = P.chimera_id(f"{S}__R", "same_family", dose)
    rows = [_row(cid, o, L, **kw) for o, _, L, kw in spec]
    truth = {C.contig_name(cid, o): (origin, L) for o, origin, L, _ in spec}
    entry = {"chimera": cid, "sample": S, "recipient": f"{S}__R", "donor": f"{S}__D",
             "relation": "same_family", "dose_target": dose, "dose_realized": dose,
             "dose_band": [round(x, 6) for x in MC.dose_band(dose)] if dose else [0.0, 0.0]}
    return {"chimera": cid, "entry": entry, "rows": rows, "truth": truth}


def _pair():
    """Dose 0 (the recipient alone) and dose 0.1 (two donor contigs a far competitor explains)."""
    base = [(f"r{i}", "recipient", 60_000, {}) for i in range(6)]
    return [_chimera(0.0, base),
            _chimera(0.1, base + [("d1", "donor", 25_000, FAR), ("d2", "donor", 15_000, FAR)])]


def _toy_work(w, chims, scopes=P.SCOPES, missing_dna=None):
    """Manifest, truth, chimera FASTAs and current evidence of the chimeras in each scope.
    missing_dna: {chimera: [genome ids]} recorded as its panel_missing_dna (else [], as
    run_planted writes it when every panel genome had DNA)."""
    rng = random.Random(3)
    man = {"sample": S, "chimeras": {}, "skipped": {}}
    truth = []
    for ch in chims:
        e = ch["entry"]
        fa = P.chimera_fasta(w, S, ch["chimera"])
        C.write_fasta(fa, [(c, _seq(rng, 50)) for c in ch["truth"]])
        e.update(fasta=fa, sha256=C.sha256_file(fa))
        man["chimeras"][ch["chimera"]] = e
        truth += [{"chimera": ch["chimera"], "contig": c, "length": L, "origin": o,
                   "donor_mag": e["donor"], "relation": e["relation"],
                   "dose_target": e["dose_target"], "dose_realized": e["dose_realized"]}
                  for c, (o, L) in ch["truth"].items()]
    C.write_json(P.sdir(w, S, "chimeras.json"), man)
    C.write_tsv(P.sdir(w, S, "truth.tsv"), truth, MC.TRUTH_COLUMNS)
    for scope in scopes:
        edir = P.evidence_dir(w, S, scope)
        for ch in chims:
            rows = [dict(r) for r in ch["rows"]]
            A.decide(rows, "competitive")
            C.write_tsv(os.path.join(edir, f"{ch['chimera']}.tsv"), rows, A.EVIDENCE_COLUMNS)
            C.write_json(os.path.join(edir, f"{ch['chimera']}.json"), {
                "schema": P.EVIDENCE_SCHEMA, "chimera": ch["chimera"], "scope": scope,
                "af_stratum": ">=60",
                "key": {"fasta_sha256": ch["entry"]["sha256"], "audit_code": P.audit_code(),
                        "raw_hit_order": RP.RAW_HIT_ORDER},
                "panel_missing_dna": list((missing_dna or {}).get(ch["chimera"], []))})
    return man


def _criterion(path, scope):
    """A criterion.json choosing a non-default grid point; scope None: no `scope` field."""
    gid = next(g["grid_id"] for g in SP.GRID if not g["is_default"])
    d = {"decision": {"chosen": {"grid_id": gid}}}
    if scope is not None:
        d["scope"] = scope
    return C.write_json(str(path), d)


# ---------------------------------------------------------------- CheckM2 subset scope
def test_checkm2_stage_refuses_a_criterion_chosen_on_another_scope(tmp_path):
    w = str(tmp_path / "work")
    _toy_work(w, _pair())
    out = str(tmp_path / "c2")
    for crit_scope, scope in (("sample", "chimera"), ("chimera", "sample"), (None, "sample")):
        crit = _criterion(tmp_path / f"crit_{crit_scope}.json", crit_scope)
        with pytest.raises(ValueError, match=f"{crit_scope or 'chimera'}-scope evidence.*"
                                             f"--scope {scope}"):
            CS.stage(w, [S], out, criterion=crit, scope=scope)
        assert not os.path.exists(out)                      # refused before anything is written
    crit = _criterion(tmp_path / "crit_s.json", "sample")
    picked = CS.stage(w, [S], out, criterion=crit, scope="sample")
    meta = C.read_json(os.path.join(out, "subset.json"))
    assert meta["scope"] == "sample" and meta["criterion"] == crit and len(picked) == 1
    assert sum(s.startswith("chosen:") for s in meta["settings"]) == 1
    # a criterion.json without `scope` counts as chimera-scope (score_planted's default)
    CS.stage(w, [S], str(tmp_path / "c2c"), criterion=_criterion(tmp_path / "n.json", None),
             scope="chimera")
    assert C.read_json(str(tmp_path / "c2c" / "subset.json"))["scope"] == "chimera"


def test_checkm2_subset_staged_for_the_other_scope_is_restaged(tmp_path):
    w = str(tmp_path / "work")
    _toy_work(w, _pair())                     # the same rows in both scopes: the same key
    out = str(tmp_path / "c2")
    CS.stage(w, [S], out, scope="chimera")
    key = C.read_json(os.path.join(out, "subset.json"))["key"]
    os.makedirs(os.path.join(out, "checkm2"))            # stands for the chimera-scope report
    CS.stage(w, [S], out, scope="sample")
    meta = C.read_json(os.path.join(out, "subset.json"))
    assert meta["key"] == key and meta["scope"] == "sample"
    assert not os.path.exists(os.path.join(out, "checkm2"))
    os.makedirs(os.path.join(out, "checkm2"))
    CS.stage(w, [S], out, scope="sample")                 # same key and scope: kept
    assert os.path.isdir(os.path.join(out, "checkm2"))


def test_checkm2_stage_takes_the_criterion_score_planted_wrote(tmp_path):
    """The seam full_run.sh relies on: the criterion.json score_planted writes for a scope is
    staged under that scope and refused under the other."""
    w = str(tmp_path / "work")
    _toy_work(w, _pair())
    for crit_scope, other in (("sample", "chimera"), ("chimera", "sample")):
        sc = str(tmp_path / f"score_{crit_scope}")
        SP.run(w, [S], out=sc, scope=crit_scope)
        crit = os.path.join(sc, "criterion.json")
        assert C.read_json(crit)["scope"] == crit_scope
        out = str(tmp_path / f"c2_{crit_scope}")
        CS.stage(w, [S], out, criterion=crit, scope=crit_scope)
        meta = C.read_json(os.path.join(out, "subset.json"))
        assert (meta["scope"], meta["criterion"]) == (crit_scope, crit)
        bad = str(tmp_path / f"c2_{crit_scope}_as_{other}")
        with pytest.raises(ValueError, match=f"{crit_scope}-scope evidence.*--scope {other}"):
            CS.stage(w, [S], bad, criterion=crit, scope=other)
        assert not os.path.exists(bad)


# ------------------------------------------------------------- missing panel DNA refusal
def test_score_refuses_evidence_gathered_without_panel_dna(tmp_path):
    w = str(tmp_path / "work")
    chims = _pair()
    d0, d1 = chims[0]["chimera"], chims[1]["chimera"]
    _toy_work(w, chims, missing_dna={d1: ["871652.3", "2851652.3"]})
    for scope in P.SCOPES:
        with pytest.raises(RuntimeError) as ei:
            SP.load_sample(w, S, scope)
        msg = str(ei.value)
        edir = P.evidence_dir(w, S, scope)
        for f in (f"{d1}.tsv", f"{d1}.json"):
            assert os.path.join(edir, f) in msg
        assert d0 not in msg and "871652.3" in msg and "2851652.3" in msg
        assert "prefetch-refs" in msg and "delete" in msg
        # rerunning `evidence` redoes these records (their key holds the panel without the
        # genomes): deleting them first is optional
        assert f"evidence --sample {S} --scope {scope}`: it redoes these records by itself" \
            in msg and "first is optional" in msg
    out = str(tmp_path / "score")
    with pytest.raises(RuntimeError, match="panel_missing_dna"):
        SP.run(w, [S], out=out, scope="sample")
    assert not os.path.exists(os.path.join(out, "criterion.json"))
    with pytest.raises(RuntimeError, match="panel_missing_dna"):
        SP.compare_scopes(w, [S], out=str(tmp_path / "cmp"))
    with pytest.raises(RuntimeError, match="panel_missing_dna"):
        CS.stage(w, [S], str(tmp_path / "c2"), scope="sample")
    _toy_work(w, chims)                       # every panel genome had DNA: scored
    SP.run(w, [S], out=out, scope="sample")
    assert C.read_json(os.path.join(out, "criterion.json"))["n_chimeras"] == 2


# ------------------------------------------------------------------------ fidelity gate
FCH = [f"{FID}__concoct.bin.044__pl_diff_phylum_d30",
       f"{FID}__metabat2.bin.028__pl_diff_phylum_d00"]


def _fidelity_files(w, sample, chims, scope):
    """report.json and compare.json, all equal, laid out as run_planted fidelity and
    fidelity-compare write them (run_planted.fidelity_dir)."""
    d = RP.fidelity_dir(w, sample, scope)
    rules = sorted(A.RULES)
    C.write_json(os.path.join(d, "report.json"), {
        "sample": sample, "scope": scope, "created": C.now_ct(),
        "chimeras": {c: {"fasta_sha256": "0" * 64, "step1_selection_equal": True,
                         "step1_selection_differs": [],
                         "rules": {r: {"cells_differing": {}, "decisions_equal": True}
                                   for r in rules},
                         "all_cells_equal": True, "all_decisions_equal": True} for c in chims},
        "all_cells_equal": True, "all_decisions_equal": True})
    C.write_json(os.path.join(d, "compare.json"), {
        "sample": sample, "scope": scope, "created": C.now_ct(),
        "chimeras": {c: {"rules": {r: {"evidence_cells_equal": True, "decisions_equal": True,
                                       "replayed_equal": True, "reason_text_diffs": 0}
                                   for r in rules},
                         "n_rules": len(rules), "evidence_cells_equal": True,
                         "decisions_equal": True, "replayed_equal": True} for c in chims},
        "summary": {"evidence_cells_equal": len(chims), "decisions_equal": len(chims),
                    "replayed_equal": len(chims), "n": len(chims)}})
    return d


def _edit(path, fn):
    d = C.read_json(path)
    fn(d)
    C.write_json(path, d)


def test_check_fidelity_names_each_failing_report_and_flag(tmp_path):
    w = str(tmp_path / "work")
    dirs = {sc: _fidelity_files(w, FID, FCH, sc) for sc in P.SCOPES}
    assert SP.check_fidelity(w, FID, FCH) == []
    assert SP.check_fidelity(w, FID) == []                  # every chimera the reports hold
    rep = {sc: os.path.join(dirs[sc], "report.json") for sc in P.SCOPES}
    cmp_ = {sc: os.path.join(dirs[sc], "compare.json") for sc in P.SCOPES}
    c = FCH[0]

    def problems_after(path, fn, chimeras=FCH):
        keep = C.read_json(path)
        _edit(path, fn)
        try:
            return SP.check_fidelity(w, FID, chimeras)
        finally:
            C.write_json(path, keep)
    cases = [
        (rep["chimera"], lambda d: d["chimeras"][c].update(all_cells_equal=False),
         "all_cells_equal is not true for 1 of 2 chimeras: " + c),
        (rep["sample"], lambda d: d["chimeras"][c].update(all_decisions_equal=False),
         "all_decisions_equal is not true for 1 of 2 chimeras: " + c),
        (rep["sample"], lambda d: d.update(all_decisions_equal=False),       # report level only
         "all_decisions_equal is False"),
        (cmp_["chimera"], lambda d: d["chimeras"][c].update(evidence_cells_equal=False),
         "evidence_cells_equal is not true for 1 of 2 chimeras: " + c),
        (cmp_["sample"], lambda d: d["chimeras"][c].update(decisions_equal=False),
         "decisions_equal is not true for 1 of 2 chimeras: " + c),
        (cmp_["sample"], lambda d: d["chimeras"][c]["rules"].update(literal=None),
         f"{c} has no direct audit for rule(s) literal"),
        (rep["sample"], lambda d: d.update(scope="chimera"), "scope is 'chimera', not 'sample'"),
        (cmp_["chimera"], lambda d: d.update(sample="R2_B_D1"), "sample is 'R2_B_D1'"),
        (rep["chimera"], lambda d: d["chimeras"].pop(c),
         f"covers other chimeras than requested (missing ['{c}'], extra [])"),
        (cmp_["chimera"], lambda d: d["chimeras"].update({f"{FID}__x__pl_same_genus_d05": {}}),
         f"extra ['{FID}__x__pl_same_genus_d05']"),
    ]
    for path, fn, text in cases:
        probs = problems_after(path, fn)
        assert probs and all(p.startswith(f"{path}: ") for p in probs), (text, probs)
        assert any(text in p for p in probs), (text, probs)
    probs = problems_after(rep["chimera"], lambda d: d.update(chimeras={}), chimeras=None)
    assert probs == [f"{rep['chimera']}: holds no chimera"]
    for sc in P.SCOPES:                                  # a missing report, in either scope
        for path in (rep[sc], cmp_[sc]):
            keep = C.read_json(path)
            os.remove(path)
            probs = SP.check_fidelity(w, FID, FCH)
            C.write_json(path, keep)
            assert probs == [f"{path}: missing (run `run_planted fidelity` and "
                             f"`fidelity-compare` --sample {FID} --scope {sc})"]
    assert SP.check_fidelity(w, FID, FCH) == []


def test_check_fidelity_cli_exit_status(tmp_path):
    w = str(tmp_path / "work")
    for sc in P.SCOPES:
        _fidelity_files(w, FID, FCH, sc)
    argv = ["--work", w, "--check-fidelity", "--samples", FID, "--chimeras", *FCH]
    SP.main(argv)                                                  # passes: no exit
    path = os.path.join(RP.fidelity_dir(w, FID, "sample"), "compare.json")
    _edit(path, lambda d: d["chimeras"][FCH[1]].update(decisions_equal=False))
    with pytest.raises(SystemExit) as ei:
        SP.main(argv)
    msg = ei.value.code                                  # a message: exit status 1
    assert isinstance(msg, str) and "fidelity gate FAILED" in msg
    assert f"{path}: decisions_equal is not true for 1 of 2 chimeras: {FCH[1]}" in msg
    other = "R2_B_D1__x__pl_same_genus_d05"
    with pytest.raises(SystemExit) as ei:
        SP.main(["--work", w, "--check-fidelity", "--samples", FID, "--chimeras", other])
    assert other in ei.value.code and f"{FID}: none of --chimeras belongs to it" in ei.value.code
    with pytest.raises(SystemExit) as ei:                # --chimeras only with --check-fidelity
        SP.main(["--work", w, "--samples", FID, "--chimeras", *FCH])
    assert ei.value.code == 2


# ------------------------------------------------------------------------------ sandbox
STUB = r'''
import json
import os
import sys

RULES = ("combined", "competitive", "literal")
RAW_HIT_ORDER = "(-ani, -af_query, -af_ref, genome_id)"


def _arg(a, flag, default=None):
    return a[a.index(flag) + 1] if flag in a else default


def _args(a, flag):
    out = []
    if flag in a:
        for x in a[a.index(flag) + 1:]:
            if x.startswith("--"):
                break
            out.append(x)
    return out


def load_sample_step1(work, sample):
    # run_planted.load_sample_step1 stand-in: a pointer without the canonical hit order (written
    # before it was applied on read) is refused
    with open(os.path.join(work, sample, "sample_step1.json")) as fh:
        ptr = json.load(fh)
    if ptr.get("raw_hit_order") != RAW_HIT_ORDER:
        raise RuntimeError(sample + ": its per-sample step 1 was derived from the raw skani "
                           "records in their stored hit order")
    return {"source": ptr}


def _fidelity(a, cmd):
    # report.json / compare.json where run_planted writes them, all equal unless
    # SIM_FIDELITY_BAD = '<scope>:<file>:<flag>' (that flag false for the last chimera) or
    # '<scope>:<file>:absent' (not written)
    work, s, scope = _arg(a, "--work"), _arg(a, "--sample"), _arg(a, "--scope", "chimera")
    chs = _args(a, "--chimeras")
    d = os.path.join(work, s, "fidelity" if scope == "chimera" else "fidelity_" + scope)
    os.makedirs(d, exist_ok=True)
    name = "report.json" if cmd == "fidelity" else "compare.json"
    bad = os.environ.get("SIM_FIDELITY_BAD", "::").split(":")
    if bad[:2] == [scope, name] and bad[2] == "absent":
        return
    if name == "report.json":
        flags = ("all_cells_equal", "all_decisions_equal")
        per = {c: {f: True for f in flags} for c in chs}
        rep = {"sample": s, "scope": scope, "chimeras": per}
        rep.update({f: True for f in flags})
    else:
        flags = ("evidence_cells_equal", "decisions_equal", "replayed_equal")
        per = {c: dict({f: True for f in flags}, rules={r: {"n_contigs": [1, 1]} for r in RULES})
               for c in chs}
        rep = {"sample": s, "scope": scope, "chimeras": per, "summary": {}}
    if bad[:2] == [scope, name] and chs:
        per[chs[-1]][bad[2]] = False
        if bad[2] in rep:
            rep[bad[2]] = False
    with open(os.path.join(d, name), "w") as fh:
        json.dump(rep, fh)


def main(mod):
    a = sys.argv[1:]
    with open(os.environ["SIM_CALLS"], "a") as fh:
        fh.write(json.dumps({"mod": mod, "argv": a,
                             "NEED_FREE_WAIT_MIN": os.environ.get("NEED_FREE_WAIT_MIN")}) + "\n")
    fail = os.environ.get("SIM_FAIL")
    if fail and fail in " ".join([mod] + a):
        sys.exit(7)
    if mod == "run_planted" and "prefetch-refs" in a:
        rc = int(os.environ.get("SIM_PREFETCH_RC", "0"))
        if _arg(a, "--out"):
            with open(_arg(a, "--out"), "w") as fh:
                json.dump({"missing": ["9999.9"] if rc else []}, fh)
        sys.exit(rc)
    if mod == "run_planted" and ("fidelity" in a or "fidelity-compare" in a):
        _fidelity(a, "fidelity" if "fidelity" in a else "fidelity-compare")
    if mod == "score_planted" and "--fidelity-genomes" in a:
        sys.exit(int(os.environ.get("SIM_FIDELITY_GENOMES_RC", "0")))
    if mod == "score_planted" and "--check-fidelity" in a:
        os.chdir(os.environ["SIM_REAL_ROOT"])          # the real gate, on the sandbox reports
        os.execv(sys.executable, [sys.executable, "-m",
                                  "mag_pipeline.validation.planted.score_planted"] + a)
'''
STUB_PLIB = r'''
import json
import os
import zlib


def crc32(text):
    return zlib.crc32(text.encode()) & 0xFFFFFFFF


def load_manifest(work, sample):
    p = os.path.join(work, sample, "chimeras.json")
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)
'''
FAKE_FREE = r'''#!/usr/bin/env bash
# fake `free -g`: call n prints the n-th value of SIM_FREE_SEQ as `available` (the last repeats)
n=$(( $(cat "$SIM_FREE_COUNT" 2>/dev/null || echo 0) + 1 ))
echo "$n" > "$SIM_FREE_COUNT"
set -- $SIM_FREE_SEQ
[ "$n" -gt "$#" ] && n=$#
printf '               total        used        free      shared  buff/cache   available\n'
printf 'Mem:             251         100          50           1         100  %8s\n' "${!n}"
printf 'Swap:             59          44          15\n'
'''
FAKE_SLEEP = r'''#!/usr/bin/env bash
# fake `sleep`: records its argument and returns at once
echo "$1" >> "$SIM_SLEEP_LOG"
'''
STUB_MODULES = ("run_planted", "score_planted", "checkm2_subset", "make_chimeras", "panel_run",
                "gate_check", "panel_arm")


def _fid_manifest(work):
    """A manifest of the fidelity sample: 2 classes x doses 0, 0.1, 0.3 (the stage picks 5)."""
    chs = {}
    for rel in ("same_genus", "diff_phylum"):
        for i, dose in enumerate((0.0, 0.1, 0.3)):
            chs[P.chimera_id(f"{FID}__bin.{i:03d}", rel, dose)] = {"relation": rel,
                                                                  "dose_target": dose}
    os.makedirs(os.path.join(work, FID))
    with open(os.path.join(work, FID, "chimeras.json"), "w") as fh:
        json.dump({"chimeras": chs}, fh)
    return sorted(chs)


def _sandbox(tmp_path, free="500"):
    """snap/ (a prFBA whose mag_pipeline holds the stub modules and copies of the package's
    run/*.sh), an empty work dir (plus the fidelity sample's manifest and a panel summary for
    `beside`) and bin/ (fake free and sleep). -> dict(root, snap, work, run, env)."""
    root = tmp_path / "sb"
    snap = root / "snap"
    pl = snap / "mag_pipeline" / "validation" / "planted"
    (pl / "run").mkdir(parents=True)
    for d in (snap / "mag_pipeline", snap / "mag_pipeline" / "validation", pl):
        (d / "__init__.py").write_text("")
    (pl / "_stub.py").write_text(STUB)
    (pl / "plib.py").write_text(STUB_PLIB)
    for mod in STUB_MODULES:
        (pl / f"{mod}.py").write_text("from mag_pipeline.validation.planted import _stub\n"
                                      "from mag_pipeline.validation.planted._stub import *\n"
                                      "if __name__ == '__main__':\n"
                                      f"    _stub.main({mod!r})\n")
    for sh in ("full_run.sh", "panel_gate.sh", "postmerge_chain.sh"):
        shutil.copy2(os.path.join(RUN_DIR, sh), pl / "run" / sh)
    work = root / "work"
    (work / "panel" / "run" / "score").mkdir(parents=True)
    (work / "panel" / "run" / "score" / "panel_summary.json").write_text("{}")
    _fid_manifest(str(work))
    bindir = root / "bin"
    bindir.mkdir()
    for name, text in (("free", FAKE_FREE), ("sleep", FAKE_SLEEP)):
        (bindir / name).write_text(text)
        os.chmod(bindir / name, 0o755)
    env = {"PATH": f"{bindir}:{os.environ['PATH']}", "HOME": os.environ.get("HOME", str(root)),
           "LANG": "C", "PYTHONDONTWRITEBYTECODE": "1", "PLANTED_ROOT": str(snap),
           "PLANTED_WORK": str(work), "SNAP": str(snap), "NEED_GB": "0",
           "SIM_CALLS": str(root / "calls.jsonl"), "SIM_FREE_SEQ": free,
           "SIM_FREE_COUNT": str(root / "free.count"), "SIM_SLEEP_LOG": str(root / "sleeps.log"),
           "SIM_REAL_ROOT": REAL_ROOT}
    return {"root": root, "snap": snap, "work": work, "run": pl / "run", "env": env}


def _run(sb, script, *args, timeout=300, **extra):
    """Run a sandbox copy of a script with the sandbox env (+ extra; None unsets). -> (completed
    process, stub calls [{mod, argv, NEED_FREE_WAIT_MIN}], fake sleep arguments)."""
    env = {k: v for k, v in dict(sb["env"], **extra).items() if v is not None}
    inside = os.path.realpath(str(sb["root"])) + os.sep
    for k in ("PLANTED_ROOT", "PLANTED_WORK", "SNAP", "SIM_CALLS"):
        assert os.path.realpath(env[k]).startswith(inside), (k, env[k])     # never the live tree
    for k in ("SIM_CALLS", "SIM_FREE_COUNT", "SIM_SLEEP_LOG"):
        if os.path.exists(env[k]):
            os.remove(env[k])
    r = subprocess.run(["bash", str(sb["run"] / script), *args], env=env, cwd=str(sb["root"]),
                       capture_output=True, text=True, timeout=timeout)
    calls, sleeps = [], []
    if os.path.exists(env["SIM_CALLS"]):
        with open(env["SIM_CALLS"]) as fh:
            calls = [json.loads(line) for line in fh]
    if os.path.exists(env["SIM_SLEEP_LOG"]):
        with open(env["SIM_SLEEP_LOG"]) as fh:
            sleeps = fh.read().split()
    return r, calls, sleeps


# ----------------------------------------------------------------- full_run.sh stages
def test_full_run_checkm2_stage_stages_the_deciding_scope(tmp_path):
    sb = _sandbox(tmp_path)
    r, calls, _ = _run(sb, "full_run.sh", "checkm2")
    assert r.returncode == 0, r.stderr
    st = [c["argv"] for c in calls if c["mod"] == "checkm2_subset"]
    assert [a[0] for a in st] == ["stage", "checkm2", "report"]
    assert _arg(st[0], "--scope") == "sample"
    assert _arg(st[0], "--criterion") == os.path.join(str(sb["work"]), "score_sample",
                                                      "criterion.json")


def test_full_run_fidelity_runs_both_scopes_then_gates(tmp_path):
    sb = _sandbox(tmp_path)
    r, calls, _ = _run(sb, "full_run.sh", "fidelity")
    assert r.returncode == 0, r.stderr
    rp = [c["argv"] for c in calls if c["mod"] == "run_planted"]
    assert [(a[2], _arg(a, "--scope")) for a in rp] == [
        ("fidelity", "chimera"), ("fidelity-compare", "chimera"),
        ("fidelity", "sample"), ("fidelity-compare", "sample")]
    picked = _args(rp[0], "--chimeras")
    assert len(picked) == 5 and all(_args(a, "--chimeras") == picked for a in rp)
    assert all(_arg(a, "--sample") == FID for a in rp)
    fg = calls[0]["argv"]                    # first the genome features of these mini runs
    assert calls[0]["mod"] == "score_planted" and "--fidelity-genomes" in fg
    assert _args(fg, "--samples") == [FID] and _args(fg, "--chimeras") == picked
    gate = calls[-1]["argv"]
    assert calls[-1]["mod"] == "score_planted" and "--check-fidelity" in gate
    assert _args(gate, "--samples") == [FID] and _args(gate, "--chimeras") == picked
    assert "fidelity gate passed" in r.stderr
    fd = os.path.join(str(sb["work"]), FID)
    for bad, report, flag in (
            ("sample:compare.json:decisions_equal", "fidelity_sample/compare.json",
             "decisions_equal is not true"),
            ("chimera:report.json:all_cells_equal", "fidelity/report.json",
             "all_cells_equal is not true"),
            ("sample:report.json:absent", "fidelity_sample/report.json", "missing")):
        for d in ("fidelity", "fidelity_sample"):
            shutil.rmtree(os.path.join(fd, d), ignore_errors=True)
        r, calls, _ = _run(sb, "full_run.sh", "fidelity", SIM_FIDELITY_BAD=bad)
        assert r.returncode == 1, (bad, r.stderr)
        assert len([c for c in calls if c["mod"] == "run_planted"]) == 4    # all ran first
        lines = [ln for ln in r.stderr.splitlines() if os.path.join(fd, report) in ln]
        assert len(lines) == 1 and flag in lines[0], (bad, r.stderr)
    r, calls, _ = _run(sb, "full_run.sh", "fidelity", SIM_FIDELITY_GENOMES_RC="2")
    assert r.returncode == 2 and len(calls) == 1          # no mini run without the genomes


def test_need_free_polls_only_with_the_wait_variable(tmp_path):
    sb = _sandbox(tmp_path, free="10")
    r, calls, sleeps = _run(sb, "full_run.sh", "search")              # unset: as before
    assert (r.returncode, calls, sleeps) == (3, [], [])
    assert "only 10 GB available (< 60 GB): stopping" in r.stderr
    r, calls, sleeps = _run(sb, "full_run.sh", "search", NEED_FREE_WAIT_MIN="3")
    assert (r.returncode, calls, sleeps) == (3, [], ["60"] * 3)
    assert "only 10 GB available (< 60 GB) after 180 s: stopping" in r.stderr
    r, calls, sleeps = _run(sb, "full_run.sh", "search", NEED_FREE_WAIT_MIN="3",
                            SIM_FREE_SEQ="10 10 80")
    assert r.returncode == 0 and sleeps == ["60", "60"]
    assert [c["argv"][2] for c in calls] == ["search"]
    assert "80 GB available after 120 s: continuing" in r.stderr
    r, _, sleeps = _run(sb, "full_run.sh", "search", NEED_FREE_WAIT_MIN="1", NEED_FREE_POLL_S="20")
    assert r.returncode == 3 and sleeps == ["20"] * 3
    r, _, sleeps = _run(sb, "full_run.sh", "search", NEED_FREE_WAIT_MIN="0")
    assert r.returncode == 3 and sleeps == []
    for bad in ({"NEED_FREE_WAIT_MIN": "1.5"}, {"NEED_FREE_WAIT_MIN": "2", "NEED_FREE_POLL_S": "0"},
                {"NEED_FREE_WAIT_MIN": "2", "NEED_FREE_POLL_S": "x"}):
        r, calls, sleeps = _run(sb, "full_run.sh", "search", **bad)
        assert (r.returncode, calls, sleeps) == (2, [], []), bad


def test_need_free_polls_inside_the_per_sample_loops(tmp_path):
    sb = _sandbox(tmp_path, free="100 10 10 100")
    two = {"PLANTED_SAMPLES": "A B"}
    r, calls, sleeps = _run(sb, "full_run.sh", "gunc", **two)
    assert r.returncode == 3 and sleeps == [] and [_arg(c["argv"], "--sample") for c in calls] \
        == ["A"]
    r, calls, sleeps = _run(sb, "full_run.sh", "gunc", NEED_FREE_WAIT_MIN="5", **two)
    assert r.returncode == 0 and sleeps == ["60", "60"]
    assert [_arg(c["argv"], "--sample") for c in calls] == ["A", "B"]
    r, calls, sleeps = _run(sb, "full_run.sh", "evidence", NEED_FREE_WAIT_MIN="5", **two)
    assert r.returncode == 0 and sleeps == ["60", "60"]
    assert [(_arg(c["argv"], "--sample"), _arg(c["argv"], "--scope")) for c in calls] == [
        ("A", "sample"), ("A", "chimera"), ("B", "sample"), ("B", "chimera")]


def test_panel_gate_need_free_polls_like_full_run(tmp_path):
    sb = _sandbox(tmp_path, free="10 80")
    for stage, subs in (("panel-evidence", ["evidence"]), ("gate", ["stage", "checkm2", "gate"])):
        r, calls, sleeps = _run(sb, "panel_gate.sh", stage)
        assert (r.returncode, calls, sleeps) == (3, [], []), stage
        r, calls, sleeps = _run(sb, "panel_gate.sh", stage, NEED_FREE_WAIT_MIN="2")
        assert r.returncode == 0 and sleeps == ["60"], (stage, r.stderr)
        assert [c["argv"][0] for c in calls] == subs
    r, calls, sleeps = _run(sb, "panel_gate.sh", "panel-evidence", NEED_FREE_WAIT_MIN="2",
                            SIM_FREE_SEQ="10")
    assert (r.returncode, calls, sleeps) == (3, [], ["60", "60"])


# ------------------------------------------------------------------- postmerge_chain.sh
def test_postmerge_chain_prefetches_then_runs_the_stages(tmp_path):
    sb = _sandbox(tmp_path)
    w = str(sb["work"])
    r, calls, sleeps = _run(sb, "postmerge_chain.sh", WAIT_MIN="4")
    assert r.returncode == 0, r.stdout + r.stderr
    assert r.stdout.rstrip().endswith("done") and sleeps == []
    i = next(k for k, c in enumerate(calls) if "prefetch-refs" in c["argv"])
    assert i == 13 and all("sample-step1" in c["argv"] for c in calls[:i])    # after REAPPLY
    pf = calls[i]["argv"]
    assert _arg(pf, "--work") == w and sorted(_args(pf, "--samples")) == sorted(SAMPLES13)
    assert _arg(pf, "--out") == os.path.join(w, "prefetch_refs.json")
    assert (_arg(pf, "--retries"), _arg(pf, "--workers")) == ("3", "4")
    fg = calls[i + 1]                                              # then fidelity-genomes
    assert fg["mod"] == "score_planted" and "--fidelity-genomes" in fg["argv"]
    assert _args(fg["argv"], "--samples") == [FID] and len(_args(fg["argv"], "--chimeras")) == 5
    assert calls[i + 2]["mod"] == "make_chimeras"                  # then the first stage
    assert all(c["NEED_FREE_WAIT_MIN"] == "4" for c in calls)
    st = next(c["argv"] for c in calls if c["mod"] == "checkm2_subset")
    assert _arg(st, "--scope") == "sample"
    fid = [(c["argv"][2], _arg(c["argv"], "--scope")) for c in calls
           if c["mod"] == "run_planted" and c["argv"][2].startswith("fidelity")]
    assert fid == [("fidelity", "chimera"), ("fidelity-compare", "chimera"),
                   ("fidelity", "sample"), ("fidelity-compare", "sample")]
    assert any("--check-fidelity" in c["argv"] for c in calls)
    assert "fidelity gate passed" in r.stderr
    assert calls[-1]["mod"] == "score_planted" and "--panel-summary" in calls[-1]["argv"]


def test_postmerge_chain_stops_on_a_failed_prefetch_or_fidelity_gate(tmp_path):
    sb = _sandbox(tmp_path)
    w = str(sb["work"])
    r, calls, _ = _run(sb, "postmerge_chain.sh", SIM_PREFETCH_RC="2")
    assert r.returncode == 2 and "prefetch-refs" in calls[-1]["argv"]       # no stage after it
    assert os.path.join(w, "prefetch_refs.json") in r.stdout
    r, calls, _ = _run(sb, "postmerge_chain.sh", SIM_FAIL="prefetch-refs")  # any failure
    assert r.returncode == 7 and "prefetch-refs" in calls[-1]["argv"]
    r, calls, _ = _run(sb, "postmerge_chain.sh", SIM_FIDELITY_GENOMES_RC="2")
    assert r.returncode == 2 and "--fidelity-genomes" in calls[-1]["argv"]  # no stage after it
    assert os.path.join(w, FID, "fidelity_genomes.json") in r.stdout
    r, calls, _ = _run(sb, "postmerge_chain.sh",
                       SIM_FIDELITY_BAD="sample:compare.json:decisions_equal")
    assert r.returncode == 1 and "--check-fidelity" in calls[-1]["argv"]
    assert not any(c["mod"] in ("checkm2_subset", "panel_run", "gate_check") for c in calls)


def test_postmerge_chain_lets_need_free_wait_inside_a_stage(tmp_path):
    sb = _sandbox(tmp_path, free="10")
    r, calls, sleeps = _run(sb, "postmerge_chain.sh", WAIT_MIN="2")
    assert r.returncode == 3 and sleeps == ["60", "60"]
    assert calls[-1]["mod"] == "make_chimeras"           # `search` waited 2 min, then stopped
    assert "only 10 GB available (< 60 GB) after 120 s: stopping" in r.stderr


def test_postmerge_chain_refuses_a_wait_that_is_not_a_number(tmp_path):
    sb = _sandbox(tmp_path)
    for bad in ({"WAIT_MIN": "1.5"}, {"NEED_GB": "70G"}):
        r, calls, sleeps = _run(sb, "postmerge_chain.sh", **bad)
        assert (r.returncode, calls, sleeps) == (2, [], []), (bad, r.stdout)


def test_postmerge_chain_checks_the_poll_interval_first(tmp_path):
    """NEED_FREE_POLL_S is checked with NEED_GB and WAIT_MIN, before step 1, not at the first
    need_free hours later; unset or empty, need_free's default (60 s) applies."""
    sb = _sandbox(tmp_path)
    for bad in ("0", "00", "x", "1.5", "-5"):
        r, calls, sleeps = _run(sb, "postmerge_chain.sh", NEED_FREE_POLL_S=bad)
        assert (r.returncode, calls, sleeps) == (2, [], []), (bad, r.stdout)
        assert f"NEED_FREE_POLL_S='{bad}' must be a whole number >= 1" in r.stdout
    for ok in ("30", ""):
        r, calls, _ = _run(sb, "postmerge_chain.sh", NEED_FREE_POLL_S=ok)
        assert r.returncode == 0 and r.stdout.rstrip().endswith("done"), (ok, r.stdout)


# ------------------------------------------------------- need_free at its exact threshold
def test_need_free_lets_a_step_run_at_exactly_its_threshold(tmp_path):
    """`free -g` showing exactly the GB a step needs lets it run at once (no wait, no log of
    one), in both scripts and with or without NEED_FREE_WAIT_MIN."""
    for script, stage, need, sub in (("full_run.sh", "search", "60", "search"),
                                     ("panel_gate.sh", "panel-evidence", "50", "evidence"),
                                     ("panel_gate.sh", "gate", "60", "stage")):
        sb = _sandbox(tmp_path / f"{script}_{stage}", free=need)
        for wait in (None, "3"):
            r, calls, sleeps = _run(sb, script, stage, NEED_FREE_WAIT_MIN=wait)
            assert r.returncode == 0 and sleeps == [], (script, stage, wait, r.stderr)
            argv0 = [c["argv"][2] if script == "full_run.sh" else c["argv"][0] for c in calls]
            assert argv0[0] == sub, (script, stage, argv0)
            assert "available" not in r.stderr, (script, stage, wait, r.stderr)
    sb = _sandbox(tmp_path / "below", free="59")         # one GB less: stops (or waits)
    r, calls, sleeps = _run(sb, "full_run.sh", "search")
    assert (r.returncode, calls, sleeps) == (3, [], [])


# --------------------------------------------------- full_run.sh step1: current pointers only
def _pointer(work, sample, hit_order):
    """A per-sample step-1 pointer (as run_planted sample-step1 writes it: paths of the
    snapshot files, raw_hit_order unless hit_order is None)."""
    d = os.path.join(work, sample, "sample_step1")
    os.makedirs(d, exist_ok=True)
    ptr = {"sample": sample,
           "selection": C.write_json(os.path.join(d, "selection.json"), {}),
           "hits_mapped": C.write_json(os.path.join(d, "hits_mapped.json"), {}),
           "raw_hits": C.write_json(os.path.join(d, "raw.json"), {})}
    if hit_order is not None:
        ptr["raw_hit_order"] = hit_order
    return C.write_json(os.path.join(work, sample, "sample_step1.json"), ptr)


def test_full_run_step1_derives_again_a_pointer_run_planted_refuses(tmp_path):
    # the real run_planted.load_sample_step1, which the stage asks (the sandbox's stand-in has
    # the same rule): a pointer without the canonical hit order is refused, one with it accepted
    w = str(tmp_path / "toy")
    _pointer(w, "A", RP.RAW_HIT_ORDER)
    _pointer(w, "B", None)
    assert RP.load_sample_step1(w, "A")["source"]["raw_hit_order"] == RP.RAW_HIT_ORDER
    with pytest.raises(RuntimeError, match="stored hit order"):
        RP.load_sample_step1(w, "B")
    sb = _sandbox(tmp_path)
    w = str(sb["work"])
    _pointer(w, "A", RP.RAW_HIT_ORDER)                   # current: kept
    _pointer(w, "B", None)                               # derived in the stored order: again
    _pointer(w, "D", "(skani's order)")                  # another order: again
    r, calls, _ = _run(sb, "full_run.sh", "step1", PLANTED_SAMPLES="A B C D")      # C: none
    assert r.returncode == 0, r.stderr
    assert [(c["argv"][2], _arg(c["argv"], "--sample")) for c in calls] == [
        ("sample-step1", "B"), ("sample-step1", "C"), ("sample-step1", "D")]
    assert all(_arg(c["argv"], "--threads") for c in calls)
    assert "A: step 1 present and current" in r.stderr
    assert "B: step 1 present but not current (RuntimeError: B: its per-sample step 1 was " \
           "derived from the raw skani records in their stored hit order): deriving it again" \
        in r.stderr
    assert "D: step 1 present but not current" in r.stderr


# ---------------------------------------------------------------- fidelity genomes
def test_full_run_fidelity_genomes_stage(tmp_path):
    sb = _sandbox(tmp_path)
    r, calls, _ = _run(sb, "full_run.sh", "fidelity-genomes")
    assert r.returncode == 0, r.stderr
    assert len(calls) == 1 and calls[0]["mod"] == "score_planted"
    a = calls[0]["argv"]
    assert "--fidelity-genomes" in a and _args(a, "--samples") == [FID]
    _, fcalls, _ = _run(sb, "full_run.sh", "fidelity")             # the fidelity stage's picks
    picked = _args(next(c["argv"] for c in fcalls if c["mod"] == "run_planted"), "--chimeras")
    assert len(picked) == 5 and _args(a, "--chimeras") == picked
    r, calls, _ = _run(sb, "full_run.sh", "fidelity-genomes", SIM_FIDELITY_GENOMES_RC="2")
    assert r.returncode == 2 and len(calls) == 1                # a genome still missing
    r, calls, _ = _run(sb, "full_run.sh", "fidelity-genomes", FIDELITY_SAMPLE="R2_B_D1")
    assert (r.returncode, calls) == (0, [])                     # no manifest yet: nothing
    assert "R2_B_D1 has no chimera manifest yet: nothing to fetch now" in r.stderr
    r, calls, _ = _run(sb, "full_run.sh", "fidelity", FIDELITY_SAMPLE="R2_B_D1")
    assert (r.returncode, calls) == (1, [])                     # `fidelity` cannot do without
    assert "fidelity: no chimera picked for R2_B_D1" in r.stderr


def _id_translate(raw, *a, **k):
    """refs.translate_hits stand-in: the records as they are."""
    return {m: dict(r) for m, r in raw.items()}, {"n": len(raw)}


def _first_hit_select(mapped, knobs):
    """synth.select stand-in: the first hit (of the canonical order) is the one reference."""
    return {m: {"tier": "species" if r.get("top20") else "below",
                "n_selected": 1 if r.get("top20") else 0,
                "selected": [{"genome_id": r["top20"][0]["genome_id"]}] if r.get("top20")
                else []} for m, r in mapped.items()}


def _fid_genomes_toy(tmp_path, monkeypatch):
    """FID with bins r, d, o1, o2 (own references 1001.1 .. 1004.1) and o3 (abstains); chimera
    c1 (r + d) whose step-1 record names 1001.1 first as stored but 2583990.3 first in the
    canonical order, and c2 (o1 + o2) without a step-1 record. The genome cache is cache/ in
    tmp_path (1001.1 and 1002.1 there); refs.ensure_genomes is a fake (no network)."""
    from mag_pipeline import refs as R
    monkeypatch.setattr(RP.R, "translate_hits", _id_translate)
    monkeypatch.setattr(RP.S, "select", _first_hit_select)
    w = str(tmp_path / "work")
    b = {x: f"{FID}__{x}" for x in ("r", "d", "o1", "o2", "o3")}
    sel = {b[x]: {"tier": "species", "n_selected": 1, "selected": [{"genome_id": g}]}
           for x, g in (("r", "1001.1"), ("d", "1002.1"), ("o1", "1003.1"), ("o2", "1004.1"))}
    sel[b["o3"]] = {"tier": "below", "n_selected": 0, "selected": []}
    d = os.path.join(w, FID, "sample_step1")
    C.write_json(os.path.join(w, FID, "sample_step1.json"), {
        "selection": C.write_json(os.path.join(d, "selection.json"), sel),
        "hits_mapped": C.write_json(os.path.join(d, "hits_mapped.json"), {}),
        "raw_hits": None, "raw_hit_order": RP.RAW_HIT_ORDER})
    c1 = P.chimera_id(b["r"], "diff_phylum", 0.3)
    c2 = P.chimera_id(b["o1"], "same_genus", 0.0)
    man = {"sample": FID, "chimeras": {
        c1: {"chimera": c1, "recipient": b["r"], "donor": b["d"], "sha256": "a" * 64},
        c2: {"chimera": c2, "recipient": b["o1"], "donor": b["o2"], "sha256": "b" * 64}}}
    C.write_json(os.path.join(w, FID, "chimeras.json"), man)

    def hit(g, afq):
        return {"genome_id": g, "ani": 99.1, "af_query": afq, "af_ref": 50.0, "af_pass": True}
    C.write_json(RP._step1_path(w, FID, c1), {"chimera": c1, "fasta_sha256": "a" * 64,
                                              "raw": {"top20": [hit("1001.1", 60.0),
                                                                hit("2583990.3", 80.0)]}})
    cache = tmp_path / "cache"
    cache.mkdir()
    for g in ("1001.1", "1002.1"):
        (cache / f"{g}.json").write_text("{}")
    monkeypatch.setattr(R, "genome_path", lambda g: str(cache / f"{g}.json"))
    calls, fail = [], {}

    def fake_ensure(gids, *, builder="fast", workers=4):
        calls.append(sorted(gids))
        out = {}
        for g in sorted(gids):
            if fail.get(g, 0) > 0:
                fail[g] -= 1
                out[g] = {"error": f"HTTPError: 503 for {g}"}
            else:
                (cache / f"{g}.json").write_text("{}")
                out[g] = {"path": str(cache / f"{g}.json"), "source": "fetched"}
        return out
    monkeypatch.setattr(R, "ensure_genomes", fake_ensure)
    return {"work": w, "bins": b, "c1": c1, "c2": c2, "cache": cache, "calls": calls,
            "fail": fail}


def test_fidelity_genomes_are_those_the_mini_runs_build_from(tmp_path, monkeypatch):
    t = _fid_genomes_toy(tmp_path, monkeypatch)
    w, b, c1, c2 = t["work"], t["bins"], t["c1"], t["c2"]
    need, no_step1 = SP.fidelity_source_genomes(w, FID, [c1])
    # c1's mini run: every bin but its recipient r and donor d (o3 abstains), plus c1 itself,
    # whose reference is the first hit of the canonical order (not of the stored one)
    assert need == {"1003.1": [b["o1"]], "1004.1": [b["o2"]], "2583990.3": [c1]}
    assert no_step1 == []
    need, no_step1 = SP.fidelity_source_genomes(w, FID, [c1, c2])
    assert need == {"1001.1": [b["r"]], "1002.1": [b["d"]], "1003.1": [b["o1"]],
                    "1004.1": [b["o2"]], "2583990.3": [c1]}
    assert no_step1 == [c2]                    # listed, not failed: `search` makes its record
    with pytest.raises(ValueError, match="not in"):
        SP.fidelity_source_genomes(w, FID, [f"{FID}__x__pl_same_genus_d05"])
    assert t["calls"] == []


def test_fidelity_genomes_are_fetched_with_retries_and_missing_ones_exit_2(tmp_path,
                                                                          monkeypatch):
    import time
    t = _fid_genomes_toy(tmp_path, monkeypatch)
    w, c1, c2, calls = t["work"], t["c1"], t["c2"], t["calls"]
    sleeps = []
    monkeypatch.setattr(time, "sleep", sleeps.append)
    t["fail"].update({"1004.1": 1, "2583990.3": 9})     # 1004.1 on the 2nd attempt; never
    out = str(tmp_path / "fg.json")
    argv = ["--work", w, "--fidelity-genomes", "--samples", FID, "--chimeras", c1, c2,
            "--out", out]
    with pytest.raises(SystemExit) as ei:
        SP.main(argv)
    assert ei.value.code == 2
    assert calls == [["1003.1", "1004.1", "2583990.3"], ["1004.1", "2583990.3"],
                     ["2583990.3"]] and sleeps == [20, 40]
    rep = C.read_json(out)
    assert rep["counts"] == {"needed": 5, "present": 2, "fetched": 2, "missing": 1,
                             "chimeras_without_step1": 1}
    assert (rep["present"], rep["fetched"], rep["missing"]) == (
        ["1001.1", "1002.1"], ["1003.1", "1004.1"], ["2583990.3"])
    assert rep["errors"] == {"2583990.3": "HTTPError: 503 for 2583990.3"}
    assert rep["needed"]["2583990.3"] == [c1] and rep["chimeras_without_step1"] == [c2]
    # once BV-BRC answers: nothing missing, exit 0, the default report path
    t["fail"].clear()
    calls.clear()
    SP.main(argv[:-2])
    assert calls == [["2583990.3"]]
    rep = C.read_json(os.path.join(w, FID, SP.FIDELITY_GENOMES_REPORT))
    assert rep["missing"] == [] and rep["counts"]["present"] == 4
    # all present: no fetch at all
    calls.clear()
    SP.main(argv)
    assert calls == []
    # --retries 0 reports only (exit 2 while a genome is missing)
    os.remove(t["cache"] / "1003.1.json")
    with pytest.raises(SystemExit) as ei:
        SP.main(argv + ["--retries", "0"])
    assert ei.value.code == 2 and calls == []
    assert C.read_json(out)["errors"] == {"1003.1": "not fetched (report only)"}
    # argument checks: one sample, its own chimeras
    for bad in (["--work", w, "--fidelity-genomes", "--samples", FID],
                ["--work", w, "--fidelity-genomes", "--samples", FID, "R2_B_D1",
                 "--chimeras", c1],
                ["--work", w, "--fidelity-genomes", "--samples", FID, "--chimeras", c1,
                 "R2_B_D1__x__pl_same_genus_d05"],
                ["--work", w, "--fidelity-genomes", "--check-fidelity", "--samples", FID,
                 "--chimeras", c1]):
        with pytest.raises(SystemExit) as ei:
            SP.main(bad)
        assert ei.value.code == 2 and calls == [], bad


# ------------------------------------------------------------ CheckM2's own memory check
def test_checkm2_waits_for_memory_as_need_free_does(capsys):
    def run(env, seq):
        vals, sleeps = list(seq), []

        def avail():
            return vals.pop(0) if len(vals) > 1 else vals[0]
        try:
            got = CS.wait_for_memory(60, "CheckM2", env=env, sleep=sleeps.append,
                                     available=avail)
        except SystemExit as e:
            got = ("exit", e.code)
        return got, sleeps
    assert run({}, [59.6]) == (("exit", 3), [])                    # unset: at once, exit 3
    assert "only 59.6 GB available (< 60 GB): not starting CheckM2" in capsys.readouterr().err
    assert run({}, [60.0]) == (60.0, [])                            # exactly enough: runs
    assert run({"NEED_FREE_WAIT_MIN": "3"}, [10.0]) == (("exit", 3), [60, 60, 60])
    assert "only 10.0 GB available (< 60 GB) after 180 s: not starting CheckM2" \
        in capsys.readouterr().err
    assert run({"NEED_FREE_WAIT_MIN": "3"}, [10.0, 10.0, 80.5]) == (80.5, [60, 60])
    assert "80.5 GB available after 120 s: starting CheckM2" in capsys.readouterr().err
    assert run({"NEED_FREE_WAIT_MIN": "3"}, [60.0]) == (60.0, [])
    assert run({"NEED_FREE_WAIT_MIN": "1", "NEED_FREE_POLL_S": "20"}, [10.0]) == (
        ("exit", 3), [20, 20, 20])
    assert run({"NEED_FREE_WAIT_MIN": "0"}, [10.0]) == (("exit", 3), [])
    for bad in ({"NEED_FREE_WAIT_MIN": "1.5"}, {"NEED_FREE_WAIT_MIN": "2", "NEED_FREE_POLL_S": "0"},
                {"NEED_FREE_WAIT_MIN": "2", "NEED_FREE_POLL_S": "x"}):
        assert run(bad, [80.0]) == (("exit", 2), []), bad
    assert run({"NEED_FREE_WAIT_MIN": "", "NEED_FREE_POLL_S": "x"}, [80.0]) == (80.0, [])


def test_checkm2_subset_checkm2_polls_with_the_wait_variable(tmp_path, monkeypatch):
    import time
    from mag_pipeline import qc as Q
    w = str(tmp_path / "work")
    _toy_work(w, _pair())
    out = str(tmp_path / "c2")
    CS.stage(w, [S], out, scope="sample")
    seq, sleeps, runs = [30.0, 30.0, 75.0], [], []
    monkeypatch.setattr(Q, "available_gb", lambda: seq.pop(0) if len(seq) > 1 else seq[0])
    monkeypatch.setattr(time, "sleep", sleeps.append)

    def fake_checkm2(inp, odir, threads=16):
        runs.append(sorted(os.listdir(inp)))
        rep = os.path.join(odir, "out", "quality_report.tsv")
        os.makedirs(os.path.dirname(rep), exist_ok=True)
        with open(rep, "w") as fh:
            fh.write("Name\tCompleteness_General\tContamination\n")
        return rep
    monkeypatch.setattr(Q, "run_checkm2", fake_checkm2)
    monkeypatch.setenv("NEED_FREE_WAIT_MIN", "5")
    monkeypatch.delenv("NEED_FREE_POLL_S", raising=False)
    CS.checkm2(out)
    assert sleeps == [60, 60] and len(runs) == 1             # waited 2 min, then CheckM2
    shutil.rmtree(os.path.join(out, "checkm2"))
    monkeypatch.delenv("NEED_FREE_WAIT_MIN")                  # unset: a shortfall stops at once
    seq[:] = [59.6]
    with pytest.raises(SystemExit) as ei:
        CS.checkm2(out)
    assert ei.value.code == 3 and len(runs) == 1 and sleeps == [60, 60]
    assert not os.path.exists(os.path.join(out, "checkm2"))


# ------------------------------------------------------------- evidence of another order
def test_score_refuses_evidence_from_another_hit_order(tmp_path):
    w = str(tmp_path / "work")
    chims = _pair()
    _toy_work(w, chims)
    js = os.path.join(P.evidence_dir(w, S, "sample"), f"{chims[1]['chimera']}.json")
    good = C.read_json(js)
    assert good["key"]["raw_hit_order"] == RP.RAW_HIT_ORDER
    for key in ({k: v for k, v in good["key"].items() if k != "raw_hit_order"},
                dict(good["key"], raw_hit_order="(skani's order)")):
        C.write_json(js, dict(good, key=key))
        with pytest.raises(ValueError, match="another hit order"):
            SP.load_sample(w, S, "sample")
        with pytest.raises(ValueError, match="another hit order"):
            SP.run(w, [S], out=str(tmp_path / "score"), scope="sample")
        with pytest.raises(ValueError, match="another hit order"):
            CS.stage(w, [S], str(tmp_path / "c2"), scope="sample")
    C.write_json(js, good)
    assert len(SP.load_sample(w, S, "sample")) == 2


# ------------------------------------------------------------ an unreadable fidelity report
def test_check_fidelity_names_an_unreadable_report(tmp_path):
    import sys
    w = str(tmp_path / "work")
    dirs = {sc: _fidelity_files(w, FID, FCH, sc) for sc in P.SCOPES}
    argv = ["--work", w, "--check-fidelity", "--samples", FID, "--chimeras", *FCH]
    cases = [(os.path.join(dirs["chimera"], "report.json"), '{"sample": "R2_A_H2O", "chim'),
             (os.path.join(dirs["sample"], "compare.json"), "not JSON"),
             (os.path.join(dirs["sample"], "report.json"), "[1, 2]"),
             (os.path.join(dirs["chimera"], "compare.json"), '{"chimeras": ["x"]}')]
    for path, text in cases:
        with open(path) as fh:
            keep = fh.read()
        with open(path, "w") as fh:
            fh.write(text)
        probs = SP.check_fidelity(w, FID, FCH)
        assert len(probs) == 1 and probs[0].startswith(f"{path}: unreadable ("), (text, probs)
        with pytest.raises(SystemExit) as ei:
            SP.main(argv)
        assert isinstance(ei.value.code, str) and f"{path}: unreadable (" in ei.value.code
        with open(path, "w") as fh:
            fh.write(keep)
    assert SP.check_fidelity(w, FID, FCH) == []
    # a chimera entry that is not an object fails its flags and rules, no exception
    path = os.path.join(dirs["sample"], "compare.json")
    _edit(path, lambda d: d["chimeras"].update({FCH[0]: "equal"}))
    probs = SP.check_fidelity(w, FID, FCH)
    assert f"{path}: evidence_cells_equal is not true for 1 of 2 chimeras: {FCH[0]}" in probs
    assert f"{path}: {FCH[0]} has no direct audit for rule(s) combined, competitive, literal" \
        in probs
    # the CLI as the stage runs it: exit status 1, the file named, no traceback
    path = cases[0][0]
    with open(path, "w") as fh:
        fh.write(cases[0][1])
    r = subprocess.run([sys.executable, "-m", "mag_pipeline.validation.planted.score_planted",
                        *argv], cwd=REAL_ROOT, capture_output=True, text=True, timeout=300)
    assert r.returncode == 1 and f"{path}: unreadable (" in r.stderr, r.stderr
    assert "Traceback" not in r.stderr
