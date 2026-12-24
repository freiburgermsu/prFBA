"""Loop logic of refine.py with step 1, QC and the audit replaced by fakes (no tools run).

MAGs (sample S): A loses two contaminants and converges; B's pruning fails the QC gate and is
reverted; D is clean; E is abstained and clean; F keeps a contaminant flagged past max_iter.
Run: ~/Documents/py_venv/bin/python -m pytest mag_pipeline/tests/test_refine.py (from prFBA/)
"""
import os

import pytest

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline import qc as Q
from mag_pipeline import refine as RF
from mag_pipeline import runs as RU
from mag_pipeline import synth as S

SAMPLE = "S"
BINS = {
    "A": ["a1", "a2", "a3", "a_contam1", "a_contam2"],
    "B": ["b1", "b2", "b3", "b_contam1"],
    "D": ["d1", "d2", "d3"],
    "E": ["e1", "e2"],
    "F": ["f1", "f2", "f_contam1", "f_contam2", "f_contam3", "f_contam4"],
}
SEQ = "ACGT" * 500


def _mag(b):
    return C.mag_id(SAMPLE, b)


@pytest.fixture
def run(tmp_path):
    src = tmp_path / "bins_src"
    src.mkdir()
    for b, contigs in BINS.items():
        C.write_fasta(str(src / f"{b}.fa"), [(c, SEQ) for c in contigs])
    rd = str(tmp_path / "run")
    RU.init_run(rd, {"sample": SAMPLE, "bins_src": str(src)})
    return rd


def _contigs(run_dir, k, mag):
    return [C.split_contig_name(n)[1]
            for n, _, _ in C.read_fasta(os.path.join(RU.bins_dir(run_dir, k), f"{mag}.fa"))]


def fake_step1(run_dir, k, *, mags=None, topk=100, threads=16, knobs=None, fetch_dna=True):
    it = RU.iter_dir(run_dir, k)
    allm = RU.list_mags(RU.bins_dir(run_dir, k))
    search = sorted(allm if mags is None else mags)
    sel, hits, man = {}, {}, {}
    prev = RU.iter_dir(run_dir, k - 1) if k else None
    for m in allm:
        if m in search:
            ab = m == _mag("E")
            sel[m] = {"selected": [] if ab else [{"genome_id": f"{len(m)}.{k}"}],
                      "tier": "abstain" if ab else "species"}
            hits[m] = {"top20": []}
            man[m] = {"status": "abstained" if ab else "built", "built_iter": k}
        else:
            ps = C.read_json(os.path.join(prev, "selection.json"))[m]
            sel[m] = dict(ps, carried_from=ps.get("carried_from", f"iter{k - 1}"))
            hits[m] = C.read_json(os.path.join(prev, "hits_mapped.json"))[m]
            pm = C.read_json(os.path.join(prev, "synth", "manifest.json"))[m]
            man[m] = dict(pm, carried_from=pm.get("carried_from", f"iter{k - 1}"))
    os.makedirs(os.path.join(it, "synth"), exist_ok=True)
    C.write_json(os.path.join(it, "selection.json"), sel)
    C.write_json(os.path.join(it, "hits_mapped.json"), hits)
    C.write_json(os.path.join(it, "synth", "manifest.json"),
                 {"_meta": {"searched": search}, **man})
    C.write_json(os.path.join(it, "step1.json"), {"iteration": k, "searched": len(search)})
    fake_step1.calls.append((k, search))


def fake_qc(run_dir, k, *, mags=None, threads=16, gunc=True, checkm1=False):
    rows = []
    for m in sorted(mags):
        cs = _contigs(run_dir, k, m)
        n_contam = sum("contam" in c for c in cs)
        comp = 95.0
        if m == _mag("B") and "b_contam1" not in cs:
            comp = 80.0                           # B's "contaminant" carried real markers
        cont = 6.0 * n_contam if m != _mag("B") else 3.0
        keep = comp >= 50 and cont < 10
        rows.append({"iteration": k, "mag": m, "n_contigs": len(cs), "bp": len(cs) * len(SEQ),
                     "checkm2_model": "general", "checkm2_completeness": comp,
                     "checkm2_contamination": cont, "checkm2_general_completeness": comp,
                     "checkm2_specific_completeness": comp, "gunc_pass": True,
                     "checkm1_completeness": comp - 1, "checkm1_contamination": cont + 1,
                     "keep": keep, "hq": keep and comp >= 90 and cont < 5})
    os.makedirs(os.path.join(RU.iter_dir(run_dir, k), "qc"), exist_ok=True)
    C.write_tsv(os.path.join(RU.iter_dir(run_dir, k), "qc", "qc.tsv"), rows, Q.QC_COLUMNS)
    fake_qc.calls.append((k, sorted(mags)))
    return rows


def fake_audit(run_dir, k, *, mags=None, rule=A.DEFAULT_RULE, params=None, threads=16):
    out = os.path.join(RU.iter_dir(run_dir, k), "audit")
    os.makedirs(out, exist_ok=True)
    sel = C.read_json(os.path.join(RU.iter_dir(run_dir, k), "selection.json"))
    ev, summ = [], []
    for m in sorted(mags):
        status = "built" if sel[m]["selected"] else "abstained"
        cs = _contigs(run_dir, k, m)
        flagged = [c for c in cs if "contam" in c]
        if m == _mag("F"):
            flagged = flagged[:1]                 # one per iteration: F outlives max_iter
        for c in cs:
            dec = "REMOVE_COMPETITOR" if c in flagged else "KEEP_OWN"
            ev.append({"iteration": k, "mag": m, "contig": C.contig_name(m, c),
                       "length": len(SEQ), "mag_status": status, "decision": dec,
                       "rule": rule, "reason": "fake"})
        summ.append({"iteration": k, "mag": m, "mag_status": status, "n_contigs": len(cs),
                     "n_flagged": len(flagged), "n_removed": len(flagged),
                     "status": "PRUNED" if flagged else "AUDITED", "guard": ""})
    C.write_tsv(os.path.join(out, "contig_evidence.tsv"), ev, A.EVIDENCE_COLUMNS)
    C.write_tsv(os.path.join(out, "mag_summary.tsv"), summ, A.MAG_SUMMARY_COLUMNS)
    C.write_json(os.path.join(out, "audit.json"),
                 {"iteration": k, "audited": sorted(mags), "rule": rule,
                  "params": {**A.DEFAULT_PARAMS, **(params or {})}})
    fake_audit.calls.append((k, sorted(mags)))


@pytest.fixture
def fakes(monkeypatch):
    for f in (fake_step1, fake_qc, fake_audit):
        f.calls = []
    monkeypatch.setattr(S, "run_step1", fake_step1)
    monkeypatch.setattr(Q, "run_qc", fake_qc)
    monkeypatch.setattr(A, "audit_iteration", fake_audit)
    return monkeypatch


def _check_final(run_dir):
    st = RF.load_state(run_dir)
    m = {b: _mag(b) for b in BINS}
    assert st["phase"] == "done"
    assert st["status"][m["A"]] == "CONVERGED"
    assert st["status"][m["B"]] == "FROZEN_QC"
    assert st["status"][m["D"]] == "CONVERGED"
    assert st["status"][m["E"]] == "ABSTAINED_NO_CHANGE"
    assert st["status"][m["F"]] == "MAX_ITER"
    assert st["accepted"][m["B"]] == 0 and st["accepted"][m["A"]] == 1
    fin = os.path.join(run_dir, "final", "bins")
    got = {b: sorted(C.split_contig_name(n)[1]
                     for n, _, _ in C.read_fasta(os.path.join(fin, f"{m[b]}.fa"))) for b in BINS}
    assert got["A"] == ["a1", "a2", "a3"]
    assert got["B"] == sorted(BINS["B"])                       # reverted
    assert got["F"] == ["f1", "f2", "f_contam3", "f_contam4"]  # max_iter 2: two rounds applied
    # B's rejected proposal is kept aside in iter1 and iter1 holds the accepted version
    assert os.path.exists(os.path.join(RU.iter_dir(run_dir, 1), "rejected", "bins",
                                       f"{m['B']}.fa"))
    assert "b_contam1" in _contigs(run_dir, 1, m["B"])
    sel1 = C.read_json(os.path.join(RU.iter_dir(run_dir, 1), "selection.json"))
    assert sel1[m["B"]]["reverted_from"] == "iter1" and sel1[m["B"]]["carried_from"] == "iter0"
    removed = C.read_tsv(os.path.join(run_dir, "final", "removed_contigs.tsv"))
    assert sorted(C.split_contig_name(r["contig"])[1] for r in removed) == \
        ["a_contam1", "a_contam2", "f_contam1", "f_contam2"]
    un = C.read_tsv(os.path.join(run_dir, "final", "unapplied_removals.tsv"))
    assert sorted((C.split_contig_name(r["contig"])[1], r["why"]) for r in un) == \
        [("b_contam1", "gate_rejected"), ("f_contam3", "max_iter")]
    summ = {r["mag"]: r for r in C.read_tsv(os.path.join(run_dir, "final",
                                                         "refine_summary.tsv"))}
    assert float(summ[m["A"]]["checkm2_contamination_0"]) == 12.0
    assert float(summ[m["A"]]["checkm2_contamination_final"]) == 0.0
    assert summ[m["A"]]["keep_0"] == "0" and summ[m["A"]]["keep_final"] == "1"
    report = open(os.path.join(run_dir, "final", "REPORT.md")).read()
    assert "FROZEN_QC: 1" in report and "KEEP:" in report
    return st


def test_loop(run, fakes):
    RF.refine(run, max_iter=2, threads=2)
    st = _check_final(run)
    # step 1 and QC ran for every MAG at k=0, then only for the proposals
    m = {b: _mag(b) for b in BINS}
    assert fake_step1.calls[0] == (0, sorted(m.values()))
    assert fake_step1.calls[1] == (1, sorted([m["A"], m["B"], m["F"]]))
    assert fake_step1.calls[2] == (2, [m["F"]])
    assert fake_audit.calls[1] == (1, sorted([m["A"], m["F"]]))   # B rejected: not audited
    assert [h["pruned"] for h in st["history"]] == [3, 1, 0]


def test_resume_after_crash(run, fakes):
    real_gate = Q.gate
    boom = {"n": 0}

    def crashing_gate(prev, new, gp=None):
        boom["n"] += 1
        if boom["n"] == 2:
            raise RuntimeError("simulated crash in the gate")
        return real_gate(prev, new, gp)
    fakes.setattr(Q, "gate", crashing_gate)
    with pytest.raises(RuntimeError):
        RF.refine(run, max_iter=2, threads=2)
    st = RF.load_state(run)
    assert st["k"] == 1 and st["phase"] == "gate"
    fakes.setattr(Q, "gate", real_gate)
    RF.refine(run, max_iter=2, threads=2)
    _check_final(run)


def test_settings_mismatch_refused(run, fakes):
    RF.refine(run, max_iter=2, threads=2)
    with pytest.raises(ValueError):
        RF.refine(run, max_iter=3, threads=2)


def test_report_only_is_idempotent(run, fakes):
    RF.refine(run, max_iter=2, threads=2)
    a = open(os.path.join(run, "final", "refine_summary.tsv")).read()
    RF.finalize(run)
    assert open(os.path.join(run, "final", "refine_summary.tsv")).read() == a


def _write_qa(path, vals):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("Bin Id\tMarker lineage\tCompleteness\tContamination\tStrain heterogeneity\n")
        for m, (comp, cont, het) in vals.items():
            fh.write(f"{m}\tk__Bacteria (UID203)\t{comp}\t{cont}\t{het}\n")


def test_checkm1_section(run, fakes):
    """CheckM1 outside the loop: unchanged MAGs must reproduce iteration 0; changed MAGs get
    deltas, the CheckM2 agreement line and the strain-heterogeneity split."""
    RF.refine(run, max_iter=2, threads=2)
    m = {b: _mag(b) for b in BINS}
    _write_qa(os.path.join(RU.iter_dir(run, 0), "qc", "checkm1", "qa.tsv"),
              {m["A"]: (94.0, 13.0, 10.0), m["F"]: (94.0, 25.0, 80.0)})
    _write_qa(os.path.join(run, "final", "qc", "checkm1", "qa.tsv"),
              {m["A"]: (94.0, 1.0, 0.0), m["F"]: (94.0, 13.0, 50.0), m["B"]: (94.0, 4.0, 0.0),
               m["D"]: (94.0, 1.0, 0.0), m["E"]: (94.0, 1.0, 0.0)})
    rows = {r["mag"]: r for r in RF.finalize(run)}
    assert rows[m["A"]]["checkm1_contamination_0"] == 13.0
    assert rows[m["A"]]["checkm1_contamination_final"] == 1.0
    report = open(os.path.join(run, "final", "REPORT.md")).read()
    sec = report.split("## CheckM1 (outside the loop)")[1].split("## Caveats")[0]
    assert "the 3 MAGs that lost nothing get exactly their baseline values" in sec
    assert "2 MAGs lost contigs" in sec
    assert "fell by ≥ 2 points in 2 of the 2 MAGs" in sec
    assert "1 changed MAGs below 50" in sec and "1 at or above 50" in sec
    assert "| A | 94.0 → 94.0 (+0.0) | 13.0 → 1.0 (-12.0) | +60.0 | -12.0 | 10.0 → 0.0 |" in sec
    # a MAG that lost nothing but moved is reported, not hidden
    _write_qa(os.path.join(run, "final", "qc", "checkm1", "qa.tsv"),
              {m["A"]: (94.0, 1.0, 0.0), m["F"]: (94.0, 13.0, 50.0), m["B"]: (94.0, 4.0, 0.0),
               m["D"]: (93.0, 1.5, 0.0), m["E"]: (94.0, 1.0, 0.0)})
    RF.finalize(run)
    report = open(os.path.join(run, "final", "REPORT.md")).read()
    assert "1 of the 3 MAGs that lost nothing do not reproduce" in report
    assert "D (-1.00/+0.50)" in report


def test_checkm1_floor_in_the_summary(run, fakes):
    """Andrew 2026-12-24: keep_final (and hq_final) also need CheckM1 completeness >= 30. Below it the MAG is not kept
    and REPORT.md names it; with no CheckM1 value keep_final is undecided (empty in the TSV, so no reader counts it as
    kept) until checkm1-final, and keep_0 (which nothing fills later) is the CheckM2 + GUNC flag, reported;
    final/manifest.json records the floor."""
    RF.refine(run, max_iter=2, threads=2)
    m = {b: _mag(b) for b in BINS}
    before = {r["mag"]: r for r in C.read_tsv(os.path.join(run, "final", "refine_summary.tsv"))}
    assert all(before[m[b]]["keep_final"] == "1" for b in "ABDE") and before[m["F"]]["keep_final"] == "0"
    acc = RF.load_state(run)["accepted"]
    for k in {0, acc[m["D"]]}:                  # D: no CheckM1 at iteration 0 or in its accepted iteration
        q = os.path.join(RU.iter_dir(run, k), "qc", "qc.tsv")
        rows = C.read_tsv(q)
        for r in rows:
            if r["mag"] == m["D"]:
                r["checkm1_completeness"] = r["checkm1_contamination"] = ""
        C.write_tsv(q, rows, Q.QC_COLUMNS)
    _write_qa(os.path.join(run, "final", "qc", "checkm1", "qa.tsv"),
              {m["A"]: (94.0, 1.0, 0.0), m["B"]: (29.99, 1.0, 0.0), m["E"]: (30.0, 1.0, 0.0),
               m["F"]: (10.0, 1.0, 0.0)})
    rows = {r["mag"]: r for r in RF.finalize(run)}
    assert (rows[m["A"]]["keep_final"], rows[m["E"]]["keep_final"]) == (True, True)    # 30 is kept
    assert (rows[m["B"]]["keep_final"], rows[m["B"]]["hq_final"]) == (False, False)    # 29.99 is not
    assert rows[m["B"]]["keep_0"] is True        # iteration 0's CheckM1 (from qc.tsv) is above the floor
    assert (rows[m["D"]]["keep_final"], rows[m["D"]]["hq_final"]) == (None, None)
    assert (rows[m["D"]]["keep_0"], rows[m["D"]]["hq_0"]) == (True, True)   # no iteration-0 CheckM1: CheckM2 + GUNC
    assert rows[m["F"]]["keep_final"] is False   # failed CheckM2 + GUNC already
    tsv = {r["mag"]: r for r in C.read_tsv(os.path.join(run, "final", "refine_summary.tsv"))}
    assert (tsv[m["B"]]["keep_final"], tsv[m["D"]]["keep_final"], tsv[m["E"]]["keep_final"]) == ("0", "", "1")
    report = open(os.path.join(run, "final", "REPORT.md")).read()
    assert "CheckM1 completeness ≥ 30 (the CheckM1 floor, from 2026-12-24)" in report
    assert f"KEEP lost to the CheckM1 floor (CheckM2 + GUNC pass, CheckM1 completeness < 30), final: 1 ({m['B']})" \
        in report
    assert "KEEP undecided for 1 MAGs" in report
    assert "KEEP at iteration 0 without the CheckM1 floor for 1 MAGs" in report
    meta = C.read_json(os.path.join(run, "final", "manifest.json"))["_meta"]
    assert meta["keep_rule"] == {"checkm1_min_completeness": 30.0}


def test_checkm1_section_absent(run, fakes):
    RF.refine(run, max_iter=2, threads=2)
    report = open(os.path.join(run, "final", "REPORT.md")).read()
    assert "CheckM1 has not been run on the final bins yet" in report


# --------------------------------------------------- review item 23: no baseline_qc_dir
def _cwd_checkm1(cwd, bin_id, het):
    """A CheckM1 qa.tsv and lineage.ms in <cwd>/checkm1, where a run without baseline_qc_dir
    must never look."""
    _write_qa(os.path.join(str(cwd), "checkm1", "qa.tsv"), {bin_id: (90.0, 2.0, het)})
    os.makedirs(os.path.join(str(cwd), "checkm1", "out"), exist_ok=True)
    with open(os.path.join(str(cwd), "checkm1", "out", "lineage.ms"), "w") as fh:
        fh.write(f"# [Lineage Marker File]\n{bin_id}\t1\tUID1\tk__Bacteria\t5449\t104\n")


def test_strain_het_0_ignores_the_working_directory(run, tmp_path, monkeypatch):
    """run.json without baseline_qc_dir and no iteration-0 CheckM1: no strain heterogeneity,
    never the qa.tsv of the current directory (it was read as os.path.join('', 'checkm1'))."""
    assert not RU.load_run(run)["inputs"].get("baseline_qc_dir")
    _cwd_checkm1(tmp_path / "cwd", "A", 42.5)
    monkeypatch.chdir(tmp_path / "cwd")
    assert RF._strain_het_0(run, [_mag("A"), _mag("B")]) == {_mag("A"): None, _mag("B"): None}


def test_iter0_checkm1_files_ignore_the_working_directory(run, tmp_path, monkeypatch):
    """Same pattern in _iter0_checkm1_files (finalize's marker lineages, checkm1-fixed's
    iteration-0 marker sets): nothing is resolved against the current directory."""
    _cwd_checkm1(tmp_path / "cwd", "A", 42.5)
    monkeypatch.chdir(tmp_path / "cwd")
    qa0, ms0, key0 = RF._iter0_checkm1_files(run)
    assert not (qa0 and os.path.exists(qa0)), qa0
    assert not (ms0 and os.path.exists(ms0)), ms0
    assert key0(_mag("A")) == "A"


def test_checkm1_fixed_without_iteration0_checkm1_refuses(run, fakes, tmp_path, monkeypatch):
    """checkm1-fixed needs the iteration-0 lineage.ms: with no baseline and no own CheckM1 it
    refuses (RuntimeError), it neither crashes on a missing path nor uses the cwd's file."""
    RF.refine(run, max_iter=2, threads=2)
    ms_final = os.path.join(run, "final", "qc", "checkm1", "out", "lineage.ms")
    os.makedirs(os.path.dirname(ms_final))
    with open(ms_final, "w") as fh:
        fh.write("# [Lineage Marker File]\n")
    _cwd_checkm1(tmp_path / "cwd", "A", 42.5)
    monkeypatch.chdir(tmp_path / "cwd")
    monkeypatch.setattr(Q, "run_checkm1_markers", lambda *a, **k: (_ for _ in ()).throw(
        AssertionError("checkm1-fixed scored bins with marker sets from the cwd")))
    with pytest.raises(RuntimeError, match="needs CheckM1 of iteration 0"):
        RF.checkm1_fixed(run, threads=2)


# ---------------------------------- review item 27: MINORITY_ANCHOR / IDENTITY_CONFLICT flags
GUARDED = {"D": "MINORITY_ANCHOR", "E": "IDENTITY_CONFLICT"}     # E is abstained (no flags key)


def guarded_audit(run_dir, k, *, mags=None, rule=A.DEFAULT_RULE, params=None, threads=16):
    """fake_audit, with D's anchor a minority (DESIGN 4.3) and E tripping the majority guard."""
    fake_audit(run_dir, k, mags=mags, rule=rule, params=params, threads=threads)
    p = os.path.join(RU.iter_dir(run_dir, k), "audit", "mag_summary.tsv")
    rows = C.read_tsv(p)
    for r in rows:
        b = r["mag"].split(C.MAG_SEP, 1)[1]
        if b in GUARDED:
            r["guard"] = r["status"] = GUARDED[b]
    C.write_tsv(p, rows, A.MAG_SUMMARY_COLUMNS)


def test_finalize_flags_the_genomes_of_minority_anchor_and_identity_conflict_mags(run, fakes):
    """DESIGN 4.3: a MINORITY_ANCHOR MAG is reported, its synthetic genome is flagged and it is
    not pruned; final/manifest.json and final/selection.json carry the status (audit_status and
    a flag) so their consumers see it without reading refine_summary.tsv."""
    fakes.setattr(A, "audit_iteration", guarded_audit)
    RF.refine(run, max_iter=2, threads=2)
    st = RF.load_state(run)
    assert {b: st["status"][_mag(b)] for b in GUARDED} == GUARDED
    fin = os.path.join(run, "final")

    def check():
        man = C.read_json(os.path.join(fin, "manifest.json"))
        sel = C.read_json(os.path.join(fin, "selection.json"))
        for b, status in GUARDED.items():
            for name, d in (("manifest", man), ("selection", sel)):
                e = d[_mag(b)]
                assert e.get("audit_status") == status, (name, b, e)
                assert e.get("flags", []).count(f"audit_status:{status}") == 1, (name, b, e)
        for b in ("A", "B", "F"):                    # CONVERGED / FROZEN_QC / MAX_ITER: unchanged
            assert "audit_status" not in man[_mag(b)] and "audit_status" not in sel[_mag(b)]
            assert not any(str(f).startswith("audit_status:")
                           for f in man[_mag(b)].get("flags") or [])
    check()
    RF.finalize(run)                                  # report-only rerun: idempotent
    check()
    # the iteration records the final entries were copied from are untouched
    m0 = C.read_json(os.path.join(RU.iter_dir(run, 0), "synth", "manifest.json"))[_mag("D")]
    s0 = C.read_json(os.path.join(RU.iter_dir(run, 0), "selection.json"))[_mag("D")]
    assert "audit_status" not in m0 and "flags" not in m0 and "flags" not in s0


# ------------------------------------------- review item 35: refine.json statuses and FROZEN_QC
def test_refine_json_statuses_include_the_mags_the_gate_froze(run, fakes):
    """DESIGN 5.4 (iter<k>/refine.json statuses) and 5.1 (FROZEN_QC: gate rejected; reverted):
    every MAG finishes in exactly one iteration's statuses, the gate's FROZEN_QC included."""
    RF.refine(run, max_iter=2, threads=2)
    st = RF.load_state(run)
    recs = [C.read_json(os.path.join(RU.iter_dir(run, k), "refine.json")) for k in range(3)]
    assert recs[1]["statuses"].get(_mag("B")) == "FROZEN_QC"       # rejected at iter1
    seen = {}
    for k, rec in enumerate(recs):
        for m, status in rec["statuses"].items():
            assert m not in seen, (m, seen.get(m), k)
            seen[m] = status
    assert seen == st["status"]
    assert [r["stop_reason"] for r in recs] == [None, None, "max_iter"]
    assert recs[1]["gate"][_mag("B")]["accepted"] is False


# --------------------------------------------- review item 36c: final/manifest.json provenance
def test_final_manifest_meta_carries_code_provenance(run, fakes):
    """DESIGN 2: final/manifest.json's _meta records the code that wrote final/ (until then it
    was recorded nowhere once final/ was rewritten by a later version of refine.py)."""
    RF.refine(run, max_iter=2, threads=2)
    meta = C.read_json(os.path.join(run, "final", "manifest.json"))["_meta"]
    code = meta["code"]
    assert {"git_head", "dirty", "files"} <= set(code)
    assert code["files"]["mag_pipeline/refine.py"]["sha256"] == C.sha256_file(RF.__file__)
    assert meta["settings"] == RF.load_state(run)["settings"]


# ================================================= refine CLI --param / --gate (review item 50)
def _refine_cli(argv, monkeypatch):
    """Parse `refine ...` argv as `python -m mag_pipeline` does and run its fn with refine()
    replaced; returns the keyword arguments refine() got."""
    import argparse
    got = {}
    monkeypatch.setattr(RF, "refine", lambda run_dir, **kw: got.update(kw, run_dir=run_dir))
    ap = argparse.ArgumentParser(prog="python -m mag_pipeline")
    sub = ap.add_subparsers(dest="cmd", required=True)
    RF.add_cli(sub)
    a = ap.parse_args(["refine", "--run-dir", "/nonexistent/run", *argv])
    a.fn(a)
    return got


def test_refine_cli_parses_overrides_as_the_defaults_types(monkeypatch):
    """A list parameter (mm_args) is shell words, or a JSON list; numbers take the default's
    type (an int written as a float default becomes a float)."""
    kw = _refine_cli(["--param", "mm_args=--secondary=no -N 5 -p '0.5'",
                      "--param", "comp_frac=0.2", "--param", "floor_bp=50000",
                      "--param", "comp_af_min=2", "--param", "preset=asm10",
                      "--gate", "max_completeness_drop=5", "--knob", "select_all_window=0.1"],
                     monkeypatch)
    assert kw["params"] == {"mm_args": ["--secondary=no", "-N", "5", "-p", "0.5"],
                            "comp_frac": 0.2, "floor_bp": 50000, "comp_af_min": 2.0,
                            "preset": "asm10"}
    assert type(kw["params"]["comp_af_min"]) is float and type(kw["params"]["floor_bp"]) is int
    assert kw["gate_params"] == {"max_completeness_drop": 5.0}
    assert kw["knobs"] == {"select_all_window": 0.1}                 # --knob as before
    kw = _refine_cli(["--param", 'mm_args=["--secondary=no", "-N", "5"]'], monkeypatch)
    assert kw["params"] == {"mm_args": ["--secondary=no", "-N", "5"]}
    kw = _refine_cli([], monkeypatch)                                # the pilot runs' settings
    assert (kw["params"], kw["gate_params"], kw["knobs"]) == ({}, {}, {})


def test_refine_cli_takes_a_string_parameter_as_one_stripped_word(monkeypatch):
    """Repair round: contig_audit hands preset to minimap2 as one argument (-x), and minimap2
    refuses ' asm20' and 'asm20 -k 15' ('unknown preset'). Recorded unchecked in the run's
    settings, such a value fails only at the iteration-0 audit, after step 1 and QC, and the
    run then needs a new run dir (refine refuses other settings on resume)."""
    kw = _refine_cli(["--param", "preset= asm20 "], monkeypatch)
    assert kw["params"] == {"preset": "asm20"}


@pytest.mark.parametrize("argv, key", [
    (["--param", "comp_frc=0.2"], "comp_frc"),                       # misspelt key
    (["--gate", "max_completness_drop=5"], "max_completness_drop"),
    (["--param", "floor_bp=1.5"], "floor_bp"),                       # int parameter
    (["--param", "comp_frac=lots"], "comp_frac"),
    (["--param", "mm_args=[1, 2]"], "mm_args"),                      # not a list of strings
    (["--param", "mm_args=-N '5"], "mm_args"),                       # unbalanced quote
    (["--gate", "q_weight=nan"], "q_weight"),
    (["--param", "preset="], "preset"),
    (["--param", "preset= "], "preset"),
    (["--param", "preset=asm20 -k 15"], "preset"),                   # one minimap2 preset word
    (["--gate", "q_weight"], "q_weight"),                            # no '='
])
def test_refine_cli_rejects_an_override_it_cannot_use_and_names_the_key(argv, key, monkeypatch):
    with pytest.raises(SystemExit, match=key) as exc:
        _refine_cli(argv, monkeypatch)
    assert exc.value.code not in (0, None)


# ============ refine --param through contig_audit's validator (integration pass, 2026-12-03)
def _audit_outcome(tokens):
    """contig_audit's own verdict on `--param` tokens: ('ok', the validated overrides) or
    ('refused', the message the refine CLI exits with: 'refine: ' + the validator's)."""
    try:
        return "ok", A.parse_params(tokens)
    except ValueError as exc:
        return "refused", f"refine: {exc}"


def _refine_outcome(tokens, monkeypatch):
    """The refine CLI's verdict on the same tokens, in _audit_outcome's form."""
    try:
        kw = _refine_cli([x for t in tokens for x in ("--param", t)], monkeypatch)
    except SystemExit as exc:
        return "refused", str(exc.code)
    return "ok", kw["params"]


def _types(d):
    return {k: type(v) for k, v in d.items()}


@pytest.mark.parametrize("token, want", [
    ("preset= asm20", {"preset": "asm20"}),          # space-padded: stripped to the one word
    ("preset=asm20 -k 15", None),                    # minimap2 -x takes one preset word
    ("mm_args=-N 50", {"mm_args": ["-N", "50"]}),    # shell words, never a str to splat
    ("min_len=-1", None),                            # int parameters are counts and lengths
    ("min_len=3.0", {"min_len": 3}),                 # an integral number is the int
    ("comp_genera=1e1", {"comp_genera": 10}),
    ("comp_frc=0.2", None),                          # misspelt key
], ids=["padded-preset", "multiword-preset", "mm_args-words", "min_len=-1", "min_len=3.0",
        "comp_genera=1e1", "misspelt-key"])
def test_refine_param_follows_contig_audit_parse_params(token, want, monkeypatch):
    """DEFAULT_PARAMS has one rule set: refine --param gives exactly what contig_audit's
    parse_params (`audit --param`) gives, the same overrides of the same types or the same
    refusal. The three int cases are where refine's own validator differed (it took
    min_len=-1 and refused min_len=3.0 and comp_genera=1e1)."""
    got = _refine_outcome([token], monkeypatch)
    assert got == _audit_outcome([token])
    if want is None:
        assert got[0] == "refused" and token.partition("=")[0] in got[1], got
    else:
        assert got == ("ok", want) and _types(got[1]) == _types(want)


def _magp_refine(run_dir, argv):
    """`python -m mag_pipeline refine --run-dir RUN_DIR ARGV` in-process, with refine() itself
    running (step 1, QC and the audit are the fakes)."""
    import argparse
    ap = argparse.ArgumentParser(prog="python -m mag_pipeline")
    sub = ap.add_subparsers(dest="cmd", required=True)
    RF.add_cli(sub)
    a = ap.parse_args(["refine", "--run-dir", run_dir, *argv])
    return a.fn(a)


def _files(d):
    """{path under d: (size, mtime_ns)} of every file below d."""
    out = {}
    for root, _, names in os.walk(d):
        for n in names:
            p = os.path.join(root, n)
            st = os.lstat(p)
            out[os.path.relpath(p, d)] = (st.st_size, st.st_mtime_ns)
    return out


LOOP = ["--max-iter", "2", "--threads", "2"]       # test_loop's settings, through the CLI


@pytest.mark.parametrize("token", ["comp_frc=0.2", "min_len=-1", "mm_args=-N '50",
                                   "preset=asm20 -k 15"])
def test_refine_cli_refuses_a_bad_param_before_writing_anything(token, run, fakes):
    """A misspelt key, or a value contig_audit refuses, stops the CLI before refine() records
    its settings: no refine_state.json, no file of the run dir changed, no phase run."""
    before = _files(run)
    with pytest.raises(SystemExit, match=token.partition("=")[0]) as exc:
        _magp_refine(run, ["--param", token, *LOOP])
    assert exc.value.code not in (0, None)
    assert not os.path.exists(RF.state_path(run))
    assert _files(run) == before
    assert fake_step1.calls == fake_qc.calls == fake_audit.calls == []


SAME = {"mm_args": ["-N", "50"], "min_len": 3, "comp_af_min": 2.0}     # validated overrides


def test_refine_cli_resume_with_the_same_params_is_not_refused(run, fakes):
    """refine_state.json records the validated overrides, and the audit phase compares
    DEFAULT_PARAMS plus them with audit.json['params']. A run killed after iteration 1's audit
    wrote audit.json resumes with the same overrides (spelt otherwise here: a JSON list, 3 for
    3.0, 2.0 for 2), keeps that audit instead of redoing it and ends as test_loop's run does;
    a call on the finished run only rewrites final/."""
    crashed = []

    def audit_then_crash(run_dir, k, **kw):
        fake_audit(run_dir, k, **kw)
        aj = os.path.join(RU.iter_dir(run_dir, k), "audit", "audit.json")
        C.write_json(aj, dict(C.read_json(aj), audit_version=A.AUDIT_VERSION))
        if k == 1 and not crashed:
            crashed.append(k)
            raise RuntimeError("killed after the audit wrote audit.json")
    fakes.setattr(A, "audit_iteration", audit_then_crash)
    with pytest.raises(RuntimeError, match="killed"):
        _magp_refine(run, ["--param", "mm_args=-N 50", "--param", "min_len=3.0",
                           "--param", "comp_af_min=2", *LOOP])
    st = RF.load_state(run)
    assert (st["k"], st["phase"]) == (1, "audit")
    assert st["settings"]["params"] == SAME and _types(st["settings"]["params"]) == _types(SAME)
    aj = C.read_json(os.path.join(RU.iter_dir(run, 1), "audit", "audit.json"))
    assert aj["params"] == {**A.DEFAULT_PARAMS, **SAME}           # mm_args a list, not a str
    respelt = ["--param", 'mm_args=["-N", "50"]', "--param", "min_len=3",
               "--param", "comp_af_min=2.0", *LOOP]
    _magp_refine(run, respelt)
    assert [c[0] for c in fake_audit.calls] == [0, 1, 2]          # iteration 1's audit kept
    st = _check_final(run)
    assert st["settings"]["params"] == SAME
    _magp_refine(run, respelt)                                    # finished: final/ only
    assert [c[0] for c in fake_audit.calls] == [0, 1, 2] and len(fake_step1.calls) == 3


def test_refine_cli_resume_with_other_params_is_refused(run, fakes):
    """Other validated overrides than the run's are refused as before (ValueError naming
    clone-run) and nothing is recorded: another value, another list, an override dropped, none
    at all."""
    _magp_refine(run, ["--param", "mm_args=-N 50", "--param", "min_len=3.0", *LOOP])
    state = open(RF.state_path(run)).read()
    for other in (["--param", "mm_args=-N 50", "--param", "min_len=4"],
                  ["--param", "mm_args=-N 5 0", "--param", "min_len=3"],
                  ["--param", "min_len=3"], []):
        with pytest.raises(ValueError, match="other settings.*clone-run"):
            _magp_refine(run, [*other, *LOOP])
        assert open(RF.state_path(run)).read() == state
