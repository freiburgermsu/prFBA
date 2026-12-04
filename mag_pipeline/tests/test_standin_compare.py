"""validation/recruit_holdout/standin.compare(): a stand-in's final/ against its source's.

Since the Batch B merge (2026-12-03, 10:26 PM CST; review item 27) refine.finalize adds to the
final/selection.json entries of MINORITY_ANCHOR and IDENTITY_CONFLICT MAGs the key
'audit_status' and the flag 'audit_status:<status>' (DESIGN 4.3, 5.5). A source final/ written
before that merge (the four pilot runs') and a stand-in's final/ written after it differ only
there: compare() reports selection_equal without those two additions (on both sides),
selection_equal_raw as stored, and the MAGs whose entries differ only by them. Synthetic final/
dirs; the last test runs the real refine loop (step 1, QC and the audit faked), refine.finalize
and standin.build.
Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest mag_pipeline/tests/test_standin_compare.py
"""
import copy
import os

import pytest

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline import qc as Q
from mag_pipeline import refine as RF
from mag_pipeline import runs as RU
from mag_pipeline import synth as S
from mag_pipeline.validation.recruit_holdout import standin as SI

SAMPLE = "S"
SEQ = "ACGT" * 50
ABSENT = object()                 # an entry without a 'flags' key


def _mag(b):
    return C.mag_id(SAMPLE, b)


def _set_flags(entry, flags):
    if flags is ABSENT:
        entry.pop("flags", None)
    else:
        entry["flags"] = copy.deepcopy(flags)


# final statuses of the synthetic finals: D and E are of the flagged kind (refine.FLAGGED_STATUSES)
STATUSES = {_mag("A"): "CONVERGED", _mag("B"): "FROZEN_QC", _mag("D"): "MINORITY_ANCHOR",
            _mag("E"): "IDENTITY_CONFLICT"}
FLAGGED = [_mag("D"), _mag("E")]


def _pre_selection():
    """final/selection.json as refine.finalize wrote it before the Batch B merge: each MAG's
    record of its accepted iteration plus accepted_iteration (shaped like the pilot's entries)."""
    two = ["select_all:window=0.0", "tie_union"]
    return {
        _mag("A"): {"selected": [{"genome_id": "1.1"}], "tier": "species", "flags": list(two),
                    "accepted_iteration": 1},
        _mag("B"): {"selected": [{"genome_id": "2.1"}], "tier": "genus", "flags": list(two),
                    "accepted_iteration": 0},
        _mag("D"): {"selected": [{"genome_id": "3.1"}], "tier": "species", "flags": list(two),
                    "accepted_iteration": 0},
        _mag("E"): {"status": "abstained", "tier": "below", "flags": ["abstain_below_family"],
                    "accepted_iteration": 0},
    }


def _finalize_additions(sel, statuses):
    """The same entries as refine.finalize writes them since the Batch B merge (its own
    expression; the last test checks it against the real finalize)."""
    out = copy.deepcopy(sel)
    for m, e in out.items():
        status = statuses.get(m)
        if status in RF.FLAGGED_STATUSES:
            flag = f"audit_status:{status}"
            e["audit_status"] = status
            e["flags"] = [f for f in e.get("flags") or [] if f != flag] + [flag]
    return out


def _write_final(run_dir, sel, statuses=None, removed=None, seqs=None):
    """run_dir/final: selection.json, refine_summary.tsv, removed_contigs.tsv (refine's frozen
    columns) and bins/<mag>.fa for every MAG of `statuses`."""
    statuses = STATUSES if statuses is None else statuses
    fin = os.path.join(run_dir, "final")
    os.makedirs(os.path.join(fin, "bins"), exist_ok=True)
    C.write_json(os.path.join(fin, "selection.json"), sel)
    C.write_tsv(os.path.join(fin, "refine_summary.tsv"),
                [{"mag": m, "status": s} for m, s in sorted(statuses.items())],
                RF.SUMMARY_COLUMNS)
    removed = [(_mag("A"), "a_contam1")] if removed is None else removed
    C.write_tsv(os.path.join(fin, "removed_contigs.tsv"),
                [{"mag": m, "contig": C.contig_name(m, c), "length": 1000, "iteration": 0,
                  "decision": "REMOVE_COMPETITOR", "rule": "competitive", "reason": "test"}
                 for m, c in removed], RF.REMOVED_COLUMNS)
    for m in statuses:
        C.write_fasta(os.path.join(fin, "bins", f"{m}.fa"),
                      [(C.contig_name(m, "c1"), (seqs or {}).get(m, SEQ))])
    return run_dir


def _selection(run_dir):
    return C.read_json(os.path.join(run_dir, "final", "selection.json"))


def _set_selection(run_dir, sel):
    C.write_json(os.path.join(run_dir, "final", "selection.json"), sel)


@pytest.fixture
def pair(tmp_path):
    """(src, dst): src/final as written before the Batch B merge, dst/final the same outputs as
    the current refine.finalize writes them (D and E carry the audit_status additions)."""
    src = _write_final(str(tmp_path / "src"), _pre_selection())
    dst = _write_final(str(tmp_path / "dst"), _finalize_additions(_pre_selection(), STATUSES))
    return src, dst


# ------------------------------------------------------------------------- synthetic final/
def test_identical_finals_agree_as_stored_and_without_audit_status(tmp_path):
    src = _write_final(str(tmp_path / "src"), _pre_selection())
    dst = _write_final(str(tmp_path / "dst"), _pre_selection())
    assert SI.compare(src, dst) == {
        "selection_equal": True, "selection_equal_raw": True, "selection_audit_status_only": [],
        "status_equal": True, "removed_equal": True, "n_removed": 1, "fasta_differences": [],
        "n_mags": 4}


def test_the_audit_status_additions_are_ignored_either_way_and_reported_raw(pair):
    src, dst = pair
    assert sorted(m for m, s in STATUSES.items() if s in RF.FLAGGED_STATUSES) == FLAGGED
    for a, b in ((src, dst), (dst, src)):            # either side may hold the older final/
        res = SI.compare(a, b)
        assert res["selection_equal"] is True and res["selection_equal_raw"] is False, res
        assert res["selection_audit_status_only"] == FLAGGED
        assert res["status_equal"] and res["removed_equal"] and res["fasta_differences"] == []
    res = SI.compare(dst, dst)                        # both written by the current finalize
    assert res["selection_equal"] is True and res["selection_equal_raw"] is True
    assert res["selection_audit_status_only"] == []


@pytest.mark.parametrize("before", [ABSENT, None, [], ["select_all:window=0.0"]],
                         ids=["absent", "null", "empty", "one_flag"])
def test_a_flags_list_made_by_finalize_is_undone_against_the_other_sides_flags(tmp_path, before):
    """finalize builds the list from `flags or []`: an absent, null or empty 'flags' becomes
    ['audit_status:<status>']. Stripped empty, the list is dropped when the other side has no
    'flags', set back to null when the other side's is null, and kept when it is a list."""
    pre = _pre_selection()
    for m in FLAGGED:
        _set_flags(pre[m], before)
    post = _finalize_additions(pre, STATUSES)
    assert post[_mag("D")]["flags"] == ([] if before in (ABSENT, None) else before) + \
        ["audit_status:MINORITY_ANCHOR"]
    src = _write_final(str(tmp_path / "src"), pre)
    dst = _write_final(str(tmp_path / "dst"), post)
    for a, b in ((src, dst), (dst, src)):
        res = SI.compare(a, b)
        assert res["selection_equal"] is True and res["selection_equal_raw"] is False, res
        assert res["selection_audit_status_only"] == FLAGGED
    ns, nd = SI.selection_without_audit_status(pre, post)
    assert ns == pre and nd == pre


@pytest.mark.parametrize("bin_, src_flags, dst_flags", [
    ("A", [], ABSENT),             # finalize never drops a key; [] was empty before any strip
    ("A", ABSENT, []),
    ("A", None, ABSENT),
    ("A", None, []),
    ("D", ["select_all:window=0.0"], ["audit_status:MINORITY_ANCHOR"]),   # a real flag lost
    ("D", [], ABSENT),             # finalize always leaves a flagged MAG a list
], ids=["empty_vs_absent", "absent_vs_empty", "null_vs_absent", "null_vs_empty",
        "flag_lost_beside_the_audit_flag", "flagged_without_a_list"])
def test_flags_differences_that_finalize_does_not_make_stay_differences(pair, bin_, src_flags,
                                                                        dst_flags):
    src, dst = pair
    ss, sd = _selection(src), _selection(dst)
    _set_flags(ss[_mag(bin_)], src_flags)
    _set_flags(sd[_mag(bin_)], dst_flags)
    _set_selection(src, ss)
    _set_selection(dst, sd)
    for a, b in ((src, dst), (dst, src)):
        res = SI.compare(a, b)
        assert res["selection_equal"] is False and res["selection_equal_raw"] is False, res
        assert _mag(bin_) not in res["selection_audit_status_only"]


MUTATIONS = {
    "tier": lambda e: e.update(tier="family"),
    "selected_genome": lambda e: e["selected"][0].update(genome_id="9.9"),
    "flag_changed": lambda e: e["flags"].__setitem__(0, "abstain_below_family"),
    "flag_added": lambda e: e["flags"].insert(0, "best_hit_unmapped"),
    "flag_removed": lambda e: e["flags"].remove("tie_union"),
    "flags_reordered": lambda e: e["flags"].__setitem__(slice(0, 2), e["flags"][1::-1]),
    "flags_cleared": lambda e: e.update(flags=[f for f in e["flags"]
                                               if f.startswith("audit_status:")]),
    "key_added": lambda e: e.update(note="x"),
    "key_removed": lambda e: e.pop("tier"),
    "accepted_iteration": lambda e: e.update(accepted_iteration=e["accepted_iteration"] + 1),
    "flag_audit_status_without_colon": lambda e: e["flags"].insert(0, "audit_status"),
    "flag_not_a_string": lambda e: e["flags"].insert(0, 7),
    "key_with_the_audit_status_prefix": lambda e: e.update(audit_status_note="x"),
}


@pytest.mark.parametrize("bin_", ["A", "D"], ids=["unflagged", "flagged"])
@pytest.mark.parametrize("what", sorted(MUTATIONS))
def test_any_other_change_of_an_entry_is_a_difference(pair, bin_, what):
    src, dst = pair
    sd = _selection(dst)
    MUTATIONS[what](sd[_mag(bin_)])
    _set_selection(dst, sd)
    for a, b in ((src, dst), (dst, src)):
        res = SI.compare(a, b)
        assert res["selection_equal"] is False and res["selection_equal_raw"] is False, res
        assert res["selection_audit_status_only"] == [m for m in FLAGGED if m != _mag(bin_)]


@pytest.mark.parametrize("change", ["missing", "extra"])
def test_a_missing_or_extra_mag_is_a_difference(pair, change):
    src, dst = pair
    sd = _selection(dst)
    if change == "missing":
        del sd[_mag("D")]
    else:
        sd[_mag("Z")] = {"status": "abstained", "tier": "below", "flags": [],
                         "accepted_iteration": 0}
    _set_selection(dst, sd)
    for a, b in ((src, dst), (dst, src)):
        res = SI.compare(a, b)
        assert res["selection_equal"] is False and res["selection_equal_raw"] is False, res
        assert res["selection_audit_status_only"] == ([_mag("E")] if change == "missing"
                                                      else FLAGGED)


def test_two_sides_flagged_with_different_statuses_differ_in_status_equal_and_raw(tmp_path):
    """The additions are dropped whatever status they name; status_equal (refine_summary.tsv)
    and selection_equal_raw report the difference."""
    other = dict(STATUSES, **{_mag("D"): "IDENTITY_CONFLICT"})
    src = _write_final(str(tmp_path / "src"), _finalize_additions(_pre_selection(), STATUSES))
    dst = _write_final(str(tmp_path / "dst"), _finalize_additions(_pre_selection(), other),
                       statuses=other)
    res = SI.compare(src, dst)
    assert res["selection_equal"] is True
    assert res["selection_equal_raw"] is False and res["status_equal"] is False
    assert res["selection_audit_status_only"] == [_mag("D")]


def test_statuses_removals_and_fasta_bytes_are_still_compared(tmp_path):
    src = _write_final(str(tmp_path / "src"), _pre_selection())
    post = _finalize_additions(_pre_selection(), STATUSES)
    same = _write_final(str(tmp_path / "same"), post)
    status = _write_final(str(tmp_path / "status"), post,
                          statuses=dict(STATUSES, **{_mag("A"): "MAX_ITER"}))
    removed = _write_final(str(tmp_path / "removed"), post,
                           removed=[(_mag("A"), "a_contam1"), (_mag("D"), "d_contam1")])
    fasta = _write_final(str(tmp_path / "fasta"), post, seqs={_mag("A"): SEQ + "A"})
    res = SI.compare(src, same)
    assert (res["status_equal"], res["removed_equal"], res["n_removed"],
            res["fasta_differences"], res["n_mags"]) == (True, True, 1, [], 4)
    assert SI.compare(src, status)["status_equal"] is False
    res = SI.compare(src, removed)
    assert res["removed_equal"] is False and res["n_removed"] == 2
    assert SI.compare(src, fasta)["fasta_differences"] == [_mag("A")]
    for d in (same, status, removed, fasta):          # the selection verdicts stand apart
        res = SI.compare(src, d)
        assert res["selection_equal"] is True and res["selection_equal_raw"] is False
        assert res["selection_audit_status_only"] == FLAGGED
    assert SI.compare(str(tmp_path / "unfinished"), same) is None     # src has no final/


def test_the_normalisation_leaves_its_inputs_unchanged():
    pre = _pre_selection()
    _set_flags(pre[_mag("D")], ABSENT)
    _set_flags(pre[_mag("E")], None)
    post = _finalize_additions(pre, STATUSES)
    keep_pre, keep_post = copy.deepcopy(pre), copy.deepcopy(post)
    ns, nd = SI.selection_without_audit_status(pre, post)
    assert pre == keep_pre and post == keep_post
    assert ns == pre and nd == pre
    assert nd[_mag("D")] is not post[_mag("D")] and "audit_status" in post[_mag("D")]


# ------------------------------------- the real loop, refine.finalize and standin.build
# bin: ('flags' of its iter0/selection.json record, the audit's guard = its final status)
LOOP = {
    "A": (["select_all:window=0.0"], ""),            # CONVERGED
    "B": (ABSENT, ""),                                # CONVERGED
    "D": (ABSENT, "MINORITY_ANCHOR"),
    "E": (None, "IDENTITY_CONFLICT"),
    "G": ([], "MINORITY_ANCHOR"),
    "H": (["select_all:window=0.0"], "IDENTITY_CONFLICT"),
}


def _bin(mag):
    return mag.split(C.MAG_SEP, 1)[1]


def _loop_step1(run_dir, k, *, mags=None, **_):
    it = RU.iter_dir(run_dir, k)
    allm = RU.list_mags(RU.bins_dir(run_dir, k))
    sel, hits, man = {}, {}, {}
    for i, m in enumerate(allm):
        sel[m] = {"selected": [{"genome_id": f"{i + 1}.1"}], "tier": "species"}
        _set_flags(sel[m], LOOP[_bin(m)][0])
        hits[m] = {"top20": []}
        man[m] = {"status": "built", "built_iter": k}
    os.makedirs(os.path.join(it, "synth"), exist_ok=True)
    C.write_json(os.path.join(it, "selection.json"), sel)
    C.write_json(os.path.join(it, "hits_mapped.json"), hits)
    C.write_json(os.path.join(it, "synth", "manifest.json"),
                 {"_meta": {"searched": sorted(allm)}, **man})
    C.write_json(os.path.join(it, "step1.json"), {"iteration": k, "searched": len(allm)})


def _loop_qc(run_dir, k, *, mags=None, **_):
    rows = [{"iteration": k, "mag": m, "n_contigs": 1, "bp": len(SEQ),
             "checkm2_model": "general", "checkm2_completeness": 95.0,
             "checkm2_contamination": 1.0, "checkm2_general_completeness": 95.0,
             "checkm2_specific_completeness": 95.0, "gunc_pass": True, "keep": True,
             "hq": True} for m in sorted(mags)]
    os.makedirs(os.path.join(RU.iter_dir(run_dir, k), "qc"), exist_ok=True)
    C.write_tsv(os.path.join(RU.iter_dir(run_dir, k), "qc", "qc.tsv"), rows, Q.QC_COLUMNS)
    return rows


def _loop_audit(run_dir, k, *, mags=None, rule=A.DEFAULT_RULE, params=None, **_):
    """Nothing flagged; LOOP's guard sets each MAG's final status (refine._terminal_status)."""
    out = os.path.join(RU.iter_dir(run_dir, k), "audit")
    os.makedirs(out, exist_ok=True)
    ev, summ = [], []
    for m in sorted(mags):
        guard = LOOP[_bin(m)][1]
        ev.append({"iteration": k, "mag": m, "contig": C.contig_name(m, "c1"),
                   "length": len(SEQ), "mag_status": "built", "decision": "KEEP_OWN",
                   "rule": rule, "reason": "fake"})
        summ.append({"iteration": k, "mag": m, "mag_status": "built", "n_contigs": 1,
                     "n_flagged": 0, "n_removed": 0, "status": guard or "AUDITED",
                     "guard": guard})
    C.write_tsv(os.path.join(out, "contig_evidence.tsv"), ev, A.EVIDENCE_COLUMNS)
    C.write_tsv(os.path.join(out, "mag_summary.tsv"), summ, A.MAG_SUMMARY_COLUMNS)
    C.write_json(os.path.join(out, "audit.json"),
                 {"iteration": k, "audited": sorted(mags), "rule": rule,
                  "params": {**A.DEFAULT_PARAMS, **(params or {})}})


@pytest.fixture
def finished_run(tmp_path, monkeypatch):
    """A refine run finished by the real loop at iteration 0 (step 1, QC and the audit faked);
    final/ written by the current refine.finalize."""
    bins = tmp_path / "bins_src"
    bins.mkdir()
    for b in LOOP:
        C.write_fasta(str(bins / f"{b}.fa"), [("c1", SEQ)])
    rd = str(tmp_path / "run")
    RU.init_run(rd, {"sample": SAMPLE, "bins_src": str(bins)})
    monkeypatch.setattr(S, "run_step1", _loop_step1)
    monkeypatch.setattr(Q, "run_qc", _loop_qc)
    monkeypatch.setattr(A, "audit_iteration", _loop_audit)
    RF.refine(rd, max_iter=2, threads=1)
    return rd


def test_a_stand_in_finalized_now_matches_a_source_final_written_before_the_change(
        finished_run, tmp_path):
    src = finished_run
    st = RF.load_state(src)
    assert st["phase"] == "done"
    assert st["status"] == {_mag(b): guard or "CONVERGED" for b, (_, guard) in LOOP.items()}
    post = _selection(src)
    for b, (flags, guard) in LOOP.items():          # what the real finalize added, and to whom
        e = post[_mag(b)]
        if guard:
            before = [] if flags is ABSENT or flags is None else flags
            assert e["audit_status"] == guard, e
            assert e["flags"] == before + [f"audit_status:{guard}"], e
        else:
            assert "audit_status" not in e and e.get("flags", ABSENT) == flags, e
    dst = str(tmp_path / "standin")
    SI.build(src, dst)
    res = SI.compare(src, dst)                       # both final/ written by the same finalize
    assert res["selection_equal"] is True and res["selection_equal_raw"] is True, res
    # src/final/selection.json as finalize wrote it before the Batch B merge: the accepted
    # iteration's record of each MAG plus accepted_iteration
    _set_selection(src, {m: dict(C.read_json(os.path.join(RU.iter_dir(src, j),
                                                          "selection.json"))[m],
                                 accepted_iteration=j)
                         for m, j in st["accepted"].items()})
    res = SI.compare(src, dst)
    assert res["selection_equal"] is True and res["selection_equal_raw"] is False, res
    assert res["selection_audit_status_only"] == sorted(_mag(b) for b, (_, g) in LOOP.items()
                                                        if g)
    assert res["status_equal"] and res["removed_equal"] and res["fasta_differences"] == []
    assert res["n_mags"] == len(LOOP)
