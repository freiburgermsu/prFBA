"""Offline tests for the NCBI merged.dmp fix (2026-12-28) in the builders: the hit-lineage repair
of build_synthetic_genomes.selection_hits (both builders), the refusal of a prebuilt --selection
audit selected from unrepaired lineages (both builders and reweight_build_e3.py), the manifest's
lineage verdict and the audit's own record (lineage_repair, lineage_repair_in_audit), the out-dir
guard against a build made before the fix or a manifest that cannot be parsed (run before the
content and domain out-dir guards), reweight_build_e3's lineage_repair stamp (the source's, else
its own check's verdict, or none when that check could not cover the build), the help texts of
--pfunc-allow-stale-catalogue and --out-dir, the catalogue-taxonomy gates of the PGFam E3 catalogue and the function-namespace catalogue, which
--pfunc-allow-stale-catalogue does not bypass (a stale catalogue included), the code provenance of
ncbi_taxdump.py, and the release of the cached TaxDb before the build.

Every test runs on the tiny real dump tests/fixtures/taxdump_mini (PRGR_TAXDUMP_DIR, pinned by
tests/conftest.py; taxopy loads it in milliseconds): 900001 is retired into 562 (Escherichia coli,
species rank). The worlds are test_consensus_vote_strings.make_world and test_build_e3's
catalogue helper; the network is never touched. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_lineage_repair_builders.py
"""
import argparse
import copy
import json
import os
import socket
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import build_synthetic_genomes as BSG  # noqa: E402
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import ncbi_taxdump as NT  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import pfunc_strings as PS  # noqa: E402
import reweight_build_e3 as R  # noqa: E402
import select_references as S  # noqa: E402
import test_build_e3 as TB  # noqa: E402  (write_cache_and_catalogue)
import test_consensus_vote_strings as TV  # noqa: E402  (the shared world)
import test_integration_strings as TI  # noqa: E402  (the function-namespace catalogue)

for _m in (BSG, BSGP, NT, P, PS, R, S):       # the worktree's modules, never the live tree's
    assert os.path.dirname(os.path.abspath(_m.__file__)) == ROOT, _m.__file__

MINI = os.path.join(HERE, "fixtures", "taxdump_mini")
RETIRED, CURRENT = "900001.5", "562.1"         # 900001 -> 562 in the mini merged.dmp
# 562.1 carries more PGFams, so the gene-richest-conspecific tie-break keeps it once the two are
# one species
FEATS = {CURRENT: [("Alpha", 1), ("Beta", 3), ("Gamma", 2)],
         RETIRED: [("Alpha", 1), ("Delta", 4)]}


@pytest.fixture(autouse=True)
def mini_dump(monkeypatch):
    """tests/conftest.py pins PRGR_TAXDUMP_DIR to the mini dump for every test here: checked, so
    that no test here can read the live tree's dump (2.7 GB) if that pin changes. The species-
    dedup map of retired ids (a process-wide cache that a --hits run points at its dump) of the
    select_references module THIS file imported starts unloaded and is restored afterwards."""
    assert os.environ.get("PRGR_TAXDUMP_DIR") == MINI
    monkeypatch.setattr(S, "_DEDUP_MERGED", None)


@pytest.fixture
def offline(monkeypatch):
    def no_net(*a, **k):
        raise OSError("network disabled in this test")
    monkeypatch.setattr(socket.socket, "connect", no_net)
    monkeypatch.setattr(socket, "create_connection", no_net)


def ecoli_lineage():
    return NT.lineage_or_none(562, NT.load_taxdb())


def hit(rank, gid, lineage, ident=0.99):
    return {"rank": rank, "genome_id": gid, "taxon_id": int(gid.split(".")[0]),
            "organism": f"Org {gid}", "identity": ident, "align_score": ident * 800,
            "aligned_len": 400, "edlib_identity": ident, "lineage": lineage}


def hits_table():
    """One ASV whose two tied hits are one species: 562.1 with the alignment's lineage, and
    900001.5 under the retired id with the EMPTY lineage the alignment stored for it."""
    return {"asv_r": {"asv_len": 400, "midas_taxonomy": None, "rel_ab": 0.01,
                      "best_identity": 0.99, "best_align_score": 792.0,
                      "top20": [hit(1, CURRENT, ecoli_lineage()),
                                hit(2, RETIRED, NT.empty_lineage())]}}


def retired_world(tmp_path, audit=None):
    w = TV.make_world(tmp_path, feats=FEATS, audit=audit or {}, name="r")
    hp = w["tmp"] / "hits.json"
    hp.write_text(json.dumps(hits_table()))
    w["hits"] = str(hp)
    return w


def ns(**kw):
    base = dict(hits=None, selection=None, limit=0, estimated=False, no_prefetch=True,
                allow_estimated=False, workers=2, selection_key=BSG.SELECTION_KEY_DEFAULT,
                selection_hypothetical="keep", domain_taxdump=None)
    return argparse.Namespace(**{**base, **kw})


def selected(audit, asv="asv_r"):
    return [s["genome_id"] for s in audit[asv]["selected"]]


def run_hits(w, out, monkeypatch, *, parallel):
    """A --hits run (union content, k/n: no store, no network); returns (manifest, audit)."""
    sel = out.parent / f"{out.name}_selection.json"
    argv = ["build.py", "--hits", w["hits"], "--out-dir", str(out), "--selection-out", str(sel),
            "--gene-cache", w["pgfam"], "--genome-cache-dir", w["cache"], "--pfunc", "kn",
            "--pfunc-pgfam-cache", w["pgfam"], "--pfunc-catalogue", w["catalogue"],
            "--pfunc-no-fetch", "--content", "union"]
    argv += ["--procs", "2", "--io-workers", "2"] if parallel else ["--no-prefetch", "--workers", "2"]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    (BSGP.main if parallel else BSG.main)()
    return TV.jl(out / "synthetic_genome_manifest.json"), TV.jl(sel)


def run_selection(w, sel, out, monkeypatch, *, parallel, extra=(), pfunc="kn", catalogue=None):
    argv = ["build.py", "--selection", str(sel), "--out-dir", str(out),
            "--genome-cache-dir", w["cache"], "--pfunc", pfunc,
            "--pfunc-pgfam-cache", w["pgfam"], "--pfunc-catalogue", catalogue or w["catalogue"],
            "--pfunc-no-fetch", "--content", "union", *extra]
    if parallel:
        argv += ["--procs", "2", "--io-workers", "2"]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    (BSGP.main if parallel else BSG.main)()
    return TV.jl(out / "synthetic_genome_manifest.json")


def unrepaired_audit(w):
    """The audit an exact selection made from the hits AS STORED (what every audit before the fix
    is): 900001.5 selected as a second species, with no family, genus or species."""
    raw = BSG.limited_hits(ns(hits=w["hits"]))
    audit, _summary = BSG.exact_selection(raw, w["pgfam"], prefetch=False)
    return audit


# =========================================================================== the repair
def test_a_retired_hit_is_one_species_after_the_repair(tmp_path):
    w = retired_world(tmp_path)
    before = open(w["hits"], "rb").read()
    # as stored: the retired-id hit has no species, so the selection keeps two "species"
    old = unrepaired_audit(w)
    assert selected(old) == [CURRENT, RETIRED] and old["asv_r"]["n_selected"] == 2
    ret = next(s for s in old["asv_r"]["selected"] if s["genome_id"] == RETIRED)
    assert ret["species"] is None and ret["genus"] is None and ret["family"] is None
    # selection_hits repairs it before anything reads it: one species, 562.1 kept
    hits, rep = BSG.selection_hits(ns(hits=w["hits"]))
    fixed = hits["asv_r"]["top20"][1]
    assert fixed["genome_id"] == RETIRED and fixed["taxon_id"] == 900001     # the BV-BRC id kept
    assert fixed["lineage"] == ecoli_lineage()
    audit, _s = BSG.exact_selection(hits, w["pgfam"], prefetch=False)
    assert selected(audit) == [CURRENT] and audit["asv_r"]["n_selected"] == 1
    dedup = next(d for d in audit["asv_r"]["decisions"] if d["genome_id"] == RETIRED)
    assert dedup["species"] == "Escherichia coli" and dedup["stage"] == "species_dedup"
    assert NT.repair_is_current(rep)
    assert rep["n_hits"] == 2 and rep["n_hits_repaired"] == 1 and rep["n_retired_taxids"] == 1
    assert rep["n_hits_empty_lineage_after"] == 0
    assert rep["taxdump"]["merged"]["path"] == os.path.join(MINI, "merged.dmp")
    assert open(w["hits"], "rb").read() == before                  # the hit file is only read


def test_the_repair_runs_before_the_domain_filter(tmp_path):
    """The domain filter counts each hit's species: it must see the repaired lineage."""
    w = retired_world(tmp_path)
    seen = []

    class Filter:
        class resolver:
            @staticmethod
            def save_if_changed():
                seen.append("saved")

        @staticmethod
        def filter_hits(hits):
            h = hits["asv_r"]["top20"][1]
            assert h["genome_id"] == RETIRED and h["lineage"] == ecoli_lineage()
            seen.append("filtered")
            return hits
    hits, rep = BSG.selection_hits(ns(hits=w["hits"]), Filter)
    assert seen == ["filtered", "saved"] and rep["n_hits_repaired"] == 1


def test_the_repair_reads_the_domain_taxdump_directory(tmp_path, monkeypatch):
    w = retired_world(tmp_path)
    # --domain-taxdump wins over PRGR_TAXDUMP_DIR (here: a directory without any dump)
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(empty))
    _h, rep = BSG.selection_hits(ns(hits=w["hits"], domain_taxdump=MINI))
    assert NT.repair_is_current(rep) and rep["n_hits_repaired"] == 1
    assert rep["taxdump"]["nodes"]["path"] == os.path.join(MINI, "nodes.dmp")
    # the selection's species-dedup fallback maps retired ids through the same merged.dmp
    assert S._DEDUP_MERGED is NT.load_merged(os.path.join(MINI, "merged.dmp"))
    # a --domain-taxdump without merged.dmp is refused, never paired with another dump's
    bare = tmp_path / "bare"
    bare.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        (bare / f).write_text(open(os.path.join(MINI, f)).read())
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    with pytest.raises(SystemExit) as ei:
        BSG.selection_hits(ns(hits=w["hits"], domain_taxdump=str(bare)))
    msg = str(ei.value.code)
    assert "merged.dmp" in msg and "Nothing was written." in msg


def test_no_dump_stops_a_hits_run(tmp_path, monkeypatch):
    w = retired_world(tmp_path)
    old = unrepaired_audit(w)                      # (selected while the mini dump is pinned)
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(empty))
    with pytest.raises(SystemExit) as ei:
        BSG.selection_hits(ns(hits=w["hits"]))
    assert "[lineage]" in str(ei.value.code) and "Nothing was written." in str(ei.value.code)
    with pytest.raises(SystemExit) as ei:          # nor can a prebuilt audit be checked
        BSG.audit_lineage_check({}, old, "the audit")
    msg = str(ei.value.code)
    # the refusal says what the check needs: merged.dmp, found through PRGR_TAXDUMP_DIR (else
    # this tree or the live checkout), with nodes.dmp and names.dmp beside it
    assert msg.startswith("[lineage] the audit cannot be checked") and msg.endswith(
        "Nothing was written.")
    for word in ("PRGR_TAXDUMP_DIR", "merged.dmp", "nodes.dmp and names.dmp", NT.LIVE_TREE):
        assert word in msg, word
    # it does not send the user to a --hits run, which needs the same dump and is refused above
    assert "select again" not in msg and "(a --hits run reads the same dump)" in msg
    # an audit whose lineage_repair is current needs no dump at all
    rep = {**NT.LineageRepair(paths=NT.taxdump_paths(MINI)).report()}
    assert NT.repair_is_current(rep)
    assert BSG.audit_lineage_check({"lineage_repair": rep}, old, "the audit") == rep


def test_get_selection_repairs_its_own_reads_and_refuses_unstamped_hits(tmp_path):
    w = retired_world(tmp_path)
    out = tmp_path / "gs_audit.json"
    audit, gd = BSG.get_selection(ns(hits=w["hits"]), gene_cache=w["pgfam"], selection_out=str(out))
    assert gd == "bvbrc" and selected(audit) == [CURRENT]
    assert NT.repair_is_current(TV.jl(out)["_meta"]["lineage_repair"])
    hits, _rep = BSG.selection_hits(ns(hits=w["hits"]))
    with pytest.raises(ValueError):
        BSG.get_selection(ns(hits=w["hits"]), gene_cache=w["pgfam"], selection_out=str(out),
                          hits=hits)


@pytest.mark.parametrize("parallel", [False, True])
def test_both_builders_select_one_species_and_stamp_the_repair(tmp_path, monkeypatch, offline,
                                                               parallel):
    w = retired_world(tmp_path)
    man, audit = run_hits(w, w["tmp"] / "out", monkeypatch, parallel=parallel)
    rep = audit["_meta"]["lineage_repair"]
    assert NT.repair_is_current(rep) and rep["n_hits_repaired"] == 1
    assert selected(audit) == [CURRENT]
    assert man["asv_r"]["status"] == "built" and man["asv_r"]["genomes"] == [CURRENT]
    assert man["_meta"]["lineage_repair"] == rep and "lineage_repair_in_audit" not in man["_meta"]
    # an audit with a current lineage_repair is accepted with --selection; the manifest carries it
    # as the verdict (and no copy of it: the audit's record IS the verdict)
    sel = w["tmp"] / "out_selection.json"
    m2 = run_selection(w, sel, w["tmp"] / "from_sel", monkeypatch, parallel=parallel)
    assert m2["_meta"]["lineage_repair"] == rep and m2["asv_r"]["genomes"] == [CURRENT]
    assert "lineage_repair_in_audit" not in m2["_meta"]


def test_a_limit_run_of_the_parallel_builder_stamps_the_manifest(tmp_path, monkeypatch, offline):
    """A --limit run writes no audit; its manifest still records the run's repair."""
    w = retired_world(tmp_path)
    out = w["tmp"] / "lim"
    argv = ["build.py", "--hits", w["hits"], "--out-dir", str(out), "--gene-cache", w["pgfam"],
            "--genome-cache-dir", w["cache"], "--pfunc", "kn", "--pfunc-pgfam-cache", w["pgfam"],
            "--pfunc-catalogue", w["catalogue"], "--pfunc-no-fetch", "--content", "union",
            "--limit", "1", "--procs", "2", "--io-workers", "2"]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    BSGP.main()
    man = TV.jl(out / "synthetic_genome_manifest.json")
    assert man["_meta"]["selection"] == "(limit run)"
    assert NT.repair_is_current(man["_meta"]["lineage_repair"])
    assert man["asv_r"]["genomes"] == [CURRENT]


# =========================================================================== prebuilt audits
@pytest.mark.parametrize("parallel", [False, True])
def test_a_prebuilt_audit_with_an_unrepaired_retired_entry_is_refused(tmp_path, monkeypatch,
                                                                      parallel):
    w = retired_world(tmp_path)
    old = unrepaired_audit(w)
    for i, meta in enumerate(({"gene_data": "bvbrc"},
                              # a lineage_repair without the marker is not a current one
                              {"gene_data": "bvbrc", "lineage_repair": {"taxid_rule": None}})):
        sel = w["tmp"] / f"old_{i}.json"
        sel.write_text(json.dumps({"_meta": meta, **old}))
        out = w["tmp"] / f"refused_{i}"
        with pytest.raises(SystemExit) as ei:
            run_selection(w, sel, out, monkeypatch, parallel=parallel)
        msg = str(ei.value.code)
        assert msg.startswith("[lineage] refusing") and RETIRED in msg
        assert "Nothing was written." in msg
        assert not out.exists()


@pytest.mark.parametrize("parallel", [False, True])
def test_an_old_audit_without_retired_entries_still_builds(tmp_path, monkeypatch, parallel):
    """An audit from before the fix whose entries needed no repair builds as before; its
    manifest's lineage_repair is None."""
    w = TV.make_world(tmp_path)
    man = TV.run_cli(w, w["tmp"] / "o", monkeypatch, parallel=parallel, content="union")
    assert "lineage_repair" in man["_meta"] and man["_meta"]["lineage_repair"] is None
    assert "lineage_repair_in_audit" not in man["_meta"]          # the audit carries no record
    assert man["asv_n2"]["status"] == "built"


TRIAL = {"taxid_rule": None, "note": "12-25 trial"}    # a lineage_repair without the fix's marker


def trial_audit(w):
    """The world's audit (no retired entry) with a lineage_repair record that is not current."""
    sel = w["tmp"] / "trial.json"
    sel.write_text(json.dumps({"_meta": {"gene_data": "bvbrc", "lineage_repair": TRIAL},
                               **w["audit"]}))
    return sel


@pytest.mark.parametrize("parallel", [False, True])
def test_a_non_current_audit_record_is_kept_beside_the_verdict(tmp_path, monkeypatch, parallel):
    """An audit whose lineage_repair is not current and whose entries need no repair builds; the
    manifest's verdict is None and the audit's own record is kept as lineage_repair_in_audit."""
    w = TV.make_world(tmp_path)
    sel = trial_audit(w)
    before = open(sel, "rb").read()
    man = run_selection(w, sel, w["tmp"] / "trial_out", monkeypatch, parallel=parallel)
    assert man["_meta"]["lineage_repair"] is None
    assert man["_meta"]["lineage_repair_in_audit"] == TRIAL
    assert man["asv_n2"]["status"] == "built"
    assert open(sel, "rb").read() == before                         # the audit is only read


def test_get_selection_hands_back_the_audits_own_record(tmp_path):
    """meta_out is the audit's _meta as read (the serial builder no longer overwrites its
    lineage_repair with the verdict); the verdict is accepted_lineage, and lineage_stamp writes
    both."""
    w = TV.make_world(tmp_path)
    meta = {}
    audit, gd = BSG.get_selection(ns(selection=str(trial_audit(w))), gene_cache=w["pgfam"],
                                  selection_out=None, meta_out=meta)
    assert gd == "bvbrc" and set(audit) == set(w["audit"])
    assert meta == {"gene_data": "bvbrc", "lineage_repair": TRIAL}
    assert BSG.accepted_lineage(meta) is None
    cur = NT.LineageRepair(paths=NT.taxdump_paths(MINI)).report()
    assert NT.repair_is_current(cur) and BSG.accepted_lineage({"lineage_repair": cur}) == cur
    assert BSG.lineage_stamp({}, None, audit_meta=meta) == {
        "lineage_repair": None, "lineage_repair_in_audit": TRIAL}
    for audit_meta in ({"lineage_repair": cur}, {}, {"lineage_repair": None}, None):
        want = cur if audit_meta and audit_meta.get("lineage_repair") else None
        assert BSG.lineage_stamp({}, want, audit_meta=audit_meta) == {"lineage_repair": want}


def test_reweight_refuses_a_build_selected_from_unrepaired_lineages(tmp_path, monkeypatch):
    """A k/n build made before the fix (simulated: the builder's check switched off) cannot be
    re-weighted: its audit records are refused before --out-dir is created."""
    w = retired_world(tmp_path)
    sel = w["tmp"] / "old.json"
    sel.write_text(json.dumps({"_meta": {"gene_data": "bvbrc"}, **unrepaired_audit(w)}))
    src = w["tmp"] / "kn_old"
    with monkeypatch.context() as mp:
        mp.setattr(BSG, "audit_lineage_check", lambda meta, audit, source="": None)
        man = run_selection(w, sel, src, monkeypatch, parallel=False)
    assert man["asv_r"]["genomes"] == [CURRENT, RETIRED]
    out = w["tmp"] / "rw"
    with pytest.raises(SystemExit) as ei:
        R.main(["--build-dir", str(src), "--out-dir", str(out), "--genome-cache-dir", w["cache"],
                "--pfunc-pgfam-cache", w["pgfam"], "--pfunc-catalogue", w["catalogue"],
                "--pfunc-no-fetch"])
    assert str(ei.value.code).startswith("[lineage] refusing") and not out.exists()


def test_reweight_records_the_lineage_check_of_a_repaired_build(tmp_path, monkeypatch, offline):
    w = retired_world(tmp_path)
    _man, audit = run_hits(w, w["tmp"] / "kn", monkeypatch, parallel=False)
    # a catalogue that holds both genomes, so no anchor is resolved through a taxdump
    genomes = {**TV.CATALOGUE, CURRENT: [562, "Enterobacteriaceae", "Enterobacterales"],
               RETIRED: [562, "Enterobacteriaceae", "Enterobacterales"]}
    pg, cat = TB.write_cache_and_catalogue(w["tmp"], "rw", TV.jl(w["pgfam"]), genomes)
    out = w["tmp"] / "rw"
    assert R.main(["--build-dir", str(w["tmp"] / "kn"), "--out-dir", str(out),
                   "--genome-cache-dir", w["cache"], "--pfunc-pgfam-cache", pg,
                   "--pfunc-catalogue", cat, "--pfunc-no-fetch"]) == 0
    meta = TV.jl(out / "synthetic_genome_manifest.json")["_meta"]
    pm = meta["pfunc"]
    al = pm["input_checks"]["audit_lineage"]
    assert al["n_records_checked"] == 1 and al["lineage_repair"] == audit["_meta"]["lineage_repair"]
    # the source build's verdict (its run's repair report) is kept at the top level
    rep = audit["_meta"]["lineage_repair"]
    assert meta["lineage_repair"] == rep == _man["_meta"]["lineage_repair"]
    assert "lineage_repair_in_audit" not in meta
    # the code that mapped the retired ids is in the build's code provenance
    assert "ncbi_taxdump.py" in pm["code_provenance"]["files"]


# =========================================================================== the out-dir guard
MANIFEST = "synthetic_genome_manifest.json"


def test_the_lineage_outdir_guard(tmp_path):
    d = tmp_path / "g"
    assert BSG.lineage_outdir_guard(str(d)) is None                 # not there yet
    d.mkdir()
    assert BSG.lineage_outdir_guard(str(d)) is None                 # a new, empty directory
    man = d / MANIFEST
    # a manifest that exists but cannot be parsed (cut off mid-write, empty, not an object) is
    # refused: the guard cannot tell which build wrote it (the other out-dir guards pass it)
    for text in ("{not json", "", json.dumps(["not", "an", "object"]),
                 json.dumps({"_meta": ["not", "an", "object"]})):
        man.write_text(text)
        with pytest.raises(SystemExit) as ei:
            BSG.lineage_outdir_guard(str(d))
        msg = str(ei.value.code)
        assert msg.startswith(f"[lineage] refusing to build into {d}: its manifest {man} "
                              f"cannot be read or parsed"), text
        assert "cannot tell which build wrote it; use a new --out-dir" in msg
        assert msg.endswith("Nothing was written.")
    man.write_text("{not json")
    assert BSG._outdir_manifest_meta(str(d)) is None                # what the other guards read
    assert BSG.domain_outdir_guard(str(d), "none") is None          # ... and they still pass it
    assert BSG.content_outdir_guard(str(d), "vote") is None
    current = NT.LineageRepair(paths=NT.taxdump_paths(MINI), log=None)
    current.repair({})
    for meta in ({"lineage_repair": None}, {"lineage_repair": current.report()}):
        man.write_text(json.dumps({"_meta": meta}))
        assert BSG.lineage_outdir_guard(str(d)) is True             # written by the fixed code
    # a value the fixed code never writes (a trial record without the marker, a marker without a
    # merged.dmp stamp, anything else) is refused: nothing says how those genomes were selected
    for rep in (TRIAL, {"taxid_rule": NT.TAXID_RULE}, "ncbi-merged-v1", 0, []):
        man.write_text(json.dumps({"_meta": {"lineage_repair": rep}}))
        assert not BSG.manifest_lineage_ok({"lineage_repair": rep})
        with pytest.raises(SystemExit) as ei:
            BSG.lineage_outdir_guard(str(d))
        msg = str(ei.value.code)
        assert msg.startswith(f"[lineage] refusing to build into {d}: its manifest's "
                              f"lineage_repair is neither"), rep
        assert msg.endswith("Nothing was written.")
    # no key: a build from before the fix; JSON that holds no _meta object (an empty list, null,
    # a null _meta) reads as a manifest without _meta and is refused the same way
    for obj in ({"_meta": {"gene_data": "bvbrc", "pfunc": {"estimator": "kn"}}}, {"_meta": {}},
                {}, {"_meta": None}, [], None):
        man.write_text(json.dumps(obj))
        with pytest.raises(SystemExit) as ei:
            BSG.lineage_outdir_guard(str(d))
        msg = str(ei.value.code)
        assert msg.startswith(f"[lineage] refusing to build into {d}")
        assert "before the NCBI merged.dmp fix" in msg and "new --out-dir" in msg
        assert msg.endswith("Nothing was written.")


@pytest.mark.parametrize("parallel", [False, True])
def test_both_builders_refuse_an_out_dir_built_before_the_fix(tmp_path, monkeypatch, offline,
                                                              parallel):
    """An --out-dir whose manifest has no lineage_repair key (a build made before the fix,
    simulated by removing the key from a real build) is refused, with --selection and with
    --hits, before anything is read or written; with the key (None included) the build
    continues."""
    w = TV.make_world(tmp_path)
    old = w["tmp"] / "old_build"
    man = run_selection(w, w["selection"], old, monkeypatch, parallel=parallel)
    meta = man.pop("_meta")
    del meta["lineage_repair"]
    (old / MANIFEST).write_text(json.dumps({"_meta": meta, **man}))
    before = TV.tree_digest(old)
    r = retired_world(tmp_path)
    for how in ("selection", "hits"):
        with monkeypatch.context() as mp:
            # refused before the audit or the hits are read (a read would call these)
            mp.setattr(BSG, "get_selection", None)
            mp.setattr(BSG, "_load", None)
            mp.setattr(BSG, "selection_hits", None)
            with pytest.raises(SystemExit) as ei:
                if how == "selection":
                    run_selection(w, w["selection"], old, monkeypatch, parallel=parallel)
                else:
                    run_hits(r, old, monkeypatch, parallel=parallel)
        msg = str(ei.value.code)
        assert msg.startswith("[lineage] refusing") and "before the NCBI merged.dmp fix" in msg
        assert TV.tree_digest(old) == before, how
    assert not (old.parent / f"{old.name}_selection.json").exists()     # no audit written either
    # a manifest written by the fixed code continues, its verdict None included
    (old / MANIFEST).write_text(json.dumps({"_meta": {**meta, "lineage_repair": None}, **man}))
    m2 = run_selection(w, w["selection"], old, monkeypatch, parallel=parallel)
    assert m2["_meta"]["lineage_repair"] is None and m2["asv_n2"]["status"] == "built"
    # and so does a new directory (no manifest)
    m3 = run_selection(w, w["selection"], w["tmp"] / "new_build", monkeypatch, parallel=parallel)
    assert m3["_meta"]["lineage_repair"] is None


@pytest.mark.parametrize("parallel", [False, True])
def test_both_builders_refuse_an_out_dir_whose_manifest_cannot_be_parsed(tmp_path, monkeypatch,
                                                                         parallel):
    """A manifest cut off mid-write (a build killed while writing it; neither builder writes it
    atomically) is refused before anything is read or written: the guard cannot tell whether a
    build from before the fix wrote it."""
    w = TV.make_world(tmp_path)
    d = w["tmp"] / "cut"
    d.mkdir()
    (d / MANIFEST).write_text('{"_meta": {"gene_data": "bvbrc", "pfu')
    before = TV.tree_digest(d)
    with monkeypatch.context() as mp:
        mp.setattr(BSG, "get_selection", None)       # refused before the audit is read
        mp.setattr(BSG, "_load", None)
        with pytest.raises(SystemExit) as ei:
            run_selection(w, w["selection"], d, monkeypatch, parallel=parallel)
    msg = str(ei.value.code)
    assert msg.startswith(f"[lineage] refusing to build into {d}: its manifest")
    assert "cannot tell which build wrote it; use a new --out-dir" in msg
    assert msg.endswith("Nothing was written.") and TV.tree_digest(d) == before


def keyless_out_dir(d, **meta):
    """An --out-dir holding the manifest of a build made before the fix: a union build (no
    content stamp) without a lineage_repair key, with `meta` added to its _meta."""
    d.mkdir()
    (d / MANIFEST).write_text(json.dumps({"_meta": {"gene_data": "bvbrc", **meta}}))
    return d


def add_key(d):
    """The same manifest with the key (written by the fixed code; verdict None)."""
    obj = TV.jl(d / MANIFEST)
    obj["_meta"]["lineage_repair"] = None
    (d / MANIFEST).write_text(json.dumps(obj))


@pytest.mark.parametrize("parallel", [False, True])
def test_the_lineage_guard_runs_before_the_content_and_domain_guards(tmp_path, monkeypatch,
                                                                     parallel):
    """A folder built before the fix cannot be continued under any settings, so its refusal comes
    first. Asked first, the content and domain guards would advise passing the settings that
    folder was built with, and that run would then be refused by the lineage guard. Once the
    manifest has the key, the same runs get the content and the domain refusals as before."""
    w = TV.make_world(tmp_path)
    r = retired_world(tmp_path)
    # --content vote (the default) into a union build
    u = keyless_out_dir(w["tmp"] / "union_old")
    before = TV.tree_digest(u)
    with pytest.raises(SystemExit) as ei:
        TV.run_cli(w, u, monkeypatch, parallel=parallel, content="vote")
    msg = str(ei.value.code)
    assert msg.startswith(f"[lineage] refusing to build into {u}") and "--content" not in msg
    assert TV.tree_digest(u) == before
    add_key(u)
    with pytest.raises(SystemExit) as ei:
        TV.run_cli(w, u, monkeypatch, parallel=parallel, content="vote")
    assert str(ei.value.code).startswith(f"[content] refusing --content vote into {u}")
    # a --hits run without the domain filter into a build made with it
    dm = keyless_out_dir(w["tmp"] / "domain_old", domain_filter={"mode": "species"})
    before = TV.tree_digest(dm)
    with pytest.raises(SystemExit) as ei:
        run_hits(r, dm, monkeypatch, parallel=parallel)
    msg = str(ei.value.code)
    assert msg.startswith(f"[lineage] refusing to build into {dm}") and "domain filter" not in msg
    assert TV.tree_digest(dm) == before
    add_key(dm)
    with pytest.raises(SystemExit) as ei:
        run_hits(r, dm, monkeypatch, parallel=parallel)
    assert str(ei.value.code).startswith("[domain] refusing a selection with domain filter "
                                         f"'none' into {dm}")
    assert not (dm.parent / f"{dm.name}_selection.json").exists()       # no audit written


# =========================================================================== reweight's stamp
def keyless_source(w, sel, name, monkeypatch):
    """A k/n build made before the fix (simulated: a real build's manifest without its
    lineage_repair and lineage_repair_in_audit keys)."""
    src = w["tmp"] / name
    run_selection(w, sel, src, monkeypatch, parallel=False)
    man = TV.jl(src / MANIFEST)
    for k in ("lineage_repair", "lineage_repair_in_audit"):
        man["_meta"].pop(k, None)
    (src / MANIFEST).write_text(json.dumps(man))
    return src


def reweight(w, src, out, *extra):
    pg, cat = TB.write_cache_and_catalogue(w["tmp"], f"rw_{out.name}", TV.jl(w["pgfam"]),
                                           dict(TV.CATALOGUE))
    assert R.main(["--build-dir", str(src), "--out-dir", str(out), "--genome-cache-dir",
                   w["cache"], "--pfunc-pgfam-cache", pg, "--pfunc-catalogue", cat,
                   "--pfunc-no-fetch", *extra]) == 0
    return TV.jl(out / MANIFEST)["_meta"]


def test_reweight_of_a_build_made_before_the_fix_stamps_its_own_verdict(tmp_path, monkeypatch):
    """A k/n build made before the fix whose audit passes the check: the re-weighted manifest
    still has the key (the check's verdict), so lineage_outdir_guard reads it as written by the
    fixed code; an audit record that is not current is kept as lineage_repair_in_audit, as the
    builders keep it."""
    w = TV.make_world(tmp_path)
    for sel, own in ((w["selection"], None), (trial_audit(w), TRIAL)):
        name = "plain" if own is None else "trial"
        src = keyless_source(w, sel, f"kn_{name}", monkeypatch)
        out = w["tmp"] / f"rw_{name}"
        meta = reweight(w, src, out)
        al = meta["pfunc"]["input_checks"]["audit_lineage"]
        assert al["lineage_repair"] is None and al["n_records_checked"] >= 1
        assert "lineage_repair" in meta and meta["lineage_repair"] is None, name
        assert "lineage_repair" not in meta["reweighted_from"]["source_meta"]
        if own is None:
            assert "lineage_repair_in_audit" not in meta
        else:
            assert meta["lineage_repair_in_audit"] == own
        assert BSG.lineage_outdir_guard(str(out)) is True


def test_reweight_keeps_the_source_builds_verdict(tmp_path, monkeypatch):
    """A source manifest with the key keeps its own verdict: nothing of this run's check is
    stamped over it (here: the source kept no lineage_repair_in_audit, and none is added)."""
    w = TV.make_world(tmp_path)
    src = w["tmp"] / "kn_trial"
    man = run_selection(w, trial_audit(w), src, monkeypatch, parallel=False)
    assert man["_meta"]["lineage_repair"] is None
    assert man["_meta"]["lineage_repair_in_audit"] == TRIAL
    del man["_meta"]["lineage_repair_in_audit"]
    (src / MANIFEST).write_text(json.dumps(man))
    meta = reweight(w, src, w["tmp"] / "rw")
    assert meta["lineage_repair"] is None and "lineage_repair_in_audit" not in meta
    assert meta["pfunc"]["input_checks"]["audit_lineage"]["lineage_repair"] is None


def test_reweight_rechecks_a_source_whose_verdict_the_fix_never_writes(tmp_path, monkeypatch):
    """A source manifest whose lineage_repair is not one the fixed code writes (here the trial
    record) is checked like a build made before the fix: the new manifest carries this run's
    verdict, and the source's value is kept as lineage_repair_in_source."""
    w = TV.make_world(tmp_path)
    src = keyless_source(w, w["selection"], "kn_trialsrc", monkeypatch)
    man = TV.jl(src / MANIFEST)
    man["_meta"]["lineage_repair"] = TRIAL
    (src / MANIFEST).write_text(json.dumps(man))
    out = w["tmp"] / "rw_trialsrc"
    meta = reweight(w, src, out)
    assert meta["pfunc"]["input_checks"]["audit_lineage"]["n_records_checked"] >= 1
    assert meta["lineage_repair"] is None and meta["lineage_repair_in_source"] == TRIAL
    assert BSG.lineage_outdir_guard(str(out)) is True
    # unchecked (--pfunc kn): no verdict, the source's value kept aside, the folder refused
    out2 = w["tmp"] / "rw_trialsrc_kn"
    meta2 = reweight(w, src, out2, "--pfunc", "kn")
    assert "lineage_repair" not in meta2 and meta2["lineage_repair_in_source"] == TRIAL
    with pytest.raises(SystemExit):
        BSG.lineage_outdir_guard(str(out2))


def test_reweight_drops_the_lineage_notes_of_an_unchecked_source(tmp_path, monkeypatch):
    """A source that was itself an unchecked re-weight (no lineage_repair; lineage_repair_unchecked
    and lineage_repair_in_source from its own source) is checked again. The new manifest carries
    this run's verdict and none of those notes, which reweighted_from.source_meta keeps."""
    w = TV.make_world(tmp_path)
    src = keyless_source(w, w["selection"], "kn_chain", monkeypatch)
    man = TV.jl(src / MANIFEST)
    man["_meta"]["lineage_repair"] = TRIAL
    (src / MANIFEST).write_text(json.dumps(man))
    mid = w["tmp"] / "rw_chain_kn"
    meta1 = reweight(w, src, mid, "--pfunc", "kn")
    assert "lineage_repair" not in meta1 and meta1["lineage_repair_in_source"] == TRIAL
    assert "lineage_repair_unchecked" in meta1
    with pytest.raises(SystemExit, match="lineage_repair_unchecked"):
        BSG.lineage_outdir_guard(str(mid))
    out = w["tmp"] / "rw_chain_e3"
    meta2 = reweight(w, mid, out)
    assert meta2["lineage_repair"] is None
    for k in ("lineage_repair_unchecked", "lineage_repair_in_source", "lineage_repair_in_audit"):
        assert k not in meta2, k
    assert "lineage_repair_unchecked" in meta2["reweighted_from"]["source_meta"]
    assert BSG.lineage_outdir_guard(str(out)) is True


@pytest.mark.parametrize("extra, reason", [
    (("--pfunc", "kn"), "--pfunc kn streams no audit record"),
    (("--pfunc-min-n", "99"), "no built ASV of the scope was re-weighted")])
def test_reweight_without_an_audit_check_stamps_no_verdict(tmp_path, monkeypatch, extra, reason):
    """With no record streamed (--pfunc kn, or no built ASV re-weighted) no audit check runs, so
    the re-weighted manifest of a source without the key gets NO lineage_repair (its selection was
    not checked), says why in lineage_repair_unchecked, and lineage_outdir_guard keeps refusing
    the folder."""
    w = TV.make_world(tmp_path)
    src = keyless_source(w, w["selection"], "kn", monkeypatch)
    out = w["tmp"] / "rw_unchecked"
    meta = reweight(w, src, out, *extra)
    assert "audit_lineage" not in (meta["pfunc"].get("input_checks") or {})
    assert "lineage_repair" not in meta and "lineage_repair_in_audit" not in meta
    built = [a for a, e in TV.jl(src / MANIFEST).items()
             if a != "_meta" and e.get("status") == "built"]
    unc = meta["lineage_repair_unchecked"]
    assert unc["reason"] == reason
    assert unc["n_built"] == unc["n_built_unchecked"] == len(built) >= 1
    with pytest.raises(SystemExit, match="built before the NCBI merged.dmp fix"):
        BSG.lineage_outdir_guard(str(out))


def test_reweight_checks_every_built_asv_of_a_source_without_the_key(tmp_path, monkeypatch):
    """A source without the key is checked on the audit records of EVERY built ASV of the scope,
    also those copied unweighted (n < --pfunc-min-n), so the stamped verdict covers the whole
    build; only the re-weighted ASVs' records reach E3."""
    w = TV.make_world(tmp_path)
    src = keyless_source(w, w["selection"], "kn", monkeypatch)
    man = TV.jl(src / MANIFEST)
    built = {a: int(e.get("n_genomes") or 0) for a, e in man.items()
             if a != "_meta" and e.get("status") == "built"}
    assert any(n < 2 for n in built.values()) and any(n >= 2 for n in built.values()), built
    meta = reweight(w, src, w["tmp"] / "rw_min2", "--pfunc-min-n", "2")
    al = meta["pfunc"]["input_checks"]["audit_lineage"]
    assert al["n_records_checked"] == len(built)
    assert "lineage_repair" in meta and meta["lineage_repair"] is None
    assert "lineage_repair_unchecked" not in meta


def test_reweight_refuses_a_source_whose_unweighted_asv_was_selected_unrepaired(tmp_path,
                                                                                 monkeypatch):
    """An ASV that the run would only copy (n < --pfunc-min-n) is still checked: a source
    without the key whose audit holds an entry under a retired id with no lineage is refused
    before --out-dir is created."""
    w = TV.make_world(tmp_path)
    src = keyless_source(w, w["selection"], "kn", monkeypatch)
    bad = w["tmp"] / "bad_audit.json"
    audit = {"_meta": {"gene_data": "bvbrc"}, **w["audit"]}
    n1 = [a for a, e in TV.jl(src / MANIFEST).items()
          if a != "_meta" and e.get("status") == "built" and int(e.get("n_genomes") or 0) < 2]
    assert n1
    rec = audit[n1[0]]
    entry = copy.deepcopy(rec["decisions"][0])
    entry.update({"genome_id": RETIRED, "taxon_id": int(RETIRED.split(".")[0]),
                  "family": None, "genus": None, "species": None})
    rec["decisions"].append(entry)
    bad.write_text(json.dumps(audit))
    # the source was built from this audit: its selection stamp names it
    man = TV.jl(src / MANIFEST)
    man["_meta"]["selection"] = str(bad)
    man["_meta"]["selection_stamp"] = BSG.file_stamp(str(bad))
    (src / MANIFEST).write_text(json.dumps(man))
    out = w["tmp"] / "rw_bad"
    pg, cat = TB.write_cache_and_catalogue(w["tmp"], "rw_bad", TV.jl(w["pgfam"]),
                                           dict(TV.CATALOGUE))
    with pytest.raises(SystemExit, match="retired NCBI taxon id"):
        R.main(["--build-dir", str(src), "--out-dir", str(out), "--genome-cache-dir",
                w["cache"], "--pfunc-pgfam-cache", pg, "--pfunc-catalogue", cat,
                "--pfunc-no-fetch", "--pfunc-min-n", "2"])
    assert not out.exists()


# =========================================================================== the help texts
STALE_SUFFIX = ("Recorded in the manifest _meta.pfunc.catalogue; it does not admit a catalogue "
                "built before the merged.dmp fix")
OUT_DIR_HELP = ("--out-dir OUT_DIR output directory. One that holds a build made before the NCBI "
                "merged.dmp fix (its manifest _meta has no lineage_repair), whose lineage_repair "
                "is a value the fix never writes (neither None nor a current record), or whose "
                "manifest exists but cannot be parsed, is refused: use a new --out-dir; so is one "
                "built with other content, selection or domain-filter settings")


@pytest.mark.parametrize("tool", ["serial", "parallel", "reweight"])
def test_the_help_states_the_lineage_rules(tool, monkeypatch, capsys):
    """The parser's help (format_help, printed by --help): --pfunc-allow-stale-catalogue does not
    admit a catalogue built before the fix, and each builder's --out-dir says which folders it
    refuses. Neither phrase is in the module docstring, which --help prints as its description,
    so each is read from the argument's own help."""
    mod = {"serial": BSG, "parallel": BSGP, "reweight": R}[tool]
    monkeypatch.setenv("COLUMNS", "100000")           # no wrapping: argparse breaks at hyphens
    with pytest.raises(SystemExit) as ei:
        if tool == "reweight":
            R.main(["--help"])
        else:
            monkeypatch.setattr(sys, "argv", ["build.py", "--help"])
            mod.main()
    assert ei.value.code == 0
    text = " ".join(capsys.readouterr().out.split())
    doc = " ".join(mod.__doc__.split())
    phrases = [STALE_SUFFIX] + ([OUT_DIR_HELP] if tool != "reweight" else [])
    for phrase in phrases:
        assert phrase not in doc, (tool, phrase)
        assert phrase in text, (tool, phrase)


# =========================================================================== catalogue gates
def old_stamps():
    """The two stamps of catalogues made before the fix: merged None (every shipped catalogue),
    and merged named without the marker (the 2026-12-25 trial catalogues)."""
    n, m, g = NT.taxdump_paths(MINI)
    two = {"nodes": NT.file_stamp(n), "names": NT.file_stamp(m)}
    return [{**two, "merged": None}, {**two, "merged": NT.file_stamp(g)}]


def pgfam_catalogue(w, name, taxdump="absent", stale=False, drop=()):
    """A PGFam catalogue with the given _meta.taxdump: current for the world's PGFam cache, or
    STALE for it (stale=True: _meta.source_cache_size -1). `drop`: genomes left out of it (an
    anchor among them is resolved through taxopy)."""
    p = w["tmp"] / f"{name}.json"
    obj = TV.jl(w["catalogue"])
    if taxdump != "absent":
        obj["_meta"]["taxdump"] = taxdump
    if stale:
        obj["_meta"]["source_cache_size"] = -1
    for g in drop:
        del obj["genomes"][g]
    p.write_text(json.dumps(obj))
    return str(p)


def test_the_pgfam_catalogue_gate_is_not_bypassed_by_the_stale_flag(tmp_path, monkeypatch):
    """A catalogue built before the fix is refused on every path, whether it is current for the
    PGFam cache or STALE for it: --pfunc-allow-stale-catalogue admits a stale catalogue, and
    prepare_pfunc's preflight snapshot admits one this run's selection staled, but neither admits
    a pre-fix one (the taxonomy refusal, never the STALE message)."""
    w = TV.make_world(tmp_path)
    # the stale flag itself works: a hand-built (no _meta.taxdump) stale catalogue is refused as
    # STALE without it and admitted with it, so the refusals below come from the taxonomy gate
    hand = pgfam_catalogue(w, "hand_stale", stale=True)
    with pytest.raises(SystemExit) as ei:
        BSG.pfunc_preflight("e3", hand, w["pgfam"], log=None)
    assert "STALE" in str(ei.value.code)
    assert BSG.pfunc_preflight("e3", hand, w["pgfam"], allow_stale=True, log=None)["current"] is False
    for i, stamp in enumerate(old_stamps()):
        for stale in (False, True):
            tag = f"{i}{'s' if stale else 'c'}"
            cat = pgfam_catalogue(w, f"old{tag}", stamp, stale=stale)
            assert P.catalogue_meta_is_current(P.catalogue_meta(cat), w["pgfam"]) is (not stale)
            for allow in (False, True):
                with pytest.raises(SystemExit) as ei:
                    BSG.pfunc_preflight("e3", cat, w["pgfam"], allow_stale=allow, log=None)
                msg = str(ei.value.code)
                assert "merged.dmp" in msg and "build-catalogue" in msg and "STALE" not in msg
            # allowed staleness, and the snapshot of a catalogue current at the preflight whose
            # PGFam cache this run changed (stale here: the staled_by_this_run path)
            for j, kw in enumerate(({"allow_stale": True},
                                    {"preflight": {"current": True, "cache_stat": [0, 0]}})):
                out = w["tmp"] / f"pp{tag}{j}"
                with pytest.raises(SystemExit) as ei:
                    BSG.prepare_pfunc(w["audit"], str(out), mode="e3", pgfam_cache=w["pgfam"],
                                      catalogue=cat, fetch=False, taxdb=None, log=None, **kw)
                msg = str(ei.value.code)
                assert "merged.dmp" in msg and "STALE" not in msg, (tag, kw)
                assert not out.exists()
            with pytest.raises(SystemExit) as ei:     # a CladeCatalogue object: the same rule
                BSG.prepare_pfunc({}, str(w["tmp"] / f"po{tag}"), mode="e3",
                                  pgfam_cache=w["pgfam"], catalogue=P.load_clade_catalogue(cat),
                                  fetch=False, taxdb=None, log=None, allow_stale=True)
            assert "merged.dmp" in str(ei.value.code)
            for parallel in (False, True):            # both builders, before the audit is read
                out = w["tmp"] / f"cli{tag}{parallel}"
                with monkeypatch.context() as mp:
                    mp.setattr(BSG, "get_selection", None)
                    mp.setattr(BSG, "_load", None)
                    with pytest.raises(SystemExit) as ei:
                        run_selection(w, w["selection"], out, monkeypatch, parallel=parallel,
                                      pfunc="e3", catalogue=cat,
                                      extra=["--pfunc-allow-stale-catalogue"])
                msg = str(ei.value.code)
                assert "merged.dmp" in msg and "STALE" not in msg and not out.exists()


def test_reweight_inherits_the_pgfam_catalogue_gate(tmp_path, monkeypatch):
    w = TV.make_world(tmp_path)
    src = w["tmp"] / "kn"
    run_selection(w, w["selection"], src, monkeypatch, parallel=False)
    monkeypatch.setattr(R, "stream_records", None)
    for stale in (False, True):                   # current for the PGFam cache, and stale
        cat = pgfam_catalogue(w, f"old{stale}", old_stamps()[0], stale=stale)
        out = w["tmp"] / f"rw{stale}"
        with pytest.raises(SystemExit) as ei:
            R.main(["--build-dir", str(src), "--out-dir", str(out), "--genome-cache-dir",
                    w["cache"], "--pfunc-pgfam-cache", w["pgfam"], "--pfunc-catalogue", cat,
                    "--pfunc-no-fetch", "--pfunc-allow-stale-catalogue"])
        msg = str(ei.value.code)
        assert "merged.dmp" in msg and "STALE" not in msg and not out.exists()


def test_a_current_or_hand_built_pgfam_catalogue_passes_and_is_stamped(tmp_path):
    w = TV.make_world(tmp_path)
    stamp = NT.taxdump_stamp(NT.taxdump_paths(MINI))
    for name, taxdump, want in (("cur", stamp, stamp), ("hand", "absent", None)):
        cat = pgfam_catalogue(w, name, taxdump)
        assert BSG.pfunc_preflight("e3", cat, w["pgfam"], log=None)["current"]
        _ctx, meta = BSG.prepare_pfunc({}, str(w["tmp"] / name), mode="e3",
                                       pgfam_cache=w["pgfam"], catalogue=cat, fetch=False,
                                       taxdb=None, log=None)
        assert meta["catalogue"]["taxdump"] == want


def fv_catalogue(w, name, taxdump="absent", genomes=None, dirs=None, index=None):
    """A function-namespace catalogue (test_integration_strings.fn_catalogue) with the given
    _meta.taxdump; `dirs` / `index` replace the record dirs and index it says it was built from
    (_meta.store.dirs, _meta.index)."""
    p = TI.fn_catalogue(w, genomes=genomes)
    obj = TV.jl(p)
    if taxdump != "absent":
        obj["_meta"]["taxdump"] = taxdump
    if dirs is not None:
        obj["_meta"]["store"]["dirs"] = list(dirs)
    if index is not None:
        obj["_meta"]["index"] = index
    out = w["tmp"] / f"{name}.json"
    out.write_text(json.dumps(obj))
    return str(out)


def test_the_function_namespace_catalogue_gate(tmp_path, monkeypatch):
    w = TV.make_world(tmp_path)
    recs = {"function_dirs": [w["records"]], "function_index": w["index"]}
    for i, stamp in enumerate(old_stamps()):
        cat = fv_catalogue(w, f"fvold{i}", stamp)
        with pytest.raises(SystemExit) as ei:
            BSG.content_preflight("vote", w["pgfam"], log=None, key="role", pricing="e3",
                                  catalogue=cat, **recs)
        msg = str(ei.value.code)
        assert "merged.dmp" in msg and "build-catalogue" in msg and msg.endswith(
            "Nothing was written.") and "--no-resume" in msg
        with pytest.raises(SystemExit) as ei:
            BSG.function_price_hook("role", cat)
        msg = str(ei.value.code)                     # the catalogue's own record dirs and index
        assert f"--dir {os.path.realpath(w['records'])}" in msg and "--no-resume" in msg
        own = fv_catalogue(w, f"fvown{i}", stamp, dirs=["/data/fv/records_a", "/data/fv/b"],
                           index="/data/fv/ix/fv.sqlite")
        with pytest.raises(SystemExit) as ei:
            BSG.function_price_hook("role", own)
        msg = str(ei.value.code)
        assert "--dir /data/fv/records_a --dir /data/fv/b --index /data/fv/ix/fv.sqlite" in msg
        # rebuilt into a new file beside the refused one, which is kept
        assert f"--out {P.rebuilt_catalogue_path(str(own))} --no-resume" in msg
        assert f"--out {own} " not in msg and str(own).endswith(".json")
        with pytest.raises(SystemExit) as ei:        # an in-memory catalogue: the same rule
            BSG.function_price_hook("role", {"_meta": {"taxdump": stamp}, "genomes": {}})
        assert "in-memory" in str(ei.value.code)
        with pytest.raises(SystemExit) as ei:        # _prepare_content_strings, before any store
            BSG.prepare_content(copy.deepcopy(w["audit"]), str(w["tmp"]), mode="vote",
                                key="role", pricing="e3", content_catalogue=cat, log=None,
                                **recs)
        msg = str(ei.value.code)                     # this run's rebuild command
        assert f"--dir {w['records']}" in msg and f"--index {w['index']}" in msg
        assert "--no-resume" in msg
        assert not os.path.exists(w["index"])
        out = w["tmp"] / f"fvcli{i}"                 # no flag bypasses it
        with pytest.raises(SystemExit) as ei:
            TV.run_cli(w, out, monkeypatch, key="role",
                       extra=["--content-pricing", "e3", "--content-catalogue", cat,
                              "--pfunc-allow-stale-catalogue"])
        assert "merged.dmp" in str(ei.value.code) and not out.exists()


def test_a_current_or_hand_built_fv_catalogue_passes_and_is_stamped(tmp_path):
    w = TV.make_world(tmp_path)
    stamp = NT.taxdump_stamp(NT.taxdump_paths(MINI))
    for name, taxdump, want in (("fvcur", stamp, stamp), ("fvhand", "absent", None)):
        cat = fv_catalogue(w, name, taxdump)
        _ctx, meta = BSG.prepare_content(copy.deepcopy(w["audit"]), str(w["tmp"]), mode="vote",
                                         key="role", pricing="e3", content_catalogue=cat,
                                         log=None, function_dirs=[w["records"]],
                                         function_index=w["index"])
        assert meta["catalogue"]["taxdump"] == want


# =========================================================================== provenance, memory
def test_ncbi_taxdump_is_in_the_code_provenance(tmp_path):
    """The E3 code record (PFUNC_PROVENANCE_FILES, every e3 manifest) and the function-string
    vote's own module list both carry ncbi_taxdump.py, even when a caller passes its own files."""
    assert os.path.join(P.ROOT, "ncbi_taxdump.py") in BSG.PFUNC_PROVENANCE_FILES
    w = TV.make_world(tmp_path)
    _ctx, meta = BSG.prepare_content(copy.deepcopy(w["audit"]), str(w["tmp"]), mode="vote",
                                     key="role", log=None, function_dirs=[w["records"]],
                                     function_index=w["index"],
                                     code_files=[os.path.join(ROOT, "pfunc_estimator.py")])
    files = meta["code_provenance"]["files"]
    assert "ncbi_taxdump.py" in files and files["ncbi_taxdump.py"]["sha256"] == \
        TV._sha(os.path.join(ROOT, "ncbi_taxdump.py"))


def test_e3_preparation_releases_the_cached_taxdb(tmp_path):
    """prepare_pfunc (--pfunc e3) and the function-namespace pricing (--content-pricing e3) drop
    ncbi_taxdump.load_taxdb's cache once their anchors are resolved, so the TaxDb they (or the
    lineage repair) loaded is not kept for the build."""
    w = TV.make_world(tmp_path)
    stamp = NT.taxdump_stamp(NT.taxdump_paths(MINI))
    NT.load_taxdb()                                  # the lineage repair loaded the dump
    assert NT._TAXDB_CACHE
    cat = pgfam_catalogue(w, "cur", stamp, drop=("1.1",))     # anchor 1.1: resolved by taxopy
    _ctx, meta = BSG.prepare_pfunc(w["audit"], str(w["tmp"] / "pp"), mode="e3",
                                   pgfam_cache=w["pgfam"], catalogue=cat, fetch=False,
                                   log=None)
    assert meta["catalogue"]["anchors_resolved_with_taxopy"] >= 1
    assert NT._TAXDB_CACHE == {} and P._TAXDB is None
    NT.load_taxdb()
    fcat = fv_catalogue(w, "fvcur", stamp, genomes={g: v for g, v in TI.FN_CATALOGUE.items()
                                                    if g != "1.1"})
    _ctx, meta = BSG.prepare_content(copy.deepcopy(w["audit"]), str(w["tmp"]), mode="vote",
                                     key="role", pricing="e3", content_catalogue=fcat, log=None,
                                     function_dirs=[w["records"]], function_index=w["index"])
    assert meta["catalogue"]["anchors_resolved_with_taxopy"] >= 1
    assert NT._TAXDB_CACHE == {} and PS._TAXDB is None


@pytest.mark.parametrize("parallel", [False, True])
def test_no_worker_loads_the_taxdump_after_the_release(tmp_path, monkeypatch, parallel):
    """--content-pricing e3 resolves every rep that can anchor the prior in the parent
    (content_required_genomes) and then releases the TaxDb: with the taxdump loader raising from
    then on (in the parent, and in the forked workers that inherit it), every ASV is priced
    without a pricing error, so no worker needed the dump."""
    w = TV.make_world(tmp_path)
    stamp = NT.taxdump_stamp(NT.taxdump_paths(MINI))
    cat = fv_catalogue(w, "fvcur", stamp, genomes={g: v for g, v in TI.FN_CATALOGUE.items()
                                                   if g != "1.1"})   # asv_n2's anchor
    NT.release_taxdb()
    real_prepare, seen = BSG.prepare_content, {}

    def no_load(*a, **k):
        raise RuntimeError("the NCBI taxdump was loaded after the release")

    def prepare(*a, **k):
        out = real_prepare(*a, **k)
        seen.update(cache=len(NT._TAXDB_CACHE),
                    lookups=out[1]["catalogue"]["anchors_resolved_with_taxopy"])
        monkeypatch.setattr(NT, "load_taxdb", no_load)
        return out
    monkeypatch.setattr(BSG, "prepare_content", prepare)
    man = TV.run_cli(w, w["tmp"] / "o", monkeypatch, parallel=parallel, key="role",
                     extra=["--content-pricing", "e3", "--content-catalogue", cat])
    assert seen == {"cache": 0, "lookups": 1}
    for asv in TV.BUILT:
        assert man[asv]["status"] == "built"
        assert not man[asv]["content"].get("pricing_error"), man[asv]["content"]
    assert man["asv_n2"]["content"]["applied"]


@pytest.mark.parametrize("parallel", [False, True])
def test_a_kn_hits_run_releases_the_repairs_taxdb_before_the_build(tmp_path, monkeypatch,
                                                                   offline, parallel):
    """--pfunc kn prepares no E3, but the lineage repair loads the dump for a retired-id hit:
    each builder drops ncbi_taxdump.load_taxdb's cache before it builds (the parallel builder:
    before its pool forks)."""
    w = retired_world(tmp_path)
    NT.release_taxdb()
    seen = []
    real_hits = BSG.selection_hits

    def hits(*a, **k):
        out = real_hits(*a, **k)
        seen.append(("after the repair", len(NT._TAXDB_CACHE)))
        return out
    monkeypatch.setattr(BSG, "selection_hits", hits)
    if parallel:
        real_pool = BSGP.ProcessPoolExecutor

        def pool(*a, **k):
            seen.append(("at the build", len(NT._TAXDB_CACHE)))
            return real_pool(*a, **k)
        monkeypatch.setattr(BSGP, "ProcessPoolExecutor", pool)
    else:
        real_build = BSG.build_for_asv

        def build(*a, **k):
            seen.append(("at the build", len(NT._TAXDB_CACHE)))
            return real_build(*a, **k)
        monkeypatch.setattr(BSG, "build_for_asv", build)
    man, audit = run_hits(w, w["tmp"] / "out", monkeypatch, parallel=parallel)
    assert audit["_meta"]["lineage_repair"]["n_hits_repaired"] == 1     # the dump was loaded
    assert seen == [("after the repair", 1), ("at the build", 0)]
    assert man["asv_r"]["genomes"] == [CURRENT]

