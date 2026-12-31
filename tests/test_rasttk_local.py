"""RASTtk (local) records ('fv1-rasttk-local', source 'rasttk_local'): the builder, the writer's
guards, the store's reading of them, and the readers that must tell them from BV-BRC's own
annotation (genome_source, the vote's and E3's source gates, store_feature).

Run: ~/Documents/py_venv/bin/python -B -m pytest -q tests/test_rasttk_local.py
"""
import copy
import gzip
import json
import os
import shutil
import sqlite3
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import consensus_vote as CV  # noqa: E402
import function_strings as F  # noqa: E402
import genome_source as GS  # noqa: E402
import pfunc_strings as PS  # noqa: E402

GID = "562.77"
SHA = [f"{i:064x}" for i in range(1, 20)]
ANNOTATOR = {"image": {"tag": "docker.io/kbase/rast_base:1.9.1", "digest": "sha256:" + "a" * 64},
             "workflow": {"stages": [{"name": "annotate_proteins_kmer_v2"},
                                     {"name": "annotate_proteins_kmer_v1"}]},
             "sent": {"scientific_name": "Unknown", "domain": "Bacteria", "genetic_code": 11,
                      "pooled": True},
             "tables": {}, "patched_files": {}, "run_folder": "/scratch/x", "result": {}}
BOTH = ("bvbrc", "rasttk_local")
SOURCE = {"fetched_at": "2026-12-28 01:20:59 CST", "queries": ["genome_feature: ..."]}


def gene(n, fn=None, step=None, sha=True, prod="hypothetical protein", hits=None):
    return {"patric_id": f"fig|{GID}.peg.{n}", "sha256": SHA[n] if sha else None, "function": fn,
            "step": step, "hits": hits, "bvbrc_product": prod}


GENES = [gene(1, "Enzyme A (EC 1.1.1.1)", "kmer_v1", hits=3),      # kmer_v1 first in gene order
         gene(2, "Enzyme A (EC 1.1.1.1)", "kmer_v2", hits=40),
         gene(3, "Only weak / Second role", "kmer_v1", hits=2, prod="Phage protein"),
         gene(4, "hypothetical protein", "kmer_v2", hits=9),
         gene(5),                                                     # sent, blank
         gene(6, sha=False),                                          # no protein: not sent
         gene(10, "Enzyme B", "kmer_v2", hits=12, prod="Enzyme B")]


def build(genes=GENES, gid=GID, **kw):
    args = dict(returned=set(SHA), annotator=ANNOTATOR, gene_source=SOURCE,
                annotated_at="2026-12-28 01:42:20 AM CST")
    args.update(kw)
    return F.rasttk_local_record(gid, copy.deepcopy(genes), **args)


def fv1_record(gid, fns):
    """A minimal fetched fv1 record with function strings fns."""
    fn = {s: {"n": 1, "fid": f"fig|{gid}.peg.{i}", "fid_pg": None, "pgfam": None, "pgfams": [],
              "figfam": None, "plfam": None, "gene": None} for i, s in enumerate(fns, 1)}
    return {"genome_id": gid, "schema": "fv1", "source": "fetched", "snapshot": "2026-12-20",
            "fetched_at": "x", "n_rows": len(fns), "n_rows_not_own": 0,
            "n_rows_with_product": len(fns), "n_rows_with_pgfam": 0, "pgfams_all": [], "fn": fn}


@pytest.fixture
def dirs(tmp_path):
    """An overlay directory with GID's RASTtk record, a plain one with fv1 records of GID and
    of 562.78."""
    rtl, plain = tmp_path / "rtl", tmp_path / "fv1"
    F.write_rasttk_local_record(build(), rtl)
    F.write_record(fv1_record(GID, ["hypothetical protein", "Phage protein"]), plain)
    F.write_record(fv1_record("562.78", ["Enzyme A (EC 1.1.1.1)"]), plain)
    return str(rtl), str(plain)


# ----------------------------------------------------------------------------- the builder
def test_record_shape_counts_and_fid_preference():
    r = build()
    assert (r["schema"], r["source"], r["genome_id"]) == ("fv1-rasttk-local", "rasttk_local", GID)
    assert r["pgfams_available"] is False and r["pgfams_all"] == [] and r["n_rows_with_pgfam"] == 0
    assert list(r["genes"]) == [f"{GID}.peg.{n}" for n in (1, 2, 3, 4, 5, 6, 10)]   # gene order
    assert r["genes"][f"{GID}.peg.6"] == {"patric_id": f"fig|{GID}.peg.6", "sha256": None,
                                          "function": None, "step": None, "hits": None,
                                          "bvbrc_product": "hypothetical protein"}
    assert (r["n_rows"], r["n_rows_own"], r["n_rows_not_own"]) == (7, 7, 0)
    assert (r["n_no_sequence"], r["n_blank"], r["n_kmer_v1"]) == (1, 1, 2)
    assert r["n_bvbrc_named_not_used"] == 2               # 'Phage protein', 'Enzyme B'
    a = r["fn"]["Enzyme A (EC 1.1.1.1)"]
    assert a["fid"] == f"{GID}.peg.2" and a["n"] == 2 and a["n_by_step"] == {"kmer_v2": 1, "kmer_v1": 1}
    assert r["fn"]["Only weak / Second role"]["fid"] == f"{GID}.peg.3"
    assert {k: v for k, v in a.items() if k not in ("n", "fid", "n_by_step")} == {
        "fid_pg": None, "pgfam": None, "pgfams": [], "figfam": None, "plfam": None, "gene": None}
    assert r["n_rows_with_product"] == 5 and r["vote_steps"] == ["kmer_v2", "kmer_v1"]
    assert F.validate_record(r) is r


def test_vote_steps_without_kmer_v1_keeps_genes_and_drops_weak_names():
    r = build(vote_steps=("kmer_v2",))
    assert r["vote_steps"] == ["kmer_v2"] and "Only weak / Second role" not in r["fn"]
    assert r["fn"]["Enzyme A (EC 1.1.1.1)"]["n_by_step"] == {"kmer_v2": 1}
    assert r["genes"][f"{GID}.peg.3"]["step"] == "kmer_v1" and r["n_kmer_v1"] == 2
    assert r["n_rows_with_product"] == 3


@pytest.mark.parametrize("change, msg", [
    (dict(gid="bin.7"), "not a BV-BRC genome id"),
    (dict(genes=GENES + [dict(gene(11), patric_id="fig|562.99.peg.11")]), "own PATRIC ids"),
    (dict(genes=GENES + [gene(2)]), "twice"),
    (dict(returned=set(SHA) - {SHA[5]}), "incomplete"),
    (dict(genes=GENES + [gene(12, "X", "kmer_v2", sha=False)]), "no protein"),
    (dict(genes=GENES + [gene(12, "X")]), "with step"),
    (dict(genes=GENES + [gene(12, "X", "kmer_v3")]), "with step"),
    (dict(genes=[gene(5), gene(6, sha=False)]), "nothing to store"),
    (dict(genes=[gene(1, "X", "kmer_v1")], vote_steps=("kmer_v2",)), "nothing to store"),
    (dict(vote_steps=("kmer_v1",)), "vote_steps"),
    (dict(annotator={**ANNOTATOR, "workflow": {"stages": [{"name": "annotate_proteins_kmer_v2"}]}}),
     "does not run"),
    (dict(annotated_at=""), "annotated_at"),
    (dict(genes=GENES + [{**gene(12), "pgfam": "PGF_00000001"}]), "unknown fields"),
])
def test_builder_refuses(change, msg):
    with pytest.raises(ValueError, match=msg):
        build(**change)


# ----------------------------------------------------------------------------- validation
def test_validation_pairs_schema_and_source_exactly():
    rec = fv1_record(GID, ["X"])
    for src in ("rasttk_local", "seed", "converted:", "guessed", None):
        with pytest.raises(F.BadRecord, match="does not go with schema"):
            F.validate_record({**rec, "source": src})
    F.validate_record({**rec, "source": "converted:bvbrc_cache"})
    with pytest.raises(F.BadRecord, match="does not go with schema"):
        F.validate_record({**build(), "source": "fetched"})


@pytest.mark.parametrize("tamper, msg", [
    (lambda r: r.update(n_blank=0), "n_blank"),
    (lambda r: r.update(pgfams_available=True), "no PGFam"),
    (lambda r: r["fn"]["Enzyme B"].update(fid=f"fig|{GID}.peg.10"), "own"),
    (lambda r: r["fn"]["Enzyme A (EC 1.1.1.1)"].update(fid=f"{GID}.peg.1"), "fn is not"),
    (lambda r: r["genes"][f"{GID}.peg.10"].update(function="Enzyme C"), "fn is not"),
    (lambda r: r["genes"][f"{GID}.peg.10"].update(patric_id=f"fig|{GID}.peg.11"), "patric_id"),
    (lambda r: r.update(vote_steps=["kmer_v1", "kmer_v2"]), "vote_steps"),
    (lambda r: r.pop("annotator"), "annotator missing"),
    (lambda r: r.update(annotator={"image": 1}), "annotator must hold"),
    (lambda r: r.update(n_rows=8), "n_rows"),
    (lambda r: r["fn"]["Enzyme B"].pop("n_by_step"), "fields"),
])
def test_validation_refuses_a_tampered_record(tamper, msg):
    r = build()
    tamper(r)
    with pytest.raises(F.BadRecord, match=msg):
        F.validate_record(r)


# ----------------------------------------------------------------------------- the writer
def test_writer_marks_its_directory_and_keeps_record_kinds_apart(tmp_path):
    r, d = build(), tmp_path / "rtl"
    F.write_rasttk_local_record(r, d)
    assert F.dir_schema(d) == "fv1-rasttk-local"
    with pytest.raises(FileExistsError):
        F.write_rasttk_local_record(r, d)
    F.write_rasttk_local_record(r, d, overwrite=True)
    with pytest.raises(ValueError, match="marked for"):
        F.write_record(fv1_record("562.78", ["X"]), d)                # no fv1 record in it
    with pytest.raises(ValueError, match="write_rasttk_local_record"):
        F.write_record(r, tmp_path / "plain")                         # no RASTtk record outside
    F.write_record(fv1_record("562.78", ["X"]), tmp_path / "plain")
    with pytest.raises(ValueError, match="holds records and no"):
        F.write_rasttk_local_record(r, tmp_path / "plain")            # an fv1 store
    with pytest.raises(ValueError, match="inside the BV-BRC record store"):
        F.write_rasttk_local_record(r, os.path.join(F.STORE_HOME, "records_rasttk"))
    with pytest.raises(ValueError, match="not a fv1-rasttk-local record"):
        F.write_rasttk_local_record(fv1_record("562.78", ["X"]), d)


# ----------------------------------------------------------------------------- the store
def test_store_reads_the_overlay_as_rasttk_local(dirs):
    rtl, plain = dirs
    st = F.FunctionStore([rtl, plain], None, log=None, accept=("bvbrc", "rasttk_local"))
    p = st.provenance(GID)
    assert p["source"] == "rasttk_local" and p["pgfams_available"] is False
    assert p["rasttk_local"]["vote_steps"] == ["kmer_v2", "kmer_v1"]
    assert p["rasttk_local"]["n_functions_kmer_v1_only"] == 1
    with pytest.raises(F.KeyUnavailable, match="RASTtk"):
        st.keys(GID, "pgfam")
    assert st.view("pgfam").get(GID) is None and GID not in st.view("pgfam")
    assert "enzymea" not in st.keys(GID, "role") and "enzymeaec1111" in st.keys(GID, "role")
    sf = st.source(GID, "enzymeaec1111", "role")
    assert (sf.origin, sf.fid, sf.step, sf.feature_id) == ("rasttk_local", f"{GID}.peg.2", "kmer_v2",
                                                           f"{GID}.peg.2")
    assert st.source(GID, "secondrole", "role").step == "kmer_v1"
    assert st.provenance("562.78")["source"] == "bvbrc"
    assert st.source("562.78", "Enzyme A (EC 1.1.1.1)", "string").step is None
    assert st.ensure([GID])["shadowed"] == [GID]


def test_accept_skips_other_sources_and_refuses_a_late_overlay(dirs, tmp_path):
    rtl, plain = dirs
    st = F.FunctionStore([rtl, plain], None, log=None, accept=("bvbrc",))
    assert st.skipped_dirs == [os.path.realpath(rtl)] and st.provenance(GID)["source"] == "bvbrc"
    assert st.report()["skipped_dirs"] == [os.path.realpath(rtl)]
    with pytest.raises(ValueError, match="list them first"):
        F.FunctionStore([plain, rtl], None, log=None, accept=("bvbrc", "rasttk_local"))
    with pytest.raises(ValueError, match="never fetched into it"):
        F.FunctionStore([plain], None, fetch_dir=rtl, log=None)
    with pytest.raises(ValueError, match="accept must name"):
        F.FunctionStore([plain], None, log=None, accept=("rasttk",))
    odd = tmp_path / "odd"
    odd.mkdir()
    (odd / F.DIR_MARKER).write_text("fv9\n")
    with pytest.raises(ValueError, match="unknown schemas"):
        F.FunctionStore([str(odd)], None, log=None)


def test_records_out_of_their_directory_kind_are_bad(dirs, tmp_path):
    rtl, plain = dirs
    stray = tmp_path / "stray"
    stray.mkdir()
    shutil.copy(F.record_path(rtl, GID), F.record_path(stray, GID))        # RASTtk, no marker
    with pytest.raises(F.BadRecord, match="marked for it"):
        F.FunctionStore([str(stray)], None, log=None).keys(GID, "string")
    shutil.copy(F.record_path(plain, "562.78"), F.record_path(rtl, "562.78"))   # fv1 in an overlay
    with pytest.raises(F.BadRecord, match="does not go there"):
        F.FunctionStore([rtl], None, log=None, accept=("rasttk_local",)).keys("562.78", "string")


def test_index_keys_overlay_rows_apart_from_the_path(dirs, tmp_path):
    rtl, plain = dirs
    ix = str(tmp_path / "ix.sqlite")
    st = F.FunctionStore([rtl, plain], ix, log=None, accept=BOTH)
    st.ensure([GID, "562.78"])
    con = sqlite3.connect(ix)
    rows = dict(con.execute("SELECT dir, count(*) FROM record GROUP BY dir").fetchall())
    assert rows == {os.path.realpath(rtl) + "#schema=fv1-rasttk-local": 1, os.path.realpath(plain): 1}
    st2 = F.FunctionStore([rtl, plain], ix, log=None, accept=BOTH)        # reused, not parsed again
    assert st2.ensure([GID])["reused"] == 1 and st2.provenance(GID)["source"] == "rasttk_local"


# ----------------------------------------------------------------------------- genome_source
def test_genome_source_knows_the_third_source():
    assert "rasttk_local" in GS.SOURCES
    for s in GS.SOURCES:
        assert GS.GENE_ID_ALIASES[GS.alias_key(s)] == s
    assert GS.RECORD_SCHEMAS == {v.source: k for k, v in F.SCHEMAS.items()}
    assert GS.check_id(GID, "rasttk_local") == GID
    with pytest.raises(GS.GenomeSourceError):
        GS.check_id("bin.7", "rasttk_local")
    assert GS.feature_prefix(GID, "rasttk_local") == f"{GID}."
    assert GS.is_own_feature_id(f"{GID}.peg.3", GID, "rasttk_local")
    assert not GS.is_own_feature_id(f"fig|{GID}.peg.3", GID, "rasttk_local")
    assert GS.gene_owner(f"{GID}.peg.3", "rasttk_local") == GID
    assert GS.gene_owner(f"fig|{GID}.peg.3", "rasttk_local") is None
    assert GS.gene_owner("bin.7.peg.3", "rasttk_local") is None
    assert GS.gene_owner("bin.7.peg.3", "seed") == "bin.7"
    stamp = GS.annotation_stamp(["rasttk_local", "bvbrc"])
    assert GS.sources_of_stamp(stamp) == ("bvbrc", "rasttk_local")
    assert stamp.startswith(GS.ANNOTATION_STAMPS["bvbrc"] + " + ")


def test_source_of_a_record_checks_its_schema():
    assert GS.source_of(GID, record=build()) == "rasttk_local"
    assert GS.source_of(GID, record={"source": "fetched"}) == "bvbrc"           # legacy, no schema
    for rec in ({"source": "rasttk_local"}, {"source": "rasttk_local", "schema": "fv1"},
                {"source": "fetched", "schema": "fv1-rasttk-local"},
                {"source": "seed", "schema": "fv1"}, {"source": "rasttk"}):
        with pytest.raises(GS.UnknownGenomeSource):
            GS.source_of(GID, record=rec)


def test_seed_and_rasttk_genes_of_one_genome_differ_by_alias_only(dirs):
    rtl, plain = dirs
    st = F.FunctionStore([rtl, plain], None, log=None, accept=BOTH)
    ft = CV.store_feature(st.source(GID, "Enzyme B", "string"))
    assert ft["aliases"] == [["RASTtk_local_id", f"{GID}.peg.10"]] and ft["function_stage"] == "kmer_v2"
    seed = {"aliases": [["feature_id", f"{GID}.peg.10"]]}
    assert GS.gene_ids(ft) == [("rasttk_local", f"{GID}.peg.10")]
    assert GS.gene_ids(seed) == [("seed", f"{GID}.peg.10")]
    bv = CV.store_feature(st.source("562.78", "Enzyme A (EC 1.1.1.1)", "string"))
    assert bv["aliases"][0][0] == "PATRIC_id" and "function_stage" not in bv


# ----------------------------------------------------------------------------- vote and E3 gates
def test_kmer_v1_names_carry_the_warning_and_nothing_else_does(dirs):
    rtl, plain = dirs
    st = F.FunctionStore([rtl, plain], None, log=None, accept=BOTH)
    weak = CV.store_feature(st.source(GID, "Only weak / Second role", "string"))
    f, cds = CV._new_feature("A1", 1, weak, "Only weak / Second role")[:2]
    assert f["warnings"] == [F.WEAK_FUNCTION_WARNING] == cds["warnings"]
    assert f["warnings"] is not cds["warnings"]
    for sf in (st.source(GID, "Enzyme B", "string"), st.source("562.78", "Enzyme A (EC 1.1.1.1)", "string")):
        f, cds = CV._new_feature("A1", 2, CV.store_feature(sf), sf.function)[:2]
        assert f["warnings"] == [] == cds["warnings"]
    plain_ft = {"type": "CDS", "aliases": [["PATRIC_id", "fig|1.1.peg.1"]]}
    assert CV._new_feature("A1", 3, plain_ft, "X")[0]["warnings"] == []


def test_source_gates_refuse_rasttk_unless_declared_and_fail_closed(dirs, monkeypatch):
    rtl, plain = dirs
    st = F.FunctionStore([rtl, plain], None, log=None, accept=BOTH)
    nb = [(GID, 1.0), ("562.78", 0.5), ("1.1", 0.2)]           # 1.1 has no record
    ok, refused = CV.split_by_source(nb, st, ("bvbrc",))
    assert ok == [("562.78", 0.5), ("1.1", 0.2)] and refused == [(GID, 1.0, "rasttk_local")]
    assert CV.split_by_source(nb, st, ("bvbrc", "rasttk_local")) == (nb, [])
    kept, mem, d = PS.filter_by_source(nb, [GID, "562.78"], st, ("bvbrc",))
    assert [g for g, _ in kept] == ["562.78", "1.1"] and mem == ["562.78"]
    assert d["refused_source_counts"] == {"neighbour:rasttk_local": 1, "member:rasttk_local": 1}
    with pytest.raises(F.SourceNotAccepted):
        st.require([GID], "string", sources=("bvbrc",))
    with pytest.raises(F.SourceNotAccepted):
        PS.require_records(st, [GID], "string", sources=("bvbrc",))
    assert set(st.require([GID], "string", sources=("bvbrc", "rasttk_local"))) == {GID}
    # a source genome_source cannot name is refused, not kept
    real = st.provenance
    monkeypatch.setattr(st, "provenance", lambda g: {**real(g), "source": "martian"})
    assert CV.split_by_source([(GID, 1.0)], st, ("bvbrc",)) == ([], [(GID, 1.0, "unknown")])
    kept, mem, d = PS.filter_by_source([(GID, 1.0)], [GID], st, ("bvbrc",))
    assert kept == [] and mem == [] and d["n_source_unknown_kept"] == 0


def test_run_counts_carry_rasttk_keys_only_when_entries_do():
    base = {"applied": True, "content_key": "role", "n_kept_by_source": {"bvbrc": 2},
            "source_relatives_by_source": {"bvbrc": 1}, "n_values_from_seed_relatives": 0}
    old = CV.counts([{"content": base}])
    assert "n_values_sourced_from_rasttk_local_relatives" not in old and "n_values_kmer_v1" not in old
    new = CV.counts([{"content": {**base, "n_values_from_rasttk_local_relatives": 3,
                                  "n_values_kmer_v1": 1}}, {"content": base}])
    assert new["n_values_sourced_from_rasttk_local_relatives"] == 3 and new["n_values_kmer_v1"] == 1
    assert CV.rule_id("q", key="role", sources=("rasttk_local", "bvbrc")).count("sources=bvbrc+rasttk_local") == 1
