"""Offline tests for the BUILD side of the RASTtk (local) records (--content-sources
bvbrc+rasttk_local): the store's accept rule, the selection's gene provider and its audit word,
the build's preflight, stamps and out-dir guard, a built reference read as its RASTtk (local)
record (consensus_vote.rasttk_rep_dict), the kmer_v1 warning on the vote genome and the union
genome, the clade catalogue's digest, and the uploader's texts and feature gate on the result.
The record side (rasttk_local_record, the writer, validation) is tests/test_rasttk_local.py.

The world is test_consensus_vote_strings.make_world plus a marked directory holding RASTtk (local)
records of the built rep 2.1 and the relative 6.1; the network is never touched. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_rasttk_local_build.py
"""
import argparse
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_synthetic_genomes as BSG  # noqa: E402
import consensus_vote as CV  # noqa: E402
import function_strings as F  # noqa: E402
import genome_source as GS  # noqa: E402
import pfunc_strings as PS  # noqa: E402
import select_references as S  # noqa: E402
import upload_kbase_genomes as UP  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402  (the shared world fixtures)

BOTH = ("bvbrc", "rasttk_local")
AB = TV.AB
ANNOTATOR = {"image": {"tag": "docker.io/kbase/rast_base:1.9.1", "digest": "sha256:" + "a" * 64},
             "workflow": {"stages": [{"name": "annotate_proteins_kmer_v2"},
                                     {"name": "annotate_proteins_kmer_v1"}]},
             "sent": {}, "tables": {}, "patched_files": {}, "run_folder": "/scratch/x",
             "result": {}}
SOURCE = {"fetched_at": "2026-12-28 01:20:59 CST", "queries": ["genome_feature: ..."]}

# gene n -> (function, step); None = blank (sent, no name); "noseq" = no protein
RTL = {"2.1": {1: (AB, "kmer_v2"), 2: ("Kappa", "kmer_v1"), 3: None, 4: "noseq",
               5: (TV.GD, "kmer_v2")},
       "6.1": {1: ("Alpha", "kmer_v2"), 2: ("Kappa", "kmer_v2"), 3: (TV.ETA, "kmer_v1")}}


def rtl_record(gid, table, vote_steps=F.RASTTK_STEPS):
    genes, returned = [], set()
    for n, v in table.items():
        sha = None if v == "noseq" else f"{abs(hash((gid, n))) % 16**64:064x}"
        fn, step = (v if isinstance(v, tuple) else (None, None))
        genes.append({"patric_id": f"fig|{gid}.peg.{n}", "sha256": sha, "function": fn,
                      "step": step, "hits": None, "bvbrc_product": "hypothetical protein"})
        if sha:
            returned.add(sha)
    return F.rasttk_local_record(gid, genes, returned=returned, annotator=ANNOTATOR,
                                 gene_source=SOURCE, annotated_at="2026-12-28 01:42:00 CST",
                                 vote_steps=vote_steps)


def make_rtl_world(tmp_path, name="rw", vote_steps=F.RASTTK_STEPS, table=None):
    w = TV.make_world(tmp_path, name=name)
    d = w["tmp"] / "rasttk_records"
    for g, t in (table or RTL).items():
        F.write_rasttk_local_record(rtl_record(g, t, vote_steps), str(d))
    w["overlay"] = str(d)
    return w


@pytest.fixture
def rw(tmp_path):
    return make_rtl_world(tmp_path)


def dirs_of(w, overlay=True):
    return ([w["overlay"]] if overlay else []) + [w["records"]]


def ctx_for(w, sources, overlay=True, steps=None):
    ctx, meta = BSG.prepare_content(w["audit"], str(w["tmp"]), mode="vote", key="role", log=None,
                                    function_dirs=dirs_of(w, overlay), function_index=w["index"],
                                    sources=sources, rasttk_steps=steps)
    return ctx, meta


def run(w, out, monkeypatch, sources="bvbrc", overlay=True, steps=None):
    extra = ["--content-function-dir", w["overlay"]] if overlay else []
    extra += ["--content-sources", sources]
    if steps:
        extra += ["--content-rasttk-steps", steps]
    return TV.run_cli(w, out, monkeypatch, key="role", pfunc="kn", extra=extra)


def genome(out, asv):
    return TV.jl(os.path.join(str(out), "genome_objects", f"{asv}.json"))


def by_fn(g):
    return {f["functions"][0]: f for f in g["features"]}


def alias(f, kind):
    return [a[1] for a in f.get("aliases") or () if a[0] == kind]


# =========================================================================== the store
def test_a_store_that_names_no_source_refuses_a_marked_directory(rw):
    with pytest.raises(ValueError, match="accept="):
        F.FunctionStore(dirs_of(rw), rw["index"], log=None)
    st = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=("bvbrc",))
    assert st.skipped_dirs == [os.path.realpath(rw["overlay"])] and st.overlay_sources == ()
    assert st.provenance("2.1")["source"] == "bvbrc"
    st = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=BOTH)
    assert st.overlay_sources == ("rasttk_local",) and st.provenance("2.1")["source"] == "rasttk_local"
    assert st.overlay_vote_steps() == {("kmer_v2", "kmer_v1"): 2}
    with pytest.raises(ValueError, match="come after"):
        F.FunctionStore([rw["records"], rw["overlay"]], rw["index"], log=None, accept=BOTH)


def test_the_named_genes_are_exactly_what_fn_counts(rw):
    st = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=BOTH)
    rec = st.record("2.1")
    assert F.rasttk_local_named(rec) == [("2.1.peg.1", AB, "kmer_v2"), ("2.1.peg.2", "Kappa", "kmer_v1"),
                                         ("2.1.peg.5", TV.GD, "kmer_v2")]
    rec2 = rtl_record("2.1", RTL["2.1"], vote_steps=("kmer_v2",))
    assert [g for g, _f, _s in F.rasttk_local_named(rec2)] == ["2.1.peg.1", "2.1.peg.5"]
    rec["fn"]["Kappa"]["n"] = 2
    with pytest.raises(ValueError, match="fn map"):
        F.rasttk_local_named(rec)
    with pytest.raises(ValueError):
        F.rasttk_local_named(TV.fv1("1.1", TV.FEATS["1.1"]))


def test_the_catalogue_digest_leaves_the_overlay_out(rw):
    assert PS.store_digest(dirs_of(rw))["sha256"] == PS.store_digest([rw["records"]])["sha256"]
    assert PS.plain_dirs(dirs_of(rw)) == [os.path.realpath(rw["records"])]
    st = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=BOTH)
    with pytest.raises(ValueError, match="BV-BRC"):
        PS.build_clade_catalogue(store=st, out_path=str(rw["tmp"] / "cat.json"))
    with pytest.raises(ValueError):                  # skipped is no better: it is still listed
        PS.build_clade_catalogue(dirs=dirs_of(rw), index=rw["index"],
                                 out_path=str(rw["tmp"] / "cat2.json"))
    assert "--dir " + rw["overlay"] not in PS.catalogue_rebuild_command("x.json", dirs_of(rw))


# =========================================================================== the vote
def test_a_rasttk_rep_is_its_record_everywhere(rw):
    st = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=BOTH)
    loaded = TV.src("2.1", TV.FEATS["2.1"])
    d = CV.rasttk_rep_dict(loaded, st)
    assert {k: d[k] for k in ("id", "scientific_name", "taxonomy", "gc_content")} == \
        {k: loaded[k] for k in ("id", "scientific_name", "taxonomy", "gc_content")}
    assert [(f["functions"][0], alias(f, "RASTtk_local_id"), f["function_stage"])
            for f in d["features"]] == [(AB, ["2.1.peg.1"], "kmer_v2"),     # kmer_v2's genes,
                                        (TV.GD, ["2.1.peg.5"], "kmer_v2"),  # then kmer_v1's
                                        ("Kappa", ["2.1.peg.2"], "kmer_v1")]
    assert all(not alias(f, "PATRIC_id") and not alias(f, "PGFAM") for f in d["features"])
    assert loaded["features"][0]["aliases"][0][0] == "PATRIC_id"      # the input is untouched
    with pytest.raises(ValueError, match="not RASTtk"):
        CV.rasttk_rep_dict(TV.src("1.1", TV.FEATS["1.1"]), st)


def test_the_vote_reads_rasttk_names_only_when_asked(rw, tmp_path):
    ctx, meta = ctx_for(rw, BOTH)
    assert ctx.rule_id == CV.rule_id("q", key="role", sources=BOTH)
    assert "rasttk_steps=" not in ctx.rule_id and ctx.reads_rasttk_local
    assert meta["rasttk_local"]["n_records"] == 2 and meta["rasttk_local"]["vote_steps"] == \
        ["kmer_v2", "kmer_v1"]
    rl = meta["rasttk_local"]           # each distinct run value once, with its record count
    assert rl["image"] == [{"value": ANNOTATOR["image"], "n_records": 2}]
    assert rl["run_folder"] == [{"value": ANNOTATOR["run_folder"], "n_records": 2}]
    assert [v["n_records"] for v in rl["annotator_sha256"]] == [2]
    assert rl["genes_fetched_at"]["n_records"] == 2
    assert rl["genes_fetched_at"]["earliest"] <= rl["genes_fetched_at"]["latest"]
    assert meta["function_store"]["skipped_dirs"] == []
    assert "RASTtk (local)" in meta["annotation_sources"]["rule"]
    e = TV.build_one(rw, str(tmp_path / "o"), "asv_n2", ctx)
    c = e["content"]
    assert c["applied"] and c["rasttk_local_reps"] == ["2.1"]
    assert (c["n_values_from_rasttk_local_reps"], c["n_values_from_rasttk_local_relatives"],
            c["n_values_kmer_v1"]) == (1, 2, 2)
    assert c["source_relatives_by_source"] == {"rasttk_local": 1}
    g = by_fn(genome(tmp_path / "o", "asv_n2"))
    assert alias(g["Kappa"], "RASTtk_local_id") == ["2.1.peg.2"]          # the re-annotated rep
    assert alias(g["Alpha"], "RASTtk_local_id") == ["6.1.peg.1"]          # a RASTtk relative
    assert g["Kappa"]["warnings"] == [F.WEAK_FUNCTION_WARNING] == g[TV.ETA]["warnings"]
    assert g["Alpha"]["warnings"] == [] and alias(g["Beta"], "PATRIC_id") == ["fig|1.1.peg.1"]
    prov = TV.jl(os.path.join(str(tmp_path / "o"), "provenance", "asv_n2.json"))
    assert prov["rasttk_local_reps"] == ["2.1"] and prov["source_relatives"] == ["6.1"]
    assert prov["function_prevalence"].get("Kappa") == 1              # the rep's own names
    # the same records, not accepted: the BV-BRC vote of every build so far
    ctx0, meta0 = ctx_for(rw, ("bvbrc",))
    assert ctx0.rule_id == CV.rule_id("q", key="role") and not ctx0.reads_rasttk_local
    assert meta0["function_store"]["skipped_dirs"] == [os.path.realpath(rw["overlay"])]
    e0 = TV.build_one(rw, str(tmp_path / "o0"), "asv_n2", ctx0)
    assert "rasttk_local_reps" not in e0["content"]
    assert [(f["functions"][0], f["probability"]) for f in genome(tmp_path / "o0", "asv_n2")[
        "features"]] == [(t, p) for t, p in TV.ROLE_GENOME]


def test_the_union_genome_of_a_rasttk_rep_keeps_the_kmer_v1_warning(rw, tmp_path):
    ctx, _m = ctx_for(rw, BOTH)
    e = TV.build_one(rw, str(tmp_path / "u"), "asv_d6", ctx)           # rep 6.1, no usable neighbour
    assert not e["content"]["applied"] and e["content"]["rasttk_local_reps"] == ["6.1"]
    g = by_fn(genome(tmp_path / "u", "asv_d6"))
    assert set(g) == {"Alpha", "Kappa", TV.ETA}
    assert g[TV.ETA]["warnings"] == [F.WEAK_FUNCTION_WARNING] and g["Kappa"]["warnings"] == []
    assert alias(g[TV.ETA], "RASTtk_local_id") == ["6.1.peg.3"]
    on_disk = TV.jl(os.path.join(str(tmp_path / "u"), "asv_d6.json"))
    assert [f["warnings"] for f in on_disk["features"]] == [f["warnings"] for f in
                                                           genome(tmp_path / "u", "asv_d6")["features"]]


def test_the_digests_are_of_the_dicts_as_loaded(rw, tmp_path):
    ctx, _m = ctx_for(rw, BOTH)
    dg = {}
    TV.build_one(rw, str(tmp_path / "d"), "asv_n2", ctx, digests=dg)
    import pfunc_estimator as P
    loaded = [BSG.build_genome(g, rw["cache"], "fast") for g in ("1.1", "2.1")]
    assert dg == P.source_digests(["1.1", "2.1"], loaded)


def test_the_context_refuses_a_store_that_disagrees_with_its_sources(rw):
    st = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=("bvbrc",))
    with pytest.raises(ValueError, match="stamp"):
        BSG.ContentContext("vote", store=st, key="role", sources=BOTH)
    st2 = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=BOTH)
    with pytest.raises(ValueError, match="stamp"):
        BSG.ContentContext("vote", store=st2, key="role", sources=("bvbrc",))
    with pytest.raises(ValueError):
        BSG.ContentContext("vote", store=st, key="role", rasttk_steps=("kmer_v2",))


# =========================================================================== preflight and guard
def test_the_preflight_checks_the_overlay_and_its_steps(rw, tmp_path):
    kw = dict(key="role", function_dirs=dirs_of(rw), function_index=rw["index"])
    got = BSG.content_preflight("vote", rw["pgfam"], log=None, sources=BOTH, **kw)
    assert got["rasttk_local"]["n_records"] == 2
    with pytest.raises(SystemExit, match="records vote"):
        BSG.content_preflight("vote", rw["pgfam"], log=None, sources=BOTH,
                              rasttk_steps=("kmer_v2",), **kw)
    with pytest.raises(SystemExit, match="no record directory given is marked"):
        BSG.content_preflight("vote", rw["pgfam"], log=None, sources=BOTH, key="role",
                              function_dirs=[rw["records"]], function_index=rw["index"])
    with pytest.raises(SystemExit, match="come after"):
        BSG.content_preflight("vote", rw["pgfam"], log=None, sources=BOTH, key="role",
                              function_dirs=[rw["records"], rw["overlay"]],
                              function_index=rw["index"])
    with pytest.raises(SystemExit, match="need the source rasttk_local"):
        BSG.content_preflight("vote", rw["pgfam"], log=None, rasttk_steps=("kmer_v2",), **kw)
    said = []
    got = BSG.content_preflight("vote", rw["pgfam"], log=said.append, **kw)
    assert "rasttk_local" not in got and any("skipping" in s for s in said)
    w2 = make_rtl_world(tmp_path, name="k2", vote_steps=("kmer_v2",))
    got = BSG.content_preflight("vote", w2["pgfam"], log=None, sources=BOTH, key="role",
                                rasttk_steps=("kmer_v2",), function_dirs=dirs_of(w2),
                                function_index=w2["index"])
    assert got["rasttk_local"]["vote_steps"] == ["kmer_v2"]


def test_the_cli_builds_both_ways_and_the_guard_keeps_them_apart(rw, monkeypatch, tmp_path):
    man = run(rw, tmp_path / "on", monkeypatch, sources="bvbrc+rasttk_local")
    meta = man["_meta"]
    assert meta["annotation"] == GS.annotation_stamp(BOTH)
    assert CV.content_sources_of(meta["content"]) == BOTH
    cm = meta["content_meta"]
    assert (cm["n_rasttk_local_reps"], cm["n_values_sourced_from_rasttk_local_reps"],
            cm["n_values_sourced_from_rasttk_local_relatives"], cm["n_values_kmer_v1"]) == (2, 1, 2, 2)
    # listed but not accepted: the genomes and the content stamp of a run that never saw it
    off = run(rw, tmp_path / "off", monkeypatch, sources="bvbrc")
    none = run(rw, tmp_path / "none", monkeypatch, sources="bvbrc", overlay=False)
    assert off["_meta"]["content"] == none["_meta"]["content"]
    assert off["_meta"]["annotation"] == none["_meta"]["annotation"]
    for asv in ("asv_n2", "asv_d6"):
        assert TV._sha(os.path.join(str(tmp_path / "off"), f"{asv}.json")) == \
            TV._sha(os.path.join(str(tmp_path / "none"), f"{asv}.json"))
        assert {k: v for k, v in off[asv].items()} == {k: v for k, v in none[asv].items()}
    with pytest.raises(SystemExit, match="content-sources"):
        run(rw, tmp_path / "on", monkeypatch, sources="bvbrc")
    with pytest.raises(SystemExit, match="rasttk-steps"):
        BSG.content_outdir_guard(str(tmp_path / "on"), "vote", key="role", sources=BOTH,
                                 rasttk_steps=("kmer_v2",))
    assert BSG.content_outdir_guard(str(tmp_path / "on"), "vote", key="role", sources=BOTH) == "vote"


# =========================================================================== selection
def test_the_selection_reads_the_overlay_only_with_the_source(rw):
    p0 = BSG.selection_provider("role", function_dirs=dirs_of(rw), function_index=rw["index"])
    p1 = BSG.selection_provider("role", function_dirs=dirs_of(rw), function_index=rw["index"],
                                accept=BOTH)
    assert p0.overlay == () and p1.overlay == ("rasttk_local",)
    assert "kappa" not in p0("2.1") and "kappa" in p1("2.1")
    assert p1.report()["overlay"] == ["rasttk_local"] and p0.report()["skipped_dirs"]
    with pytest.raises(ValueError, match="accept="):
        S.function_gene_provider("role", dirs=dirs_of(rw), index=rw["index"], accept=None)


def test_the_audit_word_names_the_overlay_and_is_checked(rw):
    assert BSG.selection_gene_data("role", "keep", ("rasttk_local",), F.RASTTK_STEPS) == \
        "functions:role+overlay=rasttk_local"
    w2 = BSG.selection_gene_data("role", "drop", ("rasttk_local",), ("kmer_v2",))
    assert w2 == "functions:role+hypothetical=drop+overlay=rasttk_local+rasttk_steps=kmer_v2"
    assert BSG.gene_data_overlay(w2) == (("rasttk_local",), ("kmer_v2",))
    assert BSG.gene_data_overlay("functions:role") == ((), None)
    assert BSG._outdir_selection_key({"gene_data": w2}) == "role"
    assert BSG.check_selection_gene_data(w2, "role", ("rasttk_local",), ("kmer_v2",)) == w2
    for args in (((), None), (("rasttk_local",), None)):
        with pytest.raises(SystemExit, match="selection read"):
            BSG.check_selection_gene_data(w2, "role", *args)
    with pytest.raises(SystemExit, match="selection read"):
        BSG.check_selection_gene_data("functions:role", "role", ("rasttk_local",))
    ns = argparse.Namespace(selection_key="role", content_sources="bvbrc+rasttk_local",
                            content_rasttk_steps="kmer_v2")
    assert BSG.selection_overlay(ns) == (("rasttk_local",), ("kmer_v2",))
    ns.selection_key = "pgfam"
    assert BSG.selection_overlay(ns) == ((), None)
    p0 = BSG.selection_provider("role", function_dirs=dirs_of(rw), function_index=rw["index"])
    with pytest.raises(SystemExit, match="declares"):
        BSG.check_provider_overlay(p0, argparse.Namespace(
            selection_key="role", content_sources="bvbrc+rasttk_local"))


# =========================================================================== upload
def test_the_uploader_gate_passes_the_build_and_reads_its_sources(rw, monkeypatch, tmp_path):
    out = tmp_path / "up"
    man = run(rw, out, monkeypatch, sources="bvbrc+rasttk_local")
    assert UP.require_declared_sources(man["_meta"], str(out)) == BOTH
    res = UP.require_own_patric_ids(str(out), man, workers=1, log=lambda *_: None)
    assert res["relatives"]["asv_n2"] == {"6.1": "rasttk_local"}
    e = man["asv_n2"]["content"]
    assert UP.genome_sources(man["_meta"]["content"], e) == BOTH
    txt = UP.function_annotation_text(man["_meta"]["content"], e)
    assert "RASTtk (local)" in txt and "1 of 4" not in txt and "2 of them kmer_v1" in txt
    u = man["asv_d6"]["content"]
    assert UP.union_genome_ontology_event("abc", UP.rasttk_reps_of(u))[0].count("6.1") == 1
    assert UP.FUNCTIONS_RASTTK_LOCAL in UP.string_functions_text(man["_meta"]["content"], u)
    assert UP.FUNCTIONS_RASTTK_LOCAL not in UP.string_functions_text(       # P.FUNCTIONS_BVBRC
        man["_meta"]["content"], {**u, "rasttk_local_reps": []})            # says 'RASTtk' too
    assert UP.WEAK_WARNING == F.WEAK_FUNCTION_WARNING
    assert "--content-sources bvbrc+rasttk_local" in UP.string_builder_options(
        man["_meta"]["content"], "functions:role")
    assert "--content-rasttk-steps" not in UP.string_builder_options(man["_meta"]["content"], "x")
    stamp = CV.rule_id("q", key="role", sources=BOTH, rasttk_steps=("kmer_v2",))
    assert "--content-rasttk-steps kmer_v2" in UP.string_builder_options(stamp, "x")
    assert UP.selection_key_text("functions:role+overlay=rasttk_local").startswith(
        " on functions:role gene sets (RASTtk (local)")


def _tamper(out, asv, fn):
    p = os.path.join(str(out), f"{asv}.json")
    g = TV.jl(p)
    fn(g)
    with open(p, "w") as fh:
        json.dump(g, fh)


def _set_warnings(asv, which, colls=("features", "cdss")):
    """A _tamper function: the kmer_v1 warning exactly on the entries `which(entry)` picks."""
    def fn(g):
        for coll in colls:
            for f in g.get(coll) or ():
                f["warnings"] = [UP.WEAK_WARNING] if which(f) else []
    return fn


GATE_CASES = {
    "bvbrc_gene_of_rtl_rep": r"another genome's id fig\|2\.1\.",
    "warning_dropped": "0 features carry the kmer_v1 warning, the manifest counts 2",
    "warning_moved_to_bvbrc": "the kmer_v1 warning on an entry with no RASTtk",
    "warning_on_a_cds_only": "the kmer_v1 warning only on the CDS of feature",
    "union_warning_dropped": r"0 features carry the kmer_v1 warning, the manifest counts 1 \(union",
    "union_warning_added": r"3 features carry the kmer_v1 warning, the manifest counts 1 \(union",
    "union_count_absent": "no usable n_values_kmer_v1",
    "rep_not_listed": "'rasttk_local_reps' \\['2.1'\\] differs from the manifest entry's",
    "counts": r"features carry a RASTtk \(local\) gene id of a relative \+ a reference",
    "prov": r"no list of references read as RASTtk \(local\) records",
}


@pytest.mark.parametrize("what", sorted(GATE_CASES))
def test_the_uploader_gate_refuses_what_does_not_add_up(rw, monkeypatch, tmp_path, what):
    out = tmp_path / what
    man = run(rw, out, monkeypatch, sources="bvbrc+rasttk_local")
    is_rtl = lambda f: bool(alias(f, "RASTtk_local_id"))                  # noqa: E731
    if what == "bvbrc_gene_of_rtl_rep":
        _tamper(out, "asv_n2", lambda g: g["features"][0]["aliases"].append(
            ["PATRIC_id", "fig|2.1.peg.1"]))
    elif what == "warning_dropped":
        _tamper(out, "asv_n2", _set_warnings("asv_n2", lambda f: False))
    elif what == "warning_moved_to_bvbrc":       # as many warnings, on BV-BRC-named features
        _tamper(out, "asv_n2", _set_warnings("asv_n2", lambda f: not is_rtl(f)
                                             and f["functions"][0] in ("Beta", "Alpha (EC 1.1.1.1)")))
    elif what == "warning_on_a_cds_only":
        def cds_only(g):
            for f in g["cdss"]:
                f["warnings"] = [UP.WEAK_WARNING]
        _tamper(out, "asv_n2", cds_only)
    elif what == "union_warning_dropped":
        _tamper(out, "asv_d6", _set_warnings("asv_d6", lambda f: False))
    elif what == "union_warning_added":
        _tamper(out, "asv_d6", _set_warnings("asv_d6", lambda f: True))
    elif what == "union_count_absent":
        del man["asv_d6"]["content"]["n_values_kmer_v1"]
    elif what == "rep_not_listed":
        man["asv_n2"]["content"]["rasttk_local_reps"] = []
    elif what == "counts":
        man["asv_n2"]["content"]["n_values_from_rasttk_local_reps"] = 0
    elif what == "prov":
        p = os.path.join(str(out), "provenance", "asv_n2.json")
        prov = TV.jl(p)
        del prov["rasttk_local_reps"]
        with open(p, "w") as fh:
            json.dump(prov, fh)
    with pytest.raises(SystemExit, match="REFUSED") as ei:
        UP.require_own_patric_ids(str(out), man, workers=1, log=lambda *_: None)
    import re
    assert re.search(GATE_CASES[what], ei.value.code), ei.value.code


def test_a_bvbrc_build_refuses_a_rasttk_gene(rw, monkeypatch, tmp_path):
    out = tmp_path / "plain"
    man = run(rw, out, monkeypatch, sources="bvbrc")
    _tamper(out, "asv_n2", lambda g: g["features"][0]["aliases"].append(
        ["RASTtk_local_id", "2.1.peg.1"]))
    with pytest.raises(SystemExit, match="REFUSED"):
        UP.require_own_patric_ids(str(out), man, workers=1, log=lambda *_: None)


# =========================================================================== the step a name comes from
# 2.1 names Kappa by kmer_v1 on gene 2 and by kmer_v2 on genes 6 and 10 (as text, 'peg.10' sorts
# before 'peg.2' and 'peg.6'); 6.1 names Eta by kmer_v1 on gene 3 and by kmer_v2 on gene 4
MIX = {"2.1": {1: (AB, "kmer_v2"), 2: ("Kappa", "kmer_v1"), 3: None, 4: "noseq",
               5: (TV.GD, "kmer_v2"), 6: ("Kappa", "kmer_v2"), 10: ("Kappa", "kmer_v2")},
       "6.1": {1: ("Alpha", "kmer_v2"), 2: ("Kappa", "kmer_v2"), 3: (TV.ETA, "kmer_v1"),
               4: (TV.ETA, "kmer_v2")}}


@pytest.fixture
def mw(tmp_path):
    return make_rtl_world(tmp_path, name="mw", table=MIX)


def test_the_named_genes_come_in_gene_order_from_disk(mw):
    st = F.FunctionStore(dirs_of(mw), mw["index"], log=None, accept=BOTH)
    rec = st.record("2.1")
    assert list(rec["genes"])[:3] == ["2.1.peg.1", "2.1.peg.10", "2.1.peg.2"]   # the file: as text
    assert [g for g, _f, _s in F.rasttk_local_named(rec)] == \
        ["2.1.peg.1", "2.1.peg.2", "2.1.peg.5", "2.1.peg.6", "2.1.peg.10"]
    assert rec["fn"]["Kappa"]["fid"] == "2.1.peg.6"            # the first gene of the strongest step


def test_a_function_kmer_v2_also_names_comes_from_kmer_v2(mw, tmp_path):
    """Rep and relative alike: a function the stronger step names anywhere in the genome comes
    from that step's first gene (the record's fid, FunctionStore.source's), with no warning; only
    a function named by kmer_v1 alone would carry it."""
    st = F.FunctionStore(dirs_of(mw), mw["index"], log=None, accept=BOTH)
    d = CV.rasttk_rep_dict(TV.src("2.1", TV.FEATS["2.1"]), st)
    first = {}
    for f in d["features"]:
        first.setdefault(f["functions"][0], (alias(f, "RASTtk_local_id"), f["function_stage"]))
    assert first["Kappa"] == (["2.1.peg.6"], "kmer_v2")
    assert st.source("2.1", "Kappa", "string").fid == "2.1.peg.6"
    eta = CV.value_keys(TV.ETA, "role")[0]
    assert (st.source("6.1", eta, "role").fid, st.source("6.1", eta, "role").step) == \
        ("6.1.peg.4", "kmer_v2")
    ctx, _m = ctx_for(mw, BOTH)
    e = TV.build_one(mw, str(tmp_path / "o"), "asv_n2", ctx)
    assert e["content"]["n_values_kmer_v1"] == 0
    g = by_fn(genome(tmp_path / "o", "asv_n2"))
    assert alias(g["Kappa"], "RASTtk_local_id") == ["2.1.peg.6"] and g["Kappa"]["warnings"] == []
    assert alias(g[TV.ETA], "RASTtk_local_id") == ["6.1.peg.4"] and g[TV.ETA]["warnings"] == []
    u = TV.build_one(mw, str(tmp_path / "u"), "asv_d6", ctx)          # the union genome of 6.1
    assert not u["content"]["applied"] and u["content"]["n_values_kmer_v1"] == 0
    gu = by_fn(genome(tmp_path / "u", "asv_d6"))
    assert alias(gu[TV.ETA], "RASTtk_local_id") == ["6.1.peg.4"] and gu[TV.ETA]["warnings"] == []


def test_a_role_the_stronger_step_names_in_any_string_is_not_weak(tmp_path):
    """Keyed on roles, a role carried by a kmer_v2 string (several functions) and by a kmer_v1
    string (that role alone) comes from the kmer_v2 string, as a rep and as a relative."""
    table = {"2.1": RTL["2.1"],
             "6.1": {1: ("Alpha", "kmer_v2"), 2: ("Kappa", "kmer_v2"), 3: (TV.ETA, "kmer_v1"),
                     4: (f"Zeta / {TV.ETA}", "kmer_v2")}}
    w = make_rtl_world(tmp_path, name="rl", table=table)
    st = F.FunctionStore(dirs_of(w), w["index"], log=None, accept=BOTH)
    eta = CV.value_keys(TV.ETA, "role")[0]
    src = st.source("6.1", eta, "role")
    assert (src.fid, src.step, src.function) == ("6.1.peg.4", "kmer_v2", f"Zeta / {TV.ETA}")
    d = CV.rasttk_rep_dict(TV.src("6.1", TV.FEATS["6.1"]), st)
    carriers = [f for f in d["features"] if eta in CV.value_keys(f["functions"][0], "role")]
    assert carriers[0]["function_stage"] == "kmer_v2"


def test_a_record_replaced_during_the_run_is_not_read(rw):
    st = F.FunctionStore(dirs_of(rw), rw["index"], log=None, accept=BOTH)
    st.ensure(["2.1", "6.1"])
    loaded = TV.src("2.1", TV.FEATS["2.1"])
    CV.rasttk_rep_dict(loaded, st, steps=("kmer_v2", "kmer_v1"))
    with pytest.raises(ValueError, match="votes"):                   # not the steps it votes
        CV.rasttk_rep_dict(loaded, st, steps=("kmer_v2",))
    F.write_rasttk_local_record(rtl_record("2.1", RTL["2.1"], vote_steps=("kmer_v2",)),
                                rw["overlay"], overwrite=True)
    with pytest.raises(F.FunctionStoreError, match="changed on disk"):
        CV.rasttk_rep_dict(loaded, st)


def test_a_rasttk_store_needs_a_bvbrc_directory(rw):
    with pytest.raises(ValueError, match="no BV-BRC record directory"):
        F.FunctionStore([rw["overlay"]], rw["index"], log=None, accept=BOTH)
    with pytest.raises((ValueError, SystemExit), match="no BV-BRC record directory"):
        BSG.prepare_content(rw["audit"], str(rw["tmp"]), mode="vote", key="role", log=None,
                            function_dirs=[rw["overlay"]], function_index=rw["index"],
                            sources=BOTH)
    with pytest.raises(SystemExit, match="no BV-BRC record directory"):
        BSG.content_preflight("vote", None, log=None, key="role", function_dirs=[rw["overlay"]],
                              function_index=rw["index"], sources=BOTH, pricing="q")


def test_a_genome_of_rasttk_names_only_does_not_claim_bvbrc(rw, monkeypatch, tmp_path):
    """asv_d6 keeps the union genome of its one reference, 6.1, read as its RASTtk (local)
    record: its texts and stamp name that annotation only."""
    out = tmp_path / "t"
    man = run(rw, out, monkeypatch, sources="bvbrc+rasttk_local")
    c, m = man["_meta"]["content"], man["asv_d6"]
    assert m["genomes"] == ["6.1"] and m["content"]["rasttk_local_reps"] == ["6.1"]
    assert UP.genome_sources(c, m["content"], m["genomes"]) == ("rasttk_local",)
    assert UP.genome_sources(c, m["content"]) == BOTH                  # without its references
    txt = UP.string_functions_text(c, m["content"], m["genomes"])
    assert txt.startswith("RASTtk (local) names only") and UP.P.FUNCTIONS_BVBRC not in txt
    assert UP.function_annotation_text(c, m["content"], m["genomes"]).startswith(
        "RASTtk (local) only (union genome")
    pm = UP.pricing_meta(man["_meta"])
    p = UP.ws_provenance("asv_d6", {"selected": []}, {}, "c", "h", "s", str(out), pfunc_meta=pm,
                         content=c, entry_content=m["content"], genomes=m["genomes"])[0]
    assert p["method_params"][0]["function_annotation"] == GS.annotation_stamp(("rasttk_local",))
    meta = UP.ws_meta("asv_d6", {"selected": []}, m, "c", None, pfunc_meta=pm, content=c)
    assert meta["function_annotation"].startswith("RASTtk (local) only")
    # asv_n2 has a BV-BRC reference too: both
    n2 = man["asv_n2"]
    assert UP.genome_sources(c, n2["content"], n2["genomes"]) == BOTH
