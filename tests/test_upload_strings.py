"""Offline tests for uploading a FUNCTION-STRING build (consensus vote on --content-key role /
string): upload_kbase_genomes.py's two gates and its texts must follow what the manifest declares
(annotation sources, content key, pricing), accept a gene of every genome the build lists as a
source, and refuse everything else; a union or PGFam-vote build must behave as before. The builds
are made here by the real builder from the synthetic worlds of test_consensus_vote_strings.py; no
test touches the network, reads a token or a real store. Also the check on who writes the 'BV-BRC
PATRIC only' manifest stamp. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_upload_strings.py
"""
import ast
import copy
import inspect
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import build_synthetic_genomes as BSG  # noqa: E402
import consensus_vote as CV  # noqa: E402
import function_strings as F  # noqa: E402
import genome_source as GS  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402  the synthetic worlds
import test_integration_strings as TI  # noqa: E402  the function-namespace catalogue
import test_kbase_new_version as TK  # noqa: E402  the in-memory workspace
import upload_kbase_genomes as U  # noqa: E402

for _m in (BSG, CV, F, GS, P, U):
    assert os.path.dirname(os.path.abspath(_m.__file__)) == ROOT

BOTH = ("bvbrc", "seed")
SEED_IDS = ("7.1", "SF2.bin.27")         # a BV-BRC genome annotated again, and one of ours


# --------------------------------------------------------------------------- builds
def seed_record(gid, functions):
    """An fv1-seed record whose gene ids follow genome_source's convention ('<gid>.peg.N')."""
    genes = [{"id": f"{gid}.peg.{i}", "function": fn, "protein": "M" + "AC" * (8 + i)}
             for i, fn in enumerate(functions, 1)]
    return F.seed_record(gid, genes, organism_name="Seedus relativus", genetic_code=11,
                         stages=TI.SEED_STAGES, server_url=TI.SEED_URL,
                         annotated_at="2026-12-22 13:00:00 CST", snapshot="2026-12-22")


def seed_world(tmp_path, gid="7.1"):
    """asv_n2 has three BV-BRC relatives and one SEED-annotated one (`gid`). 'Omega' is carried by
    3.1 and by `gid` and wins the vote only when `gid` may vote (2 of 4); its feature then comes
    from the SEED record, the first of the equal weights. 'Theta' does not win."""
    feats = {"1.1": [(TV.AB, 1), ("Zeta", None)], "2.1": [(TV.AB, 1), ("Beta", 3)],
             "3.1": [(TV.AB, 1), ("Omega", None)]}
    decs = [TV.dec(1, "1.1", 0.99, "Sp one"), TV.dec(2, "2.1", 0.99, "Sp two"),
            TV.dec(3, gid, 0.99, "Sp seven"), TV.dec(4, "3.1", 0.99, "Sp three")]
    audit = {"asv_n2": TV.record([TV.sel("1.1", 0.99, "Sp one", 1),
                                  TV.sel("2.1", 0.99, "Sp two", 2)], decs)}
    w = TV.make_world(tmp_path, feats=feats, audit=audit, name="seed_world")
    F.write_record(seed_record(gid, ["Omega", "Theta (EC 3.3.3.3)"]), w["records"])
    return w


@pytest.fixture
def bvbrc_build(tmp_path, monkeypatch):
    """A role-keyed build on BV-BRC records: asv_n2 takes two functions from relative 6.1, asv_d6
    keeps the union genome (no usable neighbour)."""
    w = TV.make_world(tmp_path)
    out = w["tmp"] / "out"
    TV.run_cli(w, out, monkeypatch, key="role")
    return out


def make_seed_build(tmp_path, monkeypatch, gid="7.1", extra=()):
    w = seed_world(tmp_path, gid)
    out = w["tmp"] / "out"
    if "e3" in extra:
        extra = [*extra, "--content-catalogue",
                 TI.fn_catalogue(w, {g: [int(g[0]), "Gen", "Fam", "Ord"] for g in ("1.1", "2.1", "3.1")})]
    TV.run_cli(w, out, monkeypatch, key="role",
               extra=["--content-sources", "bvbrc+seed", *extra])
    return out


def load(out):
    return TV.jl(out / "synthetic_genome_manifest.json")


def quiet(*_a):
    return None


def gate(out, man=None):
    """Both gates, as main() calls them."""
    man = man or load(out)
    U.require_declared_sources(man["_meta"], str(out))
    return U.require_own_patric_ids(str(out), man, workers=1, log=quiet)


def refusal(out, man=None):
    with pytest.raises(SystemExit) as ei:
        gate(out, man)
    msg = ei.value.code
    assert isinstance(msg, str) and msg.startswith("[upload] REFUSED")       # exit status 1
    assert "Nothing was uploaded" in msg
    return msg


def edit(path, change):
    doc = TV.jl(path)
    change(doc)
    with open(path, "w") as fh:
        json.dump(doc, fh)


def set_id(out, asv, function, alias):
    """Give the feature (and its CDS) that holds `function` one gene-id alias, `alias`."""
    def change(g):
        n = 0
        for coll in ("features", "cdss"):
            for f in g[coll]:
                if f["functions"] == [function]:
                    f["aliases"] = [a for a in f["aliases"] if a[0] not in GS.GENE_ID_ALIASES] + [alias]
                    n += 1
        assert n == 2, (function, n)
    edit(out / f"{asv}.json", change)


# =========================================================================== genome_source
def test_a_numeric_genome_annotated_again_keeps_its_id_and_loses_the_fig():
    assert GS.feature_prefix("562.1", "seed") == "562.1." and GS.feature_prefix("562.1", "bvbrc") == "fig|562.1."
    assert GS.is_own_feature_id("562.1.peg.3", "562.1", "seed")
    assert not GS.is_own_feature_id("fig|562.1.peg.3", "562.1", "seed")
    assert not GS.is_own_feature_id("562.1.peg.3", "562.1", "bvbrc")
    with pytest.raises(GS.GenomeSourceError):          # NAMING one of ours that way stays refused
        GS.check_id("562.1", "seed")


def test_an_id_with_dots_does_not_own_the_genes_of_a_longer_one():
    assert GS.is_own_feature_id("SF2.bin.27.peg.1", "SF2.bin.27", "seed")
    assert not GS.is_own_feature_id("SF2.bin.27.peg.1", "SF2.bin", "seed")
    assert not GS.is_own_feature_id("SF2.bin.2.peg", "SF2.bin.2", "seed")


def test_stamps_read_back_as_the_sources_they_name():
    for src in (("bvbrc",), ("seed",), BOTH):
        assert GS.sources_of_stamp(GS.annotation_stamp(src)) == src
    for other in (None, "", "BV-BRC genome_feature CDS (mixed)", GS.annotation_stamp(BOTH) + "."):
        assert GS.sources_of_stamp(other) is None


@pytest.mark.parametrize("fid", [
    "fig|562.1.peg.3", "fig|562.1.rna.3", "fig|562.1.", "fig|562.1", "fig|562.peg.3", "fig|a.1.peg.3", "fig|",
    "562.1.peg.3", "SF2.bin.27.peg.1", "SF2.bin.27.peg", "SF2 bin.peg.1", "peg.1", "Omega", "", None, 3])
def test_the_owner_of_a_gene_id_is_the_genome_that_owns_it(fid):
    """gene_owner is is_own_feature_id asked without a candidate: the two may never disagree."""
    for source, gids in (("bvbrc", ("562.1", "562.10", "56.1")),
                         ("seed", ("562.1", "SF2.bin.27", "SF2.bin", "peg"))):
        own = GS.gene_owner(fid, source)
        assert [g for g in gids if GS.is_own_feature_id(fid, g, source)] == [g for g in gids if g == own]
        assert own is None or GS.is_own_feature_id(fid, own, source)


def test_gene_ids_reads_every_gene_alias_and_no_family():
    assert set(GS.GENE_ID_ALIASES) >= {GS.alias_key(s) for s in GS.SOURCES}
    assert all(GS.GENE_ID_ALIASES[GS.alias_key(s)] == s for s in GS.SOURCES)
    f = {"aliases": [["PATRIC_id", "fig|1.1.peg.1"], ["PGFAM", "PGF_1"], ["SEED_id", "x.peg.1"],
                     ["feature_id", ""]]}
    assert GS.gene_ids(f) == [("bvbrc", "fig|1.1.peg.1"), ("seed", "x.peg.1"), ("seed", "")]
    assert GS.gene_ids({}) == []


def test_the_alias_the_builder_writes_is_one_the_gate_reads():
    """consensus_vote.store_feature names a SEED gene under an alias of its own choice; the gate
    can only see a source under a name GENE_ID_ALIASES knows."""
    base = dict(genome_id="7.1", function="X", n=1, fid_pg=None, pgfam=None, pgfams=(),
                figfam=None, plfam=None, gene=None)
    for origin, fid in (("bvbrc", "fig|7.1.peg.1"), ("seed", "7.1.peg.1")):
        ft = CV.store_feature(F.SourceFeature(origin=origin, fid=fid, **base))
        assert GS.gene_ids(ft) == [(origin, fid)]


# =========================================================================== the gate: BV-BRC only
def test_a_role_build_passes_with_its_relatives_genes(bvbrc_build):
    """The case the gate refused: asv_n2's voted functions that no reference carries hold the ids
    of relative 6.1, which the provenance lists under 'source_relatives'."""
    man = load(bvbrc_build)
    g = TV.jl(bvbrc_build / "asv_n2.json")
    prov = TV.jl(bvbrc_build / "provenance" / "asv_n2.json")
    assert prov["source_relatives"] == ["6.1"] and prov["donor_genomes"] == []
    assert U.patric_id_violations(g, prov["genomes"])["foreign"] == {"fig|6.1.": 4}    # 2 features + CDSs
    res = gate(bvbrc_build, man)
    assert res["n_genomes"] == 2
    assert res["relatives"] == {"asv_n2": {"6.1": "bvbrc"}}          # none for the union genome


@pytest.mark.parametrize("key", ["role", "string"])
def test_serial_and_pooled_gates_agree(tmp_path, monkeypatch, key):
    w = TV.make_world(tmp_path)
    out = w["tmp"] / "out"
    man = TV.run_cli(w, out, monkeypatch, key=key)
    for i in range(8):                            # enough genomes for the pool (4 x workers)
        for sub in ("", "provenance/"):
            (out / f"{sub}c{i}.json").write_bytes((out / f"{sub}asv_n2.json").read_bytes())
        man[f"c{i}"] = copy.deepcopy(man["asv_n2"])
    one = U.require_own_patric_ids(str(out), man, workers=1, log=quiet, return_digests=True)
    two = U.require_own_patric_ids(str(out), man, workers=2, log=quiet, return_digests=True)
    built = {a for a, e in man.items() if e.get("status") == "built"}
    assert one == two and one["n_genomes"] == len(built) == 10 and set(one["digests"]) == built


@pytest.mark.parametrize("alias, want", [
    (["PATRIC_id", "fig|99.1.peg.1"], "another genome's id fig|99.1. x2"),
    (["PATRIC_id", "fig|6.10.peg.1"], "another genome's id fig|6.10. x2"),
    (["PATRIC_id", "fig|3.1.peg.1"], "another genome's id fig|3.1. x2"),       # voted, sourced nothing
    (["PATRIC_id", "fig|6.1."], "another genome's id fig|6.1. x2"),            # a prefix, no gene
    (["PATRIC_id", ""], "empty id x2"),
    (["PGFAM", "PGF_1"], "no gene id x2"),
    (["feature_id", "6.1.peg.1"], "a gene id of an annotation the build does not declare seed x2"),
    (["SEED_id", "6.1.peg.1"], "a gene id of an annotation the build does not declare seed x2"),
])
def test_every_other_id_refuses_a_bvbrc_only_role_build(bvbrc_build, alias, want):
    set_id(bvbrc_build, "asv_n2", TV.ETA, alias)                    # a function 6.1 sourced
    msg = refusal(bvbrc_build)
    assert "1 of 2 built genomes" in msg and "asv_n2: 2 of 12 features/CDSs" in msg and want in msg


def test_a_union_genome_of_a_role_build_owns_nothing_of_a_relative(bvbrc_build):
    """asv_d6 kept the union genome: a relative listed in its provenance does not open the gate."""
    edit(bvbrc_build / "provenance" / "asv_d6.json", lambda p: p.update(source_relatives=["4.1"]))
    set_id(bvbrc_build, "asv_d6", "Alpha", ["PATRIC_id", "fig|4.1.peg.1"])
    assert "asv_d6: 2 of" in refusal(bvbrc_build)


@pytest.mark.parametrize("change, want", [
    (lambda p: p.pop("source_relatives"), "no source-relative list"),
    (lambda p: p.update(source_relatives="6.1"), "no source-relative list"),
    (lambda p: p.update(donor_genomes=["3.1"]), "has no donors"),
    (lambda p: p.update(source_relatives=["6.1", "3.1"]), "the manifest counts {'bvbrc': 1}"),
    (lambda p: p.update(source_relatives=["6.1", "bin.27"]), "bin.27 is not a BV-BRC genome id"),
    (lambda p: p.update(genomes=["1.1"]), "differs from the manifest entry's"),
])
def test_a_source_list_that_does_not_hold_together_is_refused(bvbrc_build, change, want):
    edit(bvbrc_build / "provenance" / "asv_n2.json", change)
    msg = refusal(bvbrc_build)
    assert "asv_n2: cannot be checked:" in msg and want in msg


def test_a_manifest_entry_without_source_counts_is_refused(bvbrc_build):
    man = load(bvbrc_build)
    man["asv_n2"]["content"].pop("source_relatives_by_source")
    assert "does not count its source relatives" in refusal(bvbrc_build, man)


OTHER_KEY = CV.rule_id("q", key="string")
OTHER_SOURCES = CV.rule_id("q", key="role", sources=BOTH)
OTHER_PRICING = CV.rule_id("E3[role]", key="role")


@pytest.mark.parametrize("asv, change, want", [
    ("asv_n2", lambda e: e.pop("content"), "does not say whether the vote made this genome"),
    ("asv_n2", lambda e: e["content"].pop("applied"), "does not say whether the vote made this genome"),
    ("asv_n2", lambda e: e["content"].update(applied=False), "does not say whether the vote made this genome"),
    ("asv_n2", lambda e: e["content"].update(rule_id=OTHER_KEY), "was made by 'VOTE|"),
    ("asv_n2", lambda e: e["content"].update(rule_id=OTHER_SOURCES), "sources=bvbrc+seed"),
    ("asv_n2", lambda e: e["content"].update(rule_id=OTHER_PRICING), "p=E3[role](n>=1)"),
    ("asv_d6", lambda e: e["content"].update(rule_id=OTHER_KEY), "not by this build's vote"),
    ("asv_n2", lambda e: e["content"].pop("n_kept_by_source"), "no usable n_kept_by_source"),
    ("asv_n2", lambda e: e["content"].update(n_functions=None), "no usable n_functions"),
    ("asv_n2", lambda e: e["content"].update(n_functions=99), "the manifest counts 99 functions"),
])
def test_an_entry_of_another_vote_or_without_its_counts_is_refused(bvbrc_build, asv, change, want):
    """The texts are written from the entry, so the gate reads it before anything is uploaded: a
    missing count used to fail in the middle of the upload, and another vote's entry not at all."""
    man = load(bvbrc_build)
    change(man[asv])
    msg = refusal(bvbrc_build, man)
    assert f"{asv}: cannot be checked:" in msg and want in msg


def test_a_listed_relative_that_gave_no_gene_is_refused(bvbrc_build):
    """The counts agree with the list, and no feature backs it."""
    man = load(bvbrc_build)
    man["asv_n2"]["content"]["source_relatives_by_source"] = {"bvbrc": 2}
    edit(bvbrc_build / "provenance" / "asv_n2.json", lambda p: p.update(source_relatives=["6.1", "3.1"]))
    assert "no feature holds a gene of its listed source relative(s) 3.1" in refusal(bvbrc_build, man)


# =========================================================================== the gate: SEED relatives
@pytest.mark.parametrize("gid", SEED_IDS)
def test_a_mixed_build_passes_and_names_its_seed_relative(tmp_path, monkeypatch, gid):
    out = make_seed_build(tmp_path, monkeypatch, gid)
    res = gate(out)
    assert res["relatives"]["asv_n2"][gid] == "seed"
    assert set(res["relatives"]["asv_n2"].values()) <= set(BOTH)
    log = []
    U.require_own_patric_ids(str(out), load(out), workers=1, log=log.append)
    assert "declared sources bvbrc+seed; 1 features of 1 genomes carry a SEED gene id" in log[0]


def test_seed_genes_are_refused_unless_every_stamp_declares_them(tmp_path, monkeypatch):
    """The same genomes under stamps that say BV-BRC only: the feature gate refuses the SEED gene.
    One stamp alone cannot open or close the gate: the three must agree, and so must the entry."""
    out = make_seed_build(tmp_path, monkeypatch)
    man = load(out)
    meta = man["_meta"]
    bvbrc = {"annotation": P.ANNOTATION_STAMP, "content": meta["content"].replace("|sources=bvbrc+seed", ""),
             "content_meta": {**meta["content_meta"], "annotation_sources": {"accepted": ["bvbrc"]}}}
    entry = copy.deepcopy(man["asv_n2"])
    entry["content"]["rule_id"] = bvbrc["content"]
    assert "does not declare seed x2" in refusal(out, {"_meta": {**meta, **bvbrc}, "asv_n2": entry})
    assert "not by this build's vote" in refusal(out, {**man, "_meta": {**meta, **bvbrc}})
    for k in bvbrc:                                    # one stamp changed, two left
        assert "its stamps disagree" in refusal(out, {**man, "_meta": {**meta, k: bvbrc[k]}})
        assert "its stamps disagree" in refusal(
            out, {**man, "_meta": {**meta, **{j: v for j, v in bvbrc.items() if j != k}}})
    gone = {k: v for k, v in meta["content_meta"].items() if k != "annotation_sources"}
    assert "lists None" in refusal(out, {**man, "_meta": {**meta, "content_meta": gone}})


@pytest.mark.parametrize("alias, want", [
    (["feature_id", "8.1.peg.1"], "another genome's id 8.1. x2"),             # an unlisted genome
    (["feature_id", "1.1.peg.1"], "another genome's id 1.1. x2"),             # a reference's SEED gene
    (["feature_id", "fig|7.1.peg.1"], "another genome's id fig|7.1. x2"),     # a fig id posing as SEED's
    (["feature_id", "Omega"], "another genome's id 'Omega' x2"),
    (["PATRIC_id", "7.1.peg.1"], "another genome's id '7.1.peg.1' x2"),       # and the reverse
    (["PATRIC_id", "fig|7.1.peg.1"], "the manifest counts"),                  # 7.1's OTHER annotation
])
def test_every_other_id_refuses_a_mixed_build(tmp_path, monkeypatch, alias, want):
    out = make_seed_build(tmp_path, monkeypatch)
    set_id(out, "asv_n2", "Omega", alias)
    assert want in refusal(out)


def test_a_seed_gene_hidden_on_a_reference_s_feature_is_counted(tmp_path, monkeypatch):
    out = make_seed_build(tmp_path, monkeypatch)
    set_id(out, "asv_n2", "Beta", ["feature_id", "7.1.peg.2"])       # a listed relative's gene
    assert "2 features carry a SEED gene id, the manifest counts 1" in refusal(out)


def test_genes_of_both_annotations_of_one_relative_are_refused(tmp_path, monkeypatch):
    """A vote reads one record per relative, so 7.1 cannot have given a SEED and a BV-BRC gene."""
    out = make_seed_build(tmp_path, monkeypatch)
    set_id(out, "asv_n2", "Beta", ["PATRIC_id", "fig|7.1.peg.2"])
    assert "it holds BV-BRC and SEED genes of the same relative(s) 7.1" in refusal(out)


# =========================================================================== stamps of other builds
@pytest.mark.parametrize("content", [None, CV.RULE_ID, CV.rule_id("kn")], ids=["union", "vote", "vote_kn"])
def test_only_a_function_string_build_may_declare_seed(content):
    meta = {"annotation": P.ANNOTATION_STAMP, "content": content}
    assert U.require_declared_sources(meta, "/g") == ("bvbrc",)
    with pytest.raises(SystemExit, match="its stamps disagree.*only a function-string vote"):
        U.require_declared_sources({**meta, "annotation": GS.annotation_stamp(BOTH)}, "/g")
    for other in (None, "BV-BRC genome_feature CDS (mixed)"):
        with pytest.raises(SystemExit, match="is not a BV-BRC PATRIC-only build"):
            U.require_declared_sources({**meta, "annotation": other}, "/g")


def test_an_unreadable_content_stamp_is_refused():
    with pytest.raises(SystemExit, match="names 0 content keys"):
        U.require_declared_sources({"annotation": P.ANNOTATION_STAMP, "content": "VOTE|K=100|p=q(n>=1)"}, "/g")


def test_a_pgfam_vote_build_does_not_read_source_relatives(tmp_path):
    """The donors' rule is untouched: 'source_relatives' in a PGFam build's provenance gives no
    genome access, and its result has no 'relatives'."""
    (tmp_path / "provenance").mkdir()
    man = {"_meta": {"annotation": P.ANNOTATION_STAMP, "content": CV.RULE_ID},
           "a": {"status": "built", "genomes": ["1.1"], "content": {"applied": True}}}
    prov = {"asv": "a", "genomes": ["1.1"], "donor_genomes": ["2.1"], "source_relatives": ["3.1"]}
    (tmp_path / "provenance" / "a.json").write_text(json.dumps(prov))
    feat = lambda pid: {"id": "f", "functions": ["x"], "aliases": [["PATRIC_id", pid]]}   # noqa: E731
    (tmp_path / "a.json").write_text(json.dumps({"features": [feat("fig|1.1.peg.1"), feat("fig|2.1.peg.1")]}))
    assert gate(tmp_path, man) == {"n_genomes": 1, "n_checked": 2}
    (tmp_path / "a.json").write_text(json.dumps({"features": [feat("fig|3.1.peg.1")]}))
    msg = refusal(tmp_path, man)
    assert "another genome's id fig|3.1. x1" in msg and "'genomes' + 'donor_genomes'" in msg


# =========================================================================== texts
COMMIT = "c" * 40


def objects(out, monkeypatch):
    """{asv: (genome object, ws metadata, provenance record)} as main() makes them."""
    monkeypatch.setattr(U, "now_kbase", lambda: "2026-01-01T00:00:00+0000")
    man = load(out)
    meta, rel = man["_meta"], gate(out, man)["relatives"]
    sel = TV.jl(meta["selection"])
    pm = U.pricing_meta(meta)
    done = {}
    for asv, m in man.items():
        if asv == "_meta" or m.get("status") != "built":
            continue
        kw = {"pfunc_meta": pm, "annotation": meta["annotation"], "content": meta["content"]}
        more = {"relatives": rel.get(asv), "gene_data": meta["gene_data"]}
        done[asv] = (
            U.to_kbase_genome(TV.jl(out / f"{asv}.json"), asv=asv, sel=sel[asv], man=m, commit=COMMIT, **kw),
            U.ws_meta(asv, sel[asv], m, COMMIT, 0.1, **kw, **more),
            U.ws_provenance(asv, sel[asv], {}, COMMIT, "h", "s", str(out), entry_content=m["content"],
                            donor_genomes=U._donor_genomes(str(out), asv, meta["content"], m), **kw, **more)[0])
    return done


def words(obj):
    """Every text the uploader wrote on one object, without the source genomes' own data."""
    g, meta, prov = obj
    return " ".join([g["notes"], json.dumps(g["ontology_events"]), json.dumps(meta), prov["method"],
                     prov["description"], json.dumps(prov["method_params"][0]["feature_probability"]),
                     json.dumps(prov["external_data"])])


def test_texts_of_a_bvbrc_role_build(bvbrc_build, monkeypatch):
    done = objects(bvbrc_build, monkeypatch)
    g, meta, prov = done["asv_n2"]
    text = words(done["asv_n2"])
    for wrong in ("PGFam vote", "PGFam set", "PGFam-less", "Donor genomes", "donor_genomes", "SEED",
                  "prFBA synthetic", "prFBA 16S"):
        assert wrong not in text, wrong
    assert g["notes"].startswith("PrGR synthetic genome for 16S ASV asv_n2 (")
    assert "identity-weighted vote on the single functions" in g["notes"]
    assert "as annotated by BV-BRC (PATRIC, RASTtk), q >= 0.5" in g["notes"]
    assert "Relatives that carry voted functions the references do not: 1 (1 BV-BRC)." in g["notes"]
    assert "Feature.probability = the consensus vote's q for its single function" in g["notes"]
    assert "split into its single functions" in g["notes"]
    assert g["ontology_events"][0]["method"].startswith("PrGR synthetic genome: consensus vote on the single")
    assert meta["probability_estimator"] == "the vote's q"
    assert meta["function_annotation"] == "BV-BRC PATRIC (RASTtk) only"
    assert meta["n_source_relatives"] == "1" and meta["source_relatives"] == "6.1"
    assert "seed_annotated_relatives" not in meta
    assert "--content vote --content-key role --content-pricing q (consensus_vote.py)" in prov["method"]
    mp = prov["method_params"][0]
    assert mp["gene_data"] == "bvbrc" and mp["content_key"] == "role" and mp["content_sources"] == ["bvbrc"]
    assert mp["source_relatives"] == [{"genome_id": "6.1", "annotation": "bvbrc"}]
    assert mp["function_annotation"] == P.ANNOTATION_STAMP
    assert mp["feature_probability"]["estimator"] == "q"
    assert "every feature keeps the consensus vote's q" in mp["feature_probability"]["gating_rule"]
    assert [(e["resource_name"], e["data_id"]) for e in prov["external_data"]] == \
        [("BV-BRC", "1.1"), ("BV-BRC", "2.1"), ("BV-BRC", "6.1")]


def test_texts_of_the_union_genome_of_a_role_build(bvbrc_build, monkeypatch):
    """asv_d6: the vote was not applied, so nothing may describe a vote's probability or relatives."""
    g, meta, prov = objects(bvbrc_build, monkeypatch)["asv_d6"]
    assert "consensus vote not applied: no usable neighbour" in g["notes"]
    assert f"Feature.probability = {P.KN_DESCRIPTION} (the union genome" in g["notes"]
    assert f"Functions: {P.FUNCTIONS_BVBRC}." in g["notes"]
    assert "union of the BV-BRC (PATRIC) annotation functions" in g["ontology_events"][0]["method"]
    assert meta["probability_estimator"].startswith("k/n (union genome")
    assert meta["gene_content"].startswith("union (vote not applied") and meta["n_source_relatives"] == "0"
    mp = prov["method_params"][0]
    assert mp["feature_probability"]["estimator_id"] == "k/n" and "not applied" in mp["feature_probability"]["gating_rule"]
    assert mp["source_relatives"] == [] and mp["gene_content_applied"].startswith("no: union genome")
    assert [e["data_id"] for e in prov["external_data"]] == ["6.1"]


@pytest.mark.parametrize("gid", SEED_IDS)
def test_texts_of_a_mixed_build_say_seed_everywhere(tmp_path, monkeypatch, gid):
    out = make_seed_build(tmp_path, monkeypatch, gid, extra=["--content-pricing", "e3"])
    g, meta, prov = objects(out, monkeypatch)["asv_n2"]
    assert "or the SEED server (GenomeAnnotation, protein route)" in g["notes"]
    assert "1 SEED-annotated)" in g["notes"] and "gave the proteins of the relatives annotated there" in g["notes"]
    assert "may also hold strings of an earlier annotation, or borrowed from a genome of its species" in g["notes"]
    assert "E3 estimate (E3|K=100|tau=0.02|family->order|alpha=2|role" in g["notes"]
    assert "other features keep the consensus vote's q" in g["notes"]
    assert "SEED server" in g["ontology_events"][0]["method"]
    assert meta["probability_estimator"] == "E3[role]" and meta["seed_annotated_relatives"] == gid
    assert meta["function_annotation"] == (
        "BV-BRC PATRIC (RASTtk) and SEED server; SEED-annotated voting neighbours: 1 of 4; "
        f"functions with a SEED gene id: 1 of {len(g['features'])}")
    assert "--content-key role --content-sources bvbrc+seed --content-pricing e3" in prov["method"]
    mp = prov["method_params"][0]
    assert mp["function_annotation"] == GS.annotation_stamp(BOTH) and mp["content_sources"] == list(BOTH)
    assert {"genome_id": gid, "annotation": "seed"} in mp["source_relatives"]
    assert mp["feature_probability"]["key"] == "role" and mp["feature_probability"]["estimator"] == "E3"
    seed = [e for e in prov["external_data"] if e["data_id"] == gid]
    assert [e["resource_name"] for e in seed] == ["SEED server"] and "data_url" not in seed[0]
    assert "imported RefSeq one" not in words((g, meta, prov))        # the text of an unstamped build


def test_a_genome_of_a_mixed_build_with_no_seed_neighbour_says_so():
    content = CV.rule_id("q", key="role", sources=BOTH)
    entry = {"applied": True, "n_kept_by_source": {"bvbrc": 3}, "source_relatives_by_source": {},
             "n_values_from_seed_relatives": 0, "n_functions": 5}
    assert U.function_annotation_text(content, entry).startswith("BV-BRC PATRIC (RASTtk) only (no SEED")
    assert "SEED" not in U.string_functions_text(content, entry)
    assert "SEED server" in U.string_functions_text(content)            # the build as a whole
    kw = {"pfunc_meta": U.pricing_meta({"content": content}), "annotation": GS.annotation_stamp(BOTH)}
    for e, want in ((entry, ("bvbrc",)), ({"applied": False, "reason": "r"}, ("bvbrc",)),
                    ({**entry, "n_kept_by_source": {"bvbrc": 3, "seed": 1}}, BOTH)):
        p = U.ws_provenance("a", {"selected": []}, {}, "c", "h", "s", "/g", content=content,
                            entry_content=e, **kw)[0]
        assert p["method_params"][0]["function_annotation"] == GS.annotation_stamp(want)
        assert ("SEED" in p["description"]) == (want == BOTH)


def test_a_whole_string_build_is_not_called_split():
    content = CV.rule_id("q", key="string")
    assert "whole function strings" in U.gene_content_text(content)
    assert "split" not in U.string_functions_text(content) + "".join(U.string_ontology_event(content, "c"))


def test_the_pricing_text_must_be_the_pricing_that_was_used(tmp_path, monkeypatch):
    out = make_seed_build(tmp_path, monkeypatch, extra=["--content-pricing", "e3"])
    meta = load(out)["_meta"]
    assert meta["pfunc"]["estimator"] == "kn"          # what the PGFam estimator did: nothing
    pm = U.pricing_meta(meta)
    assert pm["estimator_id"].endswith("|role") and pm["estimator_id"] in U.build_id(meta, "/g")
    for wrong in (meta["pfunc"], None, {**pm, "key": "string"}, P.estimator_metadata()):
        with pytest.raises(ValueError, match="the content stamp names the pricing 'E3\\[role\\]'"):
            U.string_probability_text(meta["content"], wrong)
    lost = {**meta, "content_meta": {k: v for k, v in meta["content_meta"].items() if k != "pricing_estimator"}}
    with pytest.raises(SystemExit, match="the content stamp names the pricing"):
        U.require_declared_sources(lost, str(out))


def test_pricing_meta_of_the_shipped_builds_is_the_manifest_stamp():
    pf = P.estimator_metadata(content=CV.RULE_ID)
    assert U.pricing_meta({"pfunc": pf, "content": CV.RULE_ID}) is pf
    assert U.pricing_meta({"pfunc": pf}) is pf
    assert U.pricing_meta({}) is None and U.pricing_meta(None) is None


def test_the_e3_that_did_not_run_on_a_genome_is_named(tmp_path):
    content = CV.rule_id("E3[role]", key="role")
    on, off = {"applied": True}, {"applied": False, "reason": "no estimate"}
    assert U.string_estimator_tag(content, on, on) == "E3[role]"
    assert U.string_estimator_tag(content, off, on) == "the vote's q (E3[role] not applied: no estimate)"
    assert U.string_estimator_tag(content, None, {"applied": False}).startswith("k/n (union genome")


def test_the_selection_s_gene_sets_come_from_the_manifest():
    s = {"selected": [{"genome_id": "1.1"}]}
    man = {"n_features": 1}
    old, new = U.ws_meta("a", s, man, "c", 0.1), U.ws_meta("a", s, man, "c", 0.1, gene_data="functions:role")
    assert old["selection"] == "exact-tie dedup union + P3 gene tie-break (select_references.DEFAULT_KNOBS)"
    assert "P3 gene tie-break on functions:role gene sets" in new["selection"]
    p = U.ws_provenance("a", s, {}, "c", "h", "s", "/g", gene_data="estimated")[0]
    assert p["method_params"][0]["gene_data"] == "estimated"
    assert U.ws_provenance("a", s, {}, "c", "h", "s", "/g")[0]["method_params"][0]["gene_data"] == "bvbrc"
    role = CV.rule_id("q", key="role")
    assert U.string_builder_options(role, "functions:role+hypothetical=split") == \
        "--content-key role --content-pricing q --selection-key role"


def test_genomeset_description_of_the_shipped_builds_is_unchanged():
    meta = {"n_asvs": 7, "abstain": 2, "annotation": P.ANNOTATION_STAMP, "gene_data": "bvbrc"}
    head = ("prFBA synthetic genomes for the codiffusion bioreactor 16S V4-V5 ASVs: 5 of 7 ASVs (2 abstained: "
            "no BV-BRC reference passed the selection gates). prFBA commit c; selection = exact-tie "
            "de-duplicated union + P3 gene tie-break; ")
    tail = f"functions = {P.FUNCTIONS_BVBRC}; see mapping_provenance.json / abstained_asvs.md in /g."
    assert U.genomeset_description(meta, 5, "c", "/g") == head + tail
    assert U.genomeset_description({**meta, "content": CV.RULE_ID}, 5, "c", "/g") == \
        f"{head}gene content = {U.VOTE_SOURCES_TEXT} [{CV.RULE_ID}]; {tail}"
    role = U.genomeset_description({**meta, "content": CV.rule_id("q", key="role"),
                                    "gene_data": "functions:role"}, 5, "c", "/g")
    assert role.startswith("PrGR synthetic genomes") and "on functions:role gene sets; gene content = " in role


# =========================================================================== main(), end to end
@pytest.mark.parametrize("extra", [["--new-version"], []], ids=["new_version", "default_mode"])
def test_main_uploads_a_mixed_build_to_a_workspace_in_memory(tmp_path, monkeypatch, extra):
    out = make_seed_build(tmp_path, monkeypatch, extra=["--content-pricing", "e3"])
    (out / "mapping_provenance.json").write_text(json.dumps(
        {"pipeline": {"git": {"commit": COMMIT, "clean": True}}}))
    fake = TK.FakeWS()
    tok = tmp_path / "token"
    tok.write_text("not a token")
    monkeypatch.setattr(U, "WS", lambda token, url=None: fake)
    monkeypatch.setattr(U, "TOKEN_FILE", str(tok))
    monkeypatch.setattr(sys, "argv", ["upload_kbase_genomes.py", "--genome-dir", str(out), "--ws-id", "7",
                                      "--gate-workers", "1", "--genomeset-name", "s", *extra])
    U.main()
    top = fake.latest("asv_n2")
    assert top["info"][10]["seed_annotated_relatives"] == "7.1"
    mp = top["provenance"][0]["method_params"][0]
    assert mp["gene_data"] == "bvbrc" and mp["feature_probability"]["key"] == "role"
    assert {"genome_id": "7.1", "annotation": "seed"} in mp["source_relatives"]
    assert top["data"]["notes"].startswith("PrGR synthetic genome")
    assert ("role|donors=none" in top["info"][10].get("build_id", "")) == bool(extra)
    assert "SEED server" in fake.latest("s")["data"]["description"]


def test_main_refuses_before_the_token_is_read(tmp_path, monkeypatch):
    out = make_seed_build(tmp_path, monkeypatch)
    set_id(out, "asv_n2", "Omega", ["feature_id", "8.1.peg.1"])
    monkeypatch.setattr(U, "TOKEN_FILE", str(tmp_path / "no_such_token"))
    monkeypatch.setattr(sys, "argv", ["upload_kbase_genomes.py", "--genome-dir", str(out), "--ws-id", "7"])
    with pytest.raises(SystemExit, match="another genome's id 8.1. x2"):
        U.main()
    assert not (out / "kbase_upload_log.json").exists()


# =========================================================================== who writes the stamp
def _annotation_writers():
    """{file: [source text of each dict value under the key 'annotation']} over every module that
    names the stamp (ANNOTATION_STAMP or annotation_stamp)."""
    out = {}
    for base, dirs, files in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d not in {"tests", "__pycache__", ".git"}]
        for name in files:
            if not name.endswith(".py"):
                continue
            path = os.path.join(base, name)
            with open(path, encoding="utf-8") as fh:
                src = fh.read()
            if "annotation_stamp" not in src.lower():
                continue
            vals = [ast.unparse(v) for d in ast.walk(ast.parse(src)) if isinstance(d, ast.Dict)
                    for k, v in zip(d.keys, d.values)
                    if isinstance(k, ast.Constant) and k.value == "annotation" and "stamp" in ast.unparse(v).lower()]
            if vals:
                out[os.path.relpath(path, ROOT)] = vals
    return out


def test_every_writer_of_the_annotation_stamp_is_accounted_for():
    """The two ASV builders stamp the sources their vote accepted. The other writers put the
    constant, which is true only for the reasons the next test checks; a new writer fails here."""
    assert _annotation_writers() == {
        "build_synthetic_genomes.py": ["content.annotation_stamp"],
        "build_synthetic_genomes_parallel.py": ["content.annotation_stamp"],
        os.path.join("mag_pipeline", "synth.py"): ["BSG.ANNOTATION_STAMP"],
        os.path.join("mag_pipeline", "fragments.py"): ["BSG.ANNOTATION_STAMP"],
        os.path.join("mag_pipeline", "cluster.py"): ["BSG.ANNOTATION_STAMP"],
        "reweight_build_e3.py": ["BSG.ANNOTATION_STAMP"]}


def test_the_constant_stamp_is_true_of_the_builders_that_write_it():
    """MAG steps 1, 7 and 9 build through synth.build, whose build_for_asv calls name no
    gene-content argument: the genome is then a union of load_source_genome dicts, i.e. of each
    reference's own BV-BRC PATRIC features. The re-weighter starts from a build that carries the
    constant and refuses any other."""
    assert inspect.signature(BSG.build_for_asv).parameters["content"].default is None
    assert BSG.ContentContext("union").annotation_stamp == P.ANNOTATION_STAMP
    n = 0
    for name in sorted(os.listdir(os.path.join(ROOT, "mag_pipeline"))):
        if not name.endswith(".py"):
            continue
        with open(os.path.join(ROOT, "mag_pipeline", name), encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        for c in ast.walk(tree):
            if isinstance(c, ast.Call) and ast.unparse(c.func).endswith("build_for_asv"):
                n += 1
                assert None not in {k.arg for k in c.keywords}, f"{name}: **kwargs hides the content"
                assert "content" not in {k.arg for k in c.keywords}, \
                    f"mag_pipeline/{name} now chooses the gene content: stamp content.annotation_stamp"
    assert n >= 2
    import reweight_build_e3 as R
    R.check_annotation({"annotation": P.ANNOTATION_STAMP})
    for other in (None, GS.annotation_stamp(BOTH)):
        with pytest.raises(SystemExit):
            R.check_annotation({"annotation": other})


# =========================================================================== NCBI taxon ids
MINI_TAXDUMP = os.path.join(ROOT, "tests", "fixtures", "taxdump_mini")   # 900001 -> 562 retired


def retired_world_sel(anchor_gid):
    return {"tier": "species", "best_identity": 0.99, "flags": [], "asv_len": 250, "selected": [
        {"genome_id": anchor_gid, "organism": "Escherichia coli", "identity": 0.99,
         "taxon_id": int(anchor_gid.split(".")[0]), "role": "anchor"},
        {"genome_id": "28901.3", "organism": "Salmonella enterica", "identity": 0.99,
         "taxon_id": 28901, "role": "member"}]}


def uploaded(anchor_gid, merged=None):
    g = {"features": [], "cdss": []}
    s = retired_world_sel(anchor_gid)
    kw = {} if merged is None else {"merged": merged}
    return (U.to_kbase_genome(g, asv="a", sel=s, man={}, commit="c", **kw),
            U.ws_meta("a", s, {"n_features": 0}, "c", 0.1, **kw),
            U.ws_provenance("a", s, {}, "c", "h", "s", "/g", **kw)[0])


def test_a_retired_anchor_taxid_is_uploaded_as_its_current_id(monkeypatch):
    """BV-BRC files some genomes under a taxon id NCBI retired (mini dump merged.dmp: 900001 ->
    562): taxon_assignments 'ncbi' and anchor_ncbi_taxon_id carry the CURRENT id, the raw BV-BRC
    id is kept (anchor_bvbrc_taxon_id; the provenance's taxon_id beside ncbi_taxon_id_current)
    and the texts say which is which. A genome whose id is not retired uploads as before."""
    import ncbi_taxdump as NT
    assert os.path.dirname(os.path.abspath(NT.__file__)) == ROOT
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)        # the default map: this dump's
    monkeypatch.setattr(U, "now_kbase", lambda: "2026-01-01T00:00:00+0000")
    merged = U.require_merged_map("/g")
    assert merged[900001] == 562 and merged == NT.load_merged(os.path.join(MINI_TAXDUMP, "merged.dmp"))
    assert U.ncbi_taxon_ids(900001, merged) == (562, 900001)
    assert U.ncbi_taxon_ids(562, merged) == (562, None) and U.ncbi_taxon_ids(None, merged) == (None, None)
    assert U.ncbi_taxon_ids("x", merged) == ("x", None)          # not an id: passed on unchanged
    for kw in ({"merged": merged}, {}):                         # passed, or read from the dump
        g, meta, prov = uploaded("900001.5", **kw)
        assert g["taxon_assignments"] == {"ncbi": "562"}
        assert meta["anchor_ncbi_taxon_id"] == "562" and meta["anchor_bvbrc_taxon_id"] == "900001"
        assert U.retired_taxon_text("900001.5", 562, 900001) in g["notes"]
        assert "retired and merged into 562" in g["notes"]
        sel_ = prov["method_params"][0]["selected"]
        assert sel_[0]["taxon_id"] == 900001 and sel_[0]["ncbi_taxon_id_current"] == 562
        assert "ncbi_taxon_id_current" not in sel_[1] and sel_[1]["taxon_id"] == 28901
        assert prov["method_params"][0]["taxon_ids"] == U.TAXON_IDS_TEXT
    # not retired: exactly the old output (the metadata, notes and provenance of before)
    g, meta, prov = uploaded("562.1", merged)
    assert g["taxon_assignments"] == {"ncbi": "562"} and meta["anchor_ncbi_taxon_id"] == "562"
    assert "anchor_bvbrc_taxon_id" not in meta and "retired" not in g["notes"]
    assert "taxon_ids" not in prov["method_params"][0]
    assert all("ncbi_taxon_id_current" not in x for x in prov["method_params"][0]["selected"])
    assert g == uploaded("562.1", {})[0] and meta == uploaded("562.1", {})[1]
    assert prov == uploaded("562.1", {})[2]


def test_the_upload_refuses_a_dump_without_merged_dmp(monkeypatch, tmp_path):
    for f in ("nodes.dmp", "names.dmp"):
        (tmp_path / f).write_text(open(os.path.join(MINI_TAXDUMP, f)).read())
    for where, env in (("no merged.dmp", str(tmp_path)), ("no nodes.dmp / names.dmp",
                                                         str(tmp_path / "nowhere"))):
        monkeypatch.setenv("PRGR_TAXDUMP_DIR", env)
        with pytest.raises(SystemExit) as ei:
            U.require_merged_map("/g")
        msg = ei.value.code
        assert msg.startswith("[upload] REFUSED: /g:") and where in msg
        assert msg.endswith("Nothing was uploaded.")
        # the object builders, given no map, refuse with the same text (no raw dump error)
        for call in (lambda: uploaded("900001.5"), lambda: uploaded("562.1")):
            with pytest.raises(SystemExit) as ei2:
                call()
            assert ei2.value.code.startswith("[upload] REFUSED: ") and where in ei2.value.code
            assert ei2.value.code.endswith("Nothing was uploaded.")
        # ... unless they need no map: no taxon id, or a map given
        s = retired_world_sel("562.1")
        for x in s["selected"]:
            x["taxon_id"] = None
        U.to_kbase_genome({"features": [], "cdss": []}, asv="a", sel=s, man={}, commit="c")
        assert uploaded("900001.5", {900001: 562})[0]["taxon_assignments"] == {"ncbi": "562"}
    src = inspect.getsource(U.main)
    # main reads the map after the build's own gates (the feature gate's refusal comes first) and
    # before the token, and passes it to every object it builds and to the stripped retry
    assert src.index("require_own_patric_ids(gdir") < src.index("require_merged_map(gdir)") \
        < src.index("open(TOKEN_FILE)")
    assert src.count("merged=merged") == 3 and src.count('"merged": merged') == 1


def test_the_stripped_retry_rebuilds_with_main_s_map(monkeypatch):
    """save_batch's retry (extra feature keys rejected) rebuilds the genome from the batch entry
    with the SAME NCBI taxon-id map main used: a sentinel map that differs from the dump's
    (900001 -> 777, the mini dump says 562) must reach the rebuilt object."""
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)
    monkeypatch.setattr(U, "now_kbase", lambda: "2026-01-01T00:00:00+0000")
    sentinel = {900001: 777}
    s = retired_world_sel("900001.5")
    raw = {"features": [], "cdss": []}

    class WS:
        """Rejects the first save (extra keys), accepts the retry."""
        def __init__(self):
            self.calls, self.saved = 0, []

        def call(self, method, params):
            self.calls += 1
            if self.calls == 1:
                raise RuntimeError("additional properties not allowed: probability")
            self.saved.extend(params[0]["objects"])
            return [[1, o["name"], "T", "t", 1, "u", 7, "w", "c", 10, {}]
                    for o in params[0]["objects"]]

    data = U.to_kbase_genome(raw, asv="a", sel=s, man={}, commit="c", merged=sentinel)
    assert data["taxon_assignments"] == {"ncbi": "777"}
    entry = {"asv": "a", "obj": {"name": "a", "data": data}, "nbytes": 1, "raw": raw, "sel": s,
             "man": {}, "commit": "c", "pfunc_meta": None, "annotation": None,
             "dataset": U.DEFAULT_DATASET, "content": None, "merged": sentinel}
    ws, log = WS(), {}
    stats = {"n": 0, "bytes": 0, "calls": 0, "failed": 0, "stripped": 0}
    U.save_batch(ws, 7, [entry], log, True, stats)
    assert stats["stripped"] == 1 and stats["failed"] == 0 and stats["n"] == 1 and ws.calls == 2
    rebuilt = ws.saved[-1]["data"]
    assert rebuilt["taxon_assignments"] == {"ncbi": "777"}          # main's map, not the dump's
    assert "retired and merged into 777" in rebuilt["notes"]
    assert rebuilt == U.to_kbase_genome(raw, asv="a", sel=s, man={}, commit="c",
                                        keep_extra_keys=False, merged=sentinel)
