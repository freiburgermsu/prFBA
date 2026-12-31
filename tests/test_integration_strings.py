"""Offline tests for the INTEGRATION of the function-string pieces into the builders: the
string/role pricing hook (pfunc_strings) wired into the vote's pricing slot (--content-pricing),
the selection provider chosen from the builder CLI (--selection-key), and SEED-annotated
relatives reaching the vote through genome_source (--content-sources). Every part also has its
own tests (test_consensus_vote_strings, test_pfunc_strings, test_select_strings,
test_seed_annotate); what is tested here is that they work together and that NOTHING a run
without the new flags does changes.

The world (genome cache, fv1 records, PGFam cache, clade catalogue, selection audit) is
test_consensus_vote_strings.make_world; this module adds a function-namespace catalogue and
SEED records. The network is never touched. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_integration_strings.py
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
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import consensus_vote as CV  # noqa: E402
import function_strings as F  # noqa: E402
import genome_source as GS  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import pfunc_strings as PS  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402  (the shared world fixtures)

AB = TV.AB                                  # 'Alpha (EC 1.1.1.1) / Beta': two role keys
SEED_URL = "https://p3.theseed.org/services/genome_annotation"
SEED_STAGES = [{"name": "call_features_CDS_prodigal"}, {"name": "annotate_proteins_kmer_v2"}]


# --------------------------------------------------------------------------- fixtures
def seed_fv(gid, functions, organism="Seedus relativus"):
    """An 'fv1-seed' record (function_strings.seed_record) with one gene per function."""
    genes = [{"id": f"{gid}|peg.{i}", "function": fn, "protein": "M" + "AC" * (8 + i)}
             for i, fn in enumerate(functions, 1)]
    return F.seed_record(gid, genes, organism_name=organism, genetic_code=11,
                         stages=SEED_STAGES, server_url=SEED_URL,
                         annotated_at="2026-12-22 13:00:00 CST", snapshot="2026-12-22")


#: the function-namespace clade catalogue of the world's genomes (4 fields: species taxid, genus,
#: family, order), with 5 species in one family so the clade prior is admissible (MIN_CLADE 3)
FN_CATALOGUE = {g: [int(g.split(".")[0]), "Gen", "Fam", "Ord"]
                for g in ("1.1", "2.1", "3.1", "6.1", "4.1", "7.1")}


def fn_catalogue(world, genomes=None):
    """Write the function-namespace catalogue next to the world's records; return its path."""
    p = os.path.join(str(world["tmp"]), "fn_catalogue.json")
    dig = PS.store_digest([world["records"]])
    with open(p, "w") as fh:
        json.dump({"_meta": {"generated": "2026-12-22T13:00:00-0600", "store": dig},
                   "genomes": genomes or FN_CATALOGUE, "taxa": {}}, fh)
    return p


@pytest.fixture
def world(tmp_path):
    return TV.make_world(tmp_path)


def records_of(world):
    return {"function_dirs": [world["records"]], "function_index": world["index"]}


def prep(world, key="role", **kw):
    """prepare_content on the world's records (vote mode)."""
    return BSG.prepare_content(world["audit"], str(world["tmp"]), mode="vote", key=key,
                               log=None, **records_of(world), **kw)


def ns(**kw):
    """The argparse namespace get_selection reads."""
    base = dict(hits=None, selection=None, limit=0, estimated=False, no_prefetch=True,
                allow_estimated=False, workers=2,
                selection_key=BSG.SELECTION_KEY_DEFAULT, selection_hypothetical="keep")
    return argparse.Namespace(**{**base, **kw})


# =========================================================================== defaults hold
def test_a_run_without_the_new_flags_stamps_exactly_what_it_stamped_before(world):
    """The three new switches are off by default: the annotation stamp, the rule id and the
    manifest keys of a pgfam vote build are the shipped ones."""
    ctx, _meta = prep(world, key="pgfam", pgfam_cache=world["pgfam"], fetch=False)
    assert ctx.annotation_stamp == P.ANNOTATION_STAMP == BSG.ANNOTATION_STAMP
    assert ctx.rule_id == CV.rule_id("kn") and ctx.sources == ("bvbrc",)
    assert CV.RULE_ID.endswith("|F2=reps|p=E3(n>=1)") and "sources=" not in CV.RULE_ID
    assert BSG.ContentContext("union").annotation_stamp == P.ANNOTATION_STAMP
    # the selection stamp is added only for a non-default key
    man = {"gene_data": "bvbrc"}
    assert BSG.selection_stamp(dict(man)) == man
    assert BSG.selection_gene_data() == "bvbrc" and BSG.selection_provider() is None


def test_the_cli_defaults_are_unchanged_by_the_new_flags(world, monkeypatch, tmp_path):
    """Both builders, run as every PGFam vote build was run (--content-key pgfam, the vote's
    default key up to 2026-12-30), write a manifest with no new keys."""
    for parallel in (False, True):
        out = tmp_path / f"def_{int(parallel)}"
        man = TV.run_cli(world, out, monkeypatch, parallel=parallel, pfunc="kn")
        meta = man["_meta"]
        assert meta["annotation"] == P.ANNOTATION_STAMP
        assert "selection_key" not in meta and meta["gene_data"] == "bvbrc"
        assert meta["content"] == CV.rule_id("kn")            # --pfunc kn: the vote's initial p
        assert "annotation_sources" not in meta["content_meta"]
        assert "catalogue" not in meta["content_meta"]
        # the merged.dmp fix: always stamped; None for an audit from before it that needed no
        # lineage repair (tests/test_lineage_repair_builders.py)
        assert meta["lineage_repair"] is None


# =========================================================================== refusals
def test_the_new_switches_are_refused_where_they_would_be_ignored(world):
    with pytest.raises(ValueError):          # the PGFam cache holds no SEED genome
        prep(world, key="pgfam", pgfam_cache=world["pgfam"], fetch=False,
             sources=("bvbrc", "seed"))
    with pytest.raises(ValueError):          # the pgfam key is priced by --pfunc
        prep(world, key="pgfam", pgfam_cache=world["pgfam"], fetch=False, pricing="e3")
    with pytest.raises(ValueError):          # two pricings at once
        prep(world, key="role", pricing="e3", content_catalogue=fn_catalogue(world),
             price=BSG.function_price_hook("role", fn_catalogue(world)))
    with pytest.raises(ValueError):
        prep(world, key="role", pricing="kn")
    for kw in ({"sources": ("bvbrc", "seed")}, {"pricing": "e3"}):
        with pytest.raises(SystemExit):      # a union build has nothing to key or to price
            BSG.content_preflight("union", world["pgfam"], log=None, **kw)
    with pytest.raises(SystemExit):
        BSG.content_preflight("vote", world["pgfam"], log=None, key="pgfam",
                              sources=("bvbrc", "seed"))
    with pytest.raises(SystemExit):          # --content-pricing e3 needs its catalogue
        BSG.content_preflight("vote", world["pgfam"], log=None, key="role", pricing="e3",
                              catalogue=os.path.join(str(world["tmp"]), "absent.json"),
                              **records_of(world))


def test_a_prebuilt_audit_from_the_other_gene_key_is_refused(world, tmp_path):
    """A role-keyed run must not build from PGFam-keyed decisions, or the reverse."""
    assert BSG.check_selection_gene_data("bvbrc", "pgfam") == "bvbrc"
    assert BSG.check_selection_gene_data("functions:role", "role") == "functions:role"
    assert BSG.check_selection_gene_data("unknown", "pgfam") == "unknown"
    with pytest.raises(SystemExit):
        BSG.check_selection_gene_data("bvbrc", "role")
    with pytest.raises(SystemExit):
        BSG.check_selection_gene_data("functions:role", "pgfam")
    sel = tmp_path / "fn_audit.json"
    sel.write_text(json.dumps({"_meta": {"gene_data": "functions:role"}, **world["audit"]}))
    with pytest.raises(SystemExit):
        BSG.get_selection(ns(selection=str(sel)), gene_cache="/nonexistent",
                          selection_out=None)


# =========================================================================== E3 pricing hook
def test_the_pricing_hook_is_wired_from_the_cli_flag(world):
    """--content-pricing e3 builds pfunc_strings' hook, names it in the rule id, and records the
    estimator and the catalogue in the manifest stamp."""
    cat = fn_catalogue(world)
    ctx, meta = prep(world, key="role", pricing="e3", content_catalogue=cat)
    assert ctx.price is not None and ctx.price.pricing_id == "E3[role]"
    assert ctx.pricing == "E3[role]"
    assert ctx.rule_id.endswith("|p=E3[role](n>=1)") and "|role|" in ctx.rule_id
    assert CV.content_key_of(ctx.rule_id) == "role"
    assert meta["pricing"] == "E3[role]"
    assert meta["pricing_estimator"]["key"] == "role"
    assert meta["pricing_estimator"]["estimator_id"] == PS.estimator_id("role")
    assert meta["pricing_estimator"]["catalogue"]["path"] == os.path.abspath(cat)
    assert meta["catalogue"]["current_vs_record_store"] is True
    assert meta["catalogue"]["n_genomes"] == len(FN_CATALOGUE)
    assert meta["catalogue"]["taxdump"] is None      # hand-built: no _meta.taxdump, gate passes
    assert any(os.path.basename(str(f)) == "pfunc_strings.py"
               for f in meta["code_provenance"]["files"])


def test_e3_prices_the_vote_genome_and_every_probability_stays_a_probability(world):
    """The hook is called where the PGFam E3 is called, prices the vote's features, and the
    genome it leaves carries probabilities in [0, 1] (no blanks, no duplicate features)."""
    ctx, _m = prep(world, key="role", pricing="e3", content_catalogue=fn_catalogue(world))
    entry = TV.build_one(world, str(world["tmp"] / "out_e3"), "asv_n2", ctx)
    assert entry["status"] == "built"
    diag = entry["content"]
    assert diag["applied"] and not diag["pricing_error"]
    assert diag["pricing"].get("E3[role]", 0) > 0          # features the hook priced
    pf = entry["pfunc"]
    assert pf["estimator"] == PS.ESTIMATOR_NAME and pf["applied"]
    genome = json.load(open(os.path.join(str(world["tmp"] / "out_e3"), "genome_objects",
                                         "asv_n2.json")))
    feats = genome["features"]
    assert len({f["id"] for f in feats}) == len(feats)      # no duplicate feature ids
    for f in feats:
        assert f["functions"] and f["functions"][0].strip()  # no blank function
        assert 0.0 <= float(f["probability"]) <= 1.0
    # the provenance records which probability the hook replaced (the vote's q), per feature
    prov = json.load(open(os.path.join(str(world["tmp"] / "out_e3"), "provenance",
                                       "asv_n2.json")))
    replaced = prov["probability_initial"]
    assert replaced and set(replaced) <= {f["id"] for f in feats}
    assert all(0.0 <= float(v) <= 1.0 for v in replaced.values())
    assert prov["content"]["rule_id"] == ctx.rule_id


def test_a_pricing_failure_keeps_the_votes_q(world, monkeypatch):
    """The integration keeps the vote's failure rule: a hook that raises is counted, and the
    genome stands at the vote's q (it is not thrown away)."""
    ctx, _m = prep(world, key="role", pricing="e3", content_catalogue=fn_catalogue(world))

    def boom(*_a, **_kw):
        raise RuntimeError("no catalogue today")

    monkeypatch.setattr(PS, "reweight_asv", boom)
    entry = TV.build_one(world, str(world["tmp"] / "out_boom"), "asv_n2", ctx)
    assert entry["status"] == "built" and entry["content"]["pricing_error"]
    assert entry["pfunc"]["applied"] is False
    assert "RuntimeError" in entry["pfunc"]["reason"]
    genome = json.load(open(os.path.join(str(world["tmp"] / "out_boom"), "genome_objects",
                                         "asv_n2.json")))
    q = TV.ROLE_Q
    for f in genome["features"]:
        assert float(f["probability"]) == pytest.approx(q[F.normalize_role(f["functions"][0])])


def test_the_whole_cli_builds_a_priced_role_set(world, monkeypatch, tmp_path):
    """Both builders end to end with --content-key role --content-pricing e3."""
    cat = fn_catalogue(world)
    mans = []
    for parallel in (False, True):
        out = tmp_path / f"cli_e3_{int(parallel)}"
        mans.append(TV.run_cli(world, out, monkeypatch, parallel=parallel, key="role",
                               pfunc="kn", extra=["--content-pricing", "e3",
                                                  "--content-catalogue", cat]))
        meta = mans[-1]["_meta"]
        # --e3-n1 off, the default since 2026-12-30: E3[role] from n = 2, p = 1 at n = 1
        assert meta["content"].endswith("|p=E3[role](n>=2)/1(n=1)")
        assert meta["content_meta"]["e3_n1"] == "off"
        assert meta["content_meta"]["pricing_estimator"]["e3_n1"] == "off"
        assert meta["content_meta"]["pricing_estimator"]["key"] == "role"
        assert meta["annotation"] == P.ANNOTATION_STAMP       # BV-BRC relatives only
        assert "E3[role]" in meta["pfunc"]["gating_rule"]
    a, b = ({k: v for k, v in m.items() if k != "_meta"} for m in mans)
    assert a == b                                            # serial == parallel


# =========================================================================== SEED relatives
def seed_world(tmp_path, name="sw"):
    """A world whose relatives are three BV-BRC genomes and one SEED-annotated genome (7.1).
    'Omega' is carried by 3.1 and by the SEED genome: with BV-BRC relatives alone its q is
    1/3 (not voted), with the SEED genome 2/4 = 0.5 (voted), and the SEED genome is its
    highest-weight carrier (it comes first among the equal weights), so the feature comes from
    a SEED record."""
    feats = {"1.1": [(AB, 1), ("Zeta", None)],
             "2.1": [(AB, 1), ("Beta", 3)],
             "3.1": [(AB, 1), ("Omega", None)]}
    decs = [TV.dec(1, "1.1", 0.99, "Sp one"), TV.dec(2, "2.1", 0.99, "Sp two"),
            TV.dec(3, "7.1", 0.99, "Sp seven"), TV.dec(4, "3.1", 0.99, "Sp three")]
    audit = {"asv_n2": TV.record([TV.sel("1.1", 0.99, "Sp one", 1),
                                  TV.sel("2.1", 0.99, "Sp two", 2)], decs)}
    w = TV.make_world(tmp_path, feats=feats, audit=audit, name=name)
    F.write_record(seed_fv("7.1", ["Omega", "Theta (EC 3.3.3.3)"]), w["records"])
    return w


def vote_on(world, sources, key="role"):
    store = F.FunctionStore(dirs=[world["records"]], index=world["index"], log=None)
    store.ensure(sorted(store.available()))
    ctx = BSG.ContentContext("vote", store=store, key=key, sources=sources)
    return ctx, store


def test_a_seed_relative_is_dropped_and_counted_unless_it_is_asked_for(tmp_path):
    w = seed_world(tmp_path)
    ctx, store = vote_on(w, ("bvbrc",))
    res = CV.vote_strings(w["audit"]["asv_n2"], [], ctx.sets, store, "role", sources=ctx.sources)
    d = res["diag"]
    assert d["content_sources"] == ["bvbrc"]
    assert d["n_refused_source"] == 1 and d["refused_source_counts"] == {"seed": 1}
    assert d["n_raw_before_source_filter"] == 4 and d["n_raw"] == d["n_neighbours"] == 3
    assert d["refused_source_weight_share"] == pytest.approx(0.25)
    assert d["n_kept_by_source"] == {"bvbrc": 3}
    assert "7.1" not in set(d["source_relatives"])
    assert d["n_values_from_seed_relatives"] == 0
    assert "Omega" not in dict(res["items"])                  # q 1/3, not voted


def test_asking_for_seed_relatives_lets_them_vote_and_source_a_feature(tmp_path):
    w = seed_world(tmp_path, name="sw2")
    ctx, store = vote_on(w, ("bvbrc", "seed"))
    res = CV.vote_strings(w["audit"]["asv_n2"], [], ctx.sets, store, "role", sources=ctx.sources)
    d = res["diag"]
    assert d["n_refused_source"] == 0 and d["n_raw"] == 4
    assert d["n_kept_by_source"] == {"bvbrc": 3, "seed": 1}
    values = dict(res["items"])                               # {function text: source feature}
    assert res["weights"]["Omega"] == pytest.approx(0.5)      # 2 of 4 relatives
    assert "Theta (EC 3.3.3.3)" not in values                 # 1 of 4: not voted
    # the source feature is the SEED record's own gene id, not a BV-BRC 'fig|...' id
    assert values["Omega"]["aliases"] == [["feature_id", "7.1|peg.1"]]
    assert "7.1" in set(d["source_relatives"])                # the SEED record sourced a feature
    assert d["n_values_from_seed_relatives"] == 1
    assert d["source_relatives_by_source"] == {"bvbrc": 1, "seed": 1}
    assert ctx.annotation_stamp == GS.annotation_stamp(("bvbrc", "seed"))
    assert ctx.annotation_stamp != P.ANNOTATION_STAMP
    assert "sources=bvbrc+seed" in ctx.rule_id
    assert CV.content_sources_of(ctx.rule_id) == ("bvbrc", "seed")


def test_the_pricing_reads_the_same_relatives_as_the_vote(tmp_path):
    """The source gate covers the PRICING too: with the shipped sources a SEED relative is
    refused by the vote AND left out of E3's neighbours (it was still priced from before the
    filter, 2026-12-22); with bvbrc+seed both use it."""
    w = seed_world(tmp_path, name="sw_price")
    cat = fn_catalogue(w, {g: [int(g.split(".")[0]), "Gen", "Fam", "Ord"]
                           for g in ("1.1", "2.1", "3.1", "7.1")})
    seen = {}
    for src in (("bvbrc",), ("bvbrc", "seed")):
        ctx, store = vote_on(w, src)
        hook = BSG.function_price_hook("role", cat, sources=src)
        assert hook.sources == tuple(sorted(src))
        rec = w["audit"]["asv_n2"]
        nb = PS.neighbours_from_decisions(rec, dedup="species")
        kept, _mem, d = PS.filter_by_source(nb, [], store, src)
        seen[src] = (len(kept), d)
    (n_bvbrc, d_bvbrc), (n_both, d_both) = seen[("bvbrc",)], seen[("bvbrc", "seed")]
    assert n_both == n_bvbrc + 1
    assert d_bvbrc["n_neighbours_refused_source"] == 1
    assert d_bvbrc["refused_source_counts"] == {"neighbour:seed": 1}
    assert d_bvbrc["refused_source_weight_share"] > 0
    assert d_both["n_neighbours_refused_source"] == 0
    # a genome the store cannot answer is kept and counted here (the estimator reports it), not
    # refused as if its source were wrong
    _k, _m, d_unknown = PS.filter_by_source([("99.9", 1.0)], [], vote_on(w, ("bvbrc",))[1],
                                            ("bvbrc",))
    assert d_unknown["n_source_unknown_kept"] == 1 and not d_unknown["refused_source_counts"]
    with pytest.raises(ValueError):
        PS.filter_by_source([], [], vote_on(w, ("bvbrc",))[1], ("kbase",))


def test_the_builder_stamps_a_mixed_source_build_for_what_it_is(tmp_path, monkeypatch):
    """A --content-sources bvbrc+seed build names both annotations in _meta['annotation'] (the
    BV-BRC-only gates read that field, so they refuse it until they learn about SEED records),
    and its content_meta says which sources the vote accepted."""
    w = seed_world(tmp_path, name="sw3")
    out = tmp_path / "out_seed"
    man = TV.run_cli(w, out, monkeypatch, key="role", pfunc="kn",
                     extra=["--content-sources", "bvbrc+seed"])
    meta = man["_meta"]
    assert meta["annotation"] == GS.annotation_stamp(("bvbrc", "seed"))
    assert not P.is_bvbrc_only_build(meta)
    assert meta["content_meta"]["annotation_sources"]["accepted"] == ["bvbrc", "seed"]
    assert "sources=bvbrc+seed" in meta["content"]
    cm = meta["content_meta"]
    assert cm["kept_relatives_by_source"] == {"bvbrc": 3, "seed": 1}
    assert cm["n_values_sourced_from_seed_relatives"] == 1
    assert cm["n_relatives_refused_by_source"] == 0
    genome = json.load(open(os.path.join(str(out), "genome_objects", "asv_n2.json")))
    fns = [f["functions"][0] for f in genome["features"]]
    assert "Omega" in fns                                     # the SEED relative's vote counted
    for f in genome["features"]:
        assert 0.0 <= float(f["probability"]) <= 1.0


def test_the_same_build_without_the_flag_has_no_seed_content(tmp_path, monkeypatch):
    w = seed_world(tmp_path, name="sw4")
    man = TV.run_cli(w, tmp_path / "out_bvbrc", monkeypatch, key="role", pfunc="kn")
    meta = man["_meta"]
    assert meta["annotation"] == P.ANNOTATION_STAMP and P.is_bvbrc_only_build(meta)
    assert "sources=" not in meta["content"]
    genome = json.load(open(os.path.join(str(tmp_path / "out_bvbrc"), "genome_objects",
                                         "asv_n2.json")))
    assert "Omega" not in [f["functions"][0] for f in genome["features"]]


# =========================================================================== selection key
def test_the_selection_provider_is_chosen_from_the_builder_flag(world):
    assert BSG.selection_provider("pgfam") is None            # the shipped PGFam path
    p = BSG.selection_provider("role", **records_of(world))
    assert p.key == "role" and isinstance(p.store, F.FunctionStore)
    assert p("1.1") == p.store.keys("1.1", "role")
    with pytest.raises(ValueError):
        BSG.selection_provider("roles", **records_of(world))
    assert BSG.selection_gene_data("role") == "functions:role"
    assert BSG.selection_gene_data("role", "split") == "functions:role+hypothetical=split"


def test_an_exact_selection_on_role_keys_touches_no_pgfam_cache(world, tmp_path):
    """exact_selection with a function provider neither prefetches nor opens the PGFam cache,
    and the audit it writes names the key it was decided on."""
    hits = {"asv_n2": {"asv_len": 400, "best_identity": 0.99, "midas_taxonomy": None,
                       "rel_ab": 0.01,
                       "top20": [{"rank": 1, "genome_id": "1.1", "taxon_id": 1, "organism": "Org 1.1",
                                  "identity": 0.99, "align_score": 495, "aligned_len": 400,
                                  "edlib_identity": None,
                                  "lineage": {"Family": "Fam", "Genus": "Gen", "Species": "Sp one"}},
                                 {"rank": 2, "genome_id": "2.1", "taxon_id": 2, "organism": "Org 2.1",
                                  "identity": 0.99, "align_score": 495, "aligned_len": 400,
                                  "edlib_identity": None,
                                  "lineage": {"Family": "Fam", "Genus": "Gen", "Species": "Sp two"}}]}}
    hits_path = tmp_path / "hits.json"
    hits_path.write_text(json.dumps(hits))
    out = tmp_path / "audit_role.json"
    prov = BSG.selection_provider("role", **records_of(world))
    audit, gd = BSG.get_selection(ns(hits=str(hits_path), selection_key="role"),
                                  gene_cache="/nonexistent/pgfam_cache.json",
                                  selection_out=str(out), provider=prov)
    assert gd == "functions:role"
    written = json.load(open(out))
    assert written["_meta"]["gene_data"] == "functions:role"
    # the hits are read through the lineage repair (no retired taxon id here: nothing repaired)
    assert written["_meta"]["lineage_repair"]["n_hits_repaired"] == 0
    assert written["_meta"]["gene_provider"]["key"] == "role"
    assert written["_meta"]["gene_provider"]["index"] == world["index"]
    assert audit["asv_n2"]["provenance"]["gene_data"] == "functions:role"
    # the default key reads the PGFam cache instead (absent here: every gene set is empty, which
    # is what a PGFam run without its cache looks like) and stamps itself 'bvbrc'
    pg_audit, pg_gd = BSG.get_selection(
        ns(hits=str(hits_path)), gene_cache="/nonexistent/pgfam_cache.json",
        selection_out=str(tmp_path / "audit_pgfam.json"))
    assert pg_gd == "bvbrc"
    assert pg_audit["asv_n2"]["provenance"]["gene_data"] == "bvbrc"
    assert "gene_provider" not in json.load(open(tmp_path / "audit_pgfam.json"))["_meta"]
    assert pg_audit["asv_n2"]["provenance"]["est_union_genes"] != \
        audit["asv_n2"]["provenance"]["est_union_genes"]


def test_the_manifest_records_a_non_default_selection_key(world):
    prov = BSG.selection_provider("role", **records_of(world))
    prov("1.1")
    man = BSG.selection_stamp({"gene_data": "functions:role"}, "role", prov)
    assert man["selection_key"]["key"] == "role"
    assert man["selection_key"]["hypothetical"] == "keep"
    assert man["selection_key"]["store"]["index"] == world["index"]
    assert man["selection_key"]["unanswered_genomes"] == {"missing": 0, "empty": 0,
                                                          "unavailable": 0}


def test_both_builders_accept_the_three_switches_together(world, monkeypatch, tmp_path):
    """One run with the selection key, the content key, E3 pricing and SEED sources all set:
    the flags reach the audit, the rule id and the manifest without colliding."""
    cat = fn_catalogue(world)
    out = tmp_path / "all_switches"
    man = TV.run_cli(world, out, monkeypatch, key="role", pfunc="kn",
                     extra=["--content-pricing", "e3", "--content-catalogue", cat,
                            "--content-sources", "bvbrc+seed"])
    meta = man["_meta"]
    assert meta["content"].endswith("|sources=bvbrc+seed|p=E3[role](n>=2)/1(n=1)")
    assert meta["annotation"] == GS.annotation_stamp(("bvbrc", "seed"))
    assert meta["content_meta"]["annotation_sources"]["accepted"] == ["bvbrc", "seed"]
    assert meta["content_meta"]["pricing_estimator"]["key"] == "role"


# ================================================= a genome the store cannot answer for
def unknown_world(tmp_path, name, rep="9.9", feats=None, record=True):
    """A world whose one answered ASV selects `rep`. The genome CACHE always has it (the merge
    can build it); the function store has a record only when `record` is true, and `feats` is
    what that record (and the cached dict) carries -- [] for a record with no function at all."""
    audit = {"asv_unk": TV.record([TV.sel(rep, 0.99, "Sp rep", 1)],
                                  [TV.dec(1, rep, 0.99, "Sp rep"),
                                   TV.dec(2, "1.1", 0.98, "Sp one")])}
    w = TV.make_world(tmp_path, audit=audit, name=name)
    with open(os.path.join(w["cache"], f"{rep}.json"), "w") as fh:
        json.dump(TV.src(rep, feats or []), fh)
    if record:
        F.write_record(TV.fv1(rep, feats or []), w["records"])
    return w


def store_over(world, gids):
    st = F.FunctionStore(dirs=[world["records"]], index=world["index"], log=None)
    st.ensure(sorted(gids))
    return st


@pytest.mark.parametrize("record,error", [(False, F.MissingGenome), (True, F.KeyNotCarried)])
def test_a_rep_the_store_cannot_answer_for_stops_every_function_key_path(tmp_path, record,
                                                                        error):
    """An unknown genome id (no record) and a record with no function of this key must raise in
    the vote, the pricing, the selection and the builder: a build made of the relatives alone,
    or of nothing, is never stamped as this genome's content."""
    w = unknown_world(tmp_path, f"unk{int(record)}", record=record)
    rec = w["audit"]["asv_unk"]
    store = store_over(w, ["1.1", "2.1", "3.1", "6.1", "4.1"])
    reps = [TV.src("9.9", [])]
    # 1. the vote
    with pytest.raises(error):
        CV.vote_strings(rec, reps, store.view("role"), store, "role")
    # 2. the pricing (E3 in the function namespace)
    with pytest.raises(error):
        PS.reweight_asv({"features": []}, rec, reps, store, fn_catalogue(w), 1, key="role",
                        built_ids=["9.9"])
    # 3. the selection's gene provider
    with pytest.raises(error if record else F.MissingGenome):
        BSG.selection_provider("role", **records_of(w))("9.9")
    # 4. the builder: nothing is written for that ASV
    out = tmp_path / f"b{int(record)}"
    ctx = BSG.ContentContext("vote", store=store, key="role")
    with pytest.raises(error):
        TV.build_one(w, str(out), "asv_unk", ctx)
    assert not os.path.exists(os.path.join(str(out), "genome_objects", "asv_unk.json"))


def test_the_cli_records_such_an_asv_as_failed_and_builds_nothing_for_it(tmp_path, monkeypatch):
    w = unknown_world(tmp_path, "unk_cli", record=False)
    out = tmp_path / "unk_cli_out"
    man = TV.run_cli(w, out, monkeypatch, key="role")
    assert man["asv_unk"]["status"] == "failed"
    assert "9.9" in man["asv_unk"]["error"] and man["_meta"]["built"] == 0
    assert not os.path.exists(os.path.join(str(out), "asv_unk.json"))
    assert not os.path.exists(os.path.join(str(out), "genome_objects", "asv_unk.json"))


def test_an_empty_genome_is_not_built_even_when_every_record_is_there(tmp_path):
    """The last guard: the reps have records with functions, but the genome dicts they were
    merged from carry no feature and the vote found no usable neighbour, so the build would be
    an empty genome. It is abandoned instead, and nothing of it is left on disk."""
    w = TV.make_world(tmp_path, name="empty")
    with open(os.path.join(w["cache"], "8.1.json"), "w") as fh:
        json.dump(TV.src("8.1", []), fh)                  # no feature in the merged dict ...
    F.write_record(TV.fv1("8.1", [(AB, 1)]), w["records"])  # ... but a record with one
    rec = TV.record([TV.sel("8.1", 0.99, "Sp eight", 1)],
                    [TV.dec(1, "4.1", 0.99, "Sp four"), TV.dec(2, "5.1", 0.98, "Sp five")])
    w["audit"]["asv_empty"] = rec
    store = store_over(w, ["8.1", "4.1"])
    out = tmp_path / "empty_out"
    with pytest.raises(RuntimeError) as e:
        TV.build_one(w, str(out), "asv_empty", BSG.ContentContext("vote", store=store, key="role"))
    assert "no feature" in str(e.value) and "empty genome is not built" in str(e.value)
    for rel in ("asv_empty.json", "genome_objects/asv_empty.json", "taxonomies/asv_empty.json"):
        assert not os.path.exists(os.path.join(str(out), rel)), rel


def test_require_records_names_what_is_wrong(tmp_path):
    """FunctionStore.require and its mapping counterpart raise the two errors apart, so a caller
    can tell 'no record' from 'a record with nothing in it'."""
    w = unknown_world(tmp_path, "req", rep="9.9", feats=[], record=True)
    store = store_over(w, ["1.1", "9.9"])
    assert set(store.require(["1.1"], "role")) == {"1.1"}
    with pytest.raises(F.KeyNotCarried):
        store.require(["9.9"], "role", what="built rep")
    with pytest.raises(F.MissingGenome):
        store.require(["404.1"], "role")
    # the same two over a plain {gid: set} mapping (pfunc_strings' own entry point)
    assert PS.require_records({"a": {"x"}}, ["a"], "role") == {"a": {"x"}}
    with pytest.raises(F.KeyNotCarried):
        PS.require_records({"a": set()}, ["a"], "role")
    with pytest.raises(F.MissingGenome):
        PS.require_records({"a": {"x"}}, ["b"], "role")


# =========================================================================== the out-dir guard
def _manifest_dir(tmp_path, name, **meta):
    """A directory holding nothing but a manifest with this _meta (what the guard reads)."""
    d = tmp_path / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "synthetic_genome_manifest.json").write_text(json.dumps({"_meta": meta}))
    return str(d)


def _built_as(key="role", sources=("bvbrc",), pricing="q", selection_key="pgfam"):
    """The _meta a run with these settings stamps (content_stamp + selection_stamp)."""
    pid = BSG.content_pricing_id(key, pricing)
    meta = {"content": CV.rule_id(pid if key != "pgfam" else "kn", key=key, sources=sources),
            "gene_data": BSG.selection_gene_data(selection_key)}
    if selection_key != "pgfam":
        meta["selection_key"] = {"key": selection_key}
    return meta


@pytest.mark.parametrize("built,asked,says", [
    # a function-string build: each of the four settings refuses on its own
    (dict(key="role"), dict(key="string"), "role-keyed vote build"),
    (dict(key="role"), dict(key="pgfam"), "role-keyed vote build"),
    (dict(key="role"), dict(key="role", sources=("bvbrc", "seed")), "--content-sources"),
    (dict(key="role", sources=("bvbrc", "seed")), dict(key="role"), "--content-sources"),
    (dict(key="role"), dict(key="role", pricing="e3"), "--content-pricing"),
    (dict(key="role", pricing="e3"), dict(key="role"), "--content-pricing"),
    (dict(key="role"), dict(key="role", selection_key="role"), "--selection-key"),
    (dict(key="role", selection_key="role"), dict(key="role"), "--selection-key"),
    # and the shipped pgfam build is still refused a function-keyed selection
    (dict(key="pgfam"), dict(key="pgfam", selection_key="role"), "--selection-key"),
])
def test_the_outdir_guard_refuses_other_content_settings(tmp_path, built, asked, says):
    d = _manifest_dir(tmp_path, "g" + str(abs(hash((str(built), str(asked))))),
                      **_built_as(**built))
    full = dict(dict(key="role", sources=("bvbrc",), pricing="q", selection_key="pgfam"), **asked)
    with pytest.raises(SystemExit) as e:
        BSG.content_outdir_guard(d, "vote", **full)
    assert says in str(e.value) and "Nothing was written" in str(e.value)
    # the settings the directory WAS built with always continue it
    same = dict(dict(key="role", sources=("bvbrc",), pricing="q", selection_key="pgfam"), **built)
    assert BSG.content_outdir_guard(d, "vote", **same) == "vote"


def test_the_outdir_guard_passes_what_it_cannot_know(tmp_path):
    """No manifest (a new or partial directory), an unreadable one, and an audit word that names
    no gene key ('estimated', or a manifest written before the word existed) all pass."""
    empty = tmp_path / "empty"
    empty.mkdir()
    assert BSG.content_outdir_guard(str(empty), "vote", key="role") is None
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "synthetic_genome_manifest.json").write_text("{not json")
    assert BSG.content_outdir_guard(str(bad), "vote", key="role") is None
    for gd in ("estimated", "unknown", None):
        d = _manifest_dir(tmp_path, f"gd_{gd}", content=CV.rule_id("q", key="role"), gene_data=gd)
        assert BSG.content_outdir_guard(d, "vote", key="role", selection_key="role") == "vote"
    # a union build is still refused a vote (and the reverse), as before
    u = _manifest_dir(tmp_path, "union", gene_data="bvbrc")
    assert BSG.content_outdir_guard(u, "union") == "union"
    with pytest.raises(SystemExit):
        BSG.content_outdir_guard(u, "vote", key="role")


def test_the_outdir_guard_reads_what_a_real_build_stamped(world, monkeypatch, tmp_path):
    """Against a directory a real CLI run wrote (role, E3 pricing, bvbrc+seed, role selection),
    the same four settings continue it and each changed one is refused."""
    cat = fn_catalogue(world)
    out = tmp_path / "stamped"
    TV.run_cli(world, out, monkeypatch, key="role", pfunc="kn",
               extra=["--content-pricing", "e3", "--content-catalogue", cat,
                      "--content-sources", "bvbrc+seed"])
    full = dict(key="role", sources=("bvbrc", "seed"), pricing="e3", selection_key="pgfam")
    assert BSG.content_outdir_guard(str(out), "vote", **full) == "vote"
    for change in (dict(key="string"), dict(sources=("bvbrc",)), dict(pricing="q"),
                   dict(selection_key="role")):
        with pytest.raises(SystemExit):
            BSG.content_outdir_guard(str(out), "vote", **dict(full, **change))


def test_both_builders_run_the_guard_with_every_setting():
    """The guard is only a guard if main() hands it the run's settings, not just the key."""
    for f in ("build_synthetic_genomes.py", "build_synthetic_genomes_parallel.py"):
        src = open(os.path.join(ROOT, f)).read()
        call = src.rsplit("content_outdir_guard(", 1)[1].split(")", 1)[0]
        for name in ("args.content_key", "args.content_sources", "args.content_pricing",
                     "args.selection_key"):
            assert name in call, (f, name)


def test_the_parallel_builder_exposes_the_same_flags():
    import argparse as _a
    ap = _a.ArgumentParser(add_help=False)
    BSG.add_content_args(ap)
    BSG.add_selection_args(ap)
    args = ap.parse_known_args(["--content-key", "role", "--content-pricing", "e3",
                                "--content-sources", "bvbrc+seed", "--selection-key", "role"])[0]
    assert (args.content_key, args.content_pricing, args.content_sources,
            args.selection_key) == ("role", "e3", "bvbrc+seed", "role")
    assert BSG.CONTENT_SOURCE_SETS[args.content_sources] == ("bvbrc", "seed")
    # the parallel builder's main() reads exactly these names
    src = open(os.path.join(ROOT, "build_synthetic_genomes_parallel.py")).read()
    for name in ("args.content_pricing", "args.content_sources", "args.selection_key",
                 "args.content_catalogue", "BSG.add_selection_args",
                 "BSG.selection_provider", "BSG.selection_stamp", "content.annotation_stamp"):
        assert name in src, name
    assert BSGP.exact_select.__doc__ and "selection_provider" in BSGP.exact_select.__doc__


# =========================================================================== the default (2026-12-30)
def test_a_vote_with_no_key_is_the_priced_role_vote(world, monkeypatch, tmp_path):
    """Andrew, 2026-12-30: the function-string vote is the default. A vote build given no
    --content-key, --content-pricing or --pfunc is --content-key role --content-pricing e3
    --pfunc kn, file for file, in both builders, and stamps it."""
    cat = fn_catalogue(world)
    for parallel in (False, True):
        d, e = tmp_path / f"nokey_{int(parallel)}", tmp_path / f"explicit_{int(parallel)}"
        md = TV.run_cli(world, d, monkeypatch, parallel=parallel, key=None, pfunc=None,
                        pricing=None, extra=["--content-catalogue", cat])
        me = TV.run_cli(world, e, monkeypatch, parallel=parallel, key="role", pfunc="kn",
                        extra=["--content-pricing", "e3", "--content-catalogue", cat])
        assert md["_meta"]["content"] == me["_meta"]["content"]
        assert CV.content_key_of(md["_meta"]["content"]) == "role"
        assert CV.content_pricing_of(md["_meta"]["content"]) == "E3[role]"
        assert md["_meta"]["pfunc"]["estimator"] == "kn" == me["_meta"]["pfunc"]["estimator"]
        assert md["_meta"]["gene_data"] == "bvbrc"               # the selection key stays pgfam
        da, de = TV.tree_digest(d), TV.tree_digest(e)
        for x in (da, de):
            x.pop("synthetic_genome_manifest.json", None)
        assert da == de and da
        assert {k: v for k, v in md.items() if k != "_meta"} == \
               {k: v for k, v in me.items() if k != "_meta"}

