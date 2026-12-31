"""--e3-n1: no E3 on a genome built from ONE source genome (Andrew's decision 5, 2026-12-30).

The pre-declared n = 1 flux test (gem_flux_validation/E3_N1_FLUX_PREDECLARE.md) found E3 at n = 1
worse than uniform p = 1 on full-length 16S and no arm better, and Andrew's rule was to omit it for
16S. The builders' --e3-n1 defaults to off: a genome built from one source genome has p = 1 on every
feature and CDS (arm A), in every key E3 prices (the pgfam key with --pfunc e3: union genomes, vote
genomes, the union genomes a vote falls back to; role/string with --content-pricing e3). n >= 2,
q and kn pricing, and the MAG pipeline's call (pfunc=None, no content) are unchanged; --e3-n1 on
reproduces the builds of 2026-12-17 to 2026-12-30, and the library default stays on.

The worlds are test_consensus_vote's (the PGFam vote and union genomes: asv_n1 is n = 1 and votes,
asv_d6 is n = 1 and falls back to the union genome, asv_n2 is n = 2) and test_consensus_vote_strings'
(role key; asv_r1, n = 1, is added here), with test_integration_strings' function-namespace
catalog and test_build_e3's retro-tool helpers.
"""
import copy
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import build_synthetic_genomes as BSG  # noqa: E402
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import consensus_vote as CV  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import pfunc_strings as PS  # noqa: E402
import reweight_build_e3 as R  # noqa: E402
import upload_kbase_genomes as U  # noqa: E402
import test_build_e3 as TBE  # noqa: E402
import test_consensus_vote as TCV  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402
import test_integration_strings as TIS  # noqa: E402

rb, jl, files = TCV.rb, TCV.jl, TCV.files


@pytest.fixture
def world(tmp_path):
    return TCV.make_world(tmp_path, TCV.SOURCES, TCV.PGFAM_CACHE, TCV.CATALOGUE, TCV.AUDIT)


# role world: asv_r1 = asv_n2's neighbours with one rep (1.1), so its vote runs at n = 1
R_AUDIT = {**TV.AUDIT, "asv_r1": TV.record([TV.sel("1.1", 0.99, "Sp one", 1)], TV.DECS)}


@pytest.fixture
def rworld(tmp_path):
    return TV.make_world(tmp_path, audit=R_AUDIT, name="rw")


def same_but_rule_id(a_path, b_path):
    """Two files byte-identical, or (a vote provenance) equal once content.rule_id, the run's
    stamp, which names the setting, is set aside."""
    if rb(a_path) == rb(b_path):
        return True
    a, b = jl(a_path), jl(b_path)
    for x in (a, b):
        (x.get("content") or {}).pop("rule_id", None)
    return a == b


def probs(genome):
    """Every feature and CDS probability of a genome dict."""
    return [x.get("probability") for c in ("features", "cdss") for x in genome.get(c) or ()]


def e3_ctx(w, out, e3_n1, extra=None):
    return BSG.prepare_pfunc(TCV.AUDIT, str(out), mode="e3", pgfam_cache=w["pgfam"],
                             catalogue=w["catalogue"], fetch=False, taxdb=None, log=None,
                             extra_genomes=extra, e3_n1=e3_n1)


def vote_ctx(w, out, pfunc, e3_n1):
    return BSG.prepare_content(TCV.AUDIT, str(out), mode="vote", pfunc=pfunc,
                               pgfam_cache=w["pgfam"], fetch=False, fetch_donors=False, log=None,
                               e3_n1=e3_n1)


def lib_build(w, out, asv, e3_n1, vote=True):
    pf, _ = e3_ctx(w, out, e3_n1, extra=BSG.content_required_genomes(TCV.AUDIT) if vote else None)
    ct = vote_ctx(w, out, pf, e3_n1)[0] if vote else None
    return TCV.build_one(out, asv, w["cache"], pfunc=pf, content=ct)


# =========================================================================== stamps
def test_on_stamps_what_was_stamped_and_off_names_p_1_at_n_1():
    assert P.E3_N1_DEFAULT == "on" and P.E3_N1_MODES == ("off", "on")
    # on: every stamp is the one written before the setting existed
    assert CV.rule_id("e3", e3_n1="on") == CV.RULE_ID
    assert CV.rule_id("E3[role]", key="role", e3_n1="on").endswith("|p=E3[role](n>=1)")
    assert CV.pricing_id("e3", 2, e3_n1="on") == "p=E3(n>=2)/initial(n<2)"
    # off: p = 1 at n = 1 in the E3 tails only
    assert CV.pricing_id("e3", 1, e3_n1="off") == "p=E3(n>=2)/1(n=1)"
    assert CV.pricing_id("e3", 2, e3_n1="off") == "p=E3(n>=2)/1(n=1)"
    assert CV.pricing_id("e3", 3, e3_n1="off") == "p=E3(n>=3)/initial(2<=n<3)/1(n=1)"
    assert CV.pricing_id("e3", 1, "genome", e3_n1="off") == "p=E3[dedup=genome](n>=2)/1(n=1)"
    assert CV.rule_id("E3[role]", key="role", e3_n1="off").endswith("|p=E3[role](n>=2)/1(n=1)")
    for k in CV.STRING_KEYS:                       # q and kn run no E3: nothing to name
        assert CV.rule_id("q", key=k, e3_n1="off") == CV.rule_id("q", key=k)
    assert CV.rule_id("kn", e3_n1="off") == CV.rule_id("kn")
    # read back
    off = CV.rule_id("e3", e3_n1="off")
    assert CV.content_e3_n1_of(off) == "off" and CV.content_pricing_of(off) == "E3"
    assert CV.content_e3_n1_of(CV.RULE_ID) == "on" and CV.content_e3_n1_of("union") is None
    assert CV.content_e3_n1_of(CV.rule_id("q", key="role")) == "on"
    with pytest.raises(ValueError):
        CV.rule_id("e3", e3_n1="bogus")
    # _meta.pfunc: 'e3_n1' only when off (absent = on)
    assert "e3_n1" not in P.estimator_metadata(e3_n1="on")
    assert P.estimator_metadata(e3_n1="off")["e3_n1"] == "off"
    assert P.estimator_metadata(e3_n1="on") == P.estimator_metadata()
    assert P.e3_n1_of({}) == "on" and P.e3_n1_of(None) == "on"
    assert "e3_n1" not in P.estimator_metadata(mode="kn", e3_n1="off")
    assert PS.estimator_metadata("role", e3_n1="off")["e3_n1"] == "off"
    assert "e3_n1" not in PS.estimator_metadata("role")


def test_the_texts_say_p_1_at_n_1_and_never_the_vote_initial_p_there():
    vote_off = CV.rule_id("e3", e3_n1="off")
    for text in (P.gating_rule_text(1, None, "off"), P.gating_rule_text(1, vote_off, "off"),
                 PS.gating_rule_text("role", 1, content=vote_off, e3_n1="off"),
                 BSG.string_vote_gating_rule("role", "E3[role]", "off"),
                 BSG.content_pricing_rule(e3_n1="off"),
                 BSG.content_pricing_rule(key="role", pricing="E3[role]", e3_n1="off")):
        assert "p = 1" in text and "n = 1" in text, text
        # E3 is not said to price n = 1 ('every selection size (n >= 1)', 'every n (n >= 1')
        assert "(n >= 1" not in text and "every selection size" not in text, text
    # on: the texts written before the setting existed
    assert P.gating_rule_text(1, None, "on") == P.gating_rule_text(1, None)
    assert BSG.content_pricing_rule(e3_n1="on") == BSG.CONTENT_PRICING_RULE
    assert BSG.string_vote_gating_rule("role", "E3[role]", "on") == \
        BSG.string_vote_gating_rule("role", "E3[role]")
    # q pricing ignores it
    assert BSG.string_vote_gating_rule("role", "q", "off") == BSG.string_vote_gating_rule("role")
    # a genome the rule set to p = 1: its own description and tags
    meta = P.estimator_metadata(e3_n1="off")
    n1 = P.n1_uniform_diag(1)
    for d in (P.probability_description(meta, n1),
              PS.probability_description(PS.estimator_metadata("role", e3_n1="off"), n1)):
        assert d == P.N1_UNIFORM_DESCRIPTION
    assert "initial" not in P.N1_UNIFORM_DESCRIPTION and "1.0" in P.N1_UNIFORM_DESCRIPTION
    # a vote genome's text also says where the values p = 1 replaced are (review 2026-12-30,
    # N1-4): its provenance keeps every feature's in 'probability_initial'; the union text does
    # not, as a union genome's k/n at n = 1 is already 1.0
    role_off_c = CV.rule_id("E3[role]", key="role", e3_n1="off")
    for d in (P.probability_description(meta, n1, content=vote_off, entry_content={"applied": True}),
              PS.probability_description(PS.estimator_metadata("role", e3_n1="off"), n1,
                                         content=role_off_c, entry_content={"applied": True})):
        assert d == P.N1_UNIFORM_VOTE_DESCRIPTION, d
    assert P.N1_UNIFORM_VOTE_DESCRIPTION.startswith(P.N1_UNIFORM_DESCRIPTION + "; ")
    assert "'probability_initial'" in P.N1_UNIFORM_VOTE_DESCRIPTION
    # the union genome a vote falls back to keeps the union text
    assert P.probability_description(meta, n1, content=vote_off,
                                     entry_content={"applied": False}) == P.N1_UNIFORM_DESCRIPTION
    for d in (P.probability_description(meta), P.probability_description(meta, content=vote_off)):
        assert "p = 1 on every feature" in d and "n = 1" in d
    assert U.probability_estimator_tag(n1, {"applied": True}).startswith("1.0 (n = 1")
    assert U.probability_estimator_tag(n1).startswith("1.0 (n = 1")
    role_off = CV.rule_id("E3[role]", key="role", e3_n1="off")
    assert U.string_estimator_tag(role_off, n1, {"applied": True}).startswith("1.0 (n = 1")
    assert "--e3-n1 off" in U.string_builder_options(role_off, "bvbrc")
    assert "--e3-n1 on" in U.string_builder_options(CV.rule_id("E3[role]", key="role"), "bvbrc")
    assert "--e3-n1" not in U.string_builder_options(CV.rule_id("q", key="role"), "bvbrc")


def test_the_reason_has_its_own_bucket():
    assert BSG.reason_bucket(P.N1_UNIFORM_REASON) == P.N1_UNIFORM_REASON
    assert not P.N1_UNIFORM_REASON.startswith("n_built")
    c = BSG.pfunc_counts([{"pfunc": BSG.pfunc_summary(P.n1_uniform_diag(1))},
                          {"pfunc": {"applied": False, "reason": "n_built 1 < min_n 2"}}])
    assert c["not_applied_by_reason"] == {P.N1_UNIFORM_REASON: 1, "n_built < min_n": 1}


def test_the_cli_default_is_off_and_on_is_accepted():
    import argparse
    ap = argparse.ArgumentParser()
    BSG.add_pfunc_args(ap, default=None)
    assert ap.parse_args([]).e3_n1 == "off" and ap.parse_args(["--e3-n1", "on"]).e3_n1 == "on"
    with pytest.raises(SystemExit):
        ap.parse_args(["--e3-n1", "maybe"])
    # the d100 pipeline's default follows the builders' (the tests read the shell's constant)
    txt = open(os.path.join(ROOT, "deployment_d100", "d100_pipeline.sh")).read()
    assert "E3_N1_DEFAULT=off" in txt and "E3_N1=${E3_N1:-$E3_N1_DEFAULT}" in txt
    for f in ("run_codif_vote_d100.sh", "run_emilykin_vote_d100.sh"):   # the 12-18 PGFam vote
        assert "export E3_N1=on" in open(os.path.join(ROOT, "deployment_d100", f)).read()


# =========================================================================== PGFam key, library
def test_a_pgfam_vote_genome_at_n_1_is_p_1_and_E3_is_not_run(world, monkeypatch):
    on = lib_build(world, world["tmp"] / "on", "asv_n1", "on")
    calls = []
    real = P.reweight_asv

    def spy(genome, rec, sources, store, cat, n_built, *a, **k):
        calls.append(int(n_built))
        return real(genome, rec, sources, store, cat, n_built, *a, **k)
    monkeypatch.setattr(P, "reweight_asv", spy)
    off = lib_build(world, world["tmp"] / "off", "asv_n1", "off")
    assert calls == []                                       # no E3 at n = 1
    for k in ("root", "genome_objects"):
        g_off = jl(files(world["tmp"] / "off", "asv_n1")[k])
        assert set(probs(g_off)) == {1.0}
        assert TBE.only_probabilities_differ(rb(files(world["tmp"] / "on", "asv_n1")[k]),
                                             rb(files(world["tmp"] / "off", "asv_n1")[k]))
    prov = jl(files(world["tmp"] / "off", "asv_n1")["provenance"])
    prov_on = jl(files(world["tmp"] / "on", "asv_n1")["provenance"])
    root = jl(files(world["tmp"] / "off", "asv_n1")["root"])
    fn = {f["id"]: f["functions"][0] for f in root["features"]}
    # the vote's initial p of every feature is kept, and is what E3 replaced in the on build
    assert {fn[f]: v for f, v in prov["probability_initial"].items()} == \
        {f_: TCV.INITIAL[f_] for f_ in fn.values()}
    assert all(prov["probability_initial"][f] == v
               for f, v in prov_on["probability_initial"].items())
    assert prov["pfunc"]["n1_uniform"] and prov["pfunc"]["reason"] == P.N1_UNIFORM_REASON
    assert off["content"]["applied"] and off["content"]["e3_n1"] == "off"
    assert off["content"]["pricing"] == {"n1_uniform": len(fn)}
    assert off["pfunc"]["n1_uniform"] and not off["pfunc"]["applied"]
    assert off["pfunc"]["e3_n1"] == "off" and on["pfunc"]["applied"]
    assert off["content"]["rule_id"] == CV.rule_id("e3", e3_n1="off")


def test_n_2_and_up_is_byte_identical_off_and_on(world):
    for vote in (True, False):
        e = {m: lib_build(world, world["tmp"] / f"{m}{vote}", "asv_n2", m, vote=vote)
             for m in ("off", "on")}
        for k in ("root", "genome_objects"):
            assert rb(files(world["tmp"] / f"off{vote}", "asv_n2")[k]) == \
                rb(files(world["tmp"] / f"on{vote}", "asv_n2")[k]), (vote, k)
        # the provenance too, apart from the run's stamp (content.rule_id) in a vote build
        assert same_but_rule_id(files(world["tmp"] / f"off{vote}", "asv_n2")["provenance"],
                                files(world["tmp"] / f"on{vote}", "asv_n2")["provenance"])
        if not vote:
            assert rb(files(world["tmp"] / f"off{vote}", "asv_n2")["provenance"]) == \
                rb(files(world["tmp"] / f"on{vote}", "asv_n2")["provenance"])
        if vote:      # the entry differs only in the rule id the run stamps
            e["off"]["content"].pop("rule_id"), e["on"]["content"].pop("rule_id")
        assert e["off"] == e["on"]


def test_a_union_genome_at_n_1_is_the_kn_build_and_the_vote_fallback_too(world, monkeypatch):
    """asv_n1 as a union genome and asv_d6 (n = 1, the vote falls back to the union genome):
    under off E3 is not run and the genome files are the k/n build's, byte for byte."""
    monkeypatch.setattr(P, "reweight_asv", lambda *a, **k: (_ for _ in ()).throw(
        AssertionError("E3 must not run at n = 1")))
    kn = BSG.PfuncContext("kn")
    for asv, vote in (("asv_n1", False), ("asv_d6", True)):
        TCV.build_one(world["tmp"] / f"kn_{asv}", asv, world["cache"], pfunc=kn)
        pf, _ = e3_ctx(world, world["tmp"] / f"off_{asv}", "off",
                       extra=BSG.content_required_genomes(TCV.AUDIT) if vote else None)
        ct = vote_ctx(world, world["tmp"] / f"off_{asv}", pf, "off")[0] if vote else None
        e = TCV.build_one(world["tmp"] / f"off_{asv}", asv, world["cache"], pfunc=pf, content=ct)
        for k in ("root", "genome_objects"):
            assert rb(files(world["tmp"] / f"off_{asv}", asv)[k]) == \
                rb(files(world["tmp"] / f"kn_{asv}", asv)[k]), (asv, k)
            assert set(probs(jl(files(world["tmp"] / f"off_{asv}", asv)[k]))) == {1.0}
        prov = jl(files(world["tmp"] / f"off_{asv}", asv)["provenance"])
        assert "probability_kn" not in prov and "pfunc" not in prov
        assert e["pfunc"]["n1_uniform"] and e["pfunc"]["n_features_changed"] == 0
        if vote:
            assert not e["content"]["applied"]


def test_the_mag_call_shape_ignores_the_setting(world):
    """mag_pipeline calls build_for_asv with pfunc=None and no content: the --e3-n1 rule cannot
    reach it (the same files as a k/n context, at n = 1 and n = 2)."""
    for asv in ("asv_n1", "asv_n2"):
        a = TCV.build_one(world["tmp"] / "none", asv, world["cache"], pfunc=None, content=None)
        b = TCV.build_one(world["tmp"] / "kn", asv, world["cache"], pfunc=BSG.PfuncContext("kn"))
        assert a == b and "pfunc" not in a
        for k in ("root", "genome_objects", "provenance"):
            assert rb(files(world["tmp"] / "none", asv)[k]) == rb(files(world["tmp"] / "kn", asv)[k])


def test_mismatched_settings_are_refused_before_anything_is_written(world):
    pf, _ = e3_ctx(world, world["tmp"] / "m", "on", extra=BSG.content_required_genomes(TCV.AUDIT))
    with pytest.raises(ValueError, match="e3_n1"):
        vote_ctx(world, world["tmp"] / "m", pf, "off")
    ct = vote_ctx(world, world["tmp"] / "m", pf, "on")[0]
    ct.e3_n1 = "off"
    with pytest.raises(ValueError, match="--e3-n1"):
        TCV.build_one(world["tmp"] / "mx", "asv_n1", world["cache"], pfunc=pf, content=ct)
    assert not os.path.exists(world["tmp"] / "mx" / "asv_n1.json")
    with pytest.raises(ValueError):
        BSG.PfuncContext("kn", e3_n1="maybe")


# =========================================================================== PGFam key, CLI
def test_the_cli_default_prices_n_1_at_p_1_and_on_reproduces_e3_at_n_1(world, monkeypatch):
    m = {}
    for name, e3n1, parallel in (("def_s", None, False), ("def_p", None, True),
                                 ("on_s", "on", False)):
        m[name] = TCV.run_cli(world, world["tmp"] / name, monkeypatch, parallel=parallel,
                              e3_n1=e3n1)
    for name in ("def_s", "def_p"):
        meta = m[name]["_meta"]
        assert meta["content"] == CV.rule_id("e3", e3_n1="off")
        assert meta["pfunc"]["e3_n1"] == "off" and meta["content_meta"]["e3_n1"] == "off"
        assert "p = 1" in meta["pfunc"]["gating_rule"]
        assert m[name]["asv_n1"]["pfunc"]["n1_uniform"]
        assert set(probs(jl(world["tmp"] / name / "asv_n1.json"))) == {1.0}
    assert m["on_s"]["_meta"]["content"] == CV.RULE_ID and "e3_n1" not in m["on_s"]["_meta"]["pfunc"]
    for a in TCV.BUILT:                                    # serial == parallel, n = 1 included
        for k in ("root", "genome_objects", "provenance"):
            assert rb(files(world["tmp"] / "def_s", a)[k]) == rb(files(world["tmp"] / "def_p", a)[k])
        assert m["def_s"][a] == m["def_p"][a]
    for k in ("root", "genome_objects", "provenance"):     # n >= 2: off == on (but the stamp)
        assert same_but_rule_id(files(world["tmp"] / "def_s", "asv_n2")[k],
                                files(world["tmp"] / "on_s", "asv_n2")[k]), k
    for k in ("root", "genome_objects"):
        assert rb(files(world["tmp"] / "def_s", "asv_n2")[k]) == \
            rb(files(world["tmp"] / "on_s", "asv_n2")[k])


def test_the_out_dir_guard_refuses_a_second_setting(world, monkeypatch):
    TCV.run_cli(world, world["tmp"] / "g", monkeypatch, e3_n1="off")
    with pytest.raises(SystemExit, match="--e3-n1 on"):
        TCV.run_cli(world, world["tmp"] / "g", monkeypatch, e3_n1="on")
    # a union E3 build without the key reads as on (every build before 2026-12-30)
    TCV.run_cli(world, world["tmp"] / "u", monkeypatch, content="union", e3_n1="on")
    assert "e3_n1" not in jl(world["tmp"] / "u" / "synthetic_genome_manifest.json")["_meta"]["pfunc"]
    with pytest.raises(SystemExit, match="--e3-n1 off"):
        TCV.run_cli(world, world["tmp"] / "u", monkeypatch, content="union", e3_n1="off")
    # kn runs no E3: nothing to compare
    assert BSG.content_outdir_guard(str(world["tmp"] / "u"), "union", pfunc="kn", e3_n1="off") \
        == "union"
    # the library call without e3_n1 compares nothing (its callers are unchanged)
    assert BSG.content_outdir_guard(str(world["tmp"] / "g"), "vote") == "vote"


def test_reweight_build_e3_copies_n_1_under_off(world, monkeypatch):
    w = {**world}
    TBE.run_serial(w, w["tmp"] / "s_kn", "kn", monkeypatch)
    src = w["tmp"] / "s_kn"
    on_rc, on = TBE.retro(w, src, w["tmp"] / "r_on", extra=["--e3-n1", "on"])
    off_rc, off = TBE.retro(w, src, w["tmp"] / "r_off", extra=["--e3-n1", "off"])
    assert on_rc == off_rc == 0
    assert on["asv_n1"]["pfunc"]["applied"] and off["asv_n1"]["pfunc"]["n1_uniform"]
    for k in ("root", "genome_objects", "provenance"):
        assert rb(files(w["tmp"] / "r_off", "asv_n1")[k]) == rb(files(src, "asv_n1")[k])
        assert rb(files(w["tmp"] / "r_off", "asv_n2")[k]) == rb(files(w["tmp"] / "r_on", "asv_n2")[k])
    assert off["_meta"]["pfunc"]["e3_n1"] == "off"


# =========================================================================== role key
def role_build(w, out, asv, e3_n1, pricing="e3"):
    kw = {"content_catalogue": TIS.fn_catalogue(w)} if pricing == "e3" else {}
    ct, _ = BSG.prepare_content(w["audit"], str(out), mode="vote", key="role",
                                function_dirs=[w["records"]], function_index=w["index"],
                                pricing=pricing, log=None, e3_n1=e3_n1, **kw)
    return TV.build_one(w, out, asv, ct, pfunc=BSG.PfuncContext("kn"))


def test_a_role_vote_genome_at_n_1_is_p_1_and_its_hook_is_not_called(rworld, monkeypatch):
    on = role_build(rworld, rworld["tmp"] / "on", "asv_r1", "on")
    assert on["content"]["applied"] and on["pfunc"]["applied"]
    seen = []
    real = PS.reweight_asv

    def spy(genome, rec, sources, store, cat, n_built, *a, **k):
        seen.append(int(n_built))
        return real(genome, rec, sources, store, cat, n_built, *a, **k)
    monkeypatch.setattr(PS, "reweight_asv", spy)
    off = role_build(rworld, rworld["tmp"] / "off", "asv_r1", "off")
    assert seen == []
    assert off["content"]["applied"] and off["pfunc"]["n1_uniform"]
    assert off["content"]["rule_id"].endswith("|p=E3[role](n>=2)/1(n=1)")
    d = files(rworld["tmp"] / "off", "asv_r1")
    for k in ("root", "genome_objects"):
        assert set(probs(jl(d[k]))) == {1.0}
    prov = jl(d["provenance"])
    assert set(prov["probability_initial"]) == {f["id"] for f in jl(d["root"])["features"]}
    # n = 2: off == on, byte for byte, and the hook runs
    for m in ("off", "on"):
        role_build(rworld, rworld["tmp"] / f"{m}2", "asv_n2", m)
    assert 2 in seen
    for k in ("root", "genome_objects", "provenance"):
        assert same_but_rule_id(files(rworld["tmp"] / "off2", "asv_n2")[k],
                                files(rworld["tmp"] / "on2", "asv_n2")[k]), k
    for k in ("root", "genome_objects"):
        assert rb(files(rworld["tmp"] / "off2", "asv_n2")[k]) == \
            rb(files(rworld["tmp"] / "on2", "asv_n2")[k])


def test_a_role_vote_priced_by_q_is_unchanged(rworld):
    for m in ("off", "on"):
        role_build(rworld, rworld["tmp"] / f"q{m}", "asv_r1", m, pricing="q")
    for k in ("root", "genome_objects", "provenance"):     # q runs no E3: same stamp, same files
        assert rb(files(rworld["tmp"] / "qoff", "asv_r1")[k]) == \
            rb(files(rworld["tmp"] / "qon", "asv_r1")[k])
    assert set(probs(jl(rworld["tmp"] / "qoff" / "asv_r1.json"))) != {1.0}   # the vote's q kept


def test_the_role_cli_default_is_the_priced_role_vote_with_p_1_at_n_1(rworld, monkeypatch):
    cat = TIS.fn_catalogue(rworld)
    m = TV.run_cli(rworld, rworld["tmp"] / "d", monkeypatch, key=None, pfunc=None, pricing=None,
                   extra=["--content-catalogue", cat])
    meta = m["_meta"]
    assert CV.content_key_of(meta["content"]) == "role"
    assert meta["content"].endswith("|p=E3[role](n>=2)/1(n=1)")
    assert m["asv_r1"]["pfunc"]["n1_uniform"] and m["asv_n2"]["pfunc"]["applied"]
    assert set(probs(jl(rworld["tmp"] / "d" / "asv_r1.json"))) == {1.0}
    assert meta["content_meta"]["pricing_estimator"]["e3_n1"] == "off"
    assert "p = 1" in meta["pfunc"]["gating_rule"]


def test_a_pgfam_vote_upload_names_the_flags_its_mapping_provenance_names():
    """Review 2026-12-30 (F1): since the role key and --e3-n1 off became the defaults, a bare
    '--content vote' in the KBase provenance 'method' describes another build. A PGFam vote
    object names --content-key pgfam, its --pfunc and (E3) its --e3-n1, the same text
    write_mapping_provenance.build_method_text prints for the build."""
    UW = TCV._worktree_module("upload_kbase_genomes")
    WMP = TCV._worktree_module("write_mapping_provenance")
    s = {"selected": [{"genome_id": "1.1", "organism": "o", "identity": 0.99, "role": "anchor",
                       "taxon_id": 1}], "tier": "species", "best_identity": 0.99, "flags": [],
         "asv_len": 400}
    prov = {"pipeline": {"git": {"commit": "c"}}}
    ann = BSG.ANNOTATION_STAMP
    for pm, rule, want in (
            (P.estimator_metadata(content=CV.rule_id("e3", e3_n1="on"), e3_n1="on"),
             CV.rule_id("e3", e3_n1="on"), "--content-key pgfam --pfunc e3 --e3-n1 on"),
            (P.estimator_metadata(content=CV.rule_id("e3", e3_n1="off"), e3_n1="off"),
             CV.rule_id("e3", e3_n1="off"), "--content-key pgfam --pfunc e3 --e3-n1 off"),
            (P.estimator_metadata(mode="kn"), CV.rule_id("kn"), "--content-key pgfam --pfunc kn")):
        assert UW.pgfam_vote_builder_options(pm) == want
        for ec in ({"applied": True}, {"applied": False, "reason": "no usable neighbour (x)"}):
            m = UW.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=pm, annotation=ann,
                                 content=rule, entry_content=ec,
                                 donor_genomes=["1.1"] if ec["applied"] else None)[0]["method"]
            assert m.endswith(f"build_synthetic_genomes_parallel.py --content vote {want} "
                              "(consensus_vote.py)"), m
        wm = WMP.build_method_text({"pfunc": pm, "annotation": ann, "content": rule})
        assert wm.startswith(f"build_synthetic_genomes_parallel.py --content vote {want}: "), wm
    # a union build's method is unchanged (no vote flags)
    pu = P.estimator_metadata()
    mu = UW.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=pu, annotation=ann)[0]
    assert "--content" not in mu["method"]
