"""Offline tests for the NEAR-EMPTY rule (--content-near-empty drop; Andrew, 2026-12-28: the
BV-BRC genomes still near-empty after the local RASTtk re-annotation are left out of the vote).

What is tested: the store's predicate (function_strings.is_near_empty / near_empty), the vote's
drop-and-count (consensus_vote.split_near_empty, vote_strings), the pricing's matching filter
(pfunc_strings.filter_near_empty), the builder's flag, stamp, preflight and out-dir guard, and the
uploader's gate and builder-options text. The world is test_consensus_vote_strings.make_world with
two genomes added: 7.1, whose record carries function names but no PGFam row (near-empty, and
still a real annotation), and 8.1, whose record carries ONE function WITH a PGFam row (small but
not near-empty: the 191 such records in the real store must not be dropped). The network is never
touched. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_near_empty.py
"""
import copy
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
import pfunc_strings as PS  # noqa: E402
import upload_kbase_genomes as UP  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402

THETA = "Theta (EC 3.3.3.3)"
IOTA = "Iota"
# 7.1: names, no PGFam row  -> near-empty.   8.1: one name, a PGFam row -> NOT near-empty.
FEATS = {**TV.FEATS, "7.1": [(THETA, None), (IOTA, None)], "8.1": [(IOTA, 7)]}
# asv_ne: reps 1.1 + 2.1, relatives 6.1 (PGFams), 7.1 (near-empty) and 8.1 (small, with a PGFam),
# all at identity 0.99, so every weight is 1 and the shares are exact.
DECS = [TV.dec(1, "1.1", 0.99, "Sp one"), TV.dec(2, "2.1", 0.99, "Sp two"),
        TV.dec(3, "6.1", 0.99, "Sp six"), TV.dec(4, "7.1", 0.99, "Sp seven"),
        TV.dec(5, "8.1", 0.99, "Sp eight")]
AUDIT = {
    "asv_ne": TV.record([TV.sel("1.1", 0.99, "Sp one", 1), TV.sel("2.1", 0.99, "Sp two", 2)], DECS),
    # a BUILT REP that is itself near-empty: counted, never dropped (its genes are its own)
    "asv_rep": TV.record([TV.sel("7.1", 0.99, "Sp seven", 1)],
                         [TV.dec(1, "7.1", 0.99, "Sp seven"), TV.dec(2, "6.1", 0.99, "Sp six")]),
}


def world(tmp_path, name="ne"):
    return TV.make_world(tmp_path, feats=FEATS, audit=AUDIT, name=name)


@pytest.fixture
def w(tmp_path):
    return world(tmp_path)


def store_of(w, gids=None):
    st = F.FunctionStore(dirs=[w["records"]], index=w["index"], log=None, accept=("bvbrc",))
    st.ensure(sorted(gids or FEATS))
    return st


def ctx_of(w, near_empty=CV.NEAR_EMPTY_DEFAULT, key="role", **kw):
    return BSG.ContentContext("vote", store=store_of(w), key=key, near_empty=near_empty, **kw)


def genome(out, asv):
    return TV.jl(os.path.join(str(out), "genome_objects", f"{asv}.json"))


def fn_catalogue(w):
    """The function-namespace clade catalogue of this world (4-tuples), as the pricing reads it:
    7.1 is a member of the reps' family, so the hook must drop it as a member too."""
    p = os.path.join(str(w["tmp"]), "fn_catalogue.json")
    genomes = {g: [int(g.split(".")[0]), "Gen", "Fam", "Ord"] for g in FEATS}
    with open(p, "w") as fh:
        json.dump({"_meta": {"generated": "2026-12-28T01:00:00-0600",
                             "store": PS.store_digest([w["records"]])},
                   "genomes": genomes, "taxa": {}}, fh)
    return p


# =========================================================================== the predicate
def test_the_predicate_is_no_pgfam_row_and_few_functions(w):
    st = store_of(w)
    assert st.is_near_empty("7.1") and st.is_near_empty("4.1")        # names only / nothing at all
    assert not st.is_near_empty("8.1")                                # one name, but a PGFam row
    assert not any(st.is_near_empty(g) for g in ("1.1", "2.1", "3.1", "6.1"))
    assert st.near_empty(["8.1", "7.1", "1.1", "4.1"]) == ["4.1", "7.1"]
    # the boundary is on the function count, and a genome with no record is not judged here
    assert st.is_near_empty("7.1", max_functions=3) and not st.is_near_empty("7.1", max_functions=2)
    with pytest.raises(F.MissingGenome):
        st.is_near_empty("5.1")
    assert st.near_empty(["5.1"]) == []                               # left out, not an error
    assert F.NEAR_EMPTY_MAX_FUNCTIONS == 100


def test_the_predicate_reads_the_index_not_the_record(w, monkeypatch):
    st = store_of(w)
    monkeypatch.setattr(st, "record", lambda *a, **k: pytest.fail("the predicate opened a record"))
    assert st.is_near_empty("7.1") and not st.is_near_empty("1.1")


# =========================================================================== the rule id
def test_keep_adds_no_field_and_drop_is_named_and_read_back():
    plain = CV.rule_id("q", key="role")
    assert CV.rule_id("q", key="role", near_empty="keep") == plain
    assert CV.content_near_empty_of(plain) == "keep"                  # every stamp written so far
    drop = CV.rule_id("q", key="role", near_empty="drop")
    assert drop == plain.replace("|p=q(n>=1)", "|near_empty=drop|p=q(n>=1)")
    assert CV.content_near_empty_of(drop) == "drop"
    both = CV.rule_id("q", key="role", sources=("bvbrc", "rasttk_local"), near_empty="drop")
    assert "sources=bvbrc+rasttk_local|near_empty=drop" in both
    assert (CV.content_sources_of(both), CV.content_near_empty_of(both),
            CV.content_key_of(both), CV.content_pricing_of(both)) == \
        (("bvbrc", "rasttk_local"), "drop", "role", "q")
    assert CV.content_near_empty_of(CV.RULE_ID) == "keep"
    assert CV.content_near_empty_of("union") is None


def test_the_rule_needs_a_function_string_key():
    with pytest.raises(ValueError, match="function-string key"):
        CV.rule_id("e3", key="pgfam", near_empty="drop")
    with pytest.raises(ValueError, match="function-string key"):
        CV.check_near_empty("drop", key="pgfam")
    with pytest.raises(ValueError, match="near-empty rule"):
        CV.check_near_empty("skip")
    assert CV.check_near_empty(None) == "keep" and CV.check_near_empty("drop") == "drop"
    assert CV.check_near_empty("drop", key="role") == "drop"


# =========================================================================== the split
def test_the_split_drops_only_near_empty_records_with_one_reason_each(w):
    st = store_of(w)
    nb = [("1.1", 1.0), ("7.1", 0.5), ("5.1", 0.25), ("8.1", 0.125)]
    assert CV.split_near_empty(nb, st, "keep") == (nb, [])
    ok, dropped = CV.split_near_empty(nb, st, "drop")
    assert ok == [("1.1", 1.0), ("5.1", 0.25), ("8.1", 0.125)]        # 5.1 has NO record: kept here
    assert dropped == [("7.1", 0.5)]
    # and keep_filter is the one place that counts the genome without a record
    _kept, kd = CV.keep_filter(ok, st.view("role"))
    assert kd["n_missing"] == 1


# =========================================================================== the vote
def test_the_vote_drops_counts_and_renormalizes(w, tmp_path):
    keep = TV.build_one(w, str(tmp_path / "k"), "asv_ne", ctx_of(w))
    drop = TV.build_one(w, str(tmp_path / "d"), "asv_ne", ctx_of(w, "drop"))
    ck, cd = keep["content"], drop["content"]
    assert ck["n_neighbours"] == 5 and cd["n_neighbours"] == 4
    assert "near_empty" not in ck and "n_refused_near_empty" not in ck   # unchanged without the flag
    assert (cd["near_empty"], cd["n_refused_near_empty"], cd["refused_near_empty"]) == \
        ("drop", 1, ["7.1"])
    assert cd["refused_near_empty_weight_share"] == pytest.approx(1 / 5)
    assert cd["n_near_empty_reps"] == 0 and cd["near_empty_reps"] == []
    # the full diagnostics (provenance) count the neighbours before any gate
    full = TV.jl(os.path.join(str(tmp_path / "d"), "provenance", "asv_ne.json"))["content"]
    assert full["n_raw_before_source_filter"] == 5 and full["n_refused_source"] == 0
    # 7.1's two names won the vote on 5 relatives (q 0.2 each? no: they are its own, so q = 0.2)
    # -- what matters is the q of a value the others carry: Beta is on 3 of 5 and 3 of 4
    gk = {f["functions"][0]: f["probability"] for f in genome(tmp_path / "k", "asv_ne")["features"]}
    gd = {f["functions"][0]: f["probability"] for f in genome(tmp_path / "d", "asv_ne")["features"]}
    assert gk["Beta"] == pytest.approx(3 / 5) and gd["Beta"] == pytest.approx(3 / 4)
    assert THETA not in gk and THETA not in gd       # q 1/5 and 0: below the threshold either way
    # and a value on exactly half of the relatives left crosses the threshold only once the
    # near-empty one is out: GD is on 2 of 5 (0.4, lost) and on 2 of 4 (0.5, won)
    assert TV.GD not in gk and gd[TV.GD] == pytest.approx(2 / 4)


def test_a_near_empty_built_rep_is_exempt_and_keeps_its_own_functions(w, tmp_path):
    """The genome is MADE OF its built references, so the rule must never take one out of the
    vote it anchors: a rep is its own rank-1 neighbour, and dropping it would leave the genome
    without the functions only that reference carries, under a stamp that names it as a source."""
    k = TV.build_one(w, str(tmp_path / "rk"), "asv_rep", ctx_of(w, "keep"))
    d = TV.build_one(w, str(tmp_path / "rd"), "asv_rep", ctx_of(w, "drop"))
    c = d["content"]
    assert c["applied"] and c["n_near_empty_reps"] == 1 and c["near_empty_reps"] == ["7.1"]
    # exempt: the rep is NOT among the relatives the rule refused
    assert c["n_refused_near_empty"] == 0 and c["refused_near_empty"] == []
    fk = {f["functions"][0]: f["probability"]
          for f in genome(tmp_path / "rk", "asv_rep")["features"]}
    fd = {f["functions"][0]: f["probability"]
          for f in genome(tmp_path / "rd", "asv_rep")["features"]}
    # 7.1's own names (it is the only genome that carries them) survive, and the genome is the
    # one the default build makes: the rule has nothing else to drop here
    assert THETA in fd and IOTA in fd
    assert fd == fk


def test_the_build_names_the_reps_it_built_from_to_the_vote(w, tmp_path, monkeypatch):
    """The exempt set is the ids the genome was BUILT from, passed down explicitly: leaving the
    vote to read them back out of the reference dicts makes the exemption depend on a shape the
    builder does not control."""
    seen = {}
    real = CV.vote_strings

    def spy(*a, **kw):
        seen["rep_ids"] = kw.get("rep_ids")
        return real(*a, **kw)
    monkeypatch.setattr(CV, "vote_strings", spy)
    TV.build_one(w, str(tmp_path / "rid"), "asv_rep", ctx_of(w, "drop"))
    assert seen["rep_ids"] == ["7.1"]           # not None: the kwarg is passed, not inferred


def test_an_asv_whose_vote_won_nothing_still_carries_the_rules_counts(tmp_path):
    """The vote can run, drop a near-empty relative and still reach no value at q >= 0.5. That
    raise is the builder's own, not the vote's, so it has to carry the counts across as well or
    the run total loses the ASV."""
    feats = {"1.1": [("Uno", 1)], "2.1": [("Dos", 2)], "3.1": [("Tres", 3)],
             "7.1": [(THETA, None), (IOTA, None)]}        # three disjoint relatives: every q <= 1/3
    audit = {"asv_thin": TV.record(
        [TV.sel("1.1", 0.99, "Sp one", 1)],
        [TV.dec(1, "1.1", 0.99, "Sp one"), TV.dec(2, "2.1", 0.99, "Sp two"),
         TV.dec(3, "3.1", 0.99, "Sp three"), TV.dec(4, "7.1", 0.99, "Sp seven")])}
    w2 = TV.make_world(tmp_path, feats=feats, audit=audit, name="thin")
    st = F.FunctionStore(dirs=[w2["records"]], index=w2["index"], log=None, accept=("bvbrc",))
    st.ensure(sorted(feats))
    ctx = BSG.ContentContext("vote", store=st, key="role", near_empty="drop")
    e = TV.build_one(w2, str(tmp_path / "th"), "asv_thin", ctx)
    c = e["content"]
    assert not c["applied"] and "the vote produced no feature" in c["reason"]
    assert c["near_empty"] == "drop" and c["n_refused_near_empty"] == 1
    assert c["refused_near_empty"] == ["7.1"] and c["n_near_empty_reps"] == 0
    out = CV.counts([e])
    assert out["n_relatives_refused_near_empty"] == 1
    assert out["n_asvs_not_voted_with_a_refused_near_empty_relative"] == 1


def test_a_default_builds_abstention_text_is_the_one_it_had_before_the_rule(tmp_path):
    """The reason text goes into the manifest entry and from there into the uploaded object, so
    a build that did not ask for the rule must not mention it."""
    audit = {"asv_none": TV.record([TV.sel("1.1", 0.99, "Sp one", 1)],
                                   [TV.dec(1, "9.9", 0.99, "Sp nine")])}
    w2 = TV.make_world(tmp_path, feats=FEATS, audit=audit, name="plain")
    st = store_of(w2)
    msgs = {}
    for ne in ("keep", "drop"):
        with pytest.raises(CV.NoUsableNeighbour) as e:
            CV.vote_strings(copy.deepcopy(audit["asv_none"]), [TV.src("1.1", FEATS["1.1"])],
                            st.view("role"), st, "role", near_empty=ne)
        msgs[ne] = str(e.value)
    assert msgs["keep"].endswith("this build does not accept (bvbrc))")
    assert "near-empty" not in msgs["keep"]
    assert msgs["drop"] == msgs["keep"][:-1] + ", 0 with a near-empty record)"


def test_the_run_counts_see_an_asv_whose_vote_the_rule_killed(tmp_path):
    """The ASVs where the rule changed the outcome most are the ones it left without a usable
    relative: their refusals have to reach the run total, not only the reason prose."""
    audit = {"asv_dead": TV.record([TV.sel("1.1", 0.99, "Sp one", 1)],
                                   [TV.dec(1, "7.1", 0.99, "Sp seven")])}
    w2 = TV.make_world(tmp_path, feats=FEATS, audit=audit, name="dead")
    ctx = BSG.ContentContext("vote", store=store_of(w2), key="role", near_empty="drop")
    e = TV.build_one(w2, str(tmp_path / "dd"), "asv_dead", ctx)
    c = e["content"]
    assert not c["applied"] and "1 with a near-empty record" in c["reason"]
    assert c["n_refused_near_empty"] == 1 and c["refused_near_empty"] == ["7.1"]
    out = CV.counts([e])
    assert out["n_relatives_refused_near_empty"] == 1
    assert out["n_asvs_with_a_refused_near_empty_relative"] == 1
    assert out["n_asvs_not_voted_with_a_refused_near_empty_relative"] == 1


def test_the_rule_reaches_the_e3_price_hook_through_the_cli(w, monkeypatch, tmp_path):
    """A build may stamp 'near_empty=drop' only if its PRICING dropped them too: without this
    the hook would price a genome from the very relatives the vote refused."""
    seen = {}
    real = PS.reweight_asv

    def spy(*a, **kw):
        seen["near_empty"] = kw.get("near_empty")
        return real(*a, **kw)
    monkeypatch.setattr(PS, "reweight_asv", spy)
    man = TV.run_cli(w, tmp_path / "e3", monkeypatch, key="role", pfunc="kn",
                     extra=["--content-near-empty", "drop", "--content-pricing", "e3",
                            "--content-catalogue", fn_catalogue(w)])
    assert CV.content_near_empty_of(man["_meta"]["content"]) == "drop"
    assert seen["near_empty"] == "drop"
    pf = TV.jl(tmp_path / "e3" / "provenance" / "asv_ne.json")["pfunc"]
    assert pf["near_empty"] == "drop" and pf["n_neighbours_refused_near_empty"] == 1


def test_the_pricing_exempts_a_built_rep(w):
    """filter_near_empty must leave a built rep alone, exactly as the vote does: otherwise E3
    would price the genome from fewer relatives than the vote voted with."""
    st = store_of(w)
    nb, mem, diag = PS.filter_near_empty([("7.1", 1.0), ("6.1", 1.0)], ["7.1", "8.1"], st,
                                         "drop", exempt=["7.1"])
    assert nb == [("7.1", 1.0), ("6.1", 1.0)] and mem == ["7.1", "8.1"]
    assert diag["n_neighbours_refused_near_empty"] == 0
    assert diag["n_members_refused_near_empty"] == 0


def test_every_relative_dropped_is_no_usable_neighbour(tmp_path):
    audit = {"asv_only": TV.record([TV.sel("1.1", 0.99, "Sp one", 1)],
                                   [TV.dec(1, "7.1", 0.99, "Sp seven")])}
    w = TV.make_world(tmp_path, feats=FEATS, audit=audit, name="only")
    st = store_of(w)
    with pytest.raises(CV.NoUsableNeighbour, match="1 with a near-empty record"):
        CV.vote_strings(copy.deepcopy(audit["asv_only"]), [TV.src("1.1", FEATS["1.1"])],
                        st.view("role"), st, "role", near_empty="drop")


# =========================================================================== the pricing
def test_the_pricing_drops_the_same_relatives(w):
    st = store_of(w)
    nb, mem, diag = PS.filter_near_empty([("1.1", 1.0), ("7.1", 1.0)], ["7.1", "8.1"], st, "keep")
    assert (nb, mem, diag) == ([("1.1", 1.0), ("7.1", 1.0)], ["7.1", "8.1"], {})
    nb, mem, diag = PS.filter_near_empty([("1.1", 1.0), ("7.1", 1.0), ("5.1", 2.0)],
                                         ["7.1", "8.1"], st, "drop")
    assert nb == [("1.1", 1.0), ("5.1", 2.0)] and mem == ["8.1"]
    assert (diag["n_neighbours_refused_near_empty"], diag["n_members_refused_near_empty"]) == (1, 1)
    assert diag["refused_near_empty_weight_share"] == pytest.approx(0.25)
    assert diag["n_near_empty_unknown_kept"] == 1               # 5.1, which has no record


def test_the_price_hook_carries_the_rule_into_the_diagnostics(w, tmp_path):
    hook = BSG.function_price_hook("role", fn_catalogue(w), near_empty="drop")
    assert hook.near_empty == "drop" and hook.pricing_id == "E3[role]"
    ctx = ctx_of(w, "drop", price=hook)
    e = TV.build_one(w, str(tmp_path / "p"), "asv_ne", ctx)
    pf = TV.jl(os.path.join(str(tmp_path / "p"), "provenance", "asv_ne.json"))["pfunc"]
    assert pf["near_empty"] == "drop" and pf["n_neighbours_refused_near_empty"] == 1
    assert CV.content_near_empty_of(ctx.rule_id) == "drop"


# =========================================================================== the build's stamp
def test_the_stamp_names_the_rule_and_the_records_it_left_out(w):
    ctx, meta = BSG.prepare_content(w["audit"], str(w["tmp"]), mode="vote", key="role", log=None,
                                    function_dirs=[w["records"]], function_index=w["index"],
                                    near_empty="drop")
    assert ctx.near_empty == "drop" and CV.content_near_empty_of(ctx.rule_id) == "drop"
    ne = meta["near_empty"]
    # only the records this run needs are judged (4.1 is in no decision list of this audit)
    assert ne["rule"] == "drop" and ne["records_refused"] == ["7.1"]
    assert ne["n_records_in_scope"] == len(BSG.content_required_genomes(w["audit"], key="role"))
    assert str(F.NEAR_EMPTY_MAX_FUNCTIONS) in ne["definition"]
    assert "exempt" in ne["applies_to"] and "2026-12-28" in ne["decision"]
    assert ne["sources_judged"] == ["bvbrc"]
    # this world reads no RASTtk (local) record, so the reason sentence must NOT claim the
    # records left out are the ones the re-annotation could not rescue
    assert "does not read the local RASTtk re-annotation" in ne["decision"]
    assert "exempt" in ne["records_refused_note"]
    # the world's audit selects 7.1 for asv_rep, so the stamp must say the rule did NOT take it
    # out of that ASV's vote, and name it on the right side of the split
    assert ne["records_matched_but_a_selected_reference"] == ["7.1"]
    assert ne["records_refused_as_a_relative_only"] == []
    _c0, meta0 = BSG.prepare_content(w["audit"], str(w["tmp"]), mode="vote", key="role", log=None,
                                     function_dirs=[w["records"]], function_index=w["index"])
    assert "near_empty" not in meta0                     # every build that does not ask for it


def test_the_run_counts_sum_the_rule(w, tmp_path):
    entries = [TV.build_one(w, str(tmp_path / "c"), a, ctx_of(w, "drop"))
               for a in ("asv_ne", "asv_rep")]
    out = CV.counts(entries)
    # asv_ne refuses 7.1 as a relative; asv_rep has 7.1 as its BUILT REP, which is exempt and
    # only counted, so it adds to the rep counts and not to the refusals
    assert out["n_relatives_refused_near_empty"] == 1
    assert out["n_asvs_with_a_refused_near_empty_relative"] == 1
    assert out["n_near_empty_reps"] == 1 and out["n_asvs_with_a_near_empty_rep"] == 1
    assert "n_relatives_refused_near_empty" not in CV.counts(
        [TV.build_one(w, str(tmp_path / "c2"), "asv_ne", ctx_of(w))])


# =========================================================================== guards
def test_the_rule_needs_a_vote_on_function_strings(w):
    for kw, msg in ((dict(key="pgfam"), "function-string key"), (dict(mode="union"), "vote")):
        with pytest.raises(ValueError):
            BSG.prepare_content(w["audit"], str(w["tmp"]), near_empty="drop", log=None,
                                **{"mode": "vote", **kw})
    kw = dict(key="role", function_dirs=[w["records"]], function_index=w["index"], log=None)
    with pytest.raises(SystemExit, match="annotation record"):
        BSG.content_preflight("vote", w["pgfam"], **{**kw, "key": "pgfam"}, near_empty="drop")
    with pytest.raises(SystemExit, match="no vote to leave a record out of"):
        BSG.content_preflight("union", w["pgfam"], log=None, near_empty="drop")
    pre = BSG.content_preflight("vote", w["pgfam"], **kw, near_empty="drop")
    assert pre["content_near_empty"] == "drop"
    assert BSG.content_preflight("vote", w["pgfam"], **kw)["content_near_empty"] == "keep"


def test_the_outdir_guard_keeps_the_two_runs_apart(w, tmp_path):
    for first, second in (("keep", "drop"), ("drop", "keep")):
        d = tmp_path / f"g_{first}"
        d.mkdir()
        (d / "synthetic_genome_manifest.json").write_text(json.dumps(
            {"_meta": {"content": CV.rule_id("q", key="role", near_empty=first),
                       "gene_data": "functions:role"}}))
        kw = dict(key="role", selection_key="role")
        assert BSG.content_outdir_guard(str(d), "vote", near_empty=first, **kw) == "vote"
        with pytest.raises(SystemExit, match="near-empty record"):
            BSG.content_outdir_guard(str(d), "vote", near_empty=second, **kw)


# =========================================================================== the uploader
def test_the_uploader_names_the_flag_and_checks_the_counts():
    drop = CV.rule_id("q", key="role", near_empty="drop")
    assert "--content-near-empty drop" in UP.string_builder_options(drop, "functions:role")
    assert "--content-near-empty" not in UP.string_builder_options(
        CV.rule_id("q", key="role"), "functions:role")
    ok = {"applied": True, "rule_id": drop, "n_kept_by_source": {"bvbrc": 2},
          "source_relatives_by_source": {}, "n_values_from_seed_relatives": 0, "n_functions": 3,
          "n_refused_near_empty": 1, "n_near_empty_reps": 0}
    UP.check_entry_content(drop, ok)
    for miss in ("n_refused_near_empty", "n_near_empty_reps"):
        with pytest.raises(ValueError, match=miss):
            UP.check_entry_content(drop, {k: v for k, v in ok.items() if k != miss})
    # a build that did not ask for the rule is not asked for its counts
    keep = CV.rule_id("q", key="role")
    UP.check_entry_content(keep, {**{k: v for k, v in ok.items()
                                     if k not in ("n_refused_near_empty", "n_near_empty_reps")},
                                  "rule_id": keep})


def test_the_descriptions_say_in_words_that_a_relative_was_left_out():
    """The GenomeSet description and the mapping provenance are what a reader of the uploaded
    objects sees: the rule has to be in their prose, not only inside the rule id they quote."""
    # by PATH, not by name: another test in the suite puts the LIVE tree on sys.path, and this
    # test is about THIS tree's text
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "wmp_under_test", os.path.join(ROOT, "write_mapping_provenance.py"))
    WMP = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(WMP)
    assert os.path.dirname(os.path.abspath(WMP.__file__)) == ROOT
    drop = CV.rule_id("q", key="role", near_empty="drop")
    keep = CV.rule_id("q", key="role")
    td = UP.string_sources_text(drop)
    tk = UP.string_sources_text(keep)
    assert "near-empty" in td and "left out of the vote" in td
    assert str(F.NEAR_EMPTY_MAX_FUNCTIONS) in td
    assert "near-empty" not in tk                      # the default build's text is unchanged
    # and the same sentence reaches mapping_provenance.json, which quotes this helper
    man = {"content": drop, "gene_data": "functions:role", "pfunc": {"estimator": "q"}}
    assert "near-empty" in WMP.build_method_text(man)
    man_keep = {**man, "content": keep}
    assert "near-empty" not in WMP.build_method_text(man_keep)


# =========================================================================== end to end
@pytest.mark.parametrize("parallel", [False, True])
def test_the_cli_builds_with_the_rule_and_stamps_it(w, monkeypatch, tmp_path, parallel):
    out = tmp_path / f"cli_{parallel}"
    man = TV.run_cli(w, out, monkeypatch, parallel=parallel, key="role", pfunc="kn",
                     extra=["--content-near-empty", "drop"])
    meta = man["_meta"]
    assert CV.content_near_empty_of(meta["content"]) == "drop"
    assert meta["content_meta"]["near_empty"]["records_refused"] == ["7.1"]
    assert meta["content_meta"]["n_relatives_refused_near_empty"] >= 1
    assert man["asv_ne"]["content"]["refused_near_empty"] == ["7.1"]
    # the same run without the flag: the stamp and the genomes of every build before the rule
    out0 = tmp_path / f"cli0_{parallel}"
    man0 = TV.run_cli(w, out0, monkeypatch, parallel=parallel, key="role", pfunc="kn")
    assert man0["_meta"]["content"] == CV.rule_id("q", key="role")
    assert "near_empty" not in man0["_meta"]["content_meta"]
    assert genome(out0, "asv_ne") != genome(out, "asv_ne")       # the rule did change this ASV
