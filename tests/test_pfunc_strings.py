"""Offline tests for pfunc_strings (E3 in the function namespace). Synthetic records and
catalogues only: no network, no taxdump, no shared PGFam cache. The central test is T-same:
with equivalent key sets the function-keyed estimator returns exactly what the shipped
PGFam-keyed one returns, so a comparison of the keys is a comparison of keys alone. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_pfunc_strings.py
"""
import json
import math
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import function_strings as F  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import pfunc_strings as PS  # noqa: E402

TAU = PS.TAU


# --------------------------------------------------------------------------- fixtures
def dec(rank, gid, ident, score=None, cov=1.0, agree=0.0, species=None, stage=None):
    return {"rank": rank, "genome_id": gid, "identity": ident,
            "align_score": score if score is not None else ident * 500, "coverage": cov,
            "edlib_agreement": agree, "species": species, "stage": stage}


def sel(gid, ident, species=None):
    return {"genome_id": gid, "identity": ident, "species": species, "taxon_id": None}


def feature(fid, *functions, probability=None):
    f = {"id": fid, "type": "CDS", "functions": list(functions)}
    if probability is not None:
        f["probability"] = probability
    return f


def genome(*features):
    return {"id": "asv1", "features": list(features),
            "cdss": [{"id": f"{f['id']}.CDS"} for f in features]}


def record(gid, strings, pgfams=None, snapshot="2026-12-22"):
    """A minimal valid 'fv1' record: one feature per string, optional PGFam per string."""
    pgfams = pgfams or {}
    fn, allpg = {}, set()
    for i, s in enumerate(strings, 1):
        pg = pgfams.get(s)
        fn[s] = {"n": 1, "fid": f"fig|{gid}.peg.{i}",
                 "fid_pg": f"fig|{gid}.peg.{i}" if pg else None, "pgfam": pg,
                 "pgfams": [pg] if pg else [], "figfam": None, "plfam": None, "gene": None}
        if pg:
            allpg.add(pg)
    return {"genome_id": gid, "schema": F.SCHEMA_BVBRC, "source": "fetched", "snapshot": snapshot,
            "fetched_at": "2026-12-22 12:00:00 CST", "n_rows": len(strings), "n_rows_not_own": 0,
            "n_rows_with_product": len(strings), "n_rows_with_pgfam": len(allpg),
            "pgfams_all": sorted(allpg), "fn": fn}


@pytest.fixture
def store(tmp_path):
    """A store of six genomes over a small vocabulary of real-looking strings."""
    d = tmp_path / "records"
    d.mkdir()
    A = "FMN adenylyltransferase (EC 2.7.7.2) / Riboflavin kinase (EC 2.7.1.26)"
    B = "Riboflavin kinase (EC 2.7.1.26)"
    C = "Thiamine kinase (EC 2.7.1.89)"
    H = "hypothetical protein"
    sets = {"100.1": [A, C], "100.2": [A], "200.1": [B, C], "300.5": [C, H],
            "400.1": [A, B], "500.1": []}
    pg = {A: "PGF_00000001", B: "PGF_00000002", C: "PGF_00000003"}
    for g, ss in sets.items():
        rec = record(g, ss, pg)
        if not ss:                       # an indexed record with no annotation at all
            rec["fn"], rec["n_rows_with_product"], rec["pgfams_all"] = {}, 0, []
            rec["n_rows"], rec["n_rows_with_pgfam"] = 0, 0
        F.write_record(rec, str(d))
    st = F.FunctionStore([str(d)], index=str(tmp_path / "ix.sqlite"), log=None)
    st.ensure(sorted(sets))
    return st, {"A": A, "B": B, "C": C, "H": H}


def catalogue():
    """(species, genus, family, order) for the store's genomes plus two extras."""
    g = {"100.1": (100, "GenA", "FamA", "OrdX"), "100.2": (100, "GenA", "FamA", "OrdX"),
         "100.10": (100, "GenA", "FamA", "OrdX"), "200.1": (200, "GenA", "FamA", "OrdX"),
         "300.5": (300, "GenB", "FamA", "OrdX"), "400.1": (400, "GenC", "FamB", "OrdX"),
         "500.1": (500, "GenC", "FamB", "OrdX"), "600.1": (600, "GenD", None, "OrdY"),
         "700.1": (700, "GenE", "FamC", "OrdY"), "800.1": (None, "GenA", "FamA", "OrdX")}
    return PS.CladeCatalogue(g, {150: (150, "GenA", "FamA", "OrdX")})


# =========================================================================== constants / ids
def test_constants_are_pe_s():
    assert (PS.K, PS.TAU, PS.ALPHA, PS.MIN_CLADE, PS.MIN_N, PS.HITS_USED) == \
           (P.K, P.TAU, P.ALPHA, P.MIN_CLADE, P.MIN_N, P.HITS_USED)
    assert PS.CLADE_RANKS == P.CLADE_RANKS == ("family", "order")
    assert PS.KEY_DEFAULT == "role" and PS.FUNCTION_KEYS == ("string", "role")
    assert PS.neighbours_from_decisions is P.neighbours_from_decisions


def test_estimator_id_names_the_key():
    assert PS.estimator_id("role") == "E3|K=100|tau=0.02|family->order|alpha=2|role"
    assert PS.estimator_id("string").endswith("|string")
    assert PS.estimator_id("pgfam") == P.ESTIMATOR_ID
    with pytest.raises(ValueError):
        PS.estimator_id("ec")


# =========================================================================== T-same
def test_same_arithmetic_as_pe_on_equivalent_sets(store):
    """The function-keyed estimator IS PE's on equivalent sets: same q, same diagnostics."""
    st, S = store
    nb = [("100.1", 1.0), ("200.1", 0.5), ("300.5", 0.25)]
    mem = ["100.2", "400.1", "300.5"]
    fk = {"f1": frozenset({S["C"]}), "f2": frozenset({S["A"], S["B"]})}
    q, d = PS.e3_probabilities(fk, nb, mem, st, key="string")
    pg = {g: st.keys(g, "pgfam") for g in ("100.1", "200.1", "300.5", "100.2", "400.1")}
    fk_pg = {"f1": {"PGF_00000003"}, "f2": {"PGF_00000001", "PGF_00000002"}}
    q2, d2 = P.e3_probabilities(fk_pg, nb, mem, pg, alpha=PS.ALPHA)
    assert q == q2
    for k in ("n_neighbours_used", "weight_total", "clade_used", "n_members_used",
              "alpha_effective", "n_features_estimated"):
        assert d[k] == d2[k]


def test_role_key_splits_and_strings_do_not(store):
    st, S = store
    nb = [("100.1", 1.0)]                       # carries A = 'FMN adenylyl... / Riboflavin kinase'
    rk = F.normalize_role("Riboflavin kinase (EC 2.7.1.26)")
    q_role, _ = PS.e3_probabilities({"f": frozenset({rk})}, nb, [], st, key="role")
    q_str, _ = PS.e3_probabilities({"f": frozenset({S["B"]})}, nb, [], st, key="string")
    assert q_role["f"] == 1.0                   # the single function is in the multi-function string
    assert q_str["f"] == 0.0                    # the whole string B is not carried by 100.1


def test_ec_digits_keep_votes_apart():
    """'X (EC 1.2.3.4)' and 'X' are different role keys (reported, not changed)."""
    a = F.normalize_role("Riboflavin kinase (EC 2.7.1.26)")
    b = F.normalize_role("Riboflavin kinase")
    assert a != b and a.endswith("ec2712 6".replace(" ", ""))


# =========================================================================== coverage
def test_coverage_accounting_and_strict(store):
    st, S = store
    nb = [("100.1", 1.0), ("999.9", 0.5), ("500.1", 0.25)]        # absent, then empty record
    mem = ["100.2", "999.8", "500.1", "400.1"]
    q, d = PS.e3_probabilities({"f": frozenset({S["A"]})}, nb, mem, st, key="string")
    assert d["n_neighbours_no_record"] == 1 and d["neighbours_missing"] == ["999.9"]
    assert d["n_members_no_record"] == 1 and d["members_missing"] == ["999.8"]
    assert d["n_members_empty_annotation"] == 1
    assert d["member_coverage"] == 0.5                 # 2 of 4 members usable
    assert d["neighbour_weight_coverage"] == pytest.approx(1.0 / 1.75)   # 999.9 and 500.1 lost
    assert not d["clade_used"] and d["clade_dropped_after_missing"]   # 2 usable < MIN_CLADE 3
    assert q["f"] == 1.0                               # only 100.1 is usable, and it carries A
    with pytest.raises(F.MissingGenome):
        PS.e3_probabilities({"f": frozenset({S["A"]})}, nb, mem, st, key="string", strict=True)


def test_no_estimate_when_nothing_is_usable(store):
    st, S = store
    q, d = PS.e3_probabilities({"f": frozenset({S["A"]})}, [("999.9", 1.0)], [], st, key="role")
    assert q == {} and d["no_estimate"] and d["key"] == "role"


# =========================================================================== feature keys
def test_resolve_feature_keys_role_and_string(store):
    _st, S = store
    g = genome(feature("f1", S["A"]), feature("f2", S["H"]), feature("f3"), feature("f4", ""))
    ks, c = PS.resolve_feature_keys(g, key="role")
    assert ks["f1"] == frozenset({F.normalize_role("FMN adenylyltransferase (EC 2.7.7.2)"),
                                  F.normalize_role("Riboflavin kinase (EC 2.7.1.26)")})
    assert c == {"features": 4, "resolved": 2, "unresolved": 2, "n_keys": 3,
                 "n_multi_role_features": 1, "n_parts_without_key": 0,
                 "n_hypothetical_features": 1}
    ks2, c2 = PS.resolve_feature_keys(g, key="string")
    assert ks2["f1"] == frozenset({S["A"]}) and c2["n_keys"] == 2
    # a feature with no function string is the only unresolved case (no PGFam lookup)
    assert "f3" not in ks and "f4" not in ks


def test_resolve_feature_keys_counts_keyless_parts():
    g = genome(feature("f1", "Alpha / ---"))
    ks, c = PS.resolve_feature_keys(g, key="role")
    assert c["n_parts_without_key"] == 1 and ks["f1"] == frozenset({"alpha"})


# =========================================================================== clade
def test_clade_rules_match_pe(store):
    cat = catalogue()
    rank, mem = PS.clade_members("100.2", cat)
    assert rank == "family" and sorted(mem) == ["100.1", "200.1", "300.5"]
    # back-off to order, and no admissible rank
    rank, mem = PS.clade_members("400.1", cat)
    assert rank == "order" and len(mem) == 5
    assert PS.clade_members("600.1", cat) == (None, [])
    assert PS.clade_members("12345.6", cat) == (None, [])
    # exclusions, including the genus one the PGFam catalogue cannot do
    rank, mem = PS.clade_members("100.1", cat, exclude_genomes={"100.1"})
    assert "100.10" in mem
    assert PS.clade_members("100.1", cat, exclude_species={100})[0] == "order"
    rank, mem = PS.clade_members("100.1", cat, exclude_genus={"GenA"})
    assert rank == "order" and not any(cat.genomes[g][1] == "GenA" for g in mem)
    # the same member list as PE's catalogue on the same taxonomy (ranks, dedup and cap)
    pe_cat = P.CladeCatalogue({g: (v[0], v[2], v[3]) for g, v in cat.genomes.items()},
                              {150: (150, "FamA", "OrdX")})
    assert PS.clade_members("100.2", cat) == P.clade_members("100.2", pe_cat)
    assert PS.clade_members("400.1", cat) == P.clade_members("400.1", pe_cat)


def test_clade_anchor_outside_the_store_uses_taxa():
    rank, mem = PS.clade_members("150.9", catalogue())
    assert rank == "family" and len(mem) == 3


def test_build_catalogue_resumable_dated_and_digest_stamped(store, tmp_path, monkeypatch):
    st, _S = store
    fake = {100: (100, "GenA", "FamA", "OrdX"), 200: (200, "GenA", "FamA", "OrdX"),
            300: (300, "GenB", "FamA", "OrdX"), 400: (400, "GenC", "FamB", "OrdX")}
    calls = []

    def resolve(t, db):
        calls.append(t)
        return fake.get(t, (None, None, None, None))
    monkeypatch.setattr(PS, "resolve_taxid", resolve)
    monkeypatch.setattr(PS, "load_taxdb", lambda *a, **k: object())
    monkeypatch.setattr(PS, "taxdump_paths", lambda: ("nodes.dmp", "names.dmp"))
    out = tmp_path / "cat.json"
    meta = PS.build_clade_catalogue(store=st, out_path=str(out), batch=2, log=None)
    assert meta["n_genomes"] == 5                     # 500.1 has no function string
    assert meta["n_records_without_function_string_excluded"] == 1
    assert meta["records_without_function_string"] == ["500.1"]
    assert meta["store"]["n_records"] == 6 and len(meta["store"]["sha256"]) == 64
    assert meta["generated"].endswith(("CST", "CDT")) and meta["n_resolved_this_run"] == 6
    assert not os.path.exists(str(out) + ".partial.json")      # removed when complete
    cat = PS.load_clade_catalogue(str(out))
    assert cat.genomes["100.1"] == (100, "GenA", "FamA", "OrdX")
    assert PS.catalogue_is_current(cat, st.dirs)
    assert PS.catalogue_is_current(PS.catalogue_meta(str(out)), st.dirs)
    # a record added (or rewritten) makes it stale, and the rebuild resolves only that one
    F.write_record(record("700.1", ["Thiamine kinase (EC 2.7.1.89)"]), st.dirs[0])
    assert not PS.catalogue_is_current(cat, st.dirs)
    st2 = F.FunctionStore(st.dirs, index=st.index, log=None)
    before = len(calls)
    meta2 = PS.build_clade_catalogue(store=st2, out_path=str(out), batch=2, log=None)
    # only the new genome's taxid is resolved; the one empty record is examined again (cheap)
    assert meta2["n_resolved_this_run"] == 2 and len(calls) - before == 1
    assert meta2["n_genomes"] == 6 and PS.catalogue_is_current(meta2, st.dirs)
    # a record removed from the store leaves the member universe on the next build
    os.remove(F.record_path(st.dirs[0], "700.1"))
    meta3 = PS.build_clade_catalogue(store=F.FunctionStore(st.dirs, index=str(tmp_path / "ix3.sqlite"),
                                                           log=None),
                                     out_path=str(out), batch=2, log=None)
    assert meta3["n_genomes"] == 5 and "700.1" not in PS.load_clade_catalogue(str(out)).genomes


def test_build_catalogue_resumes_from_a_partial_file(store, tmp_path, monkeypatch):
    st, _S = store
    monkeypatch.setattr(PS, "resolve_taxid", lambda t, db: (t, "G", "FamA", "OrdX"))
    monkeypatch.setattr(PS, "load_taxdb", lambda *a, **k: object())
    monkeypatch.setattr(PS, "taxdump_paths", lambda: ("nodes.dmp", "names.dmp"))
    out = tmp_path / "cat2.json"
    part = {"genomes": {"100.1": [100, "G", "FamA", "OrdX"]}, "taxa": {"100": [100, "G", "FamA", "OrdX"]},
            "empty": ["500.1"], "at": "2026-12-22 12:00:00 CST"}
    (tmp_path / "cat2.json.partial.json").write_text(json.dumps(part))
    meta = PS.build_clade_catalogue(store=st, out_path=str(out), log=None)
    assert meta["n_resolved_this_run"] == 4                 # 100.1 and 500.1 were already done
    assert meta["n_genomes"] == 5
    meta_f = PS.build_clade_catalogue(store=st, out_path=str(out), resume=False, log=None,
                                      taxdb=object())
    assert meta_f["n_resolved_this_run"] == 6


def test_the_pgfam_catalogue_is_refused_as_a_function_one(tmp_path):
    """The PGFam catalogue (pfunc_estimator's: species, family, order) read with this module's
    four fields would take a genome's order for its family, so loading it raises."""
    pg = tmp_path / "pgfam_catalogue.json"
    pg.write_text(json.dumps({"_meta": {}, "genomes": {"100.1": [100, "FamA", "OrdX"]}, "taxa": {}}))
    with pytest.raises(ValueError, match="not a function-namespace clade catalogue"):
        PS.load_clade_catalogue(str(pg))
    fn = tmp_path / "fn_catalogue.json"
    fn.write_text(json.dumps({"_meta": {}, "genomes": {"100.1": [100, "GenA", "FamA", "OrdX"]}}))
    assert PS.load_clade_catalogue(str(fn)).genomes == {"100.1": (100, "GenA", "FamA", "OrdX")}


def test_rebuild_command_is_one_systemd_run_command():
    cmd = PS.catalogue_rebuild_command("/tmp/x.json")
    assert cmd.startswith("systemd-run --user --unit=prgr-fvb-catalogue") and "build-catalogue" in cmd
    assert "/tmp/x.json" in cmd and os.path.join(PS.ROOT, "pfunc_strings.py") in cmd


# =========================================================================== per ASV
@pytest.fixture
def asv(store):
    st, S = store
    rec = {"selected": [sel("100.1", 0.99, "Sp one"), sel("200.1", 0.97, "Sp two")],
           "decisions": [dec(1, "100.1", 0.99, species="Sp one"),
                         dec(2, "200.1", 0.97, species="Sp two"),
                         dec(3, "300.5", 0.95, species="Sp three"),
                         dec(4, "400.1", 0.93, species="Sp four")]}
    g = genome(feature("f1", S["A"], probability=1.0), feature("f2", S["C"], probability=0.5),
               feature("f3", "Widget protein", probability=0.5), feature("f4"))
    sources = [{"id": "100.1", "features": [feature("x", S["A"])]},
               {"id": "200.1", "features": [feature("y", S["C"])]}]
    return st, S, rec, g, sources


def test_reweight_asv_prices_and_reports(asv):
    st, S, rec, g, sources = asv
    diag, old = PS.reweight_asv(g, rec, sources, st, catalogue(), 2, key="role",
                                built_ids=["100.1", "200.1"])
    assert diag["applied"] and diag["key"] == "role" and diag["estimator_id"].endswith("|role")
    assert diag["anchor"] == "100.1" and diag["clade_rank"] == "family"
    assert diag["feature_resolution"]["unresolved"] == 1          # f4 has no function string
    # the weights are PE's: id1 = 0.99, so 200.1 and the rest decay by exp(-d/tau)
    w = {g_: math.exp(-(0.99 - x) / TAU) for g_, x in
         (("100.1", 0.99), ("200.1", 0.97), ("300.5", 0.95), ("400.1", 0.93))}
    rk = F.normalize_role("Riboflavin kinase (EC 2.7.1.26)")
    carriers = {"100.1", "200.1", "400.1"}                 # A (split) or B carry that role
    den = sum(w.values()) + PS.ALPHA
    mem = PS.clade_members("100.1", catalogue())[1]
    pi = sum(1 for m in mem if rk in st.keys(m, "role")) / len(mem)
    want = (sum(w[c] for c in carriers) + PS.ALPHA * pi) / den
    assert g["features"][0]["probability"] == pytest.approx(want)
    assert g["cdss"][0]["probability"] == pytest.approx(want)     # the CDS copy too
    assert old["f1"] == 1.0                                      # the replaced base probability
    assert g["features"][3].get("probability") is None           # unresolved: untouched
    # a key no neighbour and no clade member carries is clamped to 0 and keeps its base p
    assert g["features"][2]["probability"] == 0.5 and diag["n_zero_kept_base"] == 1


def test_reweight_asv_noops_mirror_pe(asv):
    st, _S, rec, g, sources = asv
    cat = catalogue()
    d, r = PS.reweight_asv(g, rec, sources, st, cat, 2, key="role", mode="kn")
    assert (d["applied"], d["reason"], r) == (False, "mode kn", {})
    d, _ = PS.reweight_asv(g, rec, sources, st, cat, 1, key="role", min_n=2)
    assert d["reason"] == "n_built 1 < min_n 2"
    d, _ = PS.reweight_asv(g, {"selected": []}, sources, st, cat, 2, key="role")
    assert d["reason"] == "no selected reps"
    d, _ = PS.reweight_asv(genome(feature("f0")), rec, sources, st, cat, 2, key="role")
    assert d["reason"] == PS.NO_KEY_REASON
    with pytest.raises(ValueError):
        PS.reweight_asv(g, rec, sources, st, cat, 2, key="ec")


def test_reweight_asv_pgfam_key_delegates_to_pe(asv):
    """key='pgfam' is the shipped path: the same diagnostics PE returns, and the same genome."""
    st, S, rec, _g, sources = asv
    pg_sources = [{"id": "100.1", "features": [{"id": "x", "functions": [S["A"]],
                                               "pgfam_id": "PGF_00000001"}]}]
    g1 = genome(feature("f1", S["A"], probability=0.5))
    g2 = genome(feature("f1", S["A"], probability=0.5))
    pcat = P.CladeCatalogue({"100.1": (100, "FamA", "OrdX"), "200.1": (200, "FamA", "OrdX"),
                             "300.5": (300, "FamA", "OrdX")})
    pstore = P.PGFamStore({g_: st.keys(g_, "pgfam") for g_ in
                           ("100.1", "200.1", "300.5", "400.1", "100.2")})
    d1, r1 = PS.reweight_asv(g1, rec, pg_sources, pstore, pcat, 2, key="pgfam")
    d2, r2 = P.reweight_asv(g2, rec, pg_sources, pstore, pcat, 2)
    assert (d1, r1) == (d2, r2) and g1 == g2
    assert "key" not in d1                      # PE's own diagnostics, field for field


def test_required_genomes_covers_neighbours_and_members(asv):
    st, _S, rec, _g, _sources = asv
    need = PS.required_genomes(rec, catalogue())
    assert {"100.1", "200.1", "300.5", "400.1"} <= need
    assert set(PS.clade_members("100.1", catalogue())[1]) <= need
    assert PS.required_genomes({"selected": []}, catalogue()) == set()


def test_source_digest_follows_strings_only():
    a = {"features": [{"id": "1", "functions": ["Alpha"], "pgfam_id": "PGF_00000001"}]}
    b = {"features": [{"id": "9", "functions": ["Alpha"], "pgfam_id": "PGF_00000002"}]}
    c = {"features": [{"id": "1", "functions": ["Beta"], "pgfam_id": "PGF_00000001"}]}
    assert PS.source_digest(a) == PS.source_digest(b) != PS.source_digest(c)
    assert P.source_digest(a) != P.source_digest(b)      # PE's also follows the PGFAM alias
    assert PS.source_digests(["1.1"], [a]) == {"1.1": PS.source_digest(a)}


# =========================================================================== metadata
def test_metadata_and_description():
    m = PS.estimator_metadata(key="role")
    assert m["estimator_id"].endswith("|role") and m["key"] == "role"
    assert m["alpha"] == P.ALPHA and m["min_clade_species"] == P.MIN_CLADE
    assert m["clade_ranks"] == ["family", "order"] and "split_role" in m["function_namespace"]
    assert "n >= 1" in m["gating_rule"]
    assert PS.estimator_metadata(key="pgfam") == P.estimator_metadata()
    assert PS.estimator_metadata(key="role", mode="kn")["estimator"] == "kn"
    txt = PS.probability_description({"key": "role", "estimator_id": PS.estimator_id("role"),
                                      "neighbour_dedup": "species", "alpha": 2.0, "tau": 0.02})
    assert "role" in txt and "family" in txt
    # a stamp without a function key reads exactly as PE writes it
    assert PS.probability_description(P.estimator_metadata()) == \
        P.probability_description(P.estimator_metadata())
    assert PS.probability_description(None) == P.KN_DESCRIPTION


def test_metadata_follows_the_content_stamp():
    """The vote has been the default gene content since 2026-12-20: a vote build's base
    probability is the vote's initial p, not k/n, in both namespaces (PE.gating_rule_text)."""
    vote = "VOTE|q>=0.5|whatever"
    assert P.is_vote_content(vote)
    txt = PS.gating_rule_text("role", content=vote)
    assert PS.VOTE_BASE in txt and "replaces k/n" not in txt
    assert txt.endswith(P.VOTE_FALLBACK_CLAUSE)
    assert "replaces k/n" in PS.gating_rule_text("role")          # a union build is unchanged
    assert PS.estimator_metadata(key="role", content=vote)["gating_rule"] == txt
    # the shipped path delegates with the stamp, or a vote build's manifest would change
    assert PS.estimator_metadata(key="pgfam", content=vote) == P.estimator_metadata(content=vote)
    assert PS.estimator_metadata(key="pgfam", content=vote) != P.estimator_metadata()
    assert PS.estimator_metadata(key="role", mode="kn", content=vote) == \
        P.estimator_metadata(mode="kn", content=vote)
    m = PS.estimator_metadata(key="role", content=vote)
    d = PS.probability_description(m, content=vote)
    assert PS.VOTE_BASE in d and P.KN_DESCRIPTION not in d
    # a genome where the vote fell back to the union keeps the union (k/n) text
    assert P.KN_DESCRIPTION in PS.probability_description(m, content=vote,
                                                          entry_content={"applied": False})
    assert PS.probability_description(P.estimator_metadata(content=vote), content=vote) == \
        P.probability_description(P.estimator_metadata(content=vote), content=vote)


def test_metadata_records_catalogue_and_store(store, tmp_path):
    st, _S = store
    cat = catalogue()
    cat.path = "/tmp/cat.json"
    cat.meta = {"generated": "2026-12-22 13:00:00 CST", "store": {"sha256": "ab" * 32}}
    m = PS.estimator_metadata(key="string", catalogue=cat, store=st)
    assert m["catalogue"]["n_genomes"] == len(cat.genomes)
    assert m["record_store"]["index"] == st.index
