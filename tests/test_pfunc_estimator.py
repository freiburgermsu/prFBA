"""Offline tests for pfunc_estimator (production E3). Synthetic fixtures only: no network,
no real taxdump (the merged.dmp tests read the tiny NCBI-format dump tests/fixtures/taxdump_mini),
no shared cache. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_pfunc_estimator.py
"""
import copy
import json
import math
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import ncbi_taxdump as NT  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import select_references as S  # noqa: E402

TAU = P.TAU
MINI = os.path.join(ROOT, "tests", "fixtures", "taxdump_mini")       # README.md there
MINI_PATHS = tuple(os.path.join(MINI, f) for f in ("nodes.dmp", "names.dmp", "merged.dmp"))


# --------------------------------------------------------------------------- fixtures
def dec(rank, gid, ident, score=None, cov=1.0, agree=0.0, species=None, stage=None):
    """A select_references decision (identity/coverage/agreement already 4 dp)."""
    return {"rank": rank, "genome_id": gid, "identity": ident,
            "align_score": score if score is not None else ident * 500,
            "coverage": cov, "edlib_agreement": agree, "species": species,
            "family": None, "genus": None, "disposition": "excluded", "stage": stage}


def sel(gid, ident, species=None):
    return {"genome_id": gid, "identity": ident, "species": species, "taxon_id": None}


def hit(rank, gid, ident, score=None, aligned=250, edlib=None, species=None):
    return {"rank": rank, "genome_id": gid, "identity": ident,
            "align_score": score if score is not None else ident * 500,
            "aligned_len": aligned, "edlib_identity": ident if edlib is None else edlib,
            "lineage": {"Species": species}}


def w(id1, x):
    return math.exp(-(id1 - x) / TAU)


# =========================================================================== constants
def test_constants_match_stage_e_and_select_references():
    # MIN_N 1 since 2026-12-17 (Andrew: E3 prices every selection size, n = 1 included; it was 2)
    assert (P.K, P.TAU, P.ALPHA, P.MIN_CLADE, P.MIN_N) == (100, 0.02, 2.0, 3, 1)
    assert P.COV_MIN == S.DEFAULT_KNOBS["cov_min"] == 0.90
    assert P.SWED_MAX == S.DEFAULT_KNOBS["swed_max"] == 0.02
    assert P.FAMILY_FLOOR == S.DEFAULT_KNOBS["family_floor"] == 0.865


# =========================================================================== stage 0
def test_stage0_decisions_filters():
    rec = {"selected": [], "decisions": [
        dec(1, "1.1", 0.99),                              # passes
        dec(2, "2.1", 0.98, cov=0.8999),                  # coverage < 0.90
        dec(3, "3.1", 0.97, agree=0.0201),                # |SW-edlib| > 0.02
        dec(4, "4.1", 0.96, agree=None),                  # None agreement passes
        dec(5, "5.1", 0.8649),                            # below family floor
        dec(6, "6.1", 0.865, stage="identity_floor"),     # 4-dp rounding edge: raw < floor
        dec(7, "7.1", 0.865),                             # exactly at floor passes
        dec(8, "8.1", 0.95, cov=0.90, agree=0.02),        # boundaries pass
    ]}
    info = {}
    nb = P.neighbours_from_decisions(rec, dedup="genome", reps_first=False, info=info)
    assert [g for g, _ in nb] == ["1.1", "4.1", "8.1", "7.1"]
    assert info["n_stage0"] == 4


def test_stage0_hits_matches_pe_rounding():
    L = 1000
    rec = {"asv_len": L, "top20": [
        hit(1, "1.1", 0.99, aligned=900),                       # cov 0.9 passes
        hit(2, "2.1", 0.99, aligned=899),                       # cov 0.899 fails
        hit(3, "3.1", 0.98, aligned=1000, edlib=0.96004),       # agree round(0.01996,4)=0.02 passes
        hit(4, "4.1", 0.98, aligned=1000, edlib=0.9594),        # agree 0.0206 fails
        hit(5, "5.1", 0.97, aligned=1200),                      # cov capped at 1.0
        hit(6, "6.1", 0.86499, aligned=1000),                   # raw identity below floor
    ]}
    rec["top20"][2]["edlib_identity"] = 0.96004
    rec["top20"][3]["edlib_identity"] = 0.9594
    nb = P.neighbours_from_hits(rec, dedup="genome", reps_first=False)
    assert [g for g, _ in nb] == ["1.1", "3.1", "5.1"]
    # coverage rounding: 899.96/1000 rounds to 0.9 and passes (PE: round(min(.,1),4))
    rec2 = {"asv_len": 100000, "top20": [hit(1, "9.1", 0.99, aligned=89996)]}
    assert [g for g, _ in P.neighbours_from_hits(rec2, reps_first=False)] == ["9.1"]
    # edlib_identity None passes
    rec3 = {"asv_len": 100, "top20": [hit(1, "9.2", 0.99, aligned=100)]}
    rec3["top20"][0]["edlib_identity"] = None
    assert [g for g, _ in P.neighbours_from_hits(rec3, reps_first=False)] == ["9.2"]


def test_hits_used_first_100_only():
    top = [hit(i + 1, f"{i + 1}.1", 0.99 - 0.0001 * i) for i in range(150)]
    nb = P.neighbours_from_hits({"asv_len": 250, "top20": top}, reps_first=False)
    assert len(nb) == 100 and nb[-1][0] == "100.1"


# =========================================================================== sort / dedup
def test_sort_by_identity_then_score_stable():
    rec = {"selected": [], "decisions": [
        dec(1, "a.1", 0.97, score=400),
        dec(2, "b.1", 0.98, score=300),
        dec(3, "c.1", 0.97, score=450),
        dec(4, "d.1", 0.97, score=400),   # exact tie with a.1 -> keeps rank order
        dec(5, "e.1", 0.98, score=300),   # exact tie with b.1 -> keeps rank order
    ]}
    nb = P.neighbours_from_decisions(rec, dedup="genome", reps_first=False)
    assert [g for g, _ in nb] == ["b.1", "e.1", "c.1", "a.1", "d.1"]


def test_genome_vs_species_dedup():
    decs = [
        dec(1, "10.1", 0.99, species="Escherichia coli"),
        dec(2, "10.1", 0.985, species="Escherichia coli"),   # multi-copy 16S, same genome
        dec(3, "10.2", 0.985, species="escherichia coli"),   # same species (case-folded)
        dec(4, "20.1", 0.98, species="Candidatus Foo bar"),
        dec(5, "20.2", 0.975, species="Foo bar"),            # same after prefix strip
        dec(6, "30.1", 0.97, species=""),                    # blank -> genome:30.1
        dec(7, "30.2", 0.97, species=None),                  # blank -> genome:30.2
    ]
    rec = {"selected": [], "decisions": decs}
    g = P.neighbours_from_decisions(rec, dedup="genome", reps_first=False)
    s = P.neighbours_from_decisions(rec, dedup="species", reps_first=False)
    assert [x for x, _ in g] == ["10.1", "10.2", "20.1", "20.2", "30.1", "30.2"]
    assert [x for x, _ in s] == ["10.1", "20.1", "30.1", "30.2"]
    # the first (highest-identity) copy of a genome supplies its identity
    assert dict(g)["10.1"] == pytest.approx(1.0)
    assert P.species_key("", "7.1") == "genome:7.1"
    assert P.species_key("Ca. Foo bar", "7.1") == "foo bar"


def test_reps_first_and_skip_rep_species():
    decs = [
        dec(1, "11.1", 0.99, score=500, species="Sp a"),
        dec(2, "12.1", 0.99, score=510, species="Sp a"),   # same species as rep 11.1
        dec(3, "13.1", 0.99, score=520, species="Sp b"),
        dec(4, "14.1", 0.97, species="Sp c"),
    ]
    rec = {"selected": [sel("13.1", 0.99, "Sp b"), sel("11.1", 0.99, "Sp a")], "decisions": decs}
    sp = P.neighbours_from_decisions(rec, dedup="species")
    assert [g for g, _ in sp] == ["13.1", "11.1", "14.1"]       # 12.1 skipped (rep species)
    gm = P.neighbours_from_decisions(rec, dedup="genome")
    assert [g for g, _ in gm] == ["13.1", "11.1", "12.1", "14.1"]
    pure = P.neighbours_from_decisions(rec, dedup="genome", reps_first=False)
    assert [g for g, _ in pure] == ["13.1", "12.1", "11.1", "14.1"]
    # q is order-free: same multiset of (gid, w)
    assert sorted(gm) == sorted(pure)


def test_K_cap_counts_reps():
    decs = [dec(i + 1, f"{i + 1}.1", 0.99 - 0.0001 * i) for i in range(120)]
    rec = {"selected": [sel("1.1", 0.99), sel("2.1", 0.99)], "decisions": decs}
    nb = P.neighbours_from_decisions(rec, dedup="genome", K=10)
    assert len(nb) == 10 and [g for g, _ in nb[:2]] == ["1.1", "2.1"]
    assert len(P.neighbours_from_decisions(rec, dedup="genome")) == 100


# =========================================================================== weights / fallback
def test_weights_exp_decay_and_reps_at_one():
    decs = [dec(1, "1.1", 0.99, species="A a"), dec(2, "2.1", 0.97, species="B b"),
            dec(3, "3.1", 0.95, species="C c")]
    rec = {"selected": [sel("1.1", 0.99, "A a")], "decisions": decs}
    nb = P.neighbours_from_decisions(rec)
    assert nb[0] == ("1.1", 1.0)
    assert nb[1][1] == pytest.approx(math.exp(-1.0))          # 0.02 below the best
    assert nb[2][1] == pytest.approx(math.exp(-2.0))
    nb5 = P.neighbours_from_decisions(rec, tau=0.005)
    assert nb5[1][1] == pytest.approx(math.exp(-4.0))


def test_fallback_to_reps_when_no_survivor():
    rec = {"asv_len": 250, "top20": [hit(1, "1.1", 0.99, aligned=100),     # coverage fails
                                     hit(2, "2.1", 0.80)]}                  # floor fails
    info = {}
    nb = P.neighbours_from_hits(rec, reps=["5.1", "6.1"], reps_first=False, info=info)
    assert nb == [("5.1", 1.0), ("6.1", 1.0)] and info["fallback_reps"] is True
    assert P.neighbours_from_hits(rec, reps=None, reps_first=False) == []
    # decisions: no survivor and no reps -> []
    assert P.neighbours_from_decisions({"selected": [], "decisions": [dec(1, "1.1", 0.80)]}) == []


def test_hits_and_decisions_agree_through_select_representatives():
    """End to end: a synthetic hit record -> select_references -> neighbours_from_decisions
    equals neighbours_from_hits on the raw record with the same reps (4-dp identities)."""
    sps = ["Alpha one", "Alpha one", "Beta two", "", "Gamma three", "Delta four"]
    top = []
    for i, (g, x) in enumerate([("1.1", 0.9921), ("1.2", 0.9921), ("2.1", 0.9921),
                                ("3.1", 0.9802), ("4.1", 0.9711), ("5.1", 0.9500)]):
        top.append({**hit(i + 1, g, x, score=round(x * 500)), "taxon_id": int(g.split(".")[0]),
                    "organism": sps[i] or "bacterium", "aligned_len": 250,
                    "lineage": {"Species": sps[i], "Family": "Famx"}})
    hits_rec = {"asv_len": 250, "best_identity": 0.9921, "top20": top}
    audit = S.select_representatives(hits_rec)
    reps = [s["genome_id"] for s in audit["selected"]]
    assert set(reps) <= {"1.1", "1.2", "2.1"} and len(reps) == 2
    for mode in ("species", "genome"):
        a = P.neighbours_from_decisions(audit, dedup=mode)
        b = P.neighbours_from_hits(hits_rec, reps=audit["selected"], dedup=mode)
        assert a == b


# =========================================================================== e3_probabilities
STORE = {
    "n1": {"P1", "P2"}, "n2": {"P1"}, "n3": {"P3"},
    "m1": {"P1", "P3"}, "m2": {"P1"}, "m3": {"P2"}, "m4": set(),
}


def test_e3_formula_with_clade():
    nb = [("n1", 1.0), ("n2", 0.5), ("n3", 0.25)]
    feats = {"f1": {"P1"}, "f2": {"P2"}, "f3": {"P2", "P3"}, "f4": {"P9"}, "f5": set()}
    q, d = P.e3_probabilities(feats, nb, ["m1", "m2", "m3"], STORE, alpha=2.0)
    den = 1.75 + 2.0
    assert q["f1"] == pytest.approx((1.5 + 2.0 * 2 / 3) / den)
    assert q["f2"] == pytest.approx((1.0 + 2.0 * 1 / 3) / den)
    assert q["f3"] == pytest.approx((1.25 + 2.0 * 2 / 3) / den)   # any of the set (m1, m3)
    assert q["f4"] == 0.0                                          # clamped (exact 0)
    assert "f5" not in q                                           # empty set -> keeps k/n
    assert d["clade_used"] and d["n_members_used"] == 3 and d["n_features_estimated"] == 4


def test_e3_no_clade_drops_alpha():
    nb = [("n1", 1.0), ("n2", 0.5), ("n3", 0.25)]
    q, d = P.e3_probabilities({"f1": {"P1"}}, nb, [], STORE, alpha=2.0)
    assert q["f1"] == pytest.approx(1.5 / 1.75)
    assert not d["clade_used"] and d["alpha_effective"] == 0.0


def test_e3_clamping_to_one_and_zero():
    nb = [("n1", 1.0), ("n2", 1.0)]
    q, _ = P.e3_probabilities({"a": {"P1"}}, nb, [], STORE)
    assert q["a"] == 1.0
    # numerator 1e-13 of 1 -> clamped to 0
    nb2 = [("n3", 1.0), ("n2", 1e-13)]
    q2, _ = P.e3_probabilities({"a": {"P1"}}, nb2, [], STORE)
    assert q2["a"] == 0.0
    # just under 1-1e-9 -> 1.0
    nb3 = [("n2", 1.0), ("n3", 5e-10)]
    q3, _ = P.e3_probabilities({"a": {"P1"}}, nb3, [], STORE)
    assert q3["a"] == 1.0


def test_e3_missing_and_empty_are_excluded_and_counted():
    nb = [("n1", 1.0), ("zz", 0.7), ("m4", 0.3)]           # zz absent, m4 empty set
    q, d = P.e3_probabilities({"f": {"P1"}}, nb, ["m1", "m2", "absent", "m4"], STORE)
    assert d["n_neighbours_missing"] == 1 and d["n_neighbours_empty"] == 1
    assert d["weight_missing"] == pytest.approx(1.0)
    assert d["n_members_missing"] == 1 and d["n_members_empty"] == 1
    # only 2 usable members < MIN_CLADE -> prior dropped
    assert not d["clade_used"] and d["clade_dropped_after_missing"]
    assert q["f"] == 1.0
    # no usable neighbour and no clade -> no estimate
    q0, d0 = P.e3_probabilities({"f": {"P1"}}, [("zz", 1.0)], [], STORE)
    assert q0 == {} and d0["no_estimate"]
    # members only (no usable neighbour): q = pi
    q1, _ = P.e3_probabilities({"f": {"P1"}}, [("zz", 1.0)], ["m1", "m2", "m3"], STORE)
    assert q1["f"] == pytest.approx(2 / 3)


def test_e3_accepts_pgfamstore():
    st = P.PGFamStore(STORE)
    q, _ = P.e3_probabilities({"f": {"P1"}}, [("n1", 1.0), ("n3", 1.0)], [], st)
    assert q["f"] == pytest.approx(0.5)


# =========================================================================== clade catalogue
def make_catalogue():
    # genome -> (species_taxid, family, order)
    g = {
        "100.1": (100, "FamA", "OrdX"), "100.2": (100, "FamA", "OrdX"),
        "100.10": (100, "FamA", "OrdX"),
        "200.1": (200, "FamA", "OrdX"), "300.5": (300, "FamA", "OrdX"),
        "400.1": (400, "FamB", "OrdX"), "500.1": (500, "FamB", "OrdX"),
        "600.1": (600, None, "OrdY"), "700.1": (700, "FamC", "OrdY"),
        "800.1": (None, "FamA", "OrdX"),                 # no species rank: never a member
        "900.1": (None, None, None),                     # unresolved taxid
    }
    taxa = {150: (150, "FamA", "OrdX")}
    return P.CladeCatalogue(g, taxa)


def test_clade_family_one_genome_per_species_smallest_id():
    rank, mem = P.clade_members("100.2", make_catalogue())
    assert rank == "family"
    assert sorted(mem) == ["100.1", "200.1", "300.5"]   # '100.1' < '100.10' < '100.2'
    assert "800.1" not in mem


def test_clade_backoff_to_order_and_none():
    cat = make_catalogue()
    rank, mem = P.clade_members("400.1", cat)        # FamB has 2 species -> order OrdX
    assert rank == "order" and len(mem) == 5         # 100, 200, 300, 400, 500
    rank, mem = P.clade_members("600.1", cat)        # family None, OrdY has 2 species
    assert (rank, mem) == (None, [])
    assert P.clade_members("900.1", cat) == (None, [])
    assert P.clade_members("12345.6", cat) == (None, [])     # unknown anchor, no taxdb


def test_clade_anchor_outside_cache_uses_taxa():
    rank, mem = P.clade_members("150.9", make_catalogue())
    assert rank == "family" and len(mem) == 3


def test_clade_exclusions_and_cap():
    cat = make_catalogue()
    rank, mem = P.clade_members("100.1", cat, exclude_genomes={"100.1"})
    assert rank == "family" and "100.10" in mem              # next smallest of species 100
    rank, mem = P.clade_members("100.1", cat, exclude_species={100})
    assert rank == "order"                                   # FamA left with 200, 300 only
    assert not any(g.startswith("100.") for g in mem)
    # cap: the species with the smallest sha1(str(taxid)) are kept
    import hashlib
    rank, mem = P.clade_members("100.1", cat, max_species=2, min_clade=2)
    want = sorted([100, 200, 300], key=lambda s: hashlib.sha1(str(s).encode()).hexdigest())[:2]
    assert sorted(cat.genomes[g][0] for g in mem) == sorted(want)


def test_build_clade_catalogue_offline(tmp_path, monkeypatch):
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)     # what a taxdb passed in (object()) stamps
    cache = tmp_path / "cache.json"
    cache.write_text(json.dumps({"100.1": ["PGF_1"], "100.2": [], "abc": ["PGF_2"],
                                 "200.3": ["PGF_3", "PGF_4"]}))
    fake = {100: (100, "FamA", "OrdX"), 200: (None, None, None)}
    monkeypatch.setattr(P, "resolve_taxid", lambda t, db: fake.get(t, (None, None, None)))
    out = tmp_path / "cat.json"
    meta = P.build_clade_catalogue(str(cache), taxdb=object(), out_path=str(out), log=None)
    obj = json.loads(out.read_text())
    assert obj["genomes"] == {"100.1": [100, "FamA", "OrdX"], "abc": [None, None, None],
                              "200.3": [None, None, None]}
    assert meta["n_empty_pgfam_lists_excluded"] == 1 and meta["empty_pgfam_genomes"] == ["100.2"]
    assert meta["n_genome_id_without_numeric_taxid"] == 1
    assert NT.stamp_is_current_rule(meta["taxdump"]) and P.catalogue_taxonomy_ok(meta)
    assert NT.same_dump(meta["taxdump"], NT.taxdump_stamp(MINI_PATHS))
    cat = P.load_clade_catalogue(str(out))
    assert cat.ranks_for("100.7") == (100, "FamA", "OrdX")     # via taxa
    assert cache.read_text().startswith('{"100.1"')             # cache untouched
    assert P.catalogue_is_current(cat, str(cache))
    os.utime(cache, (1, 1))
    assert not P.catalogue_is_current(cat, str(cache))


# =========================================================================== PGFam store
def test_pgfamstore_ensure_side_fetch_save_load(tmp_path, monkeypatch):
    cache = tmp_path / "cache.json"
    cache.write_text(json.dumps({"1.1": ["PGF_a", "PGF_b"], "2.1": ["PGF_a"], "3.1": []}))
    side = tmp_path / "side.json"
    side.write_text(json.dumps({"4.1": ["PGF_c"]}))
    import prefetch_gene_families as PF

    def fake_fetch(g, **kw):
        if g == "5.1":
            return ["PGF_d"]
        raise RuntimeError("boom")
    monkeypatch.setattr(PF, "fetch_pgfams", fake_fetch)
    st = P.PGFamStore()
    stats = st.ensure(["1.1", "3.1", "4.1", "5.1", "6.1"], cache_path=str(cache),
                      side_path=str(side), fetch=True, workers=2, log=None)
    assert stats["from_side_file"] == 1 and stats["from_shared_cache"] == 2
    assert stats["fetched"] == 1 and stats["fetch_failed"] == 1 and stats["absent"] == 1
    assert st.get("1.1") == {"PGF_a", "PGF_b"} and st.get("3.1") == frozenset()
    assert st.get("6.1") is None and st.missing == {"6.1"}
    # the failure is never stored; the success is merged into the side file
    assert json.loads(side.read_text()) == {"4.1": ["PGF_c"], "5.1": ["PGF_d"]}
    # interned strings shared across genomes
    a1 = next(x for x in st.get("1.1") if x == "PGF_a")
    st.ensure(["2.1"], cache_path=str(cache), log=None)
    a2 = next(iter(st.get("2.1")))
    assert a1 is a2
    slim = tmp_path / "slim.json"
    st.save(str(slim))
    st2 = P.PGFamStore.load(str(slim))
    assert st2.get("5.1") == {"PGF_d"} and len(st2) == len(st)
    with pytest.raises(ValueError):
        P.PGFamStore().ensure(["9.9"], cache_path=None, fetch=True, log=None)


# =========================================================================== genome objects
def make_genome():
    feats, cdss = [], []
    # BV-BRC PATRIC features only (since 2026-11-13 no build holds a RefSeq feature; these two
    # were RefSeq-introduced, ['PATRIC_id', ''], before): PATRIC CDSs without a PGFam
    spec = [("asv_1", "Prod A", [["PATRIC_id", "fig|1"], ["PGFAM", "PGF_A"]], 1.0),
            ("asv_2", "Prod B", [["PATRIC_id", "fig|1.peg.2"]], 0.5),   # no own PGFam
            ("asv_3", "Prod C", [["PATRIC_id", "fig|2.peg.3"]], 0.5),   # no PGFam anywhere
            ("asv_4", "Prod D", [["PGFAM", "PGF_D1"], ["PGFAM", "PGF_D2"]], 1.0)]
    for fid, fn, al, p in spec:
        f = {"id": fid, "type": "gene", "functions": [fn], "aliases": al, "cdss": [f"{fid}.CDS"],
             "probability": p}
        feats.append(f)
        c = {k: copy.deepcopy(v) for k, v in f.items() if k != "cdss"}
        c.update(id=f"{fid}.CDS", type="CDS", parent_gene=fid)
        cdss.append(c)
    return {"id": "asv", "features": feats, "cdss": cdss}


def make_sources():
    return [
        {"id": "1.1", "features": [
            {"functions": ["Prod A"], "aliases": [["PGFAM", "PGF_A"]], "pgfam_id": "PGF_A"},
            {"functions": ["Prod B"], "aliases": [["PATRIC_id", "fig|1.peg.2"]]}]},
        {"id": "2.1", "features": [
            {"functions": ["Prod B"], "aliases": [["PATRIC_id", "fig|2"]], "pgfam_id": "PGF_B1"},
            {"functions": ["Prod B"], "aliases": [["PGFAM", "PGF_B2"]]},    # alias only
            {"functions": ["Prod C"], "aliases": [["PATRIC_id", "fig|2.peg.3"]]}]},
    ]


def test_resolve_feature_pgfams_routes():
    fpg, counts = P.resolve_feature_pgfams(make_genome(), make_sources())
    assert fpg == {"asv_1": {"PGF_A"}, "asv_2": {"PGF_B1", "PGF_B2"},
                   "asv_4": {"PGF_D1", "PGF_D2"}}
    assert counts == {"own_alias": 2, "product_match": 1, "unresolved": 1, "features": 4}


def test_apply_to_genome_updates_features_and_cds_only():
    g = make_genome()
    before = copy.deepcopy(g)
    old = P.apply_to_genome(g, {"asv_2": 0.25, "asv_4": 0.75})
    assert old == {"asv_2": 0.5, "asv_4": 1.0}
    fp = {f["id"]: f["probability"] for f in g["features"]}
    cp = {c["id"]: c["probability"] for c in g["cdss"]}
    assert fp == {"asv_1": 1.0, "asv_2": 0.25, "asv_3": 0.5, "asv_4": 0.75}
    assert cp == {"asv_1.CDS": 1.0, "asv_2.CDS": 0.25, "asv_3.CDS": 0.5, "asv_4.CDS": 0.75}
    assert len(g["features"]) == len(before["features"]) and len(g["cdss"]) == len(before["cdss"])
    # nothing but 'probability' changed
    for a, b in zip(g["features"] + g["cdss"], before["features"] + before["cdss"]):
        assert {k: v for k, v in a.items() if k != "probability"} == \
               {k: v for k, v in b.items() if k != "probability"}
    with pytest.raises(KeyError):
        P.apply_to_genome(g, {"nope": 0.1})


# =========================================================================== reweight_asv
def asv_fixture():
    rec = {"selected": [sel("1.1", 0.99, "Sp one"), sel("2.1", 0.99, "Sp two")],
           "decisions": [dec(1, "1.1", 0.99, species="Sp one"),
                         dec(2, "2.1", 0.99, species="Sp two"),
                         dec(3, "3.1", 0.97, species="Sp three")]}
    store = {"1.1": {"PGF_A", "PGF_B1"}, "2.1": {"PGF_A", "PGF_B1", "PGF_D1"},
             "3.1": {"PGF_A"}, "m1": {"PGF_A"}, "m2": {"PGF_D2"}, "m3": {"PGF_X"}}
    cat = P.CladeCatalogue({"1.1": (1, "Fam", "Ord"), "m1": (11, "Fam", "Ord"),
                            "m2": (12, "Fam", "Ord"), "m3": (13, "Fam", "Ord")})
    return rec, store, cat


def test_reweight_asv_kn_mode_and_below_min_n_are_noops():
    """kn mode, and n_built below min_n, change nothing. n = 1 is a no-op only with an explicit
    --pfunc-min-n 2 (the released value up to 2026-12-17): at the default min_n = 1 E3 prices it
    (test_reweight_asv_e3_applied_at_n1)."""
    rec, store, cat = asv_fixture()
    for kw in ({"mode": "kn", "n_built": 2}, {"mode": "e3", "n_built": 1, "min_n": 2}):
        g = make_genome()
        before = copy.deepcopy(g)
        diag, kn = P.reweight_asv(g, rec, make_sources(), store, cat, **kw)
        assert kn == {} and diag["applied"] is False and g == before
    assert P.reweight_asv(make_genome(), rec, make_sources(), store, cat, mode="e3",
                          n_built=1, min_n=2)[0]["reason"] == "n_built 1 < min_n 2"
    g = make_genome()
    diag, kn = P.reweight_asv(g, {"selected": [], "decisions": []}, make_sources(), store, cat,
                              n_built=3)
    assert kn == {} and not diag["applied"]


def test_reweight_asv_e3_applied_at_n2():
    rec, store, cat = asv_fixture()
    g = make_genome()
    diag, kn = P.reweight_asv(g, rec, make_sources(), store, cat, n_built=2)
    assert diag["applied"] and diag["clade_rank"] == "family"
    assert diag["anchor_in_catalogue"] and diag["anchor_family"] == "Fam"
    assert kn == {"asv_1": 1.0, "asv_2": 0.5, "asv_4": 1.0}       # asv_3 unresolved: kept
    w3 = math.exp(-1.0)
    den = 2 + w3 + 2.0
    # members m1 (11), m2 (12), m3 (13): the clade also contains 1.1 (species 1) -> 4 species
    mem = P.clade_members("1.1", cat)[1]
    assert sorted(mem) == ["1.1", "m1", "m2", "m3"]
    pi = lambda S_: sum(1 for m in mem if store[m] & S_) / len(mem)   # noqa: E731
    exp_q = {"asv_1": (2 + w3 + 2 * pi({"PGF_A"})) / den,
             "asv_2": (2 + 2 * pi({"PGF_B1", "PGF_B2"})) / den,
             "asv_4": (1 + 2 * pi({"PGF_D1", "PGF_D2"})) / den}
    fp = {f["id"]: f["probability"] for f in g["features"]}
    cp = {c["id"]: c["probability"] for c in g["cdss"]}
    for fid, q in exp_q.items():
        assert fp[fid] == pytest.approx(q) and cp[f"{fid}.CDS"] == pytest.approx(q)
    assert fp["asv_3"] == 0.5 and cp["asv_3.CDS"] == 0.5
    assert diag["feature_resolution"]["unresolved"] == 1
    assert P.required_genomes(rec, cat) == {"1.1", "2.1", "3.1", "m1", "m2", "m3"}


def test_reweight_asv_e3_applied_at_n1():
    """The 2026-12-17 default (MIN_N 1): E3 prices a single-source genome too, with exactly the
    values it gives at n = 2 -- n gates E3, it is not an input to q (the neighbours, the prior and
    the store are the same). min_n and n_built are recorded."""
    rec, store, cat = asv_fixture()
    g1, g2 = make_genome(), make_genome()
    d1, kn1 = P.reweight_asv(g1, rec, make_sources(), store, cat, n_built=1)
    _d2, kn2 = P.reweight_asv(g2, rec, make_sources(), store, cat, n_built=2)
    assert d1["applied"] and d1["reason"] is None
    assert (d1["n_built"], d1["min_n"]) == (1, 1)
    assert kn1 == kn2 == {"asv_1": 1.0, "asv_2": 0.5, "asv_4": 1.0}
    assert {f["id"]: f["probability"] for f in g1["features"]} == \
        {f["id"]: f["probability"] for f in g2["features"]}
    assert {c["id"]: c["probability"] for c in g1["cdss"]} == \
        {c["id"]: c["probability"] for c in g2["cdss"]}


def test_estimator_metadata():
    m = P.estimator_metadata()
    assert m["estimator"] == "E3" and m["neighbour_dedup"] == "species" and m["K"] == 100
    assert P.estimator_metadata(mode="kn")["estimator"] == "kn"
    # the gating rule follows min_n and the gene-content rule (2026-12-17)
    assert m["gating_rule"].startswith("E3 replaces k/n at every selection size (n >= 1)")
    assert P.estimator_metadata(min_n=2)["gating_rule"] == (
        "E3 replaces k/n only when >= 2 source genomes were built; otherwise (and for features "
        "without a PGFam, or whose estimate is 0 although a built source genome carries them) "
        "probability = k/n")             # the text the shipped builds' manifests carry
    vote = P.estimator_metadata(content="VOTE|x")["gating_rule"]
    # the vote genomes keep the vote's initial p, never k/n; the one stamp is uploaded for every
    # object, so it also names the union-fallback genomes, whose base is k/n (review 2026-12-17)
    assert vote.endswith(P.VOTE_FALLBACK_CLAUSE) and vote.count(P.VOTE_FALLBACK_CLAUSE) == 1
    head = vote[:-len(P.VOTE_FALLBACK_CLAUSE)]
    assert "k/n" not in head and "the vote's initial probability" in head
    assert "the union genome kept" in P.VOTE_FALLBACK_CLAUSE and "k/n instead" in P.VOTE_FALLBACK_CLAUSE
    v2 = P.estimator_metadata(min_n=2, content="VOTE|x")["gating_rule"]
    assert v2.endswith(P.VOTE_FALLBACK_CLAUSE) and "k/n" not in v2[:-len(P.VOTE_FALLBACK_CLAUSE)]
    # the union texts carry no fallback clause
    assert P.VOTE_FALLBACK_CLAUSE not in P.estimator_metadata()["gating_rule"]


# =========================================================================== fix round 2
def test_decisions_capped_at_hits_used_by_rank():
    """Only the first HITS_USED (100) decisions by rank enter (PE top[:100])."""
    decs = [dec(i, f"{i}.1", round(0.95 - i * 1e-4, 4), species=f"Sp {i}") for i in range(1, 101)]
    decs.append(dec(101, "101.1", 0.999, species="Sp 101"))   # best identity, rank 101
    rec = {"selected": [], "decisions": list(reversed(decs))}   # stored order must not matter
    ids = [g for g, _ in P.neighbours_from_decisions(rec)]
    assert "101.1" not in ids and len(ids) == 100 and ids[0] == "1.1"
    ids101 = [g for g, _ in P.neighbours_from_decisions(rec, hits_used=101)]
    assert ids101[0] == "101.1" and len(ids101) == 100            # K = 100 still caps
    assert P.HITS_USED == 100


def test_estimator_metadata_kn_is_minimal():
    assert P.estimator_metadata(mode="kn") == {
        "estimator": "kn", "estimator_id": "k/n", "gating_rule": "k/n everywhere (--pfunc kn)"}
    m = P.estimator_metadata()
    assert m["hits_used"] == 100 and "source_digest" in m and "prior_anchor" in m


def test_source_digest_order_insensitive_and_sensitive_to_function_and_alias():
    s1, s2 = make_sources()[:2]
    d = P.source_digest(s2)
    rev = {**s2, "features": list(reversed(s2["features"]))}
    assert P.source_digest(rev) == d
    fn = copy.deepcopy(s2)
    fn["features"][2]["functions"] = ["prod c"]                     # product string re-fetched
    assert P.source_digest(fn) != d
    al = copy.deepcopy(s2)
    al["features"][1]["aliases"] = [["PGFAM", "PGF_B9"]]            # alias alone changed
    assert P.source_digest(al) != d
    top = copy.deepcopy(s2)
    top["features"][0]["pgfam_id"] = "PGF_B7"                       # top-level pgfam_id counts
    assert P.source_digest(top) != d
    # no PGFam -> the ('function', '') pair; still a stable hex digest
    assert len(P.source_digest({"features": [{"functions": ["x"]}]})) == 64
    assert P.source_digests(["1.1", "2.1"], [s1, s2]) == {"1.1": P.source_digest(s1), "2.1": d}


def anchor_fixture():
    """selected 1.1 (FamA), 2.1 (FamB), 3.1; FamA and FamB each have 3 other member species."""
    rec = {"selected": [sel("1.1", 0.99, "Sp one"), sel("2.1", 0.99, "Sp two"),
                        sel("3.1", 0.99, "Sp three")],
           "decisions": [dec(1, "1.1", 0.99, species="Sp one"),
                         dec(2, "2.1", 0.99, species="Sp two"),
                         dec(3, "3.1", 0.99, species="Sp three")]}
    store = {"1.1": {"PGF_A"}, "2.1": {"PGF_A", "PGF_D1"}, "3.1": {"PGF_A"},
             "a1": {"PGF_A"}, "a2": {"PGF_A"}, "a3": {"PGF_A"},
             "b1": {"PGF_D1"}, "b2": {"PGF_D1"}, "b3": {"PGF_X"}}
    cat = P.CladeCatalogue({"1.1": (1, "FamA", "Ord"), "a1": (11, "FamA", "Ord"),
                            "a2": (12, "FamA", "Ord"), "a3": (13, "FamA", "Ord"),
                            "2.1": (2, "FamB", "Ord"), "b1": (21, "FamB", "Ord"),
                            "b2": (22, "FamB", "Ord"), "b3": (23, "FamB", "Ord")})
    return rec, store, cat


def test_prior_anchored_on_first_built_rep_failed_rep_stays_neighbour():
    rec, store, cat = anchor_fixture()
    assert P.prior_anchor(rec) == "1.1" and P.prior_anchor(rec, ["2.1", "3.1"]) == "2.1"
    assert P.prior_anchor(rec, ["3.1"]) == "3.1" and P.prior_anchor({"selected": []}) is None
    srcs = [{"id": "2.1", "features": []}, {"id": "3.1", "features": []}]
    g = make_genome()
    diag, kn = P.reweight_asv(g, rec, srcs, store, cat, n_built=2, built_ids=["2.1", "3.1"])
    assert diag["applied"] and diag["anchor"] == "2.1" and diag["anchor_selected"] == "1.1"
    assert diag["anchor_built"] is False and diag["reps_not_built"] == ["1.1"]
    assert diag["anchor_family"] == "FamB" and diag["clade_rank"] == "family"
    assert diag["n_neighbours"] == 3 and diag["n_neighbours_used"] == 3   # 1.1 still a neighbour
    # PGF_A: neighbours 1.1, 2.1, 3.1 all carry it (w 1); FamB members 2.1, b1, b2, b3 -> 1/4
    fp = {f["id"]: f["probability"] for f in g["features"]}
    assert fp["asv_1"] == pytest.approx((3 + 2 * 1 / 4) / (3 + 2))
    assert diag["source_digests"] == P.source_digests(["2.1", "3.1"], srcs)
    # without built ids: the old rule (anchor = selected[0]), anchor_built unknown
    d0, _ = P.reweight_asv(make_genome(), rec, srcs, store, cat, n_built=2)
    assert d0["anchor"] == "1.1" and d0["anchor_built"] is None and d0["reps_not_built"] is None
    d1, _ = P.reweight_asv(make_genome(), rec, srcs, store, cat, n_built=3,
                           built_ids=["1.1", "2.1", "3.1"])
    assert d1["anchor"] == "1.1" and d1["anchor_built"] is True and d1["reps_not_built"] == []


def test_required_genomes_covers_every_anchor_candidate():
    rec, store, cat = anchor_fixture()
    base = {"1.1", "2.1", "3.1"}
    assert P.required_genomes(rec, cat) == base | {"a1", "a2", "a3"}
    assert P.required_genomes(rec, cat, anchors=["2.1"]) == base | {"b1", "b2", "b3"}
    assert P.required_genomes(rec, cat, anchors=["1.1", "2.1"]) == \
        base | {"a1", "a2", "a3", "b1", "b2", "b3"}


def test_no_feature_resolved_reason():
    rec, store, cat = asv_fixture()
    g = {"id": "asv", "features": [{"id": "x", "functions": ["Nothing"], "aliases": [],
                                    "probability": 0.5}], "cdss": []}
    before = copy.deepcopy(g)
    diag, kn = P.reweight_asv(g, rec, [{"id": "1.1", "features": []},
                                       {"id": "2.1", "features": []}], store, cat, n_built=2,
                              built_ids=["1.1", "2.1"])
    assert not diag["applied"] and diag["reason"] == "no feature resolved to a PGFam"
    assert diag["n_neighbours_used"] == 3 and not diag["no_estimate"] and kn == {} and g == before
    # no usable neighbour and no clade -> the no-estimate reason
    g2 = make_genome()
    d2, _ = P.reweight_asv(g2, rec, make_sources(), {}, P.CladeCatalogue({}), n_built=2)
    assert not d2["applied"] and d2["reason"].startswith("no estimate")


def test_catalogue_meta_currency_and_rebuild_cli(tmp_path, monkeypatch):
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    cache = tmp_path / "cache.json"
    cache.write_text(json.dumps({"100.1": ["PGF_1"]}))
    monkeypatch.setattr(P, "resolve_taxid", lambda t, db: (100, "FamA", "OrdX"))
    monkeypatch.setattr(P, "load_taxdb", lambda *a, **k: object())
    out = tmp_path / "cat.json"
    assert P.main(["build-catalogue", "--cache", str(cache), "--out", str(out)]) == 0
    meta = P.catalogue_meta(str(out))
    assert meta["n_genomes"] == 1 and P.catalogue_meta_is_current(meta, str(cache))
    assert P.catalogue_taxonomy_ok(meta) and meta["taxdump"]["merged"]["path"] == MINI_PATHS[2]
    # the taxonomy test is separate from the staleness one: a catalogue stamped merged None (as
    # every build before the fix) is refused although it is current for the cache; a _meta with
    # no 'taxdump' key (hand-built) is accepted
    old = {**meta, "taxdump": {"nodes": MINI_PATHS[0], "names": MINI_PATHS[1], "merged": None}}
    assert P.catalogue_meta_is_current(old, str(cache)) and not P.catalogue_taxonomy_ok(old)
    assert P.catalogue_taxonomy_ok({k: v for k, v in meta.items() if k != "taxdump"})
    assert P.load_clade_catalogue(str(out)).path == str(out)
    os.utime(cache, (1, 1))
    assert not P.catalogue_meta_is_current(meta, str(cache))
    assert not P.catalogue_meta_is_current(meta, str(tmp_path / "absent.json"))
    cmd = P.catalogue_rebuild_command(str(cache), str(out))
    assert "systemd-run --user" in cmd and "MemoryMax" in cmd and "build-catalogue" in cmd
    assert f"--cache {cache}" in cmd and f"--out {out}" in cmd
    with pytest.raises(SystemExit):
        P.main(["build-catalogue", "--cache", str(cache), "--out", str(cache)])


def test_zero_estimate_keeps_kn():
    """A feature whose family no neighbour and no clade member carries (the PGFam cache
    disagrees with the genome dict that resolved it) would get q = 0; it keeps k/n instead,
    because a built source genome carries it."""
    rec, store, cat = asv_fixture()
    store = {g: set(s) for g, s in store.items()}
    for g in store:                       # nobody in the store carries asv_4's families
        store[g] -= {"PGF_D1", "PGF_D2"}
    g = make_genome()
    diag, kn = P.reweight_asv(g, rec, make_sources(), store, cat, n_built=2)
    assert diag["applied"] and diag["n_zero_kept_kn"] == 1
    fp = {f["id"]: f["probability"] for f in g["features"]}
    cp = {c["id"]: c["probability"] for c in g["cdss"]}
    assert fp["asv_4"] == 1.0 and cp["asv_4.CDS"] == 1.0          # k/n kept, not 0
    assert "asv_4" not in kn and fp["asv_1"] < 1.0                  # the others reweighted
    assert all(v > 0 for v in fp.values())


# =========================================================================== merged.dmp
def test_the_modules_are_this_worktree_s():
    """Several scripts put the live tree on sys.path: these tests must exercise this tree."""
    here = os.path.realpath(ROOT) + os.sep
    for m in (P, NT, S):
        assert os.path.realpath(m.__file__).startswith(here), m.__file__


def test_load_taxdb_reads_merged_dmp_and_keeps_the_positional_pair(tmp_path, monkeypatch):
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    db = P.load_taxdb()
    assert db.oldtaxid2newtaxid == {900001: 562, 900002: 83333, 900003: 561, 900004: 2173}
    assert P.load_taxdb(*MINI_PATHS[:2]) is db                          # merged.dmp beside nodes
    assert P.load_taxdb(nodes_dmp=MINI_PATHS[0], names_dmp=MINI_PATHS[1],
                        merged_dmp=MINI_PATHS[2]) is db
    assert os.path.basename(P.TAXDUMP_MERGED) == "merged.dmp"
    bare = tmp_path / "no_merged"                    # a dump without merged.dmp is never loaded
    bare.mkdir()
    for f in MINI_PATHS[:2]:
        (bare / os.path.basename(f)).write_bytes(open(f, "rb").read())
    with pytest.raises(NT.MergedDmpMissing):
        P.load_taxdb(str(bare / "nodes.dmp"), str(bare / "names.dmp"))


def test_resolve_taxid_maps_a_retired_id_to_its_current_id():
    """taxdump_mini: 900001 -> 562 (species), 900002 -> 83333 (a strain of 562), 900003 -> 561
    (the genus Escherichia: no species), 900099 is in neither file (a deleted taxon)."""
    import taxopy
    db = P.load_taxdb(*MINI_PATHS)
    coli = (562, "Enterobacteriaceae", "Enterobacterales")
    assert P.resolve_taxid(562, db) == coli
    assert P.resolve_taxid(900001, db) == coli and P.resolve_taxid("900001", db) == coli
    assert P.resolve_taxid(900002, db) == coli
    assert P.resolve_taxid(900003, db) == (None, "Enterobacteriaceae", "Enterobacterales")
    assert taxopy.Taxon(NT.current_taxid_in(db, 900003), db).rank_name_dictionary["genus"] == \
        "Escherichia"
    assert P.resolve_taxid(900004, db) == (2173, "Methanobacteriaceae", "Methanobacteriales")
    assert P.resolve_taxid(900099, db) == (None, None, None)
    # what the mapping prevents: taxopy keeps the retired id as its own species taxid
    assert taxopy.Taxon(900001, db).rank_taxid_dictionary["species"] == 900001
    # a test double (no merged map) maps nothing and resolves nothing, as before
    assert P.resolve_taxid(900001, object()) == (None, None, None)


def test_taxdump_of_names_the_dump_a_catalogue_is_resolved_with(tmp_path, monkeypatch):
    import taxopy
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    assert P.taxdump_of(None) == NT.taxdump_paths() == P.taxdump_of(object())
    db = P.load_taxdb(*MINI_PATHS)
    assert [os.path.realpath(f) for f in P.taxdump_of(db)] == [os.path.realpath(f) for f in MINI_PATHS]
    no_merged = taxopy.TaxDb(nodes_dmp=MINI_PATHS[0], names_dmp=MINI_PATHS[1], keep_files=True)
    with pytest.raises(ValueError, match="without merged.dmp"):
        P.taxdump_of(no_merged)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(tmp_path))                # no dump there
    with pytest.raises(NT.TaxdumpNotFound):
        P.taxdump_of(object())
    cache = tmp_path / "cache.json"
    cache.write_text(json.dumps({"562.1": ["PGF_1"]}))
    out = tmp_path / "cat.json"
    with pytest.raises(NT.TaxdumpNotFound):                              # nothing is written
        P.build_clade_catalogue(str(cache), taxdb=object(), out_path=str(out), log=None)
    with pytest.raises(ValueError, match="Nothing was written"):
        P.build_clade_catalogue(str(cache), taxdb=no_merged, out_path=str(out), log=None)
    assert not out.exists()


def test_a_catalogue_over_retired_ids_has_no_retired_species(tmp_path, monkeypatch):
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    gids = ("562.3", "900001.5", "900002.1", "900003.1", "28901.2", "2173.1", "900004.1",
            "900099.1")
    cache = tmp_path / "cache.json"
    cache.write_text(json.dumps({g: ["PGF_1"] for g in gids}))
    out = tmp_path / "cat.json"
    meta = P.build_clade_catalogue(str(cache), out_path=str(out), log=None)    # loads the dump
    assert NT.stamp_is_current_rule(meta["taxdump"]) and P.catalogue_taxonomy_ok(meta)
    assert NT.stamp_is_current_rule(P.catalogue_meta(str(out))["taxdump"])
    assert meta["n_taxa_retired"] == 4 and meta["n_genomes_retired_taxid"] == 4
    assert meta["n_unresolved_taxid"] == 1 and meta["n_without_species_rank"] == 2   # 900099, 900003
    cat = P.load_clade_catalogue(str(out))
    species = {v[0] for v in cat.genomes.values()} - {None}
    assert species == {562, 28901, 2173} and not species & set(NT.load_merged(MINI_PATHS[2]))
    assert cat.genomes["900001.5"] == cat.genomes["900002.1"] == cat.genomes["562.3"] == \
        (562, "Enterobacteriaceae", "Enterobacterales")
    assert cat.genomes["900003.1"] == (None, "Enterobacteriaceae", "Enterobacterales")
    # 562 is ONE species of the family (one member), not one per retired id; and a source of
    # species 562 filed under a retired id excludes its own species
    rank, mem = P.clade_members("900001.5", cat, min_clade=2)
    assert (rank, sorted(mem)) == ("family", ["28901.2", "562.3"])
    sp = cat.ranks_for("900002.9")[0]                                    # via 'taxa'
    assert sp == 562 and P.clade_members("900002.9", cat, exclude_species={sp}, min_clade=1)[1] \
        == ["28901.2"]


def mini_copy(where, merged_lines):
    """A copy of taxdump_mini in `where` whose merged.dmp holds `merged_lines` only: its paths."""
    os.makedirs(where, exist_ok=True)
    for f in MINI_PATHS[:2]:
        with open(f, "rb") as src, open(os.path.join(where, os.path.basename(f)), "wb") as dst:
            dst.write(src.read())
    with open(os.path.join(where, "merged.dmp"), "w") as fh:
        fh.writelines(f"{old}\t|\t{new}\t|\n" for old, new in merged_lines)
    return tuple(os.path.join(where, f) for f in ("nodes.dmp", "names.dmp", "merged.dmp"))


def test_exclude_species_maps_a_retired_id_to_the_catalogue_s_species(tmp_path, monkeypatch):
    """A held-out caller that passes its source's RETIRED species id (900001, merged into 562)
    excludes species 562, whose key in a catalogue of the fix is the current id."""
    here = os.path.realpath(ROOT) + os.sep
    assert os.path.realpath(P.__file__).startswith(here) and os.path.realpath(NT.__file__).startswith(here)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    cache = tmp_path / "cache.json"
    cache.write_text(json.dumps({g: ["PGF_1"] for g in ("562.3", "900001.5", "28901.2", "28901.7")}))
    out = tmp_path / "cat.json"
    P.build_clade_catalogue(str(cache), out_path=str(out), log=None)
    cat = P.load_clade_catalogue(str(out))
    assert P.clade_members("28901.2", cat, min_clade=1) == ("family", ["28901.2", "562.3"])
    for ex in ({562}, {900001}, {"900001"}):
        assert P.clade_members("28901.2", cat, exclude_species=ex, min_clade=1) == \
            ("family", ["28901.2"]), ex
    # the source itself filed under the retired id, excluded by its own (raw) species id
    assert P.clade_members("900001.5", cat, exclude_species={900001}, exclude_genomes={"900001.5"},
                           min_clade=1) == ("family", ["28901.2"])
    assert P.excluded_species_ids({900001, 28901}, cat.meta) == {900001, 562, 28901}
    with pytest.raises(ValueError):                                      # not an id: as before
        P.clade_members("28901.2", cat, exclude_species={"abc"}, min_clade=1)

    # the catalogue's own stamped merged.dmp maps, not the default dump: with a default dump whose
    # merged.dmp is empty, 900001 is still mapped ...
    empty = mini_copy(str(tmp_path / "dump_empty_merged"), [])
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", os.path.dirname(empty[0]))
    assert P.clade_members("28901.2", cat, exclude_species={900001}, min_clade=1)[1] == ["28901.2"]
    # ... and a catalogue stamped with another dump maps through that dump's merged.dmp only
    other = mini_copy(str(tmp_path / "dump_other"), [(900005, 562)])
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    stamped = P.CladeCatalogue(cat.genomes, cat.taxa, {"taxdump": NT.taxdump_stamp(other)})
    assert P.clade_members("28901.2", stamped, exclude_species={900005}, min_clade=1)[1] == ["28901.2"]
    assert P.clade_members("28901.2", stamped, exclude_species={900001}, min_clade=1)[1] == \
        ["28901.2", "562.3"]
    # the stamped merged.dmp gone: the default dump maps (said once); no default dump either: refused
    monkeypatch.setattr(P, "_EXCLUSION_NOTICES", set())
    os.remove(other[2])
    assert P.clade_members("28901.2", stamped, exclude_species={900001}, min_clade=1)[1] == ["28901.2"]
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(tmp_path / "no_dump_here"))
    with pytest.raises(NT.TaxdumpNotFound,
                       match=r"\[clade\] exclude_species cannot be mapped.*Set PRGR_TAXDUMP_DIR"):
        P.clade_members("28901.2", stamped, exclude_species={900001}, min_clade=1)
    # no exclusion reads no dump at all
    assert P.clade_members("28901.2", stamped, min_clade=1)[1] == ["28901.2", "562.3"]
    assert P.excluded_species_ids(None, stamped.meta) == set()
    # a catalogue built before the fix is refused for its taxonomy first, with no dump in reach
    pre_fix = P.CladeCatalogue(cat.genomes, cat.taxa, {"taxdump": {"nodes": MINI_PATHS[0],
                                                                   "names": MINI_PATHS[1],
                                                                   "merged": None}})
    with pytest.raises(P.CatalogueTaxonomyError):
        P.clade_members("28901.2", pre_fix, exclude_species={900001}, min_clade=1)


def no_dump_anywhere(tmp_path, monkeypatch):
    """PRGR_TAXDUMP_DIR unset, and neither 'this tree' nor 'the live checkout' holds a dump."""
    monkeypatch.delenv("PRGR_TAXDUMP_DIR", raising=False)
    for attr in ("ROOT", "LIVE_TREE"):
        d = tmp_path / f"empty_{attr.lower()}"
        d.mkdir(exist_ok=True)
        monkeypatch.setattr(NT, attr, str(d))
    with pytest.raises(NT.TaxdumpNotFound):
        NT.taxdump_paths()


def test_exclude_species_that_are_species_keys_read_no_dump(tmp_path, monkeypatch):
    """An id the catalogue holds as a species (a genome's, a stored taxon's, or one ranks_for looked
    up) is excluded as it is: no dump is read, so a held-out caller that passes the source's
    species as ranks_for gives it answers as before the fix on a machine without any dump."""
    here = os.path.realpath(ROOT) + os.sep
    assert os.path.realpath(P.__file__).startswith(here) and os.path.realpath(NT.__file__).startswith(here)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    cache = tmp_path / "cache.json"
    cache.write_text(json.dumps({"562.3": ["PGF_1"], "900001.5": ["PGF_1"], "28901.2": ["PGF_1"],
                                 "2173.1": []}))                       # 2173: a stored taxon only
    out = tmp_path / "cat.json"
    P.build_clade_catalogue(str(cache), out_path=str(out), log=None)
    cat = P.load_clade_catalogue(str(out))
    assert cat.species_keys == {562, 28901, 2173} and "2173.1" not in cat.genomes
    want = {}                                       # the answers with the dump in reach
    for anchor, ex in (("28901.2", {562}), ("562.3", {28901}), ("562.3", {"28901"}),
                       ("562.3", {2173}), ("562.3", {562, 28901})):
        want[anchor, frozenset(ex)] = P.clade_members(anchor, cat, exclude_species=ex, min_clade=1)
    assert want["28901.2", frozenset({562})] == ("family", ["28901.2"])
    assert want["562.3", frozenset({28901})] == ("family", ["562.3"])
    assert want["562.3", frozenset({2173})] == ("family", ["28901.2", "562.3"])
    no_dump_anywhere(tmp_path, monkeypatch)

    def no_read(*a, **k):
        raise AssertionError("merged.dmp was read")
    monkeypatch.setattr(NT, "load_merged", no_read)
    for (anchor, ex), got in want.items():
        assert P.clade_members(anchor, cat, exclude_species=set(ex), min_clade=1) == got, ex
    sp_src = cat.ranks_for("28901.99")[0]                               # via 'taxa', as the gate
    assert P.clade_members("562.3", cat, exclude_species={sp_src}, exclude_genomes={"28901.99"},
                           min_clade=1) == ("family", ["562.3"])
    with pytest.raises(AssertionError, match="merged.dmp was read"):    # a non-key id is mapped
        P.clade_members("562.3", cat, exclude_species={900001}, min_clade=1)
    assert P.excluded_species_ids({562, 28901}, cat.meta, cat.species_keys) == {562, 28901}
    # a species ranks_for looks up in a TaxDb becomes a key too
    small = P.CladeCatalogue({g: cat.genomes[g] for g in ("562.3", "28901.2")}, {}, cat.meta)
    assert small.species_keys == {562, 28901}
    assert small.ranks_for("2173.9", taxdb=P.load_taxdb(*MINI_PATHS))[0] == 2173
    assert 2173 in small.species_keys
    assert P.clade_members("562.3", small, exclude_species={2173}, min_clade=1) == \
        ("family", ["28901.2", "562.3"])


def test_exclude_species_uses_the_stamped_merged_dmp_only_while_it_is_unchanged(tmp_path,
                                                                               monkeypatch, capsys):
    """The stamped merged.dmp is used only with the size and mtime_ns its stamp records; otherwise
    the default dump's, said once per process naming both files; with no default dump, refused."""
    assert os.path.realpath(P.__file__).startswith(os.path.realpath(ROOT) + os.sep)
    monkeypatch.setattr(P, "_EXCLUSION_NOTICES", set())
    g = {"562.3": (562, "Enterobacteriaceae", "Enterobacterales"),
         "28901.2": (28901, "Enterobacteriaceae", "Enterobacterales")}
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)                        # 900005 is not retired here
    mini_merged = NT.taxdump_paths()[2]

    def clade(cat, ex):
        return P.clade_members("28901.2", cat, exclude_species=ex, min_clade=1)[1]
    # unchanged: the stamped file maps (900005 -> 562), nothing is said
    a = mini_copy(str(tmp_path / "dump_a"), [(900005, 562)])
    cat_a = P.CladeCatalogue(g, None, {"taxdump": NT.taxdump_stamp(a)})
    assert clade(cat_a, {900005}) == ["28901.2"] and capsys.readouterr().err == ""
    # replaced in place (another size): the default dump maps instead, said once with both files
    with open(a[2], "w") as fh:
        fh.write("900006\t|\t562\t|\n900007\t|\t562\t|\n")
    assert clade(cat_a, {900005}) == ["28901.2", "562.3"]
    err = capsys.readouterr().err
    assert err.count("[clade]") == 1 and a[2] in err and mini_merged in err
    assert "is not the file the catalogue was built with" in err and "another NCBI release" in err
    assert clade(cat_a, {900005}) == ["28901.2", "562.3"] and capsys.readouterr().err == ""
    # the same size, another mtime: not the stamped file either
    b = mini_copy(str(tmp_path / "dump_b"), [(900005, 562)])
    cat_b = P.CladeCatalogue(g, None, {"taxdump": NT.taxdump_stamp(b)})
    st = os.stat(b[2])
    os.utime(b[2], ns=(st.st_atime_ns, st.st_mtime_ns + 10 ** 9))
    assert clade(cat_b, {900005}) == ["28901.2", "562.3"]
    err = capsys.readouterr().err
    assert err.count("[clade]") == 1 and b[2] in err and "mtime_ns" in err
    # the dump moved (a copy that keeps size and mtime, e.g. on another machine): the default dump
    # is the stamped file's content, and the notice says so
    c = mini_copy(str(tmp_path / "dump_c"), [(900005, 562)])
    cat_c = P.CladeCatalogue(g, None, {"taxdump": NT.taxdump_stamp(c)})
    moved = tmp_path / "dump_c_moved"
    os.rename(os.path.dirname(c[0]), moved)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(moved))
    assert clade(cat_c, {900005}) == ["28901.2"]
    err = capsys.readouterr().err
    assert "is not on this machine" in err and str(moved / "merged.dmp") in err
    assert "match the stamp" in err
    # no default dump: refused, saying to set PRGR_TAXDUMP_DIR (set to nothing, or unset)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(tmp_path / "no_dump_here"))
    with pytest.raises(NT.TaxdumpNotFound, match="Set PRGR_TAXDUMP_DIR"):
        clade(cat_a, {900005})
    no_dump_anywhere(tmp_path, monkeypatch)
    with pytest.raises(NT.TaxdumpNotFound, match="Set PRGR_TAXDUMP_DIR"):
        clade(cat_c, {900005})
    assert clade(cat_c, {562}) == ["28901.2"]                           # a species key: no dump


def test_exclude_species_on_a_hand_built_catalogue(tmp_path, monkeypatch, capsys):
    """No 'taxdump' key. An id that is a species key is excluded as it is (also a retired id the
    catalogue is keyed by); any other id is mapped with the default dump. With no dump found,
    select_references._dedup_taxon's rule: PRGR_TAXDUMP_DIR set re-raises, unset keeps the raw ids
    and says so once."""
    assert os.path.realpath(P.__file__).startswith(os.path.realpath(ROOT) + os.sep)
    monkeypatch.setattr(P, "_EXCLUSION_NOTICES", set())
    fam = ("Enterobacteriaceae", "Enterobacterales")
    keyed_raw = P.CladeCatalogue({"562.3": (562, *fam), "900001.5": (900001, *fam),
                                  "28901.2": (28901, *fam)})
    hand = P.CladeCatalogue({"562.3": (562, *fam), "28901.2": (28901, *fam)})
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    # species keys, as given (as before the fix), with or without a dump
    assert P.clade_members("28901.2", keyed_raw, exclude_species={900001}, min_clade=1)[1] == \
        ["28901.2", "562.3"]
    assert P.clade_members("28901.2", keyed_raw, exclude_species={562}, min_clade=1)[1] == \
        ["28901.2", "900001.5"]
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(tmp_path / "no_dump_here"))
    assert P.clade_members("28901.2", keyed_raw, exclude_species={900001}, min_clade=1)[1] == \
        ["28901.2", "562.3"]
    # a non-key retired id is mapped with the default dump
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    assert P.clade_members("28901.2", hand, exclude_species={900001}, min_clade=1)[1] == ["28901.2"]
    # PRGR_TAXDUMP_DIR naming no dump is a misconfiguration: raised
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(tmp_path / "no_dump_here"))
    with pytest.raises(NT.TaxdumpNotFound, match="PRGR_TAXDUMP_DIR"):
        P.clade_members("28901.2", hand, exclude_species={900001}, min_clade=1)
    assert capsys.readouterr().err == ""
    # no dump anywhere and PRGR_TAXDUMP_DIR unset: the raw ids, said once per process
    with monkeypatch.context() as m:
        no_dump_anywhere(tmp_path, m)
        for _ in range(2):
            assert P.clade_members("28901.2", hand, exclude_species={900001}, min_clade=1)[1] == \
                ["28901.2", "562.3"]
        err = capsys.readouterr().err
        assert err.count("[clade] no NCBI taxdump on this machine") == 1 and "hand-built" in err
    # a dump found without merged.dmp is an error, not 'no dump'
    no_merged = os.path.dirname(mini_copy(str(tmp_path / "dump_no_merged"), [])[0])
    os.remove(os.path.join(no_merged, "merged.dmp"))
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", no_merged)
    with pytest.raises(NT.MergedDmpMissing):
        P.clade_members("28901.2", hand, exclude_species={900001}, min_clade=1)
    assert P.clade_members("28901.2", hand, exclude_species={562}, min_clade=1)[1] == ["28901.2"]
    assert sorted(P.clade_members("28901.2", keyed_raw, min_clade=1)[1]) == \
        ["28901.2", "562.3", "900001.5"]


def old_catalogue(tmp_path, taxdump):
    """A catalogue JSON as made before the fix (taxdump stamped with merged None)."""
    p = tmp_path / "old_catalogue.json"
    p.write_text(json.dumps({"_meta": {"taxdump": taxdump}, "taxa": {"150": [150, "FamA", "OrdX"]},
                             "genomes": {"100.1": [100, "FamA", "OrdX"], "200.1": [200, "FamA", "OrdX"],
                                         "300.5": [300, "FamA", "OrdX"]}}))
    return str(p)


@pytest.mark.parametrize("stamp", [
    {"nodes": "/x/nodes.dmp", "names": "/x/names.dmp", "merged": None},          # every old build
    {"nodes": "/x/nodes.dmp", "names": "/x/names.dmp", "merged": "/x/merged.dmp"},  # 12-25 trial
])
def test_a_catalogue_built_before_the_fix_loads_but_answers_no_clade(tmp_path, stamp):
    path = old_catalogue(tmp_path, stamp)
    cat = P.load_clade_catalogue(path)
    assert len(cat.genomes) == 3 and not cat.taxonomy_ok
    rec = {"selected": [sel("100.1", 0.99)], "decisions": []}
    for call in (lambda: P.clade_members("100.1", cat), lambda: cat.ranks_for("150.9"),
                 lambda: P.required_genomes(rec, cat),
                 lambda: P.reweight_asv(make_genome(), rec, make_sources(), {}, cat, n_built=2)):
        with pytest.raises(P.CatalogueTaxonomyError, match="merged.dmp fix") as e:
            call()
        assert path in str(e.value) and "build-catalogue" in str(e.value)
        assert "Nothing was written" not in str(e.value)
        assert f"--out {P.rebuilt_catalogue_path(path)}" in str(e.value)     # a new file
        assert f"--out {path}" not in str(e.value)
    # the same rows without the stamp (hand-built) or with the fix's marker answer
    hand = P.CladeCatalogue(cat.genomes, cat.taxa)
    assert hand.taxonomy_ok and P.clade_members("100.1", hand)[0] == "family"
    marked = P.CladeCatalogue(cat.genomes, cat.taxa, {"taxdump": NT.taxdump_stamp(MINI_PATHS)})
    assert P.clade_members("150.9", marked)[0] == "family"
    # the builders' preflight text (default tail) is unchanged
    assert P.catalogue_taxonomy_message("X", "CMD").endswith(
        "Rebuild it to a new file, keeping this one (builds made from it name it in their "
        f"provenance), then give the run the new file ({P.GIVE_CATALOGUE}): CMD. Nothing was "
        "written.")


def test_rebuild_commands_write_a_new_file_and_carry_the_taxdump_variable(monkeypatch, tmp_path):
    """A catalogue refused as made before the fix is rebuilt beside itself under
    '<stem>.ncbi-merged-v1.json' (the old file is kept: builds name it in their provenance), and
    both rebuild commands pass PRGR_TAXDUMP_DIR on to systemd-run, which does not inherit the
    caller's environment."""
    import shlex
    import pfunc_strings as PS
    assert P.rebuilt_catalogue_path("/a/e3_clade_catalogue.json") == \
        "/a/e3_clade_catalogue.ncbi-merged-v1.json"
    # a refused file that already carries the marker is never its own rebuild target
    assert P.rebuilt_catalogue_path("/a/x.ncbi-merged-v1.json") == "/a/x.ncbi-merged-v1.2.json"
    assert P.rebuilt_catalogue_path("/a/noext") == "/a/noext.ncbi-merged-v1.json"
    assert P.rebuilt_catalogue_path("/a/c.json.gz") == "/a/c.ncbi-merged-v1.json.gz"
    d = tmp_path / "a  dump"
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(d))
    for cmd in (P.catalogue_rebuild_command("/c.json", "/o.json"), PS.catalogue_rebuild_command("/o.json")):
        toks = shlex.split(cmd)
        assert toks[toks.index("-E") + 1] == f"PRGR_TAXDUMP_DIR={d}", cmd
        assert cmd.index("-E ") < cmd.index("--pipe")
    # a relative variable is made absolute: the unit runs in the tree root, not the caller's cwd
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", "rel")
    assert P.taxdump_env_flag() == f"-E {shlex.quote('PRGR_TAXDUMP_DIR=' + str(tmp_path / 'rel'))} "
    monkeypatch.delenv("PRGR_TAXDUMP_DIR")
    for cmd in (P.catalogue_rebuild_command("/c.json", "/o.json"), PS.catalogue_rebuild_command("/o.json")):
        assert "PRGR_TAXDUMP_DIR" not in cmd and "  " not in cmd
    # every path is one shell word, also with spaces
    sp = tmp_path / "w pg"
    toks = shlex.split(P.catalogue_rebuild_command(str(sp / "c.json"), str(sp / "o.json")))
    assert toks[toks.index("--cache") + 1] == str(sp / "c.json")
    assert toks[toks.index("--out") + 1] == str(sp / "o.json")
    toks = shlex.split(PS.catalogue_rebuild_command(str(sp / "o.json"), [str(sp / "r")], str(sp / "i.db")))
    assert toks[toks.index("--dir") + 1] == str(sp / "r")
    assert toks[toks.index("--index") + 1] == str(sp / "i.db")
    assert toks[toks.index("--out") + 1] == str(sp / "o.json")


def test_a_refusal_names_how_to_give_the_run_the_new_file_and_names_it_once_built(tmp_path):
    """The taxonomy refusal says how a run is given the rebuilt file (the option and the
    variable, with the path), and once that file exists and passes it names the file instead of
    printing the rebuild again."""
    import pfunc_strings as PS
    old = tmp_path / "cat.json"
    new = P.rebuilt_catalogue_path(str(old))
    cmd = P.catalogue_rebuild_command("/c.json", new)
    msg = P.catalogue_taxonomy_message(f"the clade catalogue {old}", cmd, new_path=new)
    assert cmd in msg and f"--pfunc-catalogue {new}" in msg and f"PRGR_PGFAM_CATALOGUE={new}" in msg
    assert "CATALOGUE=" in msg and "already exists" not in msg
    with open(new, "w") as fh:                       # a pre-fix file at the new path does not count
        json.dump({"_meta": {"taxdump": {"merged": None}}, "genomes": {}}, fh)
    assert "already exists" not in P.catalogue_taxonomy_message("x", cmd, new_path=new)
    with open(new, "w") as fh:
        json.dump({"_meta": {"taxdump": {"merged": {"path": "m"}, "taxid_rule": NT.TAXID_RULE}},
                   "genomes": {}}, fh)
    msg = P.catalogue_taxonomy_message("x", cmd, new_path=new)
    assert "already exists" in msg and new in msg and cmd not in msg
    assert f"--pfunc-catalogue {new}" in msg
    fmsg = PS.catalogue_taxonomy_message("y", PS.catalogue_rebuild_command(new) + " --no-resume",
                                         new_path=new)
    assert "already exists" in fmsg and f"PRGR_FUNCTION_CATALOGUE={new}" in fmsg
    assert f"--content-catalogue {new}" in fmsg


def test_the_catalogue_variable_sets_the_default_for_every_step(tmp_path):
    """PRGR_PGFAM_CATALOGUE replaces DEFAULT_CATALOGUE (made absolute) for a process started with
    it, so a step without a catalogue option reads the rebuilt file too."""
    import subprocess
    code = "import pfunc_estimator as P; print(P.DEFAULT_CATALOGUE)"
    env = dict(os.environ, PRGR_PGFAM_CATALOGUE="rel/new.json", PYTHONPATH=P.ROOT)
    out = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, env=env, capture_output=True,
                         text=True, check=True).stdout.strip()
    assert out == str(tmp_path / "rel" / "new.json")
    env.pop("PRGR_PGFAM_CATALOGUE")
    out = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, env=env, capture_output=True,
                         text=True, check=True).stdout.strip()
    assert out == os.path.join(P.ROOT, "bvbrc_cache", "e3_clade_catalogue.json")
