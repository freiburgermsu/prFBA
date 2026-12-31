"""Offline tests for the function-string content keys of the consensus vote (Andrew, 2026-12-22:
function strings are to reach the PGFam standard, multi-function proteins are split): consensus_vote
.vote_strings and the --content-key wiring of build_synthetic_genomes.py / _parallel.py. Synthetic
fixtures only (a tiny genome cache, function_strings records and index, the real codiffusion merge);
the network is never touched and no real store is read. The PGFam key's own behaviour is
tests/test_consensus_vote.py; what is tested here is that it does not move. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_consensus_vote_strings.py
"""
import copy
import hashlib
import json
import os
import sys
import time

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import build_synthetic_genomes as BSG  # noqa: E402
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import consensus_vote as CV  # noqa: E402
import function_strings as F  # noqa: E402
import pfunc_estimator as P  # noqa: E402

BSG._patch_taxonomy_viz()
assert os.path.dirname(os.path.abspath(CV.__file__)) == ROOT
assert os.path.dirname(os.path.abspath(F.__file__)) == ROOT

TAX = ("cellular organisms; Bacteria; Pseudomonadota; Gammaproteobacteria; Enterobacterales; "
       "Enterobacteriaceae; Escherichia")
AB = "Alpha (EC 1.1.1.1) / Beta"            # splits into two role keys
GD = "Gamma/Delta"                          # a bare '/' does not split (function_maps' rule)
ETA = "Eta (EC 2.2.2.2)"
HYP = "hypothetical protein"

# One table per genome: (product, PGFam number or None) in feature order. The genome dict (the
# fast builder's shape, what the merge reads) and the fv1 record (what the vote reads) are both
# built from it, so a relative and a built rep never disagree.
FEATS = {
    "1.1": [(AB, 1), (GD, 2), ("Zeta", None), (HYP, None)],
    "2.1": [(AB, 1), (GD, None), ("Beta", 3), (HYP, None)],
    "3.1": [(AB, 1), ("Alpha", None), (ETA, 4), (HYP, None)],
    "6.1": [("Alpha", 5), ("Beta", 3), (ETA, None)],
    "4.1": [],                               # a record with no annotation: dropped, counted
}
REPS = ("1.1", "2.1")                        # what asv_n2 selects
# q over the four kept relatives (1.1, 2.1, 3.1, 6.1 at w = 1; 4.1 empty, 5.1 no record)
ROLE_Q = {"alphaec1111": 0.75, "beta": 1.0, "gammadelta": 0.5, "zeta": 0.25,
          "hypotheticalprotein": 0.75, "alpha": 0.5, "etaec2222": 0.5}
STRING_Q = {AB: 0.75, GD: 0.5, "Zeta": 0.25, HYP: 0.75, "Beta": 0.5, "Alpha": 0.5, ETA: 0.5}
# the genome the vote builds: (function text, probability), reps' first-occurrence order first,
# then the values only a relative carries, sorted by key value
ROLE_GENOME = [("Alpha (EC 1.1.1.1)", 0.75), ("Beta", 1.0), (GD, 0.5), (HYP, 0.75),
               ("Alpha", 0.5), (ETA, 0.5)]
STRING_GENOME = [(AB, 0.75), (GD, 0.5), (HYP, 0.75), ("Beta", 0.5), ("Alpha", 0.5), (ETA, 0.5)]


# --------------------------------------------------------------------------- fixtures
def cds(gid, n, product, pg):
    al = [["PATRIC_id", f"fig|{gid}.peg.{n}"]]
    if pg:
        al.append(["PGFAM", pg])
    return {"type": "CDS", "functions": [product], "aliases": al, "pgfam_id": pg,
            "gene": None, "dna_sequence": "", "protein_translation": ""}


def pgf(n):
    return f"PGF_{n:08d}" if n else None


def src(gid, feats):
    return {"id": gid, "scientific_name": f"Org {gid}", "taxonomy": TAX, "gc_content": 0.5,
            "features": [cds(gid, i + 1, p, pgf(n)) for i, (p, n) in enumerate(feats)]}


def fv1(gid, feats):
    """The fv1 record of the same feature table (function_strings RECORDS: fn keyed by the whole
    string, with the source feature's families)."""
    fn, allpg = {}, set()
    for i, (prod, n) in enumerate(feats, 1):
        fid, p = f"fig|{gid}.peg.{i}", pgf(n)
        if p:
            allpg.add(p)
        e = fn.get(prod)
        if e is None:
            fn[prod] = {"n": 1, "fid": fid, "fid_pg": fid if p else None, "pgfam": p,
                        "pgfams": [p] if p else [], "figfam": None, "plfam": None, "gene": None}
            continue
        e["n"] += 1
        if p and not e["pgfam"]:
            e["fid_pg"], e["pgfam"] = fid, p
        if p and p not in e["pgfams"]:
            e["pgfams"].append(p)
    return {"genome_id": gid, "schema": F.SCHEMA_BVBRC, "snapshot": "test", "source": "fetched",
            "fetched_at": "2026-12-22 13:00:00 CST", "n_rows": len(feats), "n_rows_not_own": 0,
            "n_rows_with_product": len(feats),
            "n_rows_with_pgfam": sum(1 for _p, n in feats if n),
            "pgfams_all": sorted(allpg), "fn": fn}


def sel(gid, ident, species, rank):
    return {"rank": rank, "genome_id": gid, "taxon_id": int(gid.split(".")[0]),
            "organism": f"Org {gid}", "identity": ident, "align_score": ident * 500,
            "family": "Fam", "genus": None, "species": species, "role": "anchor",
            "confidence": "medium", "est_novel_fraction": 1.0, "est_genes": 100,
            "gene_set_empty": False, "equivalent_genomes": []}


def dec(rank, gid, ident, species, score=None, cov=1.0, agree=0.0, stage="identity_band"):
    return {"rank": rank, "genome_id": gid, "organism": f"Org {gid}", "identity": ident,
            "align_score": ident * 500 if score is None else score, "coverage": cov,
            "edlib_agreement": agree, "family": "Fam", "genus": None, "species": species,
            "disposition": "excluded", "stage": stage, "reason": "test"}


def record(selected, decisions):
    return {"asv_len": 400, "best_identity": 0.99, "midas_taxonomy": None, "rel_ab": 0.01,
            "tier": "species", "consensus_family": "fam", "n_selected": len(selected),
            "flags": ["select_all:window=0.0"], "selected": selected, "provenance": {},
            "decisions": decisions}


# 6.1 before 3.1: both carry 'Alpha' and ETA at w = 1, so the source rule (highest weight, list
# order breaking ties) must take 6.1
DECS = [dec(1, "1.1", 0.99, "Sp one"), dec(2, "2.1", 0.99, "Sp two"), dec(3, "6.1", 0.99, "Sp six"),
        dec(4, "3.1", 0.99, "Sp three"), dec(5, "4.1", 0.96, "Sp four"), dec(6, "5.1", 0.95, "Sp five")]
AUDIT = {
    "asv_n2": record([sel("1.1", 0.99, "Sp one", 1), sel("2.1", 0.99, "Sp two", 2)], DECS),
    # D6: the rep (6.1) has a record, its two neighbours do not have a usable one (4.1 is empty,
    # 5.1 has none), so the vote raises and the union genome stands. A rep WITHOUT a usable
    # record is a different case: the build is refused (test_integration_strings)
    "asv_d6": record([sel("6.1", 0.99, "Sp six", 1)],
                     [dec(1, "4.1", 0.99, "Sp four"), dec(2, "5.1", 0.98, "Sp five")]),
    "asv_abst": {**record([], []), "tier": "below", "flags": ["abstain_below_family"]},
}
BUILT = ("asv_n2", "asv_d6")
PGFAM_CACHE = {g: fv1(g, f)["pgfams_all"] for g, f in FEATS.items()}
CATALOGUE = {**{g: [int(g.split(".")[0]), "Fam", "Ord"] for g in ("1.1", "2.1", "3.1", "6.1")},
             "4.1": [4, "Fam4", "Ord4"]}


# Since the merged.dmp fix (2026-12-28) every --hits run reads merged.dmp (the hit-lineage
# repair) and every --selection run reads it to check the audit for retired taxon ids:
# tests/conftest.py pins PRGR_TAXDUMP_DIR to the tiny real dump tests/fixtures/taxdump_mini for
# every test under tests/ (this module's and those that build with its world), never the live
# tree's, and resets select_references' species-dedup map of retired ids around each test.


def make_world(tmp_path, feats=FEATS, audit=AUDIT, name="w"):
    """A genome cache, function-string records + index, PGFam cache, clade catalogue and
    selection audit under tmp_path/<name>. The audit is a copy: a test that adds an ASV to its
    world does not add it to the next one."""
    audit = copy.deepcopy(audit)
    base = tmp_path / name
    cache, recs = base / "genome_cache", base / "records"
    cache.mkdir(parents=True)
    recs.mkdir(parents=True)
    for g, f in feats.items():
        (cache / f"{g}.json").write_text(json.dumps(src(g, f)))
        F.write_record(fv1(g, f), str(recs))
    pg = base / "pgfam_cache.json"
    pg.write_text(json.dumps({g: fv1(g, f)["pgfams_all"] for g, f in feats.items()}))
    st = os.stat(pg)
    cat = base / "catalogue.json"
    cat.write_text(json.dumps({
        "_meta": {"source_cache_size": st.st_size,
                  "source_cache_mtime": time.strftime("%Y-%m-%dT%H:%M:%S%z",
                                                      time.localtime(st.st_mtime))},
        "genomes": CATALOGUE, "taxa": {}}))
    selp = base / "selection.json"
    selp.write_text(json.dumps({"_meta": {"gene_data": "bvbrc"}, **audit}))
    return {"tmp": base, "cache": str(cache), "records": str(recs), "pgfam": str(pg),
            "catalogue": str(cat), "selection": str(selp),
            "index": str(base / "ix" / "fv.sqlite"), "audit": audit}


@pytest.fixture
def world(tmp_path):
    return make_world(tmp_path)


def store_of(w, gids=None):
    st = F.FunctionStore(dirs=[w["records"]], index=w["index"], log=None)
    st.ensure(sorted(gids or FEATS))
    return st


def ctx_of(w, key, price=None, gids=None):
    return BSG.ContentContext("vote", store=store_of(w, gids), key=key, price=price)


def jl(path):
    with open(path) as f:
        return json.load(f)


def _sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def tree_digest(d):
    out = {}
    for r, _ds, fs in os.walk(d):
        for f in fs:
            p = os.path.join(r, f)
            out[os.path.relpath(p, d)] = _sha(p)
    return out


def build_one(w, out_dir, asv, content, pfunc=None, digests=None):
    os.makedirs(out_dir, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(out_dir)
    try:
        for d in ("genome_objects", "taxonomies", "provenance"):
            os.makedirs(d, exist_ok=True)
        return BSG.build_for_asv(asv, copy.deepcopy(w["audit"][asv]), genome_cache_dir=w["cache"],
                                 builder="fast", pfunc=pfunc, content=content, digests=digests)
    finally:
        os.chdir(cwd)


def run_cli(w, out, monkeypatch, *, parallel=False, key="pgfam", pfunc="kn", content="vote",
            extra=(), procs=2, pricing="q"):
    """One CLI build of the world. key: the --content-key passed, default pgfam (the vote's
    default key up to 2026-12-30, which these tests were written for); None passes none, so the
    builders' own default applies (role for a vote since 2026-12-30). pricing: the
    --content-pricing passed with a function-string key (also the default one) unless `extra`
    names one; default q, the builders' default for those keys up to 2026-12-30; None passes none.
    pfunc None passes no --pfunc."""
    argv = ["build.py", "--selection", w["selection"], "--out-dir", str(out),
            "--genome-cache-dir", w["cache"], *(["--pfunc", pfunc] if pfunc else []),
            "--pfunc-pgfam-cache", w["pgfam"], "--pfunc-catalogue", w["catalogue"],
            "--pfunc-no-fetch", "--content", content, *extra]
    if key:
        argv += ["--content-key", key]
    if key in CV.STRING_KEYS or (key is None and content == "vote"):
        argv += ["--content-function-dir", w["records"], "--content-function-index", w["index"]]
        if pricing and "--content-pricing" not in extra:
            argv += ["--content-pricing", pricing]
    if parallel:
        argv += ["--procs", str(procs), "--io-workers", "2"]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    (BSGP.main if parallel else BSG.main)()
    return jl(out / "synthetic_genome_manifest.json")


# =========================================================================== rule ids and keys
def test_the_pgfam_rule_id_is_the_shipped_string():
    """The stamp of every build since 2026-12-16, literal: --content-key must not move it."""
    assert CV.RULE_ID == ("VOTE|K=100|tau=0.02|species|reps_first=False|THR=0.5-1e-12|PGFam|"
                          "TOPC=8|F2=reps|p=E3(n>=1)")
    assert CV.rule_id("kn") == CV.RULE_ID.replace("p=E3(n>=1)", "p=initial(n>=1)")
    assert CV.rule_id("e3", key="pgfam") == CV.RULE_ID
    assert BSG.ContentContext("vote", store=object()).rule_id == CV.RULE_ID


def test_string_and_role_rule_ids_and_parsing():
    head = "VOTE|K=100|tau=0.02|species|reps_first=False|THR=0.5-1e-12"
    assert CV.rule_id("q", key="role") == f"{head}|role|donors=none|F2=none|p=q(n>=1)"
    assert CV.rule_id("q", key="string") == f"{head}|string|donors=none|F2=none|p=q(n>=1)"
    # a pricing callable names itself in the stamp (the E3-for-strings hook), with a short token:
    # pfunc_strings.estimator_id's own '|' fields would break the stamp
    assert CV.rule_id("E3[role]", key="role").endswith("|p=E3[role](n>=1)")
    for bad in ("E3|K=100|tau=0.02|family->order|alpha=2|role", " "):
        with pytest.raises(ValueError):
            CV.rule_id(bad, key="role")
    for k in CV.KEYS:
        assert CV.content_key_of(CV.rule_id("q" if k != "pgfam" else "e3", key=k)) == k
    assert CV.content_key_of(None) is None and CV.content_key_of("union") is None
    assert P.is_vote_content(CV.rule_id("q", key="role"))       # still a vote build


@pytest.mark.parametrize("key", ["pgfams", "PGFam", "", None, "roles"])
def test_an_unknown_key_raises_everywhere(key, world):
    with pytest.raises(ValueError):
        CV.check_key(key)
    with pytest.raises(ValueError):
        CV.rule_id("q", key=key)
    with pytest.raises(ValueError):
        BSG.ContentContext("vote", store=object(), key=key)
    with pytest.raises(ValueError):
        BSG.prepare_content(AUDIT, str(world["tmp"] / "o"), mode="vote", key=key)
    with pytest.raises(SystemExit):
        BSG.content_preflight("vote", world["pgfam"], key=key, log=None)


# =========================================================================== the vote itself
def vote_of(w, key, asv="asv_n2"):
    st = store_of(w)
    sources = [src(g, FEATS[g]) for g in REPS]
    return CV.vote_strings(copy.deepcopy(w["audit"][asv]), sources, st.view(key), st, key), st


def test_vote_arithmetic_and_the_split_rule_by_hand(world):
    """q = carriers / 4 over the kept relatives, for both keys; the role key splits ' / ' but not
    a bare '/', and keeps EC digits, so 'Alpha (EC 1.1.1.1)' and 'Alpha' are two votes."""
    for key, qs, genome in (("role", ROLE_Q, ROLE_GENOME), ("string", STRING_Q, STRING_GENOME)):
        res, st = vote_of(world, key)
        d = res["diag"]
        assert [g for g, _w in d["neighbours"]] == ["1.1", "2.1", "6.1", "3.1"]
        assert {w for _g, w in d["neighbours"]} == {1.0}
        kept = [(g, w) for g, w in d["neighbours"]]
        q, voted = CV.vote(kept, st.view(key))
        assert q == pytest.approx(qs) and sorted(voted) == sorted(v for v, x in qs.items() if x >= 0.5)
        assert d["n_values_seen"] == len(qs) and d["n_voted_values"] == len(genome)
        assert [(t, res["weights"][t]) for t, _ in res["items"]] == genome
        assert set(res["route"].values()) == {"vote"}
    # the two keys disagree exactly where splitting matters
    assert "Zeta" not in dict(ROLE_GENOME) and "zeta" not in [v for v, _ in ROLE_GENOME]
    assert ("Beta", 1.0) in ROLE_GENOME and ("Beta", 0.5) in STRING_GENOME


def test_hypothetical_proteins_stay_in_the_vote_and_are_counted(world):
    for key in CV.STRING_KEYS:
        res, _st = vote_of(world, key)
        assert HYP in res["weights"] and res["diag"]["n_voted_hypothetical_wide"] == 1


def test_a_relative_without_a_record_or_with_an_empty_one_is_dropped_and_counted(world):
    res, _st = vote_of(world, "role")
    d = res["diag"]
    assert (d["n_raw"], d["n_neighbours"], d["n_missing"], d["n_empty"]) == (6, 4, 1, 1)
    assert d["excluded_weight_share"] > 0 and d["id1_neighbour"] == "1.1"


def test_no_usable_neighbour_raises_d6(world):
    """asv_d6's only neighbours are 4.1 (empty record) and 5.1 (no record); its rep 6.1 has
    one, so what fails is the vote, not the rep."""
    st = store_of(world)
    with pytest.raises(CV.NoUsableNeighbour) as e:
        CV.vote_strings(copy.deepcopy(AUDIT["asv_d6"]), [src("6.1", FEATS["6.1"])],
                        st.view("role"), st, "role")
    assert "no usable neighbour" in str(e.value) and "role" in str(e.value)


def test_no_f2_and_no_unvoted_additions(world):
    """'Zeta' is on a built rep and has no PGFam -- the PGFam vote adds it as F2, a function-string
    vote does not: a function must win the vote (Andrew, 2026-12-22)."""
    for key in CV.STRING_KEYS:
        res, _st = vote_of(world, key)
        assert "Zeta" not in res["weights"] and "f2" not in set(res["route"].values())
        assert not any(k.startswith("n_f2") or k.startswith("donor") for k in res["diag"])


def test_the_source_feature_rule(world):
    """First occurrence among the built reps, else the highest-weight relative carrying it (its
    fv1 row, with no genome dict loaded)."""
    res, _st = vote_of(world, "role")
    srcs = dict(res["items"])
    assert srcs["Alpha (EC 1.1.1.1)"]["aliases"] == [["PATRIC_id", "fig|1.1.peg.1"],
                                                     ["PGFAM", pgf(1)]]
    assert res["diag"]["n_values_from_reps"] == 4 and res["diag"]["n_values_from_relatives"] == 2
    # 'Alpha' and ETA are on 6.1 and 3.1 (both w = 1); 6.1 is first in the neighbour list
    assert res["relatives"] == {"Alpha": "6.1", ETA: "6.1"}
    assert res["diag"]["source_relatives"] == ["6.1"]
    assert srcs["Alpha"]["aliases"] == [["PATRIC_id", "fig|6.1.peg.1"], ["PGFAM", pgf(5)]]
    assert srcs[ETA]["aliases"] == [["PATRIC_id", "fig|6.1.peg.3"]]   # 6.1's row has no PGFam
    assert srcs[ETA]["dna_sequence"] == "" and srcs[ETA]["type"] == "CDS"


def test_the_source_is_the_highest_weight_relative_not_the_first(tmp_path):
    """7.1 is earlier in the neighbour list but lighter (identity 0.97, w = e^-1): the rule takes
    6.1."""
    feats = {"1.1": [("Shared", 1)], "6.1": [("Shared", 1), ("Only", None)],
             "7.1": [("Shared", 1), ("Only", 9)]}
    audit = {"asv": record([sel("1.1", 0.99, "Sp one", 1)],
                           [dec(1, "1.1", 0.99, "Sp one"), dec(2, "7.1", 0.97, "Sp seven"),
                            dec(3, "6.1", 0.99, "Sp six")])}
    w = make_world(tmp_path, feats=feats, audit=audit, name="hw")
    st = store_of(w, feats)
    res = CV.vote_strings(audit["asv"], [src("1.1", feats["1.1"])], st.view("role"), st, "role")
    w7 = 0.36787944117144233                           # exp(-(0.99 - 0.97) / 0.02)
    assert dict(res["diag"]["neighbours"])["7.1"] == pytest.approx(w7)
    assert res["relatives"] == {"Only": "6.1"}          # 7.1 comes first, 6.1 weighs more
    assert res["weights"]["Only"] == pytest.approx((1 + w7) / (2 + w7))
    assert res["weights"]["Shared"] == pytest.approx(1.0)   # weights are keyed by text


def test_the_text_is_the_majority_spelling_among_the_kept_relatives(tmp_path):
    """FunctionStore.spell: one vote per genome, ties by sorted order (the whole string stands for
    itself under the 'string' key)."""
    feats = {"1.1": [("Foo bar", 1)], "6.1": [("foo BAR", 1)], "3.1": [("foo BAR", 1)]}
    audit = {"asv": record([sel("1.1", 0.99, "Sp one", 1)],
                           [dec(1, "1.1", 0.99, "Sp one"), dec(2, "6.1", 0.99, "Sp six"),
                            dec(3, "3.1", 0.99, "Sp three")])}
    w = make_world(tmp_path, feats=feats, audit=audit, name="sp")
    st = store_of(w, feats)
    rec = audit["asv"]
    role = CV.vote_strings(rec, [src("1.1", feats["1.1"])], st.view("role"), st, "role")
    assert [t for t, _s in role["items"]] == ["foo BAR"]              # 2 genomes of 3
    assert role["weights"]["foo BAR"] == 1.0 and role["relatives"] == {}   # a rep carries the role
    # under the 'string' key the two spellings are two values: only the majority one is voted
    string = CV.vote_strings(rec, [src("1.1", feats["1.1"])], st.view("string"), st, "string")
    assert [t for t, _s in string["items"]] == ["foo BAR"]
    assert string["weights"] == {"foo BAR": pytest.approx(2 / 3)}
    assert string["relatives"] == {"foo BAR": "6.1"}


# =========================================================================== the genome object
def test_the_genome_object_has_one_feature_per_voted_value(world):
    out = world["tmp"] / "obj"
    entry = build_one(world, out, "asv_n2", ctx_of(world, "role"))
    g = jl(out / "asv_n2.json")
    assert [(f["functions"][0], f["probability"]) for f in g["features"]] == ROLE_GENOME
    assert [f["id"] for f in g["features"]] == [f"asv_n2_{i}" for i in range(1, 7)]
    assert [c["id"] for c in g["cdss"]] == [f"asv_n2_{i}.CDS" for i in range(1, 7)]
    assert [c["probability"] for c in g["cdss"]] == [p for _t, p in ROLE_GENOME]
    assert g["feature_counts"]["gene"] == 6 and g["num_contigs"] == 6
    # the union merge's header (the reps' taxonomic call) is kept, as in a PGFam vote
    union = build_one(world, world["tmp"] / "obju", "asv_n2", None)
    u = jl(world["tmp"] / "obju" / "asv_n2.json")
    assert [g[k] for k in ("scientific_name", "taxonomy", "source_id")] == \
           [u[k] for k in ("scientific_name", "taxonomy", "source_id")]
    assert union["n_features"] == 5 and entry["n_features"] == 6   # 5 rep functions
    # the same field set as a PGFam vote's feature (consensus_vote._new_feature builds both)
    pg_out = world["tmp"] / "objpg"
    build_one(world, pg_out, "asv_n2",
              BSG.ContentContext("vote", store=P.PGFamStore(dict(PGFAM_CACHE)), fetch_donors=False,
                                 pricing="kn"))
    assert set(g["features"][0]) == set(jl(pg_out / "asv_n2.json")["features"][0])
    assert entry["content"]["content_key"] == "role" and entry["content"]["applied"]
    assert entry["n_features"] == 6 and entry["status"] == "built"
    prov = jl(out / "provenance" / "asv_n2.json")
    assert prov["genomes"] == list(REPS) and prov["source_relatives"] == ["6.1"]
    assert prov["donor_genomes"] == [] and prov["content"]["n_voted_values"] == 6


def test_role_features_are_tagged_by_the_reps_that_carry_the_single_function(tmp_path):
    """core/shared/accessory and source_genome_count count reps per single function: one split
    from a longer string, or spelled otherwise in a rep, is not 'unknown'. Only values a relative
    sourced are."""
    feats = {"1.1": [(AB, 1), ("Zeta-like", None), ("Solo / Beta", None)],
             "2.1": [("beta", 3), ("Zeta like", None), ("Alpha (EC 1.1.1.1)", 1)],
             "3.1": [(AB, 1), ("Zeta like", None), ("Solo", 6), (ETA, 4)],
             "6.1": [(ETA, 4), ("Solo", 6), ("Beta", 3)], "4.1": []}
    w = make_world(tmp_path, feats=feats)
    out = w["tmp"] / "tags"
    entry = build_one(w, out, "asv_n2", ctx_of(w, "role", gids=feats))
    got = {f["functions"][0]: (f["selection_provenance"], f["source_genome_count"])
           for f in jl(out / "asv_n2.json")["features"]}
    assert got == {"Alpha (EC 1.1.1.1)": ("core", 2), "Beta": ("core", 2), "Zeta like": ("core", 2),
                   "Solo": ("accessory", 1), ETA: ("unknown", 0)}
    assert entry["gene_union"]["feature_tags"] == {"core": 3, "accessory": 1, "unknown": 1}
    assert entry["gene_union"]["n_functions_union"] == 4      # alpha, beta, zeta, solo
    assert entry["gene_union"]["feature_tags"]["unknown"] == \
        entry["content"]["n_values_from_relatives"]
    # the provenance keeps the reps' whole strings
    assert AB in jl(out / "provenance" / "asv_n2.json")["function_prevalence"]


def test_a_pricing_hook_that_would_be_ignored_or_unnamed_is_refused(world):
    def price(*a, **k):
        raise AssertionError("never called")
    with pytest.raises(ValueError, match="pricing_id"):
        ctx_of(world, "role", price=price)                 # it would be stamped p=q
    price.pricing_id = "FAKE"
    assert ctx_of(world, "role", price=price).pricing == "FAKE"
    with pytest.raises(ValueError, match="function-string key"):
        BSG.ContentContext("vote", store=object(), price=price)
    for mode in ("vote", "union"):
        with pytest.raises(ValueError, match="function-string key"):
            BSG.prepare_content(AUDIT, str(world["tmp"] / "o"), mode=mode, price=price)


def test_every_feature_is_priced_at_the_votes_q_without_a_hook(world):
    out = world["tmp"] / "q"
    entry = build_one(world, out, "asv_n2", ctx_of(world, "role"),
                      pfunc=BSG.PfuncContext("kn"))
    assert entry["content"]["pricing"] == {"initial_vote": 6}
    assert entry["content"]["pricing_error"] is False and "pfunc" not in entry
    assert [f["probability"] for f in jl(out / "asv_n2.json")["features"]] == \
           [p for _t, p in ROLE_GENOME]


def test_the_pricing_hook_is_called_and_a_failure_keeps_q(world):
    seen = {}

    def price(genome, rec, sources, n, *, key, store, sets, weights, built_ids, source_digests):
        seen.update(key=key, n=n, built=list(built_ids), n_weights=len(weights),
                    store=store is not None, sets=sets is not None)
        for f in genome["features"][:2]:
            f["probability"] = 0.123
        for c in genome["cdss"][:2]:
            c["probability"] = 0.123
        return {"estimator": "fake", "applied": True}, {f["id"]: 1.0 for f in genome["features"][:2]}

    price.pricing_id = "FAKE"
    out = world["tmp"] / "hook"
    entry = build_one(world, out, "asv_n2", ctx_of(world, "role", price=price))
    assert seen == {"key": "role", "n": 2, "built": list(REPS), "n_weights": 6, "store": True,
                    "sets": True}
    assert [f["probability"] for f in jl(out / "asv_n2.json")["features"]][:2] == [0.123, 0.123]
    assert entry["content"]["pricing"] == {"FAKE": 2, "initial_vote": 4}
    assert entry["content"]["rule_id"].endswith("|p=FAKE(n>=1)")

    def boom(*a, **k):
        raise RuntimeError("no estimate")
    boom.pricing_id = "FAKE"
    out2 = world["tmp"] / "hookfail"
    entry2 = build_one(world, out2, "asv_n2", ctx_of(world, "role", price=boom))
    assert entry2["content"]["pricing_error"] is True
    assert entry2["content"]["pricing"] == {"initial_vote": 6}
    assert [f["probability"] for f in jl(out2 / "asv_n2.json")["features"]] == \
           [p for _t, p in ROLE_GENOME]      # the vote stands, at its q


# =========================================================================== the builders
def test_e3_is_refused_for_a_function_string_key(world):
    with pytest.raises(SystemExit) as e:
        BSG.content_preflight("vote", world["pgfam"], key="role", pfunc_mode="e3", log=None,
                              function_dirs=[world["records"]], function_index=world["index"])
    assert "--pfunc kn" in str(e.value)
    with pytest.raises(ValueError):
        BSG.prepare_content(AUDIT, str(world["tmp"] / "e3"), mode="vote", key="role",
                            pfunc=BSG.PfuncContext("e3", store=P.PGFamStore({})), log=None,
                            function_dirs=[world["records"]], function_index=world["index"])
    with pytest.raises(SystemExit):      # a key without a vote
        BSG.content_preflight("union", world["pgfam"], key="role", log=None)


def test_a_missing_record_directory_stops_the_run(world):
    with pytest.raises(SystemExit) as e:
        BSG.content_preflight("vote", world["pgfam"], key="role", log=None,
                              function_dirs=[str(world["tmp"] / "nowhere")])
    assert "not found" in str(e.value)


def test_the_outdir_guard_refuses_a_second_key(world, monkeypatch):
    out = world["tmp"] / "guard"
    run_cli(world, out, monkeypatch, key="role")
    BSG.content_outdir_guard(str(out), "vote", key="role")          # the same key continues
    for other in ("pgfam", "string"):
        with pytest.raises(SystemExit) as e:
            BSG.content_outdir_guard(str(out), "vote", key=other)
        assert "role-keyed vote build" in str(e.value)
    with pytest.raises(SystemExit):
        BSG.content_outdir_guard(str(out), "union", key="pgfam")


def test_the_cli_builds_a_role_set_and_stamps_it(world, monkeypatch):
    out = world["tmp"] / "cli"
    man = run_cli(world, out, monkeypatch, key="role")
    meta = man["_meta"]
    assert meta["content"] == CV.rule_id("q", key="role")
    cm = meta["content_meta"]
    assert cm["content_key"] == "role" and cm["pricing"] == "q"
    assert cm["parameters"]["donors"].startswith("none") and cm["parameters"]["f2"].startswith("none")
    assert cm["function_store"]["dirs"] == [world["records"]]
    assert cm["function_store"]["genomes_needed"] == 6     # 1.1 2.1 3.1 4.1 6.1 + 5.1
    assert cm["function_store"]["genomes_absent"] == 1 and cm["function_store"]["absent_examples"] == ["5.1"]
    assert cm["content_keys"] == {"role": 2} and cm["n_values_sourced_from_relatives"] == 2
    assert cm["n_applied"] == 1 and cm["not_applied_by_reason"] == {"no usable neighbour": 1}
    assert "q for its role value" in meta["pfunc"]["gating_rule"]
    assert "function_strings.py" in json.dumps(cm["code_provenance"])
    assert man["asv_n2"]["content"]["n_voted_values"] == 6
    assert man["asv_d6"]["content"]["applied"] is False      # D6: the union genome stands
    assert man["asv_abst"]["status"] == "abstain"
    assert not os.path.exists(out / "pfunc" / "pgfam_store.json")   # no PGFam store is built
    assert [(f["functions"][0], f["probability"])
            for f in jl(out / "asv_n2.json")["features"]] == ROLE_GENOME


def test_the_two_keys_build_different_sets_in_different_directories(world, monkeypatch):
    rd, sd = world["tmp"] / "k_role", world["tmp"] / "k_str"
    run_cli(world, rd, monkeypatch, key="role")
    run_cli(world, sd, monkeypatch, key="string")
    assert [f["functions"][0] for f in jl(rd / "asv_n2.json")["features"]] == \
           [t for t, _p in ROLE_GENOME]
    assert [f["functions"][0] for f in jl(sd / "asv_n2.json")["features"]] == \
           [t for t, _p in STRING_GENOME]


def _comparable(man):
    m = {k: v for k, v in man.items() if k != "_meta"}
    meta = dict(man["_meta"])
    meta.pop("source_digests", None)
    cm = dict(meta.get("content_meta") or {})
    for k in ("seconds_prepare", "code_provenance"):
        cm.pop(k, None)
    if "function_store" in cm:
        cm["function_store"] = {k: v for k, v in cm["function_store"].items() if k != "ensure"}
    meta["content_meta"] = cm
    return m, meta


def test_parallel_equals_serial_for_a_role_build(world, monkeypatch):
    a, b = world["tmp"] / "ser", world["tmp"] / "par"
    man_a = run_cli(world, a, monkeypatch, key="role")
    man_b = run_cli(world, b, monkeypatch, key="role", parallel=True)
    assert _comparable(man_a) == _comparable(man_b)
    for asv in BUILT:
        for rel in (f"{asv}.json", f"genome_objects/{asv}.json", f"provenance/{asv}.json"):
            assert _sha(os.path.join(a, rel)) == _sha(os.path.join(b, rel)), rel


def test_the_default_key_is_role_and_the_pgfam_vote_is_named(world, monkeypatch):
    """Since 2026-12-30 (Andrew: the function-string vote is the default) a vote build given no
    --content-key votes on roles: file for file what --content-key role builds, in both builders
    (priced q here, which needs no catalogue; the default e3 pricing is tested in
    test_integration_strings.py). The PGFam vote, the default from 2026-12-20 to 2026-12-30, is
    --content-key pgfam and keeps its stamp."""
    for parallel in (False, True):
        a, b, c = (world["tmp"] / f"{t}{parallel}" for t in ("d", "k", "p"))
        ma = run_cli(world, a, monkeypatch, parallel=parallel, key=None)
        mb = run_cli(world, b, monkeypatch, parallel=parallel, key="role")
        mc = run_cli(world, c, monkeypatch, parallel=parallel, key="pgfam")
        da, db = tree_digest(a), tree_digest(b)
        for d in (da, db):             # the manifest carries timings
            d.pop("synthetic_genome_manifest.json", None)
        assert da == db and da
        assert {k: v for k, v in ma.items() if k != "_meta"} == \
               {k: v for k, v in mb.items() if k != "_meta"}
        assert ma["_meta"]["content"] == mb["_meta"]["content"] == CV.rule_id("q", key="role")
        assert mc["_meta"]["content"] == CV.rule_id("kn")             # the PGFam vote, --pfunc kn
        assert tree_digest(c) != tree_digest(a)


# =========================================================================== the CLI defaults
@pytest.mark.parametrize("argv,want", [
    ([], ("vote", "role", "e3", "kn")),
    (["--content", "union"], ("union", "pgfam", "q", "e3")),
    (["--content-key", "pgfam"], ("vote", "pgfam", "q", "e3")),
    (["--content-key", "string"], ("vote", "string", "e3", "kn")),
    (["--content-pricing", "q"], ("vote", "role", "q", "kn")),
    (["--pfunc", "e3"], ("vote", "role", "e3", "e3")),          # kept: content_preflight refuses it
    (["--pfunc", "kn", "--content", "union"], ("union", "pgfam", "q", "kn")),
    (["--content-key", "pgfam", "--pfunc", "kn"], ("vote", "pgfam", "q", "kn")),
    (["--content-key", "role", "--content-pricing", "q"], ("vote", "role", "q", "kn")),
])
def test_resolve_content_defaults(argv, want):
    """The builders' defaults since 2026-12-30: a vote with no key is the role vote priced by E3
    in the function namespace (--pfunc kn); a union build keeps the pgfam key and --pfunc e3; a
    value given is never changed."""
    import argparse
    ap = argparse.ArgumentParser()
    BSG.add_pfunc_args(ap, default=None)
    BSG.add_content_args(ap)
    a = BSG.resolve_content_defaults(ap.parse_args(argv))
    assert (a.content, a.content_key, a.content_pricing, a.pfunc) == want
    # another script's namespace without the options is left alone
    ns = BSG.resolve_content_defaults(argparse.Namespace(content="vote"))
    assert vars(ns) == {"content": "vote"}
    # the library defaults are the PGFam path's, unchanged
    assert (BSG.CONTENT_KEY_DEFAULT, BSG.CONTENT_PRICING_DEFAULT, CV.KEY_DEFAULT) == ("pgfam", "q", "pgfam")
    assert (BSG.CONTENT_KEY_VOTE_DEFAULT, BSG.CONTENT_PRICING_FUNCTION_DEFAULT) == ("role", "e3")


@pytest.mark.parametrize("parallel", [False, True])
def test_the_role_default_with_the_pgfam_e3_is_refused_before_anything_is_written(
        world, monkeypatch, parallel):
    """--pfunc e3 given with no --content-key: the key resolves to role, which the PGFam E3 cannot
    price; the run stops before the selection and writes nothing."""
    out = world["tmp"] / f"refused{parallel}"
    with pytest.raises(SystemExit, match="cannot be priced by the PGFam E3"):
        run_cli(world, out, monkeypatch, parallel=parallel, key=None, pfunc="e3")
    assert not out.exists() or not os.listdir(out)

