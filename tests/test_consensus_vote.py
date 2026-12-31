"""Offline tests for the consensus-vote gene-content rule (consensus_vote.py) and its wiring into the
16S builders (build_synthetic_genomes --content vote, the parallel builder, build_d100 and
d100_pipeline.sh guards, the uploader gate, the retro tool's refusal and the description texts).
Synthetic fixtures (tiny genome cache, PGFam cache and clade catalogue; the real codiffusion merge
runs), plus a golden test cut from the committed benchmark outputs
(tests/fixtures/consensus_vote_golden.json.gz). Spec tests T1-T17 are marked in the names. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_consensus_vote.py
"""
import copy
import gzip
import json
import math
import os
import random
import subprocess
import sys
import time

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import build_synthetic_genomes as BSG  # noqa: E402
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import consensus_vote as CV  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import reweight_build_e3 as R  # noqa: E402
import select_references as S  # noqa: E402


_WT = {}


def _worktree_module(name):
    """Import ROOT/<name>.py by file path. Other test modules (test_af_gate_levels,
    test_contig_paging) exec scripts that put the live prFBA tree on sys.path, so a plain
    `import upload_kbase_genomes` could return the live copy, depending on test order."""
    if name not in _WT:
        import importlib.util
        path = os.path.join(ROOT, name + ".py")
        if not os.path.exists(path):
            pytest.skip(f"{name}.py not present")
        sys.path.insert(0, ROOT)
        try:
            spec = importlib.util.spec_from_file_location(name + "__vote_test", path)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
        finally:
            sys.path.remove(ROOT)
        _WT[name] = mod
    assert os.path.realpath(_WT[name].__file__).startswith(os.path.realpath(ROOT) + os.sep)
    return _WT[name]

BSG._patch_taxonomy_viz()
assert os.path.dirname(os.path.abspath(CV.__file__)) == ROOT
assert os.path.dirname(os.path.abspath(BSG.__file__)) == ROOT

TAX = ("cellular organisms; Bacteria; Pseudomonadota; Gammaproteobacteria; Enterobacterales; "
       "Enterobacteriaceae; Escherichia")
GOLDEN = os.path.join(ROOT, "tests", "fixtures", "consensus_vote_golden.json.gz")


# --------------------------------------------------------------------------- fixtures
def cds(gid, n, product, pg):
    al = [["PATRIC_id", f"fig|{gid}.peg.{n}"]]
    if pg:
        al.append(["PGFAM", pg])
    return {"type": "CDS", "functions": [product], "aliases": al, "pgfam_id": pg,
            "gene": None, "dna_sequence": "", "protein_translation": ""}


def src(gid, prods):
    return {"id": gid, "scientific_name": f"Org {gid}", "taxonomy": TAX, "gc_content": 0.5,
            "features": [cds(gid, i + 1, p, pg) for i, (p, pg) in enumerate(prods)]}


# The vote world. PGFam store (what the vote reads): the four kept neighbours all at w = 1
# (identity 0.99), so q = carriers / 4: A 4/4, D 3/4, N 3/4, E 2/4 (exactly 0.5: voted), B, C, X, G
# 1/4. 4.1 has an empty set, 5.1 is absent (both dropped by the keep filter).
#   A -> donor 1.1 (rank 0): 'Prod A'
#   D -> donor 2.1 (rank 0): 'Prod D', 'Prod S'
#   E -> 6.1 (rank 0) has no PGF_E feature in its dict -> walk to 3.1 (rank 1): 'Prod E1',
#        'Prod E2' (paralogs), 'Prod S' (also donated by D: kept once, at max q 0.75)
#   N -> no dict has a PGF_N feature: no donor, dropped and counted
#   F2 = 'Prod C' (PGFam-less in 1.1; 2/2 reps carry it) + 'Prod Z' (PGFam-less in 2.1; 1/2)
# Vote genome (n = 2): A, C, S, D, Z (reps' merge order), then E1, E2 (donor-only).
SOURCES = {
    "1.1": src("1.1", [("Prod A", "PGF_A"), ("Prod B", "PGF_B"), ("Prod C", None),
                       ("Prod S", "PGF_Q"), ("Prod X", "PGF_X")]),
    "2.1": src("2.1", [("Prod A", "PGF_A"), ("Prod C", "PGF_C"), ("Prod D", "PGF_D"),
                       ("Prod S", "PGF_D"), ("Prod Z", None)]),
    "3.1": src("3.1", [("Prod A", "PGF_A"), ("Prod E1", "PGF_E"), ("Prod E2", "PGF_E"),
                       ("Prod S", "PGF_E"), ("Prod G", "PGF_G"), ("Prod D", "PGF_D")]),
    "6.1": src("6.1", [("Prod A", "PGF_A"), ("Prod D6", "PGF_D")]),
    "4.1": src("4.1", [("Prod W", None), ("Prod A", "PGF_A")]),
}
PGFAM_CACHE = {
    "1.1": ["PGF_A", "PGF_B", "PGF_N", "PGF_X"], "2.1": ["PGF_A", "PGF_C", "PGF_D"],
    "3.1": ["PGF_A", "PGF_D", "PGF_E", "PGF_G", "PGF_N"], "6.1": ["PGF_A", "PGF_D", "PGF_E", "PGF_N"],
    "4.1": [], "11.1": ["PGF_A"], "12.1": ["PGF_D"], "13.1": ["PGF_X"],
}                                                                  # 5.1: absent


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


DECS = [dec(1, "1.1", 0.99, "Sp one"), dec(2, "2.1", 0.99, "Sp two"), dec(3, "6.1", 0.99, "Sp six"),
        dec(4, "3.1", 0.99, "Sp three"), dec(5, "4.1", 0.96, "Sp four"), dec(6, "5.1", 0.95, "Sp five")]
AUDIT = {
    "asv_n2": record([sel("1.1", 0.99, "Sp one", 1), sel("2.1", 0.99, "Sp two", 2)], DECS),
    "asv_n1": record([sel("1.1", 0.99, "Sp one", 1)], DECS),
    "asv_d6": record([sel("4.1", 0.99, "Sp four", 1)],
                     [dec(1, "4.1", 0.99, "Sp four"), dec(2, "5.1", 0.98, "Sp five")]),
    "asv_abst": {**record([], []), "tier": "below", "flags": ["abstain_below_family"]},
}
BUILT = ("asv_n2", "asv_n1", "asv_d6")
VOTE_ORDER = ["Prod A", "Prod C", "Prod S", "Prod D", "Prod Z", "Prod E1", "Prod E2"]
INITIAL = {"Prod A": 1.0, "Prod C": 1.0, "Prod S": 0.75, "Prod D": 0.75, "Prod Z": 0.5,
           "Prod E1": 0.5, "Prod E2": 0.5}


def make_world(tmp_path, sources, pgfam, catalogue_genomes, audit):
    """A genome cache, PGFam cache, current clade catalogue and selection audit under tmp_path."""
    cache = tmp_path / "genome_cache"
    cache.mkdir()
    for g, s_ in sources.items():
        (cache / f"{g}.json").write_text(json.dumps(s_))
    pg = tmp_path / "pgfam_cache.json"
    pg.write_text(json.dumps(pgfam))
    st = os.stat(pg)
    cat = tmp_path / "catalogue.json"
    cat.write_text(json.dumps({
        "_meta": {"source_cache_size": st.st_size,
                  "source_cache_mtime": time.strftime("%Y-%m-%dT%H:%M:%S%z",
                                                      time.localtime(st.st_mtime))},
        "genomes": catalogue_genomes, "taxa": {}}))
    selp = tmp_path / "selection.json"
    selp.write_text(json.dumps({"_meta": {"gene_data": "bvbrc"}, **audit}))
    return {"tmp": tmp_path, "cache": str(cache), "pgfam": str(pg), "catalogue": str(cat),
            "selection": str(selp)}


# The clade catalogue of the vote world (tests/fixtures/make_union_frozen.py reads this one, so
# the frozen fixture's world is this world). 4.1, asv_d6's only rep, is in it from the E3-at-every-n
# change on (Andrew 2026-12-17): the CLI resolves an anchor outside the catalogue with taxopy
# (prepare_pfunc's taxdb='auto'), and n = 1 ASVs are now in E3 scope. Its family 'Fam4' is its own,
# so the 'Fam' clade (every E3 prior of asv_n2 / asv_n1) is exactly what it was, and 4.1's own clade
# has one species (< MIN_CLADE), i.e. no prior.
CATALOGUE = {**{g: [int(g.split(".")[0]), "Fam", "Ord"]
                for g in ("1.1", "2.1", "3.1", "6.1", "11.1", "12.1", "13.1")},
             "4.1": [4, "Fam4", "Ord4"]}


@pytest.fixture
def world(tmp_path):
    return make_world(tmp_path, SOURCES, PGFAM_CACHE, CATALOGUE, AUDIT)


def store_of(sets=PGFAM_CACHE):
    return P.PGFamStore({g: v for g, v in sets.items()})


def rb(path):
    with open(path, "rb") as f:
        return f.read()


def jl(path):
    with open(path) as f:
        return json.load(f)


def _sha(path):
    import hashlib
    return hashlib.sha256(rb(path)).hexdigest()


def tree_digest(d):
    out = {}
    for r, _ds, fs in os.walk(d):
        for f in fs:
            p_ = os.path.join(r, f)
            out[os.path.relpath(p_, d)] = (_sha(p_), os.stat(p_).st_mtime_ns)
    return out


def files(d, asv):
    return {k: os.path.join(d, *([k] if k != "root" else []), f"{asv}.json")
            for k in ("root", "genome_objects", "provenance")}


def build_one(out_dir, asv, cache, pfunc=None, content=None, digests=None, rec=None):
    os.makedirs(out_dir, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(out_dir)
    try:
        for d in ("genome_objects", "taxonomies", "provenance"):
            os.makedirs(d, exist_ok=True)
        return BSG.build_for_asv(asv, copy.deepcopy(AUDIT[asv] if rec is None else rec),
                                 genome_cache_dir=cache, builder="fast", pfunc=pfunc,
                                 content=content, digests=digests)
    finally:
        os.chdir(cwd)


def e3_ctx(w, out_dir, extra=None):
    return BSG.prepare_pfunc(AUDIT, str(out_dir), mode="e3", pgfam_cache=w["pgfam"],
                             catalogue=w["catalogue"], fetch=False, taxdb=None, log=None,
                             extra_genomes=extra)


def vote_ctx(w, out_dir, pfunc=None, fetch_donors=False):
    return BSG.prepare_content(AUDIT, str(out_dir), mode="vote", pfunc=pfunc,
                               pgfam_cache=w["pgfam"], fetch=False, fetch_donors=fetch_donors,
                               log=None)


def run_cli(world, out, monkeypatch, *, parallel=False, pfunc="e3", content=None, procs=2,
            extra=(), key="pgfam", e3_n1="on"):
    """key: the --content-key passed, default pgfam (the vote's default key up to 2026-12-30,
    the PGFam vote these tests are about); None passes none. e3_n1: the --e3-n1 passed, default
    on (E3 at n = 1 too, as these tests price the vote; the builders' default is off since
    2026-12-30, tests/test_e3_n1.py); None passes none."""
    common = ["--selection", world["selection"], "--out-dir", str(out),
              "--genome-cache-dir", world["cache"], "--pfunc", pfunc,
              "--pfunc-pgfam-cache", world["pgfam"], "--pfunc-catalogue", world["catalogue"],
              "--pfunc-no-fetch", *extra, *(["--content-key", key] if key else []),
              *(["--e3-n1", e3_n1] if e3_n1 else [])]
    if content:
        common += ["--content", content]
    if parallel:
        argv = ["build_synthetic_genomes_parallel.py", *common, "--procs", str(procs),
                "--io-workers", "2"]
    else:
        argv = ["build_synthetic_genomes.py", *common]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(world["tmp"])
    (BSGP.main if parallel else BSG.main)()
    return jl(out / "synthetic_genome_manifest.json")


# =========================================================================== T1 union identity
def test_T1_union_context_is_byte_identical_to_no_context(world):
    for pf in (None, "e3"):
        a, b = world["tmp"] / f"a_{pf}", world["tmp"] / f"b_{pf}"
        ctx = e3_ctx(world, a)[0] if pf else None
        for asv in BUILT:
            ea = build_one(a, asv, world["cache"], pfunc=ctx)
            eb = build_one(b, asv, world["cache"], pfunc=ctx, content=BSG.ContentContext("union"))
            assert ea == eb and "content" not in eb
            for k in ("root", "genome_objects", "provenance"):
                assert rb(files(a, asv)[k]) == rb(files(b, asv)[k]), (pf, asv, k)


def test_T1_cli_default_is_vote_and_equals_explicit_vote(world, monkeypatch):
    """The default is the consensus vote since 2026-12-20 (Andrew: "use the consensus as the default
    for probabilistic genome reconstruction"): a run without --content equals --content vote."""
    assert BSG.CONTENT_DEFAULT == "vote"
    for par in (False, True):
        m0 = run_cli(world, world["tmp"] / f"dv{par}", monkeypatch, parallel=par)
        m1 = run_cli(world, world["tmp"] / f"ev{par}", monkeypatch, parallel=par, content="vote")
        assert m0["_meta"]["content"] == m1["_meta"]["content"] == CV.RULE_ID
        assert {k: v for k, v in m0.items() if k != "_meta"} == \
            {k: v for k, v in m1.items() if k != "_meta"}
        for a in BUILT:
            for k in ("root", "genome_objects", "provenance"):
                assert rb(files(world["tmp"] / f"dv{par}", a)[k]) == \
                    rb(files(world["tmp"] / f"ev{par}", a)[k]), (par, a, k)


def test_T1_cli_explicit_union_has_no_content_stamp(world, monkeypatch):
    for par in (False, True):
        m1 = run_cli(world, world["tmp"] / f"u0{par}", monkeypatch, parallel=par, content="union")
        assert "content" not in m1["_meta"] and "content_meta" not in m1["_meta"]


def test_T1_cli_refuses_mixing_content_in_an_existing_build(world, monkeypatch):
    """A run that relies on the default (vote) must not write into an existing union build, nor
    the reverse: the builders refuse before writing anything."""
    for par in (False, True):
        u = world["tmp"] / f"mixu{par}"
        run_cli(world, u, monkeypatch, parallel=par, content="union")
        before = {p: rb(p) for p in sorted(u.rglob("*")) if p.is_file()}
        with pytest.raises(SystemExit, match="refusing --content vote"):
            run_cli(world, u, monkeypatch, parallel=par)                  # the default, vote
        assert {p: rb(p) for p in sorted(u.rglob("*")) if p.is_file()} == before
        v = world["tmp"] / f"mixv{par}"
        run_cli(world, v, monkeypatch, parallel=par, content="vote")
        with pytest.raises(SystemExit, match="refusing --content union"):
            run_cli(world, v, monkeypatch, parallel=par, content="union")
        run_cli(world, u, monkeypatch, parallel=par, content="union")      # continuing is allowed


def test_T1_mag_pipeline_call_shape_unchanged():
    """mag_pipeline/synth.py calls build_for_asv(..., pfunc=None) with no content argument:
    content defaults to None (the union) and the module does not import consensus_vote."""
    import inspect
    sig = inspect.signature(BSG.build_for_asv)
    assert sig.parameters["content"].default is None
    src_ = open(BSG.__file__).read()
    assert "\nimport consensus_vote" not in src_ and "\nfrom consensus_vote" not in src_


# =========================================================================== T2 neighbour builders
def _hit(rank, gid, ident, species, score, aligned=400, edlib=None):
    return {"rank": rank, "genome_id": gid, "taxon_id": int(gid.split(".")[0]),
            "organism": species or "bacterium", "identity": ident,
            "edlib_identity": ident if edlib is None else edlib, "aligned_len": aligned,
            "align_score": score, "lineage": {"Species": species, "Family": "Famx", "Genus": "G"}}


def _random_record(rng, n):
    """A d100-shaped hit record: 4-dp identities with ties, repeated species (conspecific
    assemblies), blank and Candidatus species, coverage and edlib rejects, a floor-edge hit."""
    sps = ["Alpha one", "Alpha one", "Candidatus Beta two", "Beta two", "", None, "Gamma three",
           "Delta four", "Eps five", "midas_x_Zeta six"]
    top, best = [], round(rng.uniform(0.93, 1.0), 4)
    for i in range(n):
        x = round(max(0.80, best - rng.choice([0, 0, 0.0005, 0.001, 0.003, 0.01, 0.03, 0.06])
                      - rng.random() * 0.02 * (i > 5)), 4)
        if i == 0:
            x = best
        g = f"{rng.randint(1, 40)}.{rng.randint(1, 3)}"
        aligned = 400 if rng.random() > 0.1 else 300          # coverage reject
        ed = x if rng.random() > 0.1 else round(x - 0.05, 4)   # edlib reject
        if rng.random() < 0.05:
            x = 0.8650                                          # floor edge (passes)
        top.append(_hit(i + 1, g, x, rng.choice(sps), score=round(x * 500) - rng.randint(0, 2),
                        aligned=aligned, edlib=ed))
    top.sort(key=lambda h: (-h["identity"], -h["align_score"]))
    for i, h in enumerate(top):
        h["rank"] = i + 1
    return {"asv_len": 400, "best_identity": top[0]["identity"], "top20": top}


def test_T2_decisions_equal_hits_at_reps_first_false_on_d100_records():
    rng = random.Random(20261217)
    n_checked = n_fallback = 0
    for t in range(300):
        rec = _random_record(rng, rng.choice([5, 20, 100, 100, 130]))
        audit = S.select_representatives(rec)
        if not audit["selected"]:
            continue
        for mode in ("species", "genome"):
            ia, ib = {}, {}
            a = P.neighbours_from_decisions(audit, dedup=mode, reps_first=False, info=ia)
            b = P.neighbours_from_hits(rec, reps=audit["selected"], dedup=mode, reps_first=False,
                                       info=ib)
            assert a == b, (t, mode)
            assert ia == ib
            n_fallback += ia["fallback_reps"]
        assert CV.vote_neighbours(audit) == P.neighbours_from_hits(
            rec, reps=[s["genome_id"] for s in audit["selected"]], dedup="species",
            reps_first=False)
        n_checked += 1
    assert n_checked > 200


def test_T2_floor_edge_from_raw_identity_is_rejected_by_both():
    """A raw identity 0.86496 rounds to 0.8650 in the audit; both builders reject it."""
    top = [_hit(1, "1.1", 0.95, "A a", 475), _hit(2, "2.1", 0.86496, "B b", 432)]
    rec = {"asv_len": 400, "best_identity": 0.95, "top20": top}
    audit = S.select_representatives(rec)
    a = P.neighbours_from_decisions(audit, reps_first=False)
    b = P.neighbours_from_hits(rec, reps=audit["selected"], dedup="species", reps_first=False)
    assert a == b == [("1.1", 1.0)]


# =========================================================================== T3 store scope
def test_T3_store_scope_covers_the_substituted_conspecific():
    # 1.2 and 1.1 are one species at the same identity; 1.2 has the higher score, the rep is 1.1
    decs = [dec(1, "1.2", 0.99, "Sp one", score=496), dec(2, "1.1", 0.99, "Sp one", score=495),
            dec(3, "2.1", 0.98, "Sp two")]
    rec = record([sel("1.1", 0.99, "Sp one", 2)], decs)
    vote_nb = [g for g, _ in CV.vote_neighbours(rec)]
    e3_nb = [g for g, _ in P.neighbours_from_decisions(rec)]
    assert vote_nb == ["1.2", "2.1"] and e3_nb == ["1.1", "2.1"]
    cat = P.CladeCatalogue({})
    assert set(vote_nb) <= P.required_genomes(rec, cat, reps_first=False)
    assert "1.2" not in P.required_genomes(rec, cat)                   # the E3 default
    assert P.required_genomes(rec, cat) == P.required_genomes(rec, cat, reps_first=True)
    assert CV.required_genomes(rec) == {"1.1", "1.2", "2.1"}
    assert CV.required_genomes(AUDIT["asv_abst"]) == set()


def test_T3_prepare_scopes_one_store_for_e3_and_vote(world):
    need = BSG.content_required_genomes(AUDIT)
    assert need == {"1.1", "2.1", "3.1", "4.1", "5.1", "6.1"}
    out = world["tmp"] / "o"
    pf, meta = e3_ctx(world, out, extra=need)
    ct, cmeta = vote_ctx(world, out, pfunc=pf)
    assert ct.store is pf.store and cmeta["pgfam_store"]["shared_with_e3"]
    assert need <= pf.store.genome_ids() | pf.store.missing
    assert meta["pgfam_store"]["genomes_added_for_content_vote"] >= 0
    # plain e3 (no extra): the stamp is unchanged
    _pf2, m2 = e3_ctx(world, world["tmp"] / "o2")
    assert "genomes_added_for_content_vote" not in m2["pgfam_store"]
    # kn + vote: the vote's own store, saved under OUT/pfunc
    ct3, m3 = vote_ctx(world, world["tmp"] / "o3")
    assert not m3["pgfam_store"]["shared_with_e3"] and ct3.pricing == "kn"
    assert set(jl(world["tmp"] / "o3" / BSG.PFUNC_DIR / BSG.PFUNC_STORE)) == need - {"5.1"}
    # union: nothing prepared, nothing written
    c4, m4 = BSG.prepare_content(AUDIT, str(world["tmp"] / "o4"), mode="union")
    assert not c4.vote and m4 is None and not os.path.exists(world["tmp"] / "o4")


# =========================================================================== T4 arithmetic
def test_T4_vote_arithmetic_by_hand():
    w = [1.0, math.exp(-0.5), math.exp(-1.0), 0.3]
    nb = [("a", w[0]), ("b", w[1]), ("c", w[2]), ("d", w[3]), ("e", 0.2)]
    sets = {"a": {"P1", "P2"}, "b": {"P1", "P3"}, "c": {"P2", "P3"}, "d": set()}   # e absent
    kept, kd = CV.keep_filter(nb, sets)
    assert [g for g, _ in kept] == ["a", "b", "c"]
    assert kd["n_missing"] == 1 and kd["n_empty"] == 1 and kd["n_raw"] == 5
    assert kd["excluded_weight_share"] == pytest.approx(0.5 / (sum(w) + 0.2))
    q, voted = CV.vote(kept, sets)
    W = w[0] + w[1] + w[2]                    # renormalised over the kept ones only
    assert q["P1"] == pytest.approx((w[0] + w[1]) / W)
    assert q["P2"] == pytest.approx((w[0] + w[2]) / W)
    assert q["P3"] == pytest.approx((w[1] + w[2]) / W)
    assert voted == sorted(p for p in q if q[p] >= 0.5 - 1e-12)
    # weights are fixed before the keep filter: dropping the best neighbour does not re-scale w
    nb2 = CV.vote_neighbours(record([sel("9.1", 0.99, "S9", 1)],
                                    [dec(1, "9.1", 0.99, "S9"), dec(2, "8.1", 0.97, "S8")]))
    kept2, kd2 = CV.keep_filter(nb2, {"8.1": {"P"}})
    assert kept2 == [("8.1", pytest.approx(math.exp(-1.0)))]
    # provenance names the w = 1 neighbour that set id1, even when the filter dropped it
    assert kd2["id1_neighbour"] == "9.1" and kd2["id1_neighbour_kept"] is False
    assert kd2["first_kept_neighbour"] == "8.1"
    assert kd["id1_neighbour"] == "a" and kd["id1_neighbour_kept"] is True
    assert CV.vote(kept2, {"8.1": {"P"}})[0] == {"P": 1.0}          # no prior, no clamp


def test_T4_exact_half_is_voted_and_below_is_not():
    nb = [("a", 1.0), ("b", 1.0)]
    q, voted = CV.vote(nb, {"a": {"P1", "P2"}, "b": {"P1", "P3"}})
    assert q == {"P1": 1.0, "P2": 0.5, "P3": 0.5} and voted == ["P1", "P2", "P3"]
    nb3 = [("a", 1.0), ("b", 1.0), ("c", 1.0 + 1e-9)]
    _q, v3 = CV.vote(nb3, {"a": {"P"}, "b": {"Q"}, "c": {"Q"}})
    assert v3 == ["Q"]
    assert CV.THR == 0.5 - 1e-12


# =========================================================================== T5 / T6 neighbours
def test_T5_species_dedup_before_the_K_cap():
    decs = [dec(i + 1, f"{i + 1}.1", 0.99 - 0.0001 * (i // 2), "Same sp", score=500 - i)
            for i in range(50)]
    decs += [dec(51 + i, f"{100 + i}.1", 0.97 - 0.0001 * i, f"Sp {i}") for i in range(60)]
    rec = record([sel("1.1", 0.99, "Same sp", 1)], decs)
    nb = CV.vote_neighbours(rec)
    # first 100 hits only; one per species (the best by -identity, -align_score) before K
    assert nb[0][0] == "1.1"
    assert len(nb) == 1 + 50 and all(g != "2.1" for g, _ in nb)
    # 'Candidatus X y' and 'X y' are one species
    r2 = record([sel("1.1", 0.99, "A b", 1)],
                [dec(1, "1.1", 0.99, "Candidatus A b"), dec(2, "2.1", 0.989, "A b")])
    assert [g for g, _ in CV.vote_neighbours(r2)] == ["1.1"]


def test_T6_fallback_reps_at_w1_when_nothing_survives_stage0():
    rec = record([sel("1.1", 0.99, "A a", 1), sel("2.1", 0.99, "B b", 2)],
                 [dec(1, "1.1", 0.99, "A a", cov=0.5), dec(2, "2.1", 0.99, "B b", agree=0.1),
                  dec(3, "3.1", 0.80, "C c")])
    info = {}
    assert CV.vote_neighbours(rec, info=info) == [("1.1", 1.0), ("2.1", 1.0)]
    assert info["fallback_reps"] is True


# =========================================================================== T7 / T8 donors, F2
def test_T7_donor_walk_paralogs_shared_string_and_no_donor():
    st = store_of()
    loads = []

    def load(g):
        loads.append(g)
        return BSG.bvbrc_only(SOURCES[g]) if g in SOURCES else None
    reps = [BSG.bvbrc_only(SOURCES[g]) for g in ("1.1", "2.1")]
    res = CV.vote_content(AUDIT["asv_n2"], reps, st, load)
    d = res["diag"]
    assert d["voted_families"] == {"PGF_A": 1.0, "PGF_D": 0.75, "PGF_E": 0.5, "PGF_N": 0.75}
    assert d["donors"] == {"PGF_A": ["1.1", 0], "PGF_D": ["2.1", 0], "PGF_E": ["3.1", 1]}
    assert d["no_donor_families"] == ["PGF_N"] and d["n_no_donor"] == 1
    assert d["n_fallthrough"] == 1 and d["donor_rank_counts"] == {"0": 2, "1": 1}
    assert res["donors"]["PGF_E"][2] == ["Prod E1", "Prod E2", "Prod S"]      # all paralogs
    assert res["weights"] == INITIAL                                            # S at max q
    assert res["route"]["Prod C"] == "f2" and res["route"]["Prod S"] == "vote"
    assert len(loads) == len(set(loads))                                        # loaded once each
    assert d["donor_genomes"] == ["1.1", "2.1", "3.1"]
    assert d["excluded_weight_share"] == pytest.approx(
        (math.exp(-1.5) + math.exp(-2.0)) / (4 + math.exp(-1.5) + math.exp(-2.0)))
    items = CV.vote_items(reps, res["donor_dicts"], res["donors"], res["weights"])
    assert [fn for fn, _ in items] == VOTE_ORDER


def test_T7_unavailable_carrier_is_skipped():
    cs = {"P": ["x", "y"]}
    donors, nod, d = CV.choose_donors(cs, lambda g: None if g == "x" else
                                      {"features": [{"functions": ["f"], "pgfam_id": "P"}]})
    assert donors == {"P": ("y", 1, ["f"])} and d["carriers_unavailable"] == ["x"]


def test_T8_f2_is_per_genome_and_pgfam_less_rep_reproduces_its_content():
    g1 = {"features": [{"functions": ["a"], "pgfam_id": None}, {"functions": ["b"], "pgfam_id": "P"}]}
    g2 = {"features": [{"functions": ["b"], "pgfam_id": None}, {"functions": ["a"], "pgfam_id": "Q"}]}
    # 'a' is PGFam-less only in g1, 'b' only in g2: both F2 (per genome, then the union)
    assert CV.f2_functions([g1, g2]) == {"a", "b"}
    assert CV.f2_functions([g1]) == {"a"}
    # a rep with no PGFam on any feature: every function is F2 at k/n = 1 (RULE 3351349.3 case)
    rep = {"id": "9.1", "features": [{"functions": [f], "pgfam_id": None} for f in ("x", "y")]}
    rec = record([sel("9.1", 0.99, "S9", 1)], [dec(1, "9.1", 0.99, "S9")])
    res = CV.vote_content(rec, [rep], {"9.1": {"PGF_Q"}}, lambda g: rep)
    assert res["weights"] == {"x": 1.0, "y": 1.0} and res["diag"]["no_donor_families"] == ["PGF_Q"]


# =========================================================================== builds (T9-T11, T14)
def vote_build(world, out, pricing="e3", fetch_donors=False):
    pf = None
    if pricing == "e3":
        pf, _ = e3_ctx(world, out, extra=BSG.content_required_genomes(AUDIT))
    ct, meta = vote_ctx(world, out, pfunc=pf, fetch_donors=fetch_donors)
    ents, digs = {}, {}
    for a in BUILT:
        dg = {}
        ents[a] = build_one(out, a, world["cache"], pfunc=pf, content=ct, digests=dg)
        digs[a] = dg
    return pf, ct, meta, ents, digs


def test_vote_genome_object_and_merge_rule(world):
    out = world["tmp"] / "v"
    _pf, ct, _m, ents, _d = vote_build(world, out, pricing="kn")
    g = jl(files(out, "asv_n2")["root"])
    go = jl(files(out, "asv_n2")["genome_objects"])
    assert [f["functions"][0] for f in g["features"]] == VOTE_ORDER
    assert [f["id"] for f in g["features"]] == [f"asv_n2_{i}" for i in range(1, 8)]
    assert [c["id"] for c in g["cdss"]] == [f"asv_n2_{i}.CDS" for i in range(1, 8)]
    assert g["contig_ids"] == [f"asv_n2_{i}.contig" for i in range(1, 8)] and g["num_contigs"] == 7
    assert g["feature_counts"] == {"CDS": 7, "gene": 7, "protein_encoding_gene": 7,
                                   "non_coding_features": 0}
    # kn pricing at n = 2: the initial p, on features and CDSs, in both copies
    for doc in (g, go):
        p = {f["functions"][0]: f["probability"] for f in doc["features"]}
        assert p == INITIAL
        assert all(c["probability"] == INITIAL[c["functions"][0]] for c in doc["cdss"])
    # aliases: the first occurrence (reps first, then the donor)
    al = {f["functions"][0]: f["aliases"] for f in g["features"]}
    assert al["Prod S"] == [["PATRIC_id", "fig|1.1.peg.4"], ["PGFAM", "PGF_Q"]]
    assert al["Prod E1"] == [["PATRIC_id", "fig|3.1.peg.2"], ["PGFAM", "PGF_E"]]
    # the header is the union merge of the reps (taxonomy, name, source_id)
    union = world["tmp"] / "u"
    build_one(union, "asv_n2", world["cache"])
    gu = jl(files(union, "asv_n2")["root"])
    for k in ("scientific_name", "taxonomy", "source_id", "gc_content", "domain", "warnings"):
        assert g[k] == gu[k], k
    # tags over the reps: donor-only functions are 'unknown'
    tag = {f["functions"][0]: f["selection_provenance"] for f in g["features"]}
    assert tag["Prod E1"] == tag["Prod E2"] == "unknown" and tag["Prod A"] == "core"
    assert ents["asv_n2"]["gene_union"]["n_genomes"] == 2
    # the rewrite reproduces the converter's own output when given the union's functions
    reps = [BSG.bvbrc_only(SOURCES[x]) for x in ("1.1", "2.1")]
    first, order = CV.first_occurrences(reps)
    gu2 = jl(files(union, "asv_n2")["genome_objects"])
    re = CV.rewrite_features(copy.deepcopy(gu2), "asv_n2", [(fn, first[fn]) for fn in order],
                             {f["functions"][0]: f["probability"] for f in gu2["features"]})
    assert json.dumps(re) == json.dumps(gu2)


def test_T9_abstention_and_coverage_parity(world, monkeypatch):
    mu = run_cli(world, world["tmp"] / "su", monkeypatch, content="union")
    mv = run_cli(world, world["tmp"] / "sv", monkeypatch, content="vote")
    assert {a: e["status"] for a, e in mu.items() if a != "_meta"} == \
        {a: e["status"] for a, e in mv.items() if a != "_meta"}
    assert mv["asv_abst"] == mu["asv_abst"] and "content" not in mv["asv_abst"]
    assert (mv["_meta"]["built"], mv["_meta"]["abstain"]) == (mu["_meta"]["built"], mu["_meta"]["abstain"])


def test_T10_pricing_e3_at_n2_initial_kept_where_e3_does_not_price(world):
    out = world["tmp"] / "v"
    pf, ct, _m, ents, _d = vote_build(world, out, pricing="e3")
    g = jl(files(out, "asv_n2")["root"])
    prov = jl(files(out, "asv_n2")["provenance"])
    p = {f["functions"][0]: f["probability"] for f in g["features"]}
    fid = {f["functions"][0]: f["id"] for f in g["features"]}
    # independent E3 on the vote genome: released neighbours (reps first), clade prior, the store,
    # sources = reps + donors
    srcs = [BSG.bvbrc_only(SOURCES[x]) for x in ("1.1", "2.1", "1.1", "2.1", "3.1")]
    fpg, _c = P.resolve_feature_pgfams(g, srcs)
    nb = P.neighbours_from_decisions(AUDIT["asv_n2"])
    _rank, mem = P.clade_members("1.1", pf.catalogue)
    q, _d = P.e3_probabilities(fpg, nb, mem, pf.store)
    for fn in VOTE_ORDER:
        exp = q[fid[fn]] if q.get(fid[fn], 0) > 0 else INITIAL[fn]
        assert p[fn] == pytest.approx(exp), fn
    # by hand for 'Prod A': 4 kept neighbours carry PGF_A (w 1 each; 4.1 empty, 5.1 absent);
    # family members 1, 2, 3, 6, 11, 12, 13 -> PGF_A in 1, 2, 3, 6, 11 -> 5/7
    assert p["Prod A"] == pytest.approx((4 + P.ALPHA * 5 / 7) / (4 + P.ALPHA))
    assert p["Prod S"] == 0.75          # own alias PGF_Q: E3 = 0 -> keeps the initial max q
    assert p["Prod Z"] == 0.5           # PGFam-less (F2): keeps k/n
    c = prov["content"]
    assert c["pricing"] == {"e3": 5, "initial_vote": 1, "initial_f2": 1}
    assert c["pricing_e3_zero_kept_initial"] == 1
    assert set(prov["probability_initial"]) == {fid[x] for x in
                                                ("Prod A", "Prod C", "Prod D", "Prod E1", "Prod E2")}
    assert prov["probability_initial"][fid["Prod C"]] == 1.0
    assert prov["pfunc"]["applied"] and ents["asv_n2"]["pfunc"]["applied"]
    # n = 1 is priced by E3 too (released 2026-12-17), by the same independent route
    g1 = jl(files(out, "asv_n1")["root"])
    assert {"Prod E1", "Prod E2", "Prod D", "Prod S"} <= {f["functions"][0] for f in g1["features"]}
    p1 = {f["functions"][0]: f["probability"] for f in g1["features"]}
    fid1 = {f["functions"][0]: f["id"] for f in g1["features"]}
    prov1 = jl(files(out, "asv_n1")["provenance"])
    init1 = {"Prod A": 1.0, "Prod C": 1.0, "Prod S": 0.75, "Prod D": 0.75,
             "Prod E1": 0.5, "Prod E2": 0.5}
    srcs1 = [BSG.bvbrc_only(SOURCES[x]) for x in ("1.1", "1.1", "2.1", "3.1")]  # rep + donors
    fpg1, _c1 = P.resolve_feature_pgfams(g1, srcs1)
    q1, _d1 = P.e3_probabilities(fpg1, P.neighbours_from_decisions(AUDIT["asv_n1"]),
                                 P.clade_members("1.1", pf.catalogue)[1], pf.store)
    for fn, p_ in p1.items():
        exp = q1[fid1[fn]] if q1.get(fid1[fn], 0) > 0 else init1[fn]
        assert p_ == pytest.approx(exp), fn
    assert p1["Prod S"] == 0.75                        # E3 = 0 (PGF_Q): keeps the initial max q
    assert p1["Prod A"] < 1.0 and p1["Prod C"] < 1.0   # the n = 1 '1.0 everywhere' rule is gone
    assert ents["asv_n1"]["content"]["pricing"] == {"e3": 5, "initial_vote": 1}
    assert ents["asv_n1"]["content"]["pricing_error"] is False
    assert ents["asv_n1"]["pfunc"]["applied"] is True
    assert ents["asv_n1"]["pfunc"]["n_built"] == 1
    assert set(prov1["probability_initial"]) == {fid1[x] for x in
                                                 ("Prod A", "Prod C", "Prod D", "Prod E1", "Prod E2")}
    assert prov1["probability_initial"] == {fid1[x]: init1[x] for x in
                                            ("Prod A", "Prod C", "Prod D", "Prod E1", "Prod E2")}
    # the objective reads the vote genome as it reads a union genome: feature p by id, and a
    # reaction's p = the max over its genes' feature probabilities (prfba_objective's own code)
    import types
    import prfba_objective as O
    fp = O.feature_probabilities_from_genome(files(out, "asv_n2")["genome_objects"])
    assert fp == {f["id"]: f["probability"] for f in g["features"]}
    gene = lambda fn: types.SimpleNamespace(id=fid[fn])                       # noqa: E731
    model = types.SimpleNamespace(reactions=[
        types.SimpleNamespace(id="r1", genes=[gene("Prod Z"), gene("Prod A")]),
        types.SimpleNamespace(id="r2", genes=[gene("Prod S")]),
        types.SimpleNamespace(id="r3", genes=[])])
    rp = O.set_reaction_probabilities(model, fp)
    assert rp == {"r1": max(p["Prod Z"], p["Prod A"]), "r2": 0.75, "r3": 0.0}


def test_T11_stamps_provenance_and_digests(world, monkeypatch):
    m = run_cli(world, world["tmp"] / "s", monkeypatch, content="vote")
    meta = m["_meta"]
    assert meta["content"] == CV.rule_id("e3") == CV.RULE_ID
    assert meta["content"] == ("VOTE|K=100|tau=0.02|species|reps_first=False|THR=0.5-1e-12|PGFam|"
                               "TOPC=8|F2=reps|p=E3(n>=1)")
    cm = meta["content_meta"]
    files_ = cm["code_provenance"]["files"]
    for f in ("consensus_vote.py", "pfunc_estimator.py", "build_synthetic_genomes.py"):
        assert f in files_ and files_[f]["sha256"]
    assert cm["merge_module"]["path"].endswith("bvbrc_to_kbase_genome.py")
    assert cm["merge_module"]["sha256"]
    assert cm["n_applied"] == 2 and cm["not_applied_by_reason"] == {"no usable neighbour": 1}
    assert cm["n_no_donor_families"] == 2 and cm["n_donor_fallthroughs"] == 2
    dig = jl(world["tmp"] / "s" / BSG.PFUNC_DIR / BSG.SOURCE_DIGESTS)
    assert set(dig) == {"1.1", "2.1", "3.1", "4.1"}            # reps + donor 3.1
    assert dig["3.1"] == P.source_digest(BSG.bvbrc_only(SOURCES["3.1"]))
    prov = jl(files(world["tmp"] / "s", "asv_n2")["provenance"])
    assert prov["genomes"] == ["1.1", "2.1"] and prov["donor_genomes"] == ["1.1", "2.1", "3.1"]
    assert prov["content"]["rule_id"] == CV.RULE_ID and prov["content"]["applied"]
    assert m["asv_n2"]["genomes"] == ["1.1", "2.1"]
    assert m["asv_n2"]["content"]["n_donor_genomes"] == 3
    # the run-level gating rule: the vote's initial p for the vote genomes, k/n for the
    # union-fallback ones (review 2026-12-17: this stamp is every object's KBase provenance)
    assert meta["pfunc"]["gating_rule"] == P.gating_rule_text(1, CV.RULE_ID)
    assert meta["pfunc"]["gating_rule"].endswith(P.VOTE_FALLBACK_CLAUSE)
    # kn pricing stamps its own rule id, and its gating rule no longer says 'k/n everywhere'
    mk = run_cli(world, world["tmp"] / "k", monkeypatch, pfunc="kn", content="vote")
    assert mk["_meta"]["content"].endswith("p=initial(n>=1)")
    assert mk["_meta"]["pfunc"]["estimator"] == "kn"
    assert mk["_meta"]["pfunc"]["gating_rule"] == P.KN_VOTE_GATING_RULE
    assert "initial probability" in P.KN_VOTE_GATING_RULE and "--pfunc kn" in P.KN_VOTE_GATING_RULE
    # a union build's stamps are untouched by content_stamp (kn and e3)
    for pf_ in (P.estimator_metadata(mode="kn"), {**P.estimator_metadata(), "min_n": 1}):
        mm = {"pfunc": copy.deepcopy(pf_)}
        BSG.content_stamp(mm, BSG.ContentContext("union"), None, [])
        assert mm == {"pfunc": pf_}
    assert P.estimator_metadata(mode="kn")["gating_rule"] == "k/n everywhere (--pfunc kn)"


def test_T6_D6_no_usable_neighbour_keeps_the_union_genome(world):
    out, union = world["tmp"] / "v", world["tmp"] / "u"
    pf, ct, _m, ents, _d = vote_build(world, out, pricing="e3")
    eu = build_one(union, "asv_d6", world["cache"], pfunc=pf)
    e = ents["asv_d6"]
    assert e["content"]["applied"] is False and e["content"]["reason"].startswith("no usable neighbour")
    for k in ("root", "genome_objects"):
        assert rb(files(out, "asv_d6")[k]) == rb(files(union, "asv_d6")[k])
    pv, pu = jl(files(out, "asv_d6")["provenance"]), jl(files(union, "asv_d6")["provenance"])
    assert pv.pop("content")["applied"] is False and pv == pu
    assert {k: v for k, v in e.items() if k != "content"} == eu


def test_T14_error_in_the_vote_restores_the_union_genome(world, monkeypatch):
    out, union = world["tmp"] / "v", world["tmp"] / "u"
    pf, _ = e3_ctx(world, out, extra=BSG.content_required_genomes(AUDIT))
    ct, _ = vote_ctx(world, out, pfunc=pf)
    eu = build_one(union, "asv_n2", world["cache"], pfunc=pf)
    real = CV.rewrite_features

    def half_then_boom(genome, asv, items, probability):
        real(genome, asv, items[:2], probability)       # a partial rewrite, then a failure
        raise RuntimeError("boom")
    monkeypatch.setattr(CV, "rewrite_features", half_then_boom)
    e = build_one(out, "asv_n2", world["cache"], pfunc=pf, content=ct)
    assert e["content"] == {"applied": False, "reason": "error: RuntimeError: boom",
                            "rule_id": CV.RULE_ID}
    for k in ("root", "genome_objects"):
        assert rb(files(out, "asv_n2")[k]) == rb(files(union, "asv_n2")[k])
    assert {k: v for k, v in e.items() if k != "content"} == eu
    assert e["pfunc"]["applied"]                         # the union's E3, as a union build


def test_an_E3_pricing_failure_keeps_the_vote_genome_at_its_initial_p(world, monkeypatch):
    """Andrew, 2026-12-17: an E3 failure inside the vote must not throw the vote away. Every
    probability is restored to the vote's initial p, the genome ships, the failure is logged and
    counted ('pricing_error'), and nothing lands in provenance 'probability_initial'."""
    out, kn_out = world["tmp"] / "v", world["tmp"] / "vkn"
    _pfk, _ctk, _mk, ents_kn, _dk = vote_build(world, kn_out, pricing="kn")   # the initial p
    pf, _ = e3_ctx(world, out, extra=BSG.content_required_genomes(AUDIT))
    ct, _ = vote_ctx(world, out, pfunc=pf)
    real = P.reweight_asv

    def mangle_then_boom(genome, rec, *a, **k):
        for f in genome.get("features") or ():            # a partial rewrite, then a failure
            f["probability"] = 0.123
        raise RuntimeError("e3 boom")
    monkeypatch.setattr(P, "reweight_asv", mangle_then_boom)
    e = build_one(out, "asv_n2", world["cache"], pfunc=pf, content=ct)
    assert P.reweight_asv is mangle_then_boom and real is not mangle_then_boom
    c = e["content"]
    assert c["applied"] is True and c["reason"] is None and c["pricing_error"] is True
    assert "e3" not in c["pricing"] and sum(c["pricing"].values()) == c["n_functions"]
    assert e["pfunc"]["applied"] is False
    assert e["pfunc"]["reason"] == "error: RuntimeError: e3 boom"
    g, gk = jl(files(out, "asv_n2")["root"]), jl(files(kn_out, "asv_n2")["root"])
    assert [(f["functions"][0], f["probability"]) for f in g["features"]] == \
        [(f["functions"][0], f["probability"]) for f in gk["features"]]
    assert 0.123 not in {f["probability"] for f in g["features"]}
    for c_ in ("features", "cdss"):
        assert [x["probability"] for x in g[c_]] == [x["probability"] for x in gk[c_]]
    prov = jl(files(out, "asv_n2")["provenance"])
    assert "probability_initial" not in prov
    assert prov["content"]["pricing_error"] is True
    assert prov["content"]["pricing"] == ents_kn["asv_n2"]["content"]["pricing"]
    # the run-level count
    assert CV.counts([e])["n_pricing_errors"] == 1
    assert CV.counts([ents_kn["asv_n2"]])["n_pricing_errors"] == 0
    # and through the CLIs (serial and parallel): the build completes, every vote genome ships
    for par in (False, True):
        mc = run_cli(world, world["tmp"] / f"pe_{par}", monkeypatch, content="vote", parallel=par)
        cm = mc["_meta"]["content_meta"]
        assert cm["n_pricing_errors"] == 2 and cm["n_applied"] == 2      # asv_n2, asv_n1
        assert "e3" not in (cm["pricing_feature_counts"] or {})
        assert mc["_meta"]["built"] == 3 and mc["_meta"]["failed"] == 0
        for a in ("asv_n2", "asv_n1"):
            assert mc[a]["content"]["applied"] and mc[a]["content"]["pricing_error"] is True
            assert mc[a]["pfunc"]["reason"].startswith("error: RuntimeError")
        assert [(f["functions"][0], f["probability"]) for f in
                jl(files(world["tmp"] / f"pe_{par}", "asv_n2")["root"])["features"]] == \
            [(f["functions"][0], f["probability"]) for f in gk["features"]]


# =========================================================================== T15 parallel
def test_T15_parallel_equals_serial_in_vote_mode(world, monkeypatch):
    for pf in ("e3", "kn"):
        ms = run_cli(world, world["tmp"] / f"s{pf}", monkeypatch, pfunc=pf, content="vote")
        mp_ = run_cli(world, world["tmp"] / f"p{pf}", monkeypatch, pfunc=pf, content="vote",
                      parallel=True)
        for a in BUILT:
            for k in ("root", "genome_objects", "provenance"):
                assert rb(files(world["tmp"] / f"s{pf}", a)[k]) == \
                    rb(files(world["tmp"] / f"p{pf}", a)[k]), (pf, a, k)
            assert ms[a] == mp_[a]
        assert ms["_meta"]["content"] == mp_["_meta"]["content"]
        assert {k: v for k, v in ms["_meta"]["content_meta"].items()
                if k not in ("code_provenance", "seconds_prepare")} == \
            {k: v for k, v in mp_["_meta"]["content_meta"].items()
             if k not in ("code_provenance", "seconds_prepare")}
        assert jl(world["tmp"] / f"s{pf}" / BSG.PFUNC_DIR / BSG.SOURCE_DIGESTS) == \
            jl(world["tmp"] / f"p{pf}" / BSG.PFUNC_DIR / BSG.SOURCE_DIGESTS)


def test_parallel_warms_expected_donors_and_fetches_lower_ranks_atomically(world, monkeypatch):
    """Donor 3.1 is a rank-1 carrier: missing from the cache it is not warmed by the parent
    (the rank-0 carriers are), and a worker fetches it through the atomic path."""
    os.remove(os.path.join(world["cache"], "3.1.json"))
    calls = []

    def fake_fetch(gid, builder):
        calls.append(gid)
        return BSG.bvbrc_only(SOURCES[gid], gid)
    monkeypatch.setattr(BSG, "fetch_source_genome", fake_fetch)
    monkeypatch.setattr(BSG, "fast_build_genome", lambda gid: BSG.bvbrc_only(SOURCES[gid], gid))
    st = store_of()
    assert BSGP.expected_donors(AUDIT["asv_n2"], st) == {"1.1", "2.1", "6.1"}
    out = world["tmp"] / "s"
    run_cli(world, out, monkeypatch, content="vote")
    assert calls.count("3.1") >= 1 and os.path.exists(os.path.join(world["cache"], "3.1.json"))
    assert not [f for f in os.listdir(world["cache"]) if ".tmp." in f]
    assert jl(files(out, "asv_n2")["provenance"])["content"]["donors"]["PGF_E"] == ["3.1", 1]
    # --content-no-fetch: the walk skips the uncached carrier, PGF_E has no donor
    os.remove(os.path.join(world["cache"], "3.1.json"))
    calls.clear()
    out2 = world["tmp"] / "s2"
    run_cli(world, out2, monkeypatch, content="vote", extra=("--content-no-fetch",))
    assert calls == []
    c = jl(files(out2, "asv_n2")["provenance"])["content"]
    assert set(c["no_donor_families"]) == {"PGF_E", "PGF_N"} and "3.1" in c["carriers_unavailable"]


# =========================================================================== T12 uploader
def test_T12_uploader_gate_accepts_donors_only_in_vote_builds(world, monkeypatch):
    U = _worktree_module("upload_kbase_genomes")
    out = world["tmp"] / "s"
    m = run_cli(world, out, monkeypatch, content="vote")
    g = U.require_own_patric_ids(str(out), m, workers=1, log=lambda *a: None)
    assert g["n_genomes"] == 3
    # the same build without the vote stamp: donor 3.1's ids are foreign -> refused
    m2 = copy.deepcopy(m)
    m2["_meta"].pop("content")
    with pytest.raises(SystemExit) as ei:
        U.require_own_patric_ids(str(out), m2, workers=1, log=lambda *a: None)
    assert "fig|3.1." in str(ei.value) and "asv_n2" in str(ei.value)
    # a stray id is refused in a vote build too
    gp = files(out, "asv_n2")["root"]
    doc = jl(gp)
    doc["features"][0]["aliases"][0] = ["PATRIC_id", "fig|99.1.peg.1"]
    with open(gp, "w") as f:
        json.dump(doc, f)
    with pytest.raises(SystemExit) as ei:
        U.require_own_patric_ids(str(out), m, workers=1, log=lambda *a: None)
    assert "fig|99.1." in str(ei.value) and "'donor_genomes'" in str(ei.value)


def test_T12_upload_texts_follow_the_manifest(monkeypatch):
    U = _worktree_module("upload_kbase_genomes")
    monkeypatch.setattr(U, "now_kbase", lambda: "2026-01-01T00:00:00+0000")
    s = {"selected": [{"genome_id": "1.1", "organism": "o", "identity": 0.99, "role": "anchor",
                       "taxon_id": 1}], "tier": "species", "best_identity": 0.99, "flags": [],
         "asv_len": 400}
    man = {"n_features": 5, "n_equivalent_genomes": 0}
    prov = {"pipeline": {"git": {"commit": "c"}}}
    e3 = {**P.estimator_metadata(), "min_n": 2}
    ann = P.ANNOTATION_STAMP
    g0 = {"features": [], "cdss": []}
    # union builds (no content stamp): compared with the pre-port code's frozen texts in
    # test_T1_union_texts_equal_the_pre_port_code
    vm = {**man, "pfunc": {"applied": True},
          "content": {"applied": True, "n_built": 2, "n_donor_genomes": 3}}
    g = U.to_kbase_genome(g0, asv="a", sel=s, man=vm, commit="c", pfunc_meta=e3, annotation=ann,
                          content=CV.RULE_ID)
    assert "consensus vote" in g["notes"] and "exact-tie de-duplicated union (+P3" not in g["notes"]
    assert "consensus vote" in g["ontology_events"][0]["method"]
    assert "probability_initial" in g["notes"]
    wm = U.ws_meta("a", s, vm, "c", 0.1, pfunc_meta=e3, annotation=ann, content=CV.RULE_ID)
    assert wm["gene_content"].startswith("consensus vote") and wm["probability_estimator"] == "E3"
    # at the released min_n 1 a one-genome vote genome IS E3-priced
    n1 = {**man, "pfunc": {"applied": True}, "content": {"applied": True, "n_built": 1}}
    assert U.ws_meta("a", s, n1, "c", 0.1, pfunc_meta=P.estimator_metadata(), annotation=ann,
                     content=CV.RULE_ID)["probability_estimator"] == "E3"
    # E3 out of scope (--pfunc-min-n 2) or failed: the vote's initial p, never '1.0 (n = 1)'
    n1b = {**man, "pfunc": {"applied": False, "reason": "n_built 1 < min_n 2"},
           "content": {"applied": True, "n_built": 1}}
    assert U.ws_meta("a", s, n1b, "c", 0.1, pfunc_meta=e3, annotation=ann,
                     content=CV.RULE_ID)["probability_estimator"] == \
        "vote initial p (E3 not applied: n_built 1 < min_n 2)"
    fb = {**man, "content": {"applied": False, "reason": "no usable neighbour (x)"}}
    gf = U.to_kbase_genome(g0, asv="a", sel=s, man=fb, commit="c", pfunc_meta=None, annotation=ann,
                           content=CV.RULE_ID)
    assert "consensus vote not applied: no usable neighbour" in gf["notes"]
    # the RAST ontology event of a fallback genome names the union, as its notes do
    gu = U.to_kbase_genome(g0, asv="a", sel=s, man=man, commit="c", pfunc_meta=None,
                           annotation=ann)
    assert gf["ontology_events"][0]["method"] == gu["ontology_events"][0]["method"]
    assert gf["ontology_events"][0]["method"].startswith("prFBA synthetic genome: union")
    assert "consensus vote" not in gf["ontology_events"][0]["method"]
    wp = U.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=e3, annotation=ann,
                         content=CV.RULE_ID, entry_content=vm["content"],
                         donor_genomes=["1.1", "3.1"])[0]
    assert wp["method_params"][0]["gene_content"] == CV.RULE_ID and "--content vote" in wp["method"]
    # donors whose PATRIC features the object holds are named in the KBase provenance
    assert wp["method_params"][0]["donor_genomes"] == ["1.1", "3.1"]
    assert wp["method_params"][0]["gene_content_applied"] is True
    ext = [(e["data_id"], e["description"].split(":")[0]) for e in wp["external_data"]]
    assert ext == [("1.1", "source reference genome"),
                   ("3.1", "donor genome of voted families (consensus vote)")]
    wf = U.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=None, annotation=ann,
                         content=CV.RULE_ID, entry_content=fb["content"], donor_genomes=None)[0]
    assert [e["data_id"] for e in wf["external_data"]] == ["1.1"]
    assert "donor_genomes" not in wf["method_params"][0]
    assert wf["method_params"][0]["gene_content_applied"].startswith("no: union genome")
    # a union-fallback genome of an E3 vote build (review 2026-12-17): its Feature.probability
    # text is the union one, and its provenance carries the union gating rule, not the vote's
    pm = {**P.estimator_metadata(content=CV.RULE_ID), "min_n": 1}
    ep = {"applied": True, "n_features_estimated": 7, "reason": None}
    fbc = {"applied": False, "reason": "no usable neighbour (x)"}
    union_txt = P.probability_description(pm, ep)
    assert "E3 estimate" in union_txt and "vote" not in union_txt
    assert P.probability_description(pm, ep, content=CV.RULE_ID, entry_content=fbc) == union_txt
    vote_txt = P.probability_description(pm, ep, content=CV.RULE_ID,
                                         entry_content={"applied": True})
    assert vote_txt != union_txt and "vote genome's features" in vote_txt
    gfe = U.to_kbase_genome(g0, asv="a", sel=s, man={**man, "pfunc": ep, "content": fbc},
                            commit="c", pfunc_meta=pm, annotation=ann, content=CV.RULE_ID)
    assert union_txt in gfe["notes"] and "vote genome's features" not in gfe["notes"]
    pm_before = copy.deepcopy(pm)
    wfe = U.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=pm, annotation=ann,
                          content=CV.RULE_ID, entry_content=fbc, donor_genomes=None)[0]
    fpf = wfe["method_params"][0]["feature_probability"]
    assert fpf["gating_rule"] == P.gating_rule_text(1, None)
    assert fpf["gating_rule"].startswith("E3 replaces k/n at every selection size")
    assert {k: v for k, v in fpf.items() if k != "gating_rule"} == \
        {k: v for k, v in pm.items() if k != "gating_rule"}
    assert pm == pm_before                     # the run-level dict, shared by every object
    wap = U.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=pm, annotation=ann,
                          content=CV.RULE_ID, entry_content={"applied": True},
                          donor_genomes=["1.1"])[0]
    assert wap["method_params"][0]["feature_probability"] == pm   # a vote genome: the vote rule
    assert pm["gating_rule"] == P.gating_rule_text(1, CV.RULE_ID)
    # a union build's provenance: the run's own (union) rule, unchanged
    pu = {**P.estimator_metadata(), "min_n": 1}
    assert U.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=pu, annotation=ann)[0][
        "method_params"][0]["feature_probability"] is pu
    # E3 all-zero on a vote genome: the vote's wording, never '(kept k/n)'
    zr = {"applied": False, "reason": P.E3_ALL_ZERO_REASON}
    assert P.E3_ALL_ZERO_REASON == "every estimate was 0 (kept k/n)"    # union wording, unchanged
    zt = P.probability_description(pm, zr, content=CV.RULE_ID, entry_content={"applied": True})
    assert "kept k/n" not in zt and P.E3_ALL_ZERO_REASON_VOTE in zt
    assert "kept k/n" in P.probability_description(pm, zr)               # the union genome's text
    assert U.probability_estimator_tag(zr, {"applied": True}) == \
        f"vote initial p (E3 not applied: {P.E3_ALL_ZERO_REASON_VOTE})"
    assert U.probability_estimator_tag(zr) == f"k/n (E3 not applied: {P.E3_ALL_ZERO_REASON})"
    # descriptions: unchanged without a content stamp
    assert P.probability_description(e3) == P.probability_description(e3, content=None)
    assert P.probability_description(None) == P.KN_DESCRIPTION
    # the released vote text: E3 from one source genome up, no '1.0 at n = 1' case
    dv = P.probability_description(P.estimator_metadata(), content=CV.RULE_ID)
    assert "built from >= 1 source genome(s)" in dv and "1.0" not in dv
    assert "keep the consensus vote's initial probability" in dv
    assert "--pfunc-min-n" not in dv
    assert "(--pfunc-min-n 2)" in P.probability_description(e3, content=CV.RULE_ID)
    WMP = _worktree_module("write_mapping_provenance")
    assert WMP.build_method_text({"pfunc": e3, "annotation": ann}).startswith(
        "build_synthetic_genomes_parallel.py: per-ASV union")
    assert "consensus vote" in WMP.build_method_text({"pfunc": e3, "annotation": ann,
                                                      "content": CV.RULE_ID})


# =========================================================================== T13 retro tool
def test_T13_reweight_refuses_vote_builds(world, monkeypatch):
    src_dir = world["tmp"] / "s"
    run_cli(world, src_dir, monkeypatch, pfunc="kn", content="vote")
    out = world["tmp"] / "r"
    with pytest.raises(SystemExit) as ei:
        R.main(["--build-dir", str(src_dir), "--out-dir", str(out), "--genome-cache-dir",
                world["cache"], "--pfunc-pgfam-cache", world["pgfam"], "--pfunc-catalogue",
                world["catalogue"], "--pfunc-no-fetch"])
    assert "consensus-vote build" in str(ei.value)
    assert not os.path.exists(out) or not os.listdir(out)


# =========================================================================== T17 d100 guards
PIPE = os.path.join(ROOT, "deployment_d100", "d100_pipeline.sh")


def run_pipe(env_extra):
    env = {k: v for k, v in os.environ.items()
           if k not in ("PFUNC", "CONTENT", "CONTENT_KEY", "CONTENT_PRICING")}
    env.update({"NAME": "t_d100", "FASTA": "/nonexistent.fasta", "TAXCSV": "/nonexistent.csv",
                "STAGE": "build", "MIN_AVAIL_GB": "0", **env_extra})
    return subprocess.run(["/bin/bash", PIPE], env=env, capture_output=True, text=True, timeout=120)


def test_T17_d100_pipeline_content_guards(tmp_path):
    """CONTENT=vote is accepted (2026-12-17), but only as a build stage, from the union build's
    selection audit, into a NEW empty SYN. (Was test_T17_d100_pipeline_refuses_unknown_content_
    and_vote_with_tieset, when the pipeline refused CONTENT=vote outright.)"""
    out, syn = tmp_path / "hits_d100", tmp_path / "syn_d100"
    out.mkdir()
    sel = tmp_path / "audit.json"
    sel.write_text("{}")
    r = run_pipe({"OUT": str(out), "SYN": str(syn), "CONTENT": "bogus"})
    assert r.returncode == 2 and "CONTENT=bogus (must be union or vote)" in r.stdout, r.stdout
    r = run_pipe({"OUT": str(out), "SYN": str(syn), "CONTENT": "vote"})          # no SELECTION_IN
    assert r.returncode == 2 and "CONTENT=vote needs SELECTION_IN=" in r.stdout, r.stdout
    r = run_pipe({"OUT": str(out), "SYN": str(syn), "CONTENT": "vote", "STAGE": "all",
                  "SELECTION_IN": str(sel)})                                     # never re-aligns
    assert r.returncode == 2 and "only STAGE=build is allowed" in r.stdout, r.stdout
    r = run_pipe({"OUT": str(out), "SYN": str(syn), "CONTENT": "vote", "SELECTION_IN": str(sel),
                  "OVERLAY": "relative/overlay"})
    assert r.returncode == 2 and "must be an absolute path" in r.stdout, r.stdout
    assert not syn.exists() and os.listdir(out) == []
    syn.mkdir()                                                   # only into a NEW, empty SYN
    (syn / "synthetic_genome_manifest.json").write_text("{}")
    r = run_pipe({"OUT": str(out), "SYN": str(syn), "CONTENT": "vote", "SELECTION_IN": str(sel)})
    assert r.returncode == 2 and f"[abort] SYN={syn} exists and is not empty" in r.stdout, r.stdout
    assert "CONTENT=vote" in r.stdout
    assert os.listdir(syn) == ["synthetic_genome_manifest.json"] and os.listdir(out) == []
    # the union build line passes --content, and the default follows the builders' own
    txt = open(PIPE).read()
    assert '--pfunc "$PFUNC" --e3-n1 "$E3_N1" --content "$CONTENT"' in txt
    assert f"CONTENT_DEFAULT={BSG.CONTENT_DEFAULT}" in txt
    assert "CONTENT=${CONTENT:-$CONTENT_DEFAULT}" in txt
    # the vote's key follows the builders' too (role since 2026-12-30)
    assert f"CONTENT_KEY_VOTE_DEFAULT={BSG.CONTENT_KEY_VOTE_DEFAULT}" in txt
    assert "CONTENT_KEY=${CONTENT_KEY:-$CONTENT_KEY_VOTE_DEFAULT}" in txt


def test_T17_d100_pipeline_vote_build_stage(tmp_path):
    """The vote build stage, with PY=echo: what it runs, and that it writes nothing into the
    shared genome cache, the union build or $OUT."""
    out, syn = tmp_path / "hits_d100", tmp_path / "syn_d100"
    d = tmp_path / "deployment_d100"
    d.mkdir()
    out.mkdir()
    (out / "asv_top20_alignment_hits.json").write_text("{}")
    union = tmp_path / "union_d100"
    union.mkdir()
    sel = union / "asv_reference_selection_d100.json"
    sel.write_text("{}")
    (union / "mapping_provenance.json").write_text(json.dumps(
        {"dataset": {"name": "DS"}, "stages": {"1_alignment": {"method": "ALIGN"}}}))
    shared = tmp_path / "shared_cache"
    shared.mkdir()
    for g in ("1.1", "2.1"):
        (shared / f"{g}.json").write_text("{}")
    before = {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in shared.iterdir()}
    for n_ in ("nodes.dmp", "names.dmp", "merged.dmp"):   # already present: nothing is linked
        (tmp_path / n_).write_text("x")
    stub = d / "pipe_stub.sh"
    txt = open(PIPE).read()
    stub.write_text(txt.replace("\nPY=/home/freiburger/Documents/py_venv/bin/python\n",
                                "\nPY=echo\n"))
    env = {k: v for k, v in os.environ.items()
           if k not in ("PFUNC", "CONTENT", "CONTENT_KEY", "CONTENT_PRICING")}
    memmax = tmp_path / "memory.max"
    memmax.write_text("max\n")
    # tmp_path is no git checkout and the test runs uncapped: the commit and cap guards are
    # overridden here (test_vote_stage_commit_cap_and_lock_guards tests them)
    env.update(NAME="t_vote", FASTA=str(tmp_path / "a.fasta"), TAXCSV=str(tmp_path / "t.csv"),
               STAGE="build", MIN_AVAIL_GB="0", CONTENT="vote", CONTENT_KEY="pgfam",
               OUT=str(out), SYN=str(syn),
               UNION=str(union), SELECTION_IN=str(sel), GENOME_CACHE_DIR=str(shared),
               PGFAM_CACHE=str(sel), CATALOGUE=str(sel),     # any readable files will do
               ALLOW_DIRTY="1", ALLOW_UNCAPPED="1", MEMMAX_FILE=str(memmax),
               VOTE_LOCK=str(tmp_path / "vote.lock"))
    r = subprocess.run(["/bin/bash", str(stub)], env=env, capture_output=True, text=True,
                       timeout=300)
    assert r.returncode == 0, r.stdout + r.stderr
    lines = r.stdout.splitlines()
    b = [ln for ln in lines if "build_d100.py" in ln and "--content vote" in ln
         and "--build-command" not in ln][-1]
    assert "--tieset" not in b and "--hits" not in b           # no tie-set cache, no selection run
    assert f"--selection {sel} " in b and f"--out-dir {syn}" in b and "--pfunc e3" in b
    assert f"--pfunc-pgfam-cache {sel}" in b and f"--pfunc-catalogue {sel}" in b
    overlay = tmp_path / "syn_d100.genome_cache_overlay"
    assert f"--genome-cache-dir {overlay}" in b                # the private overlay, not $shared
    st = [ln for ln in lines if "deployment_stats.py" in ln][-1]
    assert f"--selection {sel} " in st and f"--out {syn}/deployment_stats_d100.json" in st
    wp = [ln for ln in lines if "write_mapping_provenance.py" in ln][-1]
    assert f"--genome-dir {syn} " in wp and f"--selection {sel} " in wp
    assert "--record-depth 100 --alignment-script align_hits.py" in wp
    assert f"--genome-cache-dir {overlay}" in wp
    # the overlay: symlinks into the shared cache, which is untouched (bytes and mtime), plus
    # the marker overlay_setup writes into an overlay it creates (the overlay guard's key)
    assert sorted(p.name for p in overlay.iterdir()) == [".prfba_vote_overlay", "1.1.json",
                                                         "2.1.json"]
    marker = overlay / ".prfba_vote_overlay"
    assert marker.is_file() and not marker.is_symlink() and str(syn) in marker.read_text()
    for p in overlay.iterdir():
        if p != marker:
            assert p.is_symlink() and os.path.realpath(p) == os.path.realpath(shared / p.name)
    assert "0 local files" in r.stdout                        # the marker is not counted
    assert {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in shared.iterdir()} == before
    assert os.listdir(syn) == []                              # the builder writes it, not the script
    assert sorted(os.listdir(out)) == ["asv_top20_alignment_hits.json"]
    assert sorted(os.listdir(union)) == ["asv_reference_selection_d100.json",
                                         "mapping_provenance.json"]
    assert "unchanged during this run" in r.stdout
    # relaunch onto the same overlay (README section 12's recovery: the failed SYN moved aside,
    # the overlay kept): the marker admits it, and genomes a fetch put there -- a new one, and one
    # that replaced a symlink (os.replace) -- stay as they are; cp -as --update=none adds nothing
    # over them and the marker is not rewritten
    (overlay / "9.9.json").write_text('{"fetched": 9}')
    os.replace(overlay / "1.1.json", overlay / "1.1.json.old")   # a re-fetched shared genome
    (overlay / "1.1.json.old").unlink()
    (overlay / "1.1.json").write_text('{"fetched": 1}')
    mtext, mstat = marker.read_text(), marker.stat().st_mtime_ns
    syn.rmdir()
    r2 = subprocess.run(["/bin/bash", str(stub)], env=env, capture_output=True, text=True,
                        timeout=300)
    assert r2.returncode == 0, r2.stdout + r2.stderr
    assert sorted(p.name for p in overlay.iterdir()) == [".prfba_vote_overlay", "1.1.json",
                                                         "2.1.json", "9.9.json"]
    for g, txt in (("9.9", '{"fetched": 9}'), ("1.1", '{"fetched": 1}')):
        f = overlay / f"{g}.json"
        assert not f.is_symlink() and f.read_text() == txt
    assert (overlay / "2.1.json").is_symlink()
    assert marker.read_text() == mtext and marker.stat().st_mtime_ns == mstat
    assert "2 local files; was 3)" in r2.stdout, r2.stdout
    assert {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in shared.iterdir()} == before
    assert [ln for ln in r2.stdout.splitlines() if "build_d100.py" in ln and "--content vote" in ln]


def test_T17_build_d100_refuses_tieset_with_vote(world):
    tie = world["tmp"] / "tie.json"
    tie.write_text(json.dumps({"tieset": ["1.1"]}))
    out = world["tmp"] / "d100"
    for form in (["--content", "vote"], ["--content=vote"],
                 ["--content", "union", "--content", "vote"]):
        cmd = [sys.executable, os.path.join(ROOT, "deployment_d100", "build_d100.py"),
               "--tieset", str(tie), "--selection", world["selection"], "--out-dir", str(out),
               "--genome-cache-dir", world["cache"], *form]
        r = subprocess.run(cmd, cwd=world["tmp"], capture_output=True, text=True, timeout=300)
        assert r.returncode != 0 and "refusing --tieset with --content vote" in r.stderr, r.stderr
    assert not out.exists()


def _load_build_d100():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "b100__vote_test", os.path.join(ROOT, "deployment_d100", "build_d100.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_build_d100_runs_this_trees_code(tmp_path):
    """build_d100.py, run from another directory, imports the builders of THIS tree."""
    code = ("import importlib.util, sys; sys.argv = ['build_d100.py']; "
            f"s = importlib.util.spec_from_file_location('b', {os.path.join(ROOT, 'deployment_d100', 'build_d100.py')!r}); "
            "m = importlib.util.module_from_spec(s); s.loader.exec_module(m); "
            "print(m.PRFBA); print(m.BSG.__file__); print(m.BSGP.__file__); print(m.S.__file__)")
    r = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True, text=True,
                       timeout=300)
    assert r.returncode == 0, r.stderr
    lines = r.stdout.strip().splitlines()[-4:]
    assert os.path.realpath(lines[0]) == os.path.realpath(ROOT)
    for f in lines[1:]:
        assert os.path.dirname(os.path.realpath(f)) == os.path.realpath(ROOT), f


def test_build_d100_content_of_reads_argv_as_argparse_does():
    B = _load_build_d100()
    assert B._content_of(["--hits", "H"]) == BSG.CONTENT_DEFAULT
    assert B._content_of(["--content=vote"]) == "vote"
    assert B._content_of(["--hits", "H", "--content", "union", "--content", "vote"]) == "vote"
    assert B._content_of(["--content", "vote", "--content", "union"]) == "union"


# =========================================================================== preflight / context
def test_content_preflight_and_context_validation(world):
    assert BSG.content_preflight("union", world["pgfam"]) is None
    assert BSG.content_preflight("vote", world["pgfam"], log=None)["pgfam_cache"] == world["pgfam"]
    with pytest.raises(SystemExit):
        BSG.content_preflight("vote", world["pgfam"], builder="full", log=None)
    with pytest.raises(SystemExit):
        BSG.content_preflight("vote", str(world["tmp"] / "nope.json"), log=None)
    with pytest.raises(ValueError):
        BSG.ContentContext("vote")
    with pytest.raises(ValueError):
        BSG.ContentContext("bogus")


# =========================================================================== T16 golden
@pytest.fixture(scope="module")
def golden():
    with gzip.open(GOLDEN, "rt") as fh:
        return json.load(fh)


def test_T16_golden_against_the_benchmark_outputs(golden):
    """The rule on the benchmark's own inputs (5 GEM-harness records: hits, plan reps, the stored
    PGFam sets, the cached genome dicts) reproduces flux_gem.py's stored outputs: the kept
    neighbour list (ids, order, w), q for every family to the last bit, the voted set, the
    carrier lists, and the vote genome's function set (cons_digest, n_f2); every donor is rank 0
    and no family lacks a donor. One record has no usable neighbour (D6)."""
    G = golden["genomes"]
    seen_half = 0
    for key, r in golden["records"].items():
        e = r["expected"]
        sets = {g: frozenset(s) for g, s in r["sets"].items()}
        nb = P.neighbours_from_hits(r["record"], reps=r["reps"], dedup="species", reps_first=False)
        kept, kd = CV.keep_filter(nb, sets)
        assert [[g, w] for g, w in kept] == e["nbrs"], key
        if not kept:
            assert e["voted"] == []
            continue
        assert kd["n_raw"] == e["n_raw"]
        assert kd["excluded_weight_share"] == pytest.approx(e["w_nopgfam_share"], abs=1e-15)
        q, voted = CV.vote(kept, sets)
        assert q == e["q"], key                                    # bitwise
        seen_half += sum(1 for x in q.values() if abs(x - 0.5) < 1e-12)
        assert voted == e["voted"]
        cs = CV.carriers(kept, sets, voted)
        assert cs == e["carriers"]
        donors, nod, dd = CV.choose_donors(cs, lambda g: G.get(g))
        assert nod == [] and set(dd["donor_rank_counts"]) == {"0"}
        reps = [G[g] for g in r["reps"]]
        f2 = CV.f2_functions(reps)
        w, _route = CV.vote_function_weights(q, donors, f2, {fn: 1.0 for fn in f2})
        assert len(f2) == e["n_f2"] and len(w) == e["n_cons_functions"]
        assert CV.fn_digest(w) == e["cons_digest"], key
    assert seen_half > 0                     # the exact-0.5 boundary is exercised (THR)


def test_T16_golden_decisions_route_equals_hits_route(golden):
    """The production neighbour builder (selection audit -> neighbours_from_decisions) gives the
    benchmark's list on the golden records whose hits carry 4-dp identities."""
    n = 0
    for key, r in golden["records"].items():
        rec = dict(r["record"])
        top = rec["top20"]
        if not top or any(round(h["identity"], 4) != h["identity"] for h in top):
            continue
        rec["best_identity"] = max(h["identity"] for h in top)
        audit = S.select_representatives(rec)
        if not audit["selected"]:
            continue
        assert CV.vote_neighbours(audit) == P.neighbours_from_hits(
            r["record"], reps=r["reps"], dedup="species", reps_first=False), key
        n += 1
    assert n >= 1


# =========================================================================== T1 vs the pre-port code
FROZEN = os.path.join(ROOT, "tests", "fixtures", "union_frozen_19ea8ac.json")


@pytest.fixture(scope="module")
def frozen():
    with open(FROZEN) as fh:
        return json.load(fh)


def test_T1_union_texts_equal_the_pre_port_code(frozen, monkeypatch):
    """Every union upload/description text (no content stamp, and content=None given) equals
    what the 19ea8ac code wrote (tests/fixtures/make_union_frozen.py froze it)."""
    U = _worktree_module("upload_kbase_genomes")
    WMP = _worktree_module("write_mapping_provenance")
    monkeypatch.setattr(U, "now_kbase", lambda: "2026-01-01T00:00:00+0000")
    monkeypatch.setattr(sys, "argv", ["upload_kbase_genomes.py", "--frozen"])
    w = {"sel": {"selected": [{"genome_id": "1.1", "organism": "o", "identity": 0.99,
                               "role": "anchor", "taxon_id": 1}], "tier": "species",
                 "best_identity": 0.99, "flags": [], "asv_len": 400},
         "prov": {"pipeline": {"git": {"commit": "c"}}},
         "g0": {"features": [{"id": "f1", "functions": ["x"], "probability": 0.5, "aliases": []}],
                "cdss": []}}
    assert len(frozen["texts"]) == 18
    for t in frozen["texts"]:
        c, exp = t["case"], t["out"]
        pm, ann, mp = c["pfunc_meta"], c["annotation"], c["entry_pfunc"]
        man = {"n_features": 1, "n_equivalent_genomes": 0, **({"pfunc": mp} if mp else {})}
        s, prov = w["sel"], w["prov"]
        for kw in ({}, {"content": None}):
            assert U.to_kbase_genome(copy.deepcopy(w["g0"]), asv="a", sel=s, man=man, commit="c",
                                     pfunc_meta=pm, annotation=ann, **kw) == exp["to_kbase_genome"], c
            assert U.ws_meta("a", s, man, "c", 0.1, pfunc_meta=pm, annotation=ann, **kw) == \
                exp["ws_meta"], c
            assert U.ws_provenance("a", s, prov, "c", "h", "s", "/g", pfunc_meta=pm,
                                   annotation=ann, **kw) == exp["ws_provenance"], c
            assert P.probability_description(pm, mp, **kw) == exp["probability_description"], c
            assert WMP.build_method_text({"pfunc": pm, "annotation": ann}) == \
                exp["build_method_text"], c


def _frozen_digests(out, tmp):
    import hashlib
    d = {}
    for asv in BUILT:
        for k in ("root", "genome_objects", "provenance"):
            b = rb(files(out, asv)[k]).replace(str(tmp).encode(), b"<TMP>")
            if k == "provenance":
                b = json.dumps(json.loads(b), sort_keys=True).encode()
            d[f"{asv}/{k}"] = hashlib.sha256(b).hexdigest()
    man = {a: e for a, e in jl(out / "synthetic_genome_manifest.json").items() if a != "_meta"}
    d["manifest_entries"] = hashlib.sha256(
        json.dumps(man, sort_keys=True).replace(str(tmp), "<TMP>").encode()).hexdigest()
    return d


def test_T1_union_builds_equal_the_pre_port_code(world, frozen, monkeypatch):
    """The serial and parallel builders with --content union (the default until 2026-12-20, when
    it became vote: test_T1_cli_default_is_vote_and_equals_explicit_vote) write the
    same per-ASV files and manifest entries as the 19ea8ac builders did.  Three arms: the
    released default (E3 at every n, which the 19ea8ac code reproduces when it is run with
    --pfunc-min-n 1 -- the fixture's 'e3n1' arms), --pfunc-min-n 2 (19ea8ac's own default --
    the 'e3' arms, so the gate's old behaviour is still byte-reproducible), and --pfunc kn."""
    for pf, extra, key in (("e3", (), "e3n1"), ("e3", ("--pfunc-min-n", "2"), "e3"),
                           ("kn", (), "kn")):
        for par in (False, True):
            exp = frozen["builds"][f"{key}_{'par' if par else 'ser'}"]
            for content in ("union",):
                out = world["tmp"] / f"fz_{key}_{par}_{content}"
                run_cli(world, out, monkeypatch, parallel=par, pfunc=pf, content=content,
                        extra=extra)
                assert _frozen_digests(out, world["tmp"]) == exp, (key, par, content)


# =========================================================================== stamps follow the run
def test_T11_stamp_and_pricing_rule_follow_min_n_and_dedup(world, monkeypatch):
    m = run_cli(world, world["tmp"] / "m3", monkeypatch, content="vote",
                extra=("--pfunc-min-n", "3"))
    st = m["_meta"]["content"]
    assert st.endswith("|p=E3(n>=3)/initial(n<3)") and P.is_vote_content(st)
    assert "n >= 3 (--pfunc-min-n 3) with --pfunc e3" in m["_meta"]["content_meta"]["pricing_rule"]
    assert "n < 3 with --pfunc e3: the initial p" in m["_meta"]["content_meta"]["pricing_rule"]
    # asv_n2 (n = 2) is below min_n: its genome keeps the initial p, as the stamp says
    assert m["asv_n2"]["content"]["pricing"] == {"initial_vote": 5, "initial_f2": 2}
    md = run_cli(world, world["tmp"] / "gd", monkeypatch, content="vote",
                 extra=("--pfunc-dedup", "genome"))
    assert md["_meta"]["content"].endswith("|p=E3[dedup=genome](n>=1)")
    assert "genome dedup" in md["_meta"]["content_meta"]["pricing_rule"]
    assert jl(files(world["tmp"] / "gd", "asv_n2")["provenance"])["pfunc"]["dedup"] == "genome"
    # the released settings (min_n 1 since 2026-12-17): the stamp and rule text are the defaults
    assert CV.rule_id("e3", 1, "species") == CV.RULE_ID == CV.rule_id("e3", 0, "species")
    assert BSG.content_pricing_rule(1, "species") == BSG.CONTENT_PRICING_RULE
    assert CV.RULE_ID.endswith("|p=E3(n>=1)")


# =========================================================================== atomic carrier cache
def test_damaged_cached_carrier_is_fetched_again_not_skipped(world, monkeypatch):
    """A truncated carrier file in the genome cache (left by a non-atomic writer) does not push
    the donor walk past that carrier: with fetching on it is fetched again and replaced
    atomically; with --content-no-fetch it is skipped and logged."""
    p31 = os.path.join(world["cache"], "3.1.json")
    good = rb(p31)
    with open(p31, "wb") as f:
        f.write(good[: len(good) // 2])
    calls = []

    def fake_fetch(gid, builder):
        calls.append(gid)
        return BSG.bvbrc_only(SOURCES[gid], gid)
    monkeypatch.setattr(BSG, "fetch_source_genome", fake_fetch)
    out = world["tmp"] / "s"
    run_cli(world, out, monkeypatch, content="vote")
    c = jl(files(out, "asv_n2")["provenance"])["content"]
    assert calls == ["3.1"] and c["donors"]["PGF_E"] == ["3.1", 1]
    assert c["no_donor_families"] == ["PGF_N"] and c["carriers_unavailable"] == []
    assert json.loads(rb(p31)) == BSG.bvbrc_only(SOURCES["3.1"], "3.1")
    assert not [f for f in os.listdir(world["cache"]) if ".tmp." in f]
    # no fetch: skipped (and logged), the family falls to no donor
    with open(p31, "wb") as f:
        f.write(good[: len(good) // 2])
    msgs = []
    load = CV.atomic_cache_loader(world["cache"], "fast", False, BSG.load_source_genome,
                                  fake_fetch, log=msgs.append)
    assert load("3.1") is None and "unreadable" in msgs[0] and "skipped" in msgs[0]


def test_build_genome_writes_the_cache_atomically(tmp_path, monkeypatch):
    monkeypatch.setattr(BSG, "fetch_source_genome",
                        lambda gid, builder: BSG.bvbrc_only(SOURCES[gid], gid))
    g = BSG.build_genome("1.1", str(tmp_path), "fast")
    assert rb(tmp_path / "1.1.json") == json.dumps(g).encode()      # the bytes json.dump writes
    assert os.listdir(tmp_path) == ["1.1.json"]
    # a failed write leaves neither the target nor the temp file
    monkeypatch.setattr(BSG, "fetch_source_genome", lambda gid, builder: {"bad": {1, 2}})
    with pytest.raises(TypeError):
        BSG.build_genome("2.1", str(tmp_path), "fast")
    assert os.listdir(tmp_path) == ["1.1.json"]


# =========================================================================== empty vote (D6 + open)
def test_F2_only_vote_is_built_and_an_empty_vote_keeps_the_union(world):
    """A vote whose voted families have no donor still ships its F2 functions (the coded rule);
    only a vote with no feature at all (no donor, no F2) keeps the union genome, with its own
    reason (content_meta 'fallback' lists it; the D6 extension Andrew decided on 2026-12-17)."""
    out = world["tmp"] / "f2"
    ct = BSG.ContentContext("vote", store=P.PGFamStore({"1.1": ["PGF_N"], "3.1": ["PGF_N"]}),
                            fetch_donors=False, pricing="kn")
    e = build_one(out, "asv_n1", world["cache"], content=ct)
    assert e["content"]["applied"] is True and e["content"]["n_no_donor"] == 1
    g = jl(files(out, "asv_n1")["root"])
    assert [(f["functions"][0], f["probability"]) for f in g["features"]] == [("Prod C", 1.0)]
    rec3 = record([sel("3.1", 0.99, "Sp three", 1)], [dec(1, "3.1", 0.99, "Sp three")])
    e3_ = build_one(out, "asv_e", world["cache"], content=ct, rec=rec3)
    assert e3_["content"]["applied"] is False
    assert e3_["content"]["reason"].startswith("the vote produced no feature")
    eu = build_one(world["tmp"] / "u", "asv_e", world["cache"], rec=rec3)
    assert rb(files(out, "asv_e")["root"]) == rb(files(world["tmp"] / "u", "asv_e")["root"])
    assert {k: v for k, v in e3_.items() if k != "content"} == eu


# =========================================================================== T12 donors from a build
def test_T12_upload_provenance_names_the_donors_of_a_vote_build(world, monkeypatch):
    U = _worktree_module("upload_kbase_genomes")
    out = world["tmp"] / "s"
    m = run_cli(world, out, monkeypatch, content="vote")
    ct = m["_meta"]["content"]
    assert U._donor_genomes(str(out), "asv_n2", ct, m["asv_n2"]) == ["1.1", "2.1", "3.1"]
    assert U._donor_genomes(str(out), "asv_d6", ct, m["asv_d6"]) is None       # fallback
    assert U._donor_genomes(str(out), "asv_n2", None, m["asv_n2"]) is None      # union stamp


# =========================================================================== world 2: store scope, E3 sources
# asv_m2 (n = 2): reps 31.1, 32.1; neighbour 33.1. Store: 31.1 {M}, 32.1 {M, V, W},
# 33.1 {M, V, W, Y} -> voted M (1), V (2/3), W (2/3). W's rank-0 carrier 32.1 has no PGF_W
# feature -> donor 33.1 (rank 1). F2 'Prod Y' (PGFam-less in rep 31.1) resolves its PGFam only
# by product match on DONOR 33.1's feature ('Prod Y', PGF_Y), so E3 prices it only when the
# donors are among E3's sources.
# asv_k1 (n = 1): rep 41.1, neighbour 42.1, outside the catalogue and outside asv_m2's E3 need:
# its vote neighbours reach the shared store only through extra_genomes.
SOURCES2 = {
    "31.1": src("31.1", [("Prod M", "PGF_M"), ("Prod Y", None)]),
    "32.1": src("32.1", [("Prod M", "PGF_M"), ("Prod V", "PGF_V")]),
    "33.1": src("33.1", [("Prod M", "PGF_M"), ("Prod V", "PGF_V"), ("Prod W", "PGF_W"),
                         ("Prod Y", "PGF_Y")]),
    "41.1": src("41.1", [("Prod K", "PGF_K")]),
    "42.1": src("42.1", [("Prod K", "PGF_K"), ("Prod L", "PGF_L")]),
}
PGFAM_CACHE2 = {"31.1": ["PGF_M"], "32.1": ["PGF_M", "PGF_V", "PGF_W"],
                "33.1": ["PGF_M", "PGF_V", "PGF_W", "PGF_Y"], "41.1": ["PGF_K"],
                "42.1": ["PGF_K", "PGF_L"]}
AUDIT2 = {
    "asv_m2": record([sel("31.1", 0.99, "Sp 31", 1), sel("32.1", 0.99, "Sp 32", 2)],
                     [dec(1, "31.1", 0.99, "Sp 31"), dec(2, "32.1", 0.99, "Sp 32"),
                      dec(3, "33.1", 0.99, "Sp 33")]),
    "asv_k1": record([sel("41.1", 0.99, "Sp 41", 1)],
                     [dec(1, "41.1", 0.99, "Sp 41"), dec(2, "42.1", 0.99, "Sp 42")]),
}


@pytest.fixture
def world2(tmp_path):
    return make_world(tmp_path, SOURCES2, PGFAM_CACHE2,
                      {g: [int(g.split(".")[0]), "Fam2", "Ord2"] for g in ("31.1", "32.1", "33.1")},
                      AUDIT2)


def test_T3_vote_only_neighbours_enter_the_shared_store_in_one_pass(world2):
    w = world2
    need = BSG.content_required_genomes(AUDIT2)
    assert need == {"31.1", "32.1", "33.1", "41.1", "42.1"}
    out = w["tmp"] / "o"
    pf, meta = BSG.prepare_pfunc(AUDIT2, str(out), mode="e3", pgfam_cache=w["pgfam"],
                                 catalogue=w["catalogue"], fetch=False, taxdb=None, log=None,
                                 extra_genomes=need)
    # min_n 1 (released 2026-12-17): asv_k1 (n = 1) is in E3 scope, so its neighbours are
    # needed by E3 itself and the vote adds nothing -- still ONE store pass
    assert meta["n_asvs_in_scope"] == 2
    assert meta["pgfam_store"]["genomes_needed_by_e3"] == 5
    assert meta["pgfam_store"]["genomes_added_for_content_vote"] == 0
    assert {"41.1", "42.1"} <= pf.store.genome_ids()
    ct, cmeta = BSG.prepare_content(AUDIT2, str(out), mode="vote", pfunc=pf, pgfam_cache=w["pgfam"],
                                    fetch=False, fetch_donors=False, need=need, log=None)
    assert ct.store is pf.store and "wanted" not in cmeta["pgfam_store"]     # no top-up pass
    e = build_one(out, "asv_k1", w["cache"], pfunc=pf, content=ct, rec=AUDIT2["asv_k1"])
    c = e["content"]
    assert c["applied"] is True and c["n_neighbours"] == 2 and c["n_missing"] == 0
    assert c["pricing"] == {"e3": 2}                   # priced by E3 at n = 1
    g = jl(files(out, "asv_k1")["root"])
    assert [(f["functions"][0], f["probability"]) for f in g["features"]] == \
        [("Prod K", 1.0), ("Prod L", 0.5)]             # PGF_K on both neighbours, PGF_L on 42.1
    # --pfunc-min-n 2 puts asv_k1 outside the E3 scope: its vote neighbours then reach the
    # shared store only through extra_genomes, and its genome keeps the vote's initial p
    out2 = w["tmp"] / "o2"
    pf2, meta2 = BSG.prepare_pfunc(AUDIT2, str(out2), mode="e3", min_n=2, pgfam_cache=w["pgfam"],
                                   catalogue=w["catalogue"], fetch=False, taxdb=None, log=None,
                                   extra_genomes=need)
    assert meta2["n_asvs_in_scope"] == 1
    assert meta2["pgfam_store"]["genomes_needed_by_e3"] == 3
    assert meta2["pgfam_store"]["genomes_added_for_content_vote"] == 2       # 41.1, 42.1
    assert {"41.1", "42.1"} <= pf2.store.genome_ids()
    ct2, cmeta2 = BSG.prepare_content(AUDIT2, str(out2), mode="vote", pfunc=pf2,
                                      pgfam_cache=w["pgfam"], fetch=False, fetch_donors=False,
                                      need=need, log=None)
    assert ct2.store is pf2.store and "wanted" not in cmeta2["pgfam_store"]
    e2 = build_one(out2, "asv_k1", w["cache"], pfunc=pf2, content=ct2, rec=AUDIT2["asv_k1"])
    assert e2["content"]["pricing"] == {"initial_vote": 2}
    g2 = jl(files(out2, "asv_k1")["root"])
    assert [(f["functions"][0], f["probability"]) for f in g2["features"]] == \
        [("Prod K", 1.0), ("Prod L", 0.5)]             # the vote's q, unpriced by E3


def test_T10_donor_dicts_are_E3_sources(world2):
    w = world2
    out = w["tmp"] / "o"
    need = BSG.content_required_genomes(AUDIT2)
    pf, _ = BSG.prepare_pfunc(AUDIT2, str(out), mode="e3", pgfam_cache=w["pgfam"],
                              catalogue=w["catalogue"], fetch=False, taxdb=None, log=None,
                              extra_genomes=need)
    ct, _ = BSG.prepare_content(AUDIT2, str(out), mode="vote", pfunc=pf, pgfam_cache=w["pgfam"],
                                fetch=False, fetch_donors=False, need=need, log=None)
    e = build_one(out, "asv_m2", w["cache"], pfunc=pf, content=ct, rec=AUDIT2["asv_m2"])
    prov = jl(files(out, "asv_m2")["provenance"])
    g = jl(files(out, "asv_m2")["root"])
    fid = {f["functions"][0]: f["id"] for f in g["features"]}
    p = {f["functions"][0]: f["probability"] for f in g["features"]}
    assert [f["functions"][0] for f in g["features"]] == ["Prod M", "Prod Y", "Prod V", "Prod W"]
    assert prov["content"]["donors"] == {"PGF_M": ["31.1", 0], "PGF_V": ["32.1", 0],
                                         "PGF_W": ["33.1", 1]}
    assert prov["donor_genomes"] == ["31.1", "32.1", "33.1"]
    # 'Prod Y' (F2, k/n 1/2) has no PGFam on any rep: E3 resolves it through donor 33.1's
    # feature (PGF_Y) and prices it: 3 neighbours, 1 carries PGF_Y; Fam2 members 1 of 3
    assert prov["content"]["pricing"] == {"e3": 4}
    assert prov["probability_initial"][fid["Prod Y"]] == 0.5
    assert p["Prod Y"] == pytest.approx((1 + P.ALPHA / 3) / (3 + P.ALPHA))
    assert prov["pfunc"]["feature_resolution"]["product_match"] == 1
    assert e["content"]["applied"] and e["pfunc"]["applied"]


# =========================================================================== deployment safety
# The two d100 vote deployments run from this tree against the SHARED caches, which they may only
# read: deployment_d100/{run_codif_vote_d100.sh, run_emilykin_vote_d100.sh} -> d100_pipeline.sh
# CONTENT=vote. These tests pin the two mechanisms that keep the shared caches read-only.
def test_vote_fetch_writes_only_the_side_file_not_the_shared_pgfam_cache(world, monkeypatch):
    """Fetching on: a PGFam set missing from the shared cache (5.1) is fetched from BV-BRC into
    OUT/pfunc/pgfam_fetched.json. The shared cache file is streamed and never written, and the
    fetched neighbour counts in the vote's fetched_weight_share."""
    import prefetch_gene_families as PF
    calls = []

    def fake_fetch(gid):
        calls.append(gid)
        return ["PGF_A", "PGF_D"]
    monkeypatch.setattr(PF, "fetch_pgfams", fake_fetch)
    before = (rb(world["pgfam"]), os.stat(world["pgfam"]).st_mtime_ns)
    out = world["tmp"] / "fetchon"
    need = BSG.content_required_genomes(AUDIT)
    pf, pmeta = BSG.prepare_pfunc(AUDIT, str(out), mode="e3", pgfam_cache=world["pgfam"],
                                  catalogue=world["catalogue"], fetch=True, taxdb=None, log=None,
                                  extra_genomes=need)
    ct, cmeta = BSG.prepare_content(AUDIT, str(out), mode="vote", pfunc=pf,
                                    pgfam_cache=world["pgfam"], fetch=True, fetch_donors=False,
                                    need=need, log=None)
    assert calls == ["5.1"]                       # the only genome absent from the shared cache
    assert jl(out / BSG.PFUNC_DIR / BSG.PFUNC_FETCHED) == {"5.1": ["PGF_A", "PGF_D"]}
    assert pmeta["pgfam_store"]["fetched"] == 1
    assert (rb(world["pgfam"]), os.stat(world["pgfam"]).st_mtime_ns) == before
    assert ct.store is pf.store and "5.1" in ct.fetched
    # asv_d6's other neighbour (4.1) has an empty set, so the fetched 5.1 carries the whole vote
    e = build_one(out, "asv_d6", world["cache"], pfunc=pf, content=ct)
    assert e["content"]["applied"] is True
    assert e["content"]["fetched_weight_share"] == pytest.approx(1.0)
    assert (rb(world["pgfam"]), os.stat(world["pgfam"]).st_mtime_ns) == before


def test_private_genome_cache_overlay_keeps_the_shared_cache_read_only(world, monkeypatch):
    """The deployment's overlay (d100_pipeline.sh: cp -as of the shared genome cache): reads go
    through the symlinks, and a genome the vote has to fetch -- because the private cache lacks it
    (6.1) or because the shared file is damaged (3.1, truncated) -- is written into the overlay
    alone, as a regular file. Every cached-read genome stays a symlink and the shared cache keeps
    its bytes and mtimes."""
    shared, overlay = world["cache"], str(world["tmp"] / "overlay")
    os.makedirs(overlay)
    for f in sorted(os.listdir(shared)):
        os.symlink(os.path.join(shared, f), os.path.join(overlay, f))
    p31 = os.path.join(shared, "3.1.json")
    good31 = rb(p31)
    with open(p31, "wb") as fh:                   # a truncated file in the SHARED cache
        fh.write(good31[: len(good31) // 2])
    os.remove(os.path.join(overlay, "6.1.json"))  # and one genome missing from the private cache
    before = {f: (rb(os.path.join(shared, f)), os.stat(os.path.join(shared, f)).st_mtime_ns)
              for f in os.listdir(shared)}
    calls = []

    def fake_fetch(gid, builder):
        calls.append(gid)
        return BSG.bvbrc_only(SOURCES[gid], gid)
    monkeypatch.setattr(BSG, "fetch_source_genome", fake_fetch)
    out = world["tmp"] / "ov"
    pf, _ = e3_ctx(world, out, extra=BSG.content_required_genomes(AUDIT))
    ct, _ = vote_ctx(world, out, pfunc=pf, fetch_donors=True)
    e = build_one(out, "asv_n2", overlay, pfunc=pf, content=ct)
    c = jl(files(out, "asv_n2")["provenance"])["content"]
    assert sorted(calls) == ["3.1", "6.1"] and c["donors"]["PGF_E"] == ["3.1", 1]
    assert e["content"]["applied"] is True and c["carriers_unavailable"] == []
    # the overlay: the two fetched genomes are regular files, everything else a symlink
    kinds = {f: ("file" if not os.path.islink(os.path.join(overlay, f)) else "link")
             for f in os.listdir(overlay)}
    assert kinds == {"1.1.json": "link", "2.1.json": "link", "4.1.json": "link",
                     "3.1.json": "file", "6.1.json": "file"}
    assert jl(os.path.join(overlay, "3.1.json")) == BSG.bvbrc_only(SOURCES["3.1"], "3.1")
    assert jl(os.path.join(overlay, "6.1.json")) == BSG.bvbrc_only(SOURCES["6.1"], "6.1")
    assert not [f for f in os.listdir(overlay) if ".tmp." in f]
    # the shared cache: unchanged, the truncated 3.1 included
    assert {f: (rb(os.path.join(shared, f)), os.stat(os.path.join(shared, f)).st_mtime_ns)
            for f in os.listdir(shared)} == before
    assert rb(p31) == good31[: len(good31) // 2]


def test_build_d100_vote_end_to_end_and_code_provenance(world, tmp_path):
    """deployment_d100/build_d100.py --selection AUDIT --content vote, offline, as the deployment
    runs it: the stamps of the released pricing, the code provenance of BOTH wrappers, no write to
    the shared caches, and the refusal to build into a non-empty output directory."""
    out = tmp_path / "vote_d100"
    before = {p: (rb(p), os.stat(p).st_mtime_ns) for p in
              [world["pgfam"], world["catalogue"], world["selection"]]
              + [os.path.join(world["cache"], f) for f in os.listdir(world["cache"])]}
    cmd = [sys.executable, os.path.join(ROOT, "deployment_d100", "build_d100.py"),
           "--selection", world["selection"], "--content", "vote", "--content-key", "pgfam",
           "--content-no-fetch", "--pfunc", "e3", "--pfunc-pgfam-cache", world["pgfam"],
           "--pfunc-catalogue", world["catalogue"], "--pfunc-no-fetch",
           "--genome-cache-dir", world["cache"], "--out-dir", str(out),
           "--procs", "2", "--io-workers", "2"]
    r = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stdout[-4000:] + r.stderr[-4000:]
    m = jl(out / "synthetic_genome_manifest.json")
    meta = m["_meta"]
    # the released pricing since 2026-12-30 (--e3-n1 off, the default): E3 from n = 2, p = 1 at
    # n = 1; --e3-n1 on, the 2026-12-17 to 2026-12-30 default, is the run_cli tests' setting
    assert meta["content"] == CV.rule_id("e3", e3_n1="off")
    assert meta["content"].endswith("|p=E3(n>=2)/1(n=1)")
    assert meta["pfunc"]["min_n"] == 1 and meta["pfunc"]["estimator"] == "E3"
    assert meta["pfunc"]["e3_n1"] == "off"
    assert meta["built"] == 3 and meta["abstain"] == 1 and meta["failed"] == 0
    assert m["asv_n1"]["content"]["applied"] and not m["asv_n1"]["pfunc"]["applied"]
    assert m["asv_n1"]["pfunc"]["n1_uniform"] and m["asv_n1"]["content"]["e3_n1"] == "off"
    assert set(m["asv_n1"]["content"]["pricing"]) == {"n1_uniform"}       # n = 1: p = 1
    assert {f["probability"] for f in jl(out / "asv_n1.json")["features"]} == {1.0}
    assert m["asv_n2"]["pfunc"]["applied"] and m["asv_n2"]["content"]["pricing"].get("e3")
    for key in ("pfunc", "content_meta"):
        prov = meta[key]["code_provenance"]["files"]
        need_files = ["deployment_d100/build_d100.py", "build_synthetic_genomes_parallel.py",
                      "build_synthetic_genomes.py", "pfunc_estimator.py"]
        for f in need_files + (["consensus_vote.py"] if key == "content_meta" else []):
            assert f in prov and prov[f]["sha256"], (key, f, sorted(prov))
        assert prov["deployment_d100/build_d100.py"]["sha256"] == \
            _sha(os.path.join(ROOT, "deployment_d100", "build_d100.py"))
    # nothing of the shared inputs was written (the fetched side file lives in the output)
    assert {p: (rb(p), os.stat(p).st_mtime_ns) for p in before} == before
    assert os.path.exists(out / BSG.PFUNC_DIR / BSG.PFUNC_STORE)
    # a second vote build into the same directory is refused, and writes nothing
    digest = tree_digest(out)
    r2 = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True, timeout=600)
    assert r2.returncode != 0
    assert "refusing --content vote into the non-empty --out-dir" in r2.stderr, r2.stderr
    assert tree_digest(out) == digest


# =========================================================================== review 2026-12-17
def test_vote_genome_records_the_vote_wording_when_every_E3_estimate_is_0(world, monkeypatch):
    """reweight_asv's 'every estimate was 0 (kept k/n)' is the union genome's wording; on a vote
    genome (which keeps its initial p) the manifest entry's reason names the vote's initial
    probability. A union build keeps the original reason byte for byte."""
    out, uout = world["tmp"] / "z", world["tmp"] / "zu"
    pf, _ = e3_ctx(world, out, extra=BSG.content_required_genomes(AUDIT))
    ct, _ = vote_ctx(world, out, pfunc=pf)

    def all_zero(genome, rec, *a, **k):
        return {"estimator": P.ESTIMATOR_NAME, "applied": False,
                "reason": P.E3_ALL_ZERO_REASON, "n_zero_kept_kn": 3}, {}
    monkeypatch.setattr(P, "reweight_asv", all_zero)
    e = build_one(out, "asv_n2", world["cache"], pfunc=pf, content=ct)
    assert e["content"]["applied"] is True and e["pfunc"]["applied"] is False
    assert e["pfunc"]["reason"] == P.E3_ALL_ZERO_REASON_VOTE
    assert "pfunc" not in jl(files(out, "asv_n2")["provenance"])   # recorded only when applied
    assert "e3" not in e["content"]["pricing"]
    pfu, _ = e3_ctx(world, uout)
    eu = build_one(uout, "asv_n2", world["cache"], pfunc=pfu)
    assert eu["pfunc"]["reason"] == P.E3_ALL_ZERO_REASON == "every estimate was 0 (kept k/n)"


# ------------------------------------------------------------------ d100 vote stage guards
def _vote_stage(tmp_path, git=False, commit_stub=True, remote=True):
    """The vote build stage's inputs under tmp_path, the pipeline copied (PY=echo) into
    tmp_path/deployment_d100, so PRFBA = tmp_path. git: make tmp_path a git repo (the stub
    committed when commit_stub, a remote-tracking ref on HEAD when remote)."""
    out, syn = tmp_path / "hits_d100", tmp_path / "syn_d100"
    d = tmp_path / "deployment_d100"
    d.mkdir()
    out.mkdir()
    (out / "asv_top20_alignment_hits.json").write_text("{}")
    union = tmp_path / "union_d100"
    union.mkdir()
    sel = union / "asv_reference_selection_d100.json"
    sel.write_text("{}")
    shared = tmp_path / "shared_cache"
    shared.mkdir()
    for g in ("1.1", "2.1"):
        (shared / f"{g}.json").write_text("{}")
    for n_ in ("nodes.dmp", "names.dmp", "merged.dmp"):
        (tmp_path / n_).write_text("x")
    stub = d / "pipe_stub.sh"
    stub.write_text(open(PIPE).read().replace(
        "\nPY=/home/freiburger/Documents/py_venv/bin/python\n", "\nPY=echo\n"))
    memmax = tmp_path / "memory.max"
    memmax.write_text("max\n")
    if git:
        g = ["git", "-C", str(tmp_path), "-c", "user.name=t", "-c", "user.email=t@t"]
        subprocess.run(g[:3] + ["init", "-q"], check=True)
        (tmp_path / "README").write_text("x")
        subprocess.run(g + ["add", "README"] + (["deployment_d100/pipe_stub.sh"] if commit_stub
                                                 else []), check=True)
        subprocess.run(g + ["commit", "-q", "-m", "c"], check=True)
        if remote:
            subprocess.run(g[:3] + ["update-ref", "refs/remotes/origin/main", "HEAD"], check=True)
    env = {k: v for k, v in os.environ.items()
           if k not in ("PFUNC", "CONTENT", "ALLOW_DIRTY", "ALLOW_UNCAPPED", "CHECK_ONLY",
                        "OVERLAY", "VOTE_LOCK", "MEMMAX_FILE", "MIN_AVAIL_GB", "CACHE_ROOT")}
    env.update(NAME="t_vote", FASTA=str(tmp_path / "a.fasta"), TAXCSV=str(tmp_path / "t.csv"),
               STAGE="build", MIN_AVAIL_GB="0", CONTENT="vote", CONTENT_KEY="pgfam",
               OUT=str(out), SYN=str(syn),
               UNION=str(union), SELECTION_IN=str(sel), GENOME_CACHE_DIR=str(shared),
               PGFAM_CACHE=str(sel), CATALOGUE=str(sel), VOTE_LOCK=str(tmp_path / "vote.lock"),
               MEMMAX_FILE=str(memmax))
    return {"env": env, "stub": stub, "out": out, "syn": syn, "union": union, "shared": shared,
            "memmax": memmax, "overlay": tmp_path / "syn_d100.genome_cache_overlay"}


def _run_stage(v, **extra):
    env = {**v["env"], **{k: str(x) for k, x in extra.items()}}
    return subprocess.run(["/bin/bash", str(v["stub"])], env=env, capture_output=True, text=True,
                          timeout=300)


def _snapshot(*dirs):
    return {str(p): (p.is_symlink(), p.read_bytes() if p.is_file() else None)
            for d in dirs for p in sorted(d.rglob("*"))}


def test_vote_stage_overlay_guard_plants_nothing(tmp_path):
    """Review cases 8-10 (2026-12-17): an OVERLAY inside the shared cache, an existing build
    directory, or $OUT is refused before anything is written; so is an existing overlay without
    the marker. (The default overlay passing, getting the marker and being reused on a relaunch
    is test_T17_d100_pipeline_vote_build_stage.)"""
    v = _vote_stage(tmp_path)
    snap = _snapshot(v["shared"], v["union"], v["out"])
    (tmp_path / "old.genome_cache_overlay").mkdir()                 # no marker
    bad = {str(v["shared"] / "ov.genome_cache_overlay"): "shared cache",
           str(v["shared"]): "is the shared genome cache",
           str(v["union"]): ".genome_cache_overlay",
           str(v["union"] / "x.genome_cache_overlay"): "(SYN/OUT/UNION)",
           str(v["out"]): ".genome_cache_overlay",
           str(v["out"] / "x.genome_cache_overlay"): "(SYN/OUT/UNION)",
           str(v["syn"] / "x.genome_cache_overlay"): "(SYN/OUT/UNION)",
           str(tmp_path / "old.genome_cache_overlay"): "no .prfba_vote_overlay marker"}
    for ov, why in bad.items():
        r = _run_stage(v, OVERLAY=ov, ALLOW_DIRTY=1, ALLOW_UNCAPPED=1)
        assert r.returncode == 2 and "[abort] OVERLAY=" in r.stdout and why in r.stdout, \
            (ov, r.stdout[-2000:])
        assert "build_d100.py" not in r.stdout
    assert _snapshot(v["shared"], v["union"], v["out"]) == snap
    assert not (v["shared"] / "ov.genome_cache_overlay").exists()
    assert not v["syn"].exists() and os.listdir(tmp_path / "old.genome_cache_overlay") == []
    # a symlink to the shared cache resolves into it: refused as the shared cache
    (tmp_path / "ln.genome_cache_overlay").symlink_to(v["shared"])
    r = _run_stage(v, OVERLAY=tmp_path / "ln.genome_cache_overlay", ALLOW_DIRTY=1, ALLOW_UNCAPPED=1)
    assert r.returncode == 2 and "[abort] OVERLAY=" in r.stdout
    assert _snapshot(v["shared"]) == {k: x for k, x in snap.items() if "shared_cache" in k}


def test_vote_stage_commit_cap_and_lock_guards(tmp_path):
    """The vote stage refuses uncommitted or unpushed code (KBase cites the build's commit), an
    uncapped cgroup, and runs one vote build at a time; CHECK_ONLY=1 derives the memory gate
    (cap + 20 GB) and writes nothing."""
    import fcntl
    v = _vote_stage(tmp_path)                                  # not a git checkout
    r = _run_stage(v)
    assert r.returncode == 2 and "is not a git checkout" in r.stdout, r.stdout[-2000:]
    assert not v["overlay"].exists() and not v["syn"].exists()
    r = _run_stage(v, ALLOW_DIRTY=1)                           # past it: no cap
    assert r.returncode == 2 and "no memory cap" in r.stdout, r.stdout[-2000:]
    assert not v["overlay"].exists() and not v["syn"].exists()
    v["memmax"].write_text(str(40 * 1024 ** 3) + "\n")
    r = _run_stage(v, ALLOW_DIRTY=1, CHECK_ONLY=1)
    assert r.returncode == 0, r.stdout[-2000:]
    assert "memory cap 40 GiB" in r.stdout and "MIN_AVAIL_GB=60" in r.stdout
    assert "every vote-build guard passed" in r.stdout and "build_d100.py" not in r.stdout
    assert not v["overlay"].exists() and not v["syn"].exists()
    r = _run_stage(v, ALLOW_DIRTY=1, CHECK_ONLY=1, MIN_AVAIL_GB=99)   # a larger gate is kept
    assert r.returncode == 0 and "MIN_AVAIL_GB=99" in r.stdout, r.stdout[-2000:]
    with open(v["env"]["VOTE_LOCK"], "a") as fh:               # another vote build holds the lock
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        r = _run_stage(v, ALLOW_DIRTY=1, CHECK_ONLY=1)
    assert r.returncode == 2 and "is held: another consensus-vote build" in r.stdout, r.stdout[-2000:]


@pytest.mark.parametrize("case", ["untracked_sh", "unpushed", "clean_pushed"])
def test_vote_stage_commit_guard_in_a_git_tree(tmp_path, case):
    v = _vote_stage(tmp_path, git=True, commit_stub=case != "untracked_sh",
                    remote=case != "unpushed")
    v["memmax"].write_text(str(40 * 1024 ** 3))
    r = _run_stage(v, CHECK_ONLY=1)
    if case == "untracked_sh":
        assert r.returncode == 2 and "uncommitted or untracked *.py/*.sh" in r.stdout, r.stdout
        assert "pipe_stub.sh" in r.stdout
    elif case == "unpushed":
        assert r.returncode == 2 and "on no remote-tracking branch" in r.stdout, r.stdout
    else:
        assert r.returncode == 0 and "every vote-build guard passed" in r.stdout, r.stdout
    assert not v["overlay"].exists() and not v["syn"].exists()
    if case != "clean_pushed":                     # ALLOW_DIRTY=1 lets a smoke test through
        r = _run_stage(v, CHECK_ONLY=1, ALLOW_DIRTY=1)
        assert r.returncode == 0 and "[warn]" in r.stdout, r.stdout


# ------------------------------------------------------------------ vote upload wrapper
UPLOAD_SH = os.path.join(ROOT, "deployment_d100", "kbase_upload_vote_d100.sh")


def _fake_vote_build(d, *, estimator="E3", min_n=1, rule=None, clean=True, commit="0" * 40):
    d.mkdir(parents=True)
    meta = {"content": rule or CV.RULE_ID, "failed": 0, "n_asvs": 3, "abstain": 1,
            "pfunc": {"estimator": estimator, "min_n": min_n,
                      "estimator_id": P.ESTIMATOR_ID if estimator == "E3" else "k/n"},
            "content_meta": {"n_applied": 1, "not_applied_by_reason": {"no usable neighbour": 1},
                             "pricing_feature_counts": {"e3": 5, "initial_voted": 2},
                             "n_pricing_errors": 0}}
    (d / "synthetic_genome_manifest.json").write_text(json.dumps(
        {"_meta": meta, "a1": {"status": "built"}, "a2": {"status": "built"}}))
    (d / "mapping_provenance.json").write_text(json.dumps({"pipeline": {"git": {
        "commit": commit, "commit_short": commit[:7], "clean": clean,
        "uncommitted_pipeline_changes": [] if clean else ["?? consensus_vote.py"]}}}))
    (d / "prior_log.json").write_text("{}")


def _upload_stub(tmp_path, build_dir):
    """kbase_upload_vote_d100.sh in a scratch git tree (its HEAD on a remote-tracking ref), both
    builds pointed at build_dir and the uploader replaced by echo: nothing can reach KBase."""
    repo = tmp_path / "tree"
    (repo / "deployment_d100").mkdir(parents=True)
    txt = open(UPLOAD_SH).read()
    for var in ("CG", "EG"):
        line = [ln for ln in txt.splitlines() if ln.startswith(f"{var}=")][0]
        txt = txt.replace(line + "\n", f"{var}={build_dir}\n")
        line = [ln for ln in txt.splitlines() if ln.startswith(f"{var}_PRIOR=")][0]
        txt = txt.replace(line + "\n", f"{var}_PRIOR={build_dir}/prior_log.json\n")
    assert txt.count("$PY upload_kbase_genomes.py") == 2
    txt = txt.replace("$PY upload_kbase_genomes.py", "echo UPLOADER upload_kbase_genomes.py")
    (repo / "deployment_d100" / "up.sh").write_text(txt)
    g = ["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run(g[:3] + ["init", "-q"], check=True)
    subprocess.run(g + ["add", "-A"], check=True)
    subprocess.run(g + ["commit", "-q", "-m", "c"], check=True)
    subprocess.run(g[:3] + ["update-ref", "refs/remotes/origin/main", "HEAD"], check=True)
    head = subprocess.run(g[:3] + ["rev-parse", "HEAD"], capture_output=True, text=True,
                          check=True).stdout.strip()
    return repo / "deployment_d100" / "up.sh", head


def _run_upload(stub, log, **env_extra):
    env = {k: v for k, v in os.environ.items() if k not in ("DRY_RUN", "GATE_WORKERS", "PY")}
    env.update(LOG=str(log), **{k: str(x) for k, x in env_extra.items()})
    r = subprocess.run(["/bin/bash", str(stub)], env=env, capture_output=True, text=True,
                       timeout=120)
    return r.returncode, open(log).read()


def test_vote_upload_wrapper_refusals(tmp_path):
    """The vote upload wrapper (uploader replaced by echo): a real upload needs a committed,
    pushed build priced as its description says; a dry run only warns about the commit."""
    stub0, head = _upload_stub(tmp_path / "s0", tmp_path / "b_ok")
    _fake_vote_build(tmp_path / "b_ok", commit=head)
    rc, log = _run_upload(stub0, tmp_path / "ok.log", DRY_RUN=0)
    assert rc == 0, log
    up = [ln for ln in log.splitlines() if ln.startswith("UPLOADER")]
    assert len(up) == 2 and all("--dry-run" not in ln and "--gate-workers 4" in ln for ln in up)
    assert "E3 (" in log and "at every selection size" in log
    assert "The union genomes (vote not applied) are priced as in the union build" in log
    cases = {
        "dirty": (dict(clean=False, commit=head), "built from an uncommitted tree"),
        "unpushed": (dict(commit="1" * 40), "is on no remote-tracking branch"),
        "kn": (dict(estimator="kn", rule=CV.rule_id("kn"), commit=head), "the build has estimator 'kn'"),
        "min_n2": (dict(min_n=2, rule=CV.rule_id("e3", min_n=2), commit=head), "min_n 2"),
    }
    for name, (kw, why) in cases.items():
        b = tmp_path / f"b_{name}"
        stub, h = _upload_stub(tmp_path / f"s_{name}", b)
        if kw.get("commit") == head:
            kw = {**kw, "commit": h}
        _fake_vote_build(b, **kw)
        rc, log = _run_upload(stub, tmp_path / f"{name}.log", DRY_RUN=0)
        assert rc == 1 and why in log and "UPLOADER" not in log, (name, log)
        rc, log = _run_upload(stub, tmp_path / f"{name}_dry.log")            # DRY_RUN=1 default
        if name in ("dirty", "unpushed"):        # a dry run warns and goes on, with --dry-run
            assert rc == 0 and "WARNING (dry run; DRY_RUN=0 is refused)" in log, (name, log)
            assert all("--dry-run" in ln for ln in log.splitlines() if ln.startswith("UPLOADER"))
        else:                                    # mis-priced: refused even in a dry run
            assert rc == 1 and why in log and "UPLOADER" not in log, (name, log)


def test_uploader_refuses_a_real_upload_of_an_uncommitted_vote_build():
    U = _worktree_module("upload_kbase_genomes")
    dirty = {"pipeline": {"git": {"commit": "abc", "commit_short": "abc", "clean": False,
                                  "uncommitted_pipeline_changes": ["?? consensus_vote.py"]}}}
    clean = {"pipeline": {"git": {"commit": "abc", "commit_short": "abc", "clean": True}}}
    with pytest.raises(SystemExit) as ei:
        U.require_committed_vote_build(CV.RULE_ID, dirty, "/g")
    assert "not committed" in str(ei.value) and "Nothing was uploaded" in str(ei.value)
    with pytest.raises(SystemExit):
        U.require_committed_vote_build(CV.RULE_ID, {}, "/g")       # no provenance at all
    U.require_committed_vote_build(CV.RULE_ID, dirty, "/g", dry_run=True)   # warns only
    U.require_committed_vote_build(CV.RULE_ID, clean, "/g")
    U.require_committed_vote_build(None, dirty, "/g")              # union builds: unchanged


def _vote_stage_echo(tmp_path, shared_tree=None, unset=(), **env_extra):
    """The vote build stage with PY=echo (as test_T17_d100_pipeline_vote_build_stage), env_extra
    on top and the names in `unset` removed; returns (CompletedProcess, the build_d100 line or
    None). The stub's SHARED_TREE is `shared_tree` (default: an empty directory), so what the
    stage falls back to never depends on the live tree."""
    out, syn, union = tmp_path / "hits_d100", tmp_path / "syn_d100", tmp_path / "union_d100"
    for p in (out, union, tmp_path / "deployment_d100", tmp_path / "shared_cache"):
        p.mkdir()
    (out / "asv_top20_alignment_hits.json").write_text("{}")
    sel = union / "asv_reference_selection_d100.json"
    sel.write_text("{}")
    (union / "mapping_provenance.json").write_text(json.dumps(
        {"dataset": {"name": "DS"}, "stages": {"1_alignment": {"method": "ALIGN"}}}))
    (tmp_path / "shared_cache" / "1.1.json").write_text("{}")
    for n_ in ("nodes.dmp", "names.dmp", "merged.dmp"):
        (tmp_path / n_).write_text("x")
    stub = tmp_path / "deployment_d100" / "pipe_stub.sh"
    if shared_tree is None:
        shared_tree = tmp_path / "no_shared_tree"
        shared_tree.mkdir()
    txt = open(PIPE).read()
    assert txt.count("\nSHARED_TREE=/home/freiburger/Documents/prFBA ") == 1
    stub.write_text(txt.replace("\nPY=/home/freiburger/Documents/py_venv/bin/python\n", "\nPY=echo\n")
                    .replace("\nSHARED_TREE=/home/freiburger/Documents/prFBA ",
                             f"\nSHARED_TREE={shared_tree} "))
    (tmp_path / "memory.max").write_text("max\n")
    env = {k: v for k, v in os.environ.items()
           if k not in ("PFUNC", "CONTENT", "CONTENT_KEY", "CONTENT_PRICING", "FUNCTION_DIRS",
                        "FUNCTION_INDEX", "CONTENT_CATALOGUE", "PRGR_FUNCTION_DIRS",
                        "PRGR_FUNCTION_INDEX", "PRGR_FUNCTION_CATALOGUE", "PRGR_PGFAM_CATALOGUE",
                        "CACHE_ROOT")}
    env.update({**dict(NAME="t_vote", FASTA=str(tmp_path / "a.fasta"),
                       TAXCSV=str(tmp_path / "t.csv"), STAGE="build", MIN_AVAIL_GB="0",
                       CONTENT="vote", OUT=str(out), SYN=str(syn), UNION=str(union),
                       SELECTION_IN=str(sel), GENOME_CACHE_DIR=str(tmp_path / "shared_cache"),
                       PGFAM_CACHE=str(tmp_path / "absent_pgfam.json"),
                       CATALOGUE=str(tmp_path / "absent_catalogue.json"),
                       ALLOW_DIRTY="1", ALLOW_UNCAPPED="1",
                       MEMMAX_FILE=str(tmp_path / "memory.max"),
                       VOTE_LOCK=str(tmp_path / "vote.lock")), **env_extra})
    for k in unset:
        env.pop(k, None)
    r = subprocess.run(["/bin/bash", str(stub)], env=env, capture_output=True, text=True,
                       timeout=300)
    b = [ln for ln in r.stdout.splitlines() if "build_d100.py" in ln and "--content vote" in ln
         and "--build-command" not in ln]
    return r, (b[-1] if b else None)


def test_d100_pipeline_vote_defaults_to_the_priced_role_vote(tmp_path):
    """CONTENT=vote with no CONTENT_KEY (2026-12-30): the role vote, CONTENT_PRICING=e3 and
    PFUNC=kn, all passed to the builder; the PGFam cache and catalogue it does not read are not
    required; the dataset name says what the content is."""
    r, b = _vote_stage_echo(tmp_path)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "--content vote --content-key role --content-pricing e3" in b and "--pfunc kn" in b
    assert "content_key=role content_pricing=e3" in r.stdout and "pfunc=kn" in r.stdout
    wp = [ln for ln in r.stdout.splitlines() if "write_mapping_provenance.py" in ln][-1]
    # (PY=echo, so the union's dataset name is echo's output; the clause is the script's)
    assert ", function-string (role) consensus-vote gene content" in wp
    assert "--content-key role --content-pricing e3" in wp          # the --build-command text


def _shared_tree(tmp_path, store=True, rebuilt=True):
    """A stand-in for the live tree: bvbrc_cache with an installed function store and the PGFam
    catalogs (the old one, and the one rebuilt with merged.dmp when `rebuilt`)."""
    sh = tmp_path / "shared"
    fs = sh / "bvbrc_cache" / "function_strings"
    (fs / "records").mkdir(parents=True) if store else fs.mkdir(parents=True)
    for f in ("fv_index.sqlite", "e3_clade_catalogue_fv.json"):
        (fs / f).write_text("x")
    (sh / "bvbrc_cache" / "e3_clade_catalogue.json").write_text("x")
    if rebuilt:
        (sh / "bvbrc_cache" / "e3_clade_catalogue.ncbi-merged-v1.json").write_text("x")
    return sh


def test_d100_pipeline_in_a_tree_without_a_store_reads_the_shared_trees(tmp_path):
    """Review 2026-12-30 (F4): a role vote from a tree without bvbrc_cache/function_strings (a git
    worktree) is given the shared tree's installed store, all three parts, as CACHE_ROOT falls
    back for the PGFam inputs; the builders' own fallback is the scratch store, whose catalog is
    refused. Anything given (FUNCTION_* or PRGR_FUNCTION_*, any one of them) turns it off, and a
    tree with its own store, or a PGFam vote, never gets it."""
    t = tmp_path / "a"
    t.mkdir()
    sh = _shared_tree(t)
    fs = sh / "bvbrc_cache" / "function_strings"
    r, b = _vote_stage_echo(t, shared_tree=sh)
    assert r.returncode == 0, r.stdout + r.stderr
    assert (f"--content-function-dir {fs}/records --content-function-index {fs}/fv_index.sqlite "
            f"--content-catalogue {fs}/e3_clade_catalogue_fv.json") in b, b
    assert "function store = the shared tree's installed store" in r.stdout
    for name, extra, unset, prep in (
            ("given", dict(FUNCTION_INDEX=str(fs / "fv_index.sqlite")), (), None),
            ("env", dict(PRGR_FUNCTION_INDEX="/elsewhere/ix.sqlite"), (), None),
            ("own", {}, (), lambda d: (d / "bvbrc_cache" / "function_strings" / "records").mkdir(
                parents=True)),
            ("pgfam", dict(CONTENT_KEY="pgfam", PGFAM_CACHE=str(fs / "fv_index.sqlite"),
                           CATALOGUE=str(fs / "fv_index.sqlite")), (), None)):
        d = tmp_path / name
        d.mkdir()
        if prep:
            prep(d)
        r, b = _vote_stage_echo(d, shared_tree=_shared_tree(d), unset=unset, **extra)
        assert r.returncode == 0, (name, r.stdout + r.stderr)
        assert "--content-function-dir" not in b, (name, b)
        assert f"{d}/shared/bvbrc_cache/function_strings/records" not in b, (name, b)
    # no store in the shared tree either: nothing is filled in (the builders' defaults)
    d = tmp_path / "none"
    d.mkdir()
    r, b = _vote_stage_echo(d, shared_tree=_shared_tree(d, store=False))
    assert r.returncode == 0 and "--content-function-dir" not in b, r.stdout + r.stderr


def test_d100_pipeline_prefers_the_catalogue_rebuilt_with_merged_dmp(tmp_path):
    """Review 2026-12-30 (F2): with no CATALOGUE and no PRGR_PGFAM_CATALOGUE, the PGFam catalog
    is the one rebuilt with merged.dmp beside the 2026-11-13 file when it exists (the builders
    refuse the old one), and the START line says which and why; a given value always wins."""
    def cat_of(b):
        return b.split("--pfunc-catalogue ", 1)[1].split()[0]
    for name, rebuilt, extra, want, why in (
            ("rebuilt", True, {}, "e3_clade_catalogue.ncbi-merged-v1.json", "rebuilt with merged.dmp"),
            ("old", False, {}, "e3_clade_catalogue.json", "no rebuilt catalogue"),
            ("given", True, {"CATALOGUE": "GIVEN"}, "GIVEN", "(CATALOGUE)"),
            ("env", True, {"PRGR_PGFAM_CATALOGUE": "ENV"}, "ENV", "(PRGR_PGFAM_CATALOGUE)")):
        d = tmp_path / name
        d.mkdir()
        sh = _shared_tree(d, rebuilt=rebuilt)
        # CACHE_ROOT falls back to the shared tree's bvbrc_cache: this tree has none
        r, b = _vote_stage_echo(d, shared_tree=sh, unset=() if "CATALOGUE" in extra else ("CATALOGUE",),
                                **extra)
        assert r.returncode == 0, (name, r.stdout + r.stderr)
        got = cat_of(b)
        assert got == (want if want.isupper() else str(sh / "bvbrc_cache" / want)), (name, got)
        start = [ln for ln in r.stdout.splitlines() if "START vote: selection_in" in ln][-1]
        assert f"catalogue={got} (" in start and why in start, (name, start)


def test_d100_pipeline_vote_passes_the_function_store_and_refuses_bad_settings(tmp_path):
    rec, ix, cat = tmp_path / "rec", tmp_path / "ix.sqlite", tmp_path / "cat.json"
    rec.mkdir()
    ix.write_text("x")
    cat.write_text("x")
    r, b = _vote_stage_echo(tmp_path, FUNCTION_DIRS=f"{rec}:{rec}", FUNCTION_INDEX=str(ix),
                       CONTENT_CATALOGUE=str(cat))
    assert r.returncode == 0, r.stdout + r.stderr
    assert (f"--content-function-dir {rec} --content-function-dir {rec} "
            f"--content-function-index {ix} --content-catalogue {cat}") in b
    for bad, why in ((dict(CONTENT_KEY="ec"), "CONTENT_KEY=ec"),
                     (dict(CONTENT_PRICING="kn"), "CONTENT_PRICING=kn"),
                     (dict(FUNCTION_DIRS=str(tmp_path / "nowhere")), "is not a directory"),
                     (dict(CONTENT_KEY="pgfam"), "is missing or empty"),          # PGFam inputs
                     (dict(CONTENT="union", CONTENT_KEY="role"), "need CONTENT=vote")):
        d = tmp_path / f"t{abs(hash(why))}"
        d.mkdir()
        r, b = _vote_stage_echo(d, **bad)
        assert r.returncode == 2 and why in r.stdout and b is None, (bad, r.stdout[-2000:])

