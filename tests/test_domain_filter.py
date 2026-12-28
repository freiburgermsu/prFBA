"""Offline tests of the species-count domain filter (select_references.DomainFilter, Andrew
2026-12-24): per query, the distinct NCBI species of its bacterial hits against those of its
archaeal hits; the domain with more species is kept and the other domain's hits are dropped
before selection, vote, pricing and abstention.

What is tested: every decision (filtered, sole domain, tie, unresolved, no hits), the hits it
never counts or drops (third domain, unknown taxid), one count per species, best_* recomputed as
the aligner writes them, that a dropped hit reaches no later step (decisions, the vote's and E3's
neighbours, the tied genomes whose records are fetched), a query that newly abstains, the domain
map cache and its taxdump stamp, both builders end to end with --hits, a build from a filtered
--selection audit, the refusals, and the provenance and upload texts. With --domain-filter none
(the default) nothing is added anywhere.

The NCBI taxdump is never loaded: every resolver here is a fixed table or a domain map that
answers every taxid. The network is never touched. Run:
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_domain_filter.py
"""
import argparse
import copy
import csv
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
import pfunc_estimator as P  # noqa: E402
import prepare_function_records as FR  # noqa: E402
import select_references as S  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402  (the shared world fixtures)


_WT = {}


def worktree_module(name):
    """ROOT/<name>.py imported by file path: other test modules put the live prFBA tree on
    sys.path, so a plain import could return the live copy, depending on test order (the
    helper of tests/test_consensus_vote.py)."""
    if name not in _WT:
        import importlib.util
        sys.path.insert(0, ROOT)
        try:
            spec = importlib.util.spec_from_file_location(name + "__domain_test",
                                                          os.path.join(ROOT, name + ".py"))
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
        finally:
            sys.path.remove(ROOT)
        _WT[name] = mod
    assert os.path.realpath(_WT[name].__file__).startswith(os.path.realpath(ROOT) + os.sep)
    return _WT[name]

for _m in (BSG, BSGP, CV, P, FR, S):                 # this tree's modules, not the live tree's
    assert os.path.dirname(os.path.abspath(_m.__file__)) == ROOT, _m.__file__

BAC, ARC = "Bacteria", "Archaea"

#: taxid -> (domain, species key); 9 and 8 are archaea, 7 a eukaryote, 99 unknown to the dump
TABLE = {1: (BAC, 1), 2: (BAC, 2), 3: (BAC, 3), 4: (BAC, 4), 5: (BAC, 5), 6: (BAC, 6),
         11: (BAC, 1),             # a second taxid (a strain) of species 1
         9: (ARC, 9), 8: (ARC, 8), 10: (ARC, 10), 7: ("Eukaryota", 7), 99: (None, None)}


class Table:
    """A resolver with the TaxdumpDomains interface over TABLE (no taxdump)."""

    def __init__(self, table=TABLE):
        self.table, self.calls = table, 0

    def __call__(self, taxid):
        self.calls += 1
        return self.table.get(taxid, (None, None))

    def stamp(self):
        return {"source": "test table"}

    def save(self):
        return None


def hit(rank, gid, identity, score=None, cov=1.0, species=None):
    tid = int(gid.split(".")[0])
    sp = species or f"Species {tid}"
    return dict(rank=rank, genome_id=gid, taxon_id=tid, organism=f"Org {gid}",
                identity=identity, align_score=score if score is not None else identity * 800,
                aligned_len=int(400 * cov), edlib_identity=identity,
                lineage={"Family": "Fam", "Genus": "Gen", "Species": sp})


def rec(*hits, asv_len=400):
    """A hit record as the aligners write it: best_* from the FIRST hit (rank order)."""
    hs = list(hits)
    return {"asv_len": asv_len, "midas_taxonomy": None, "rel_ab": 0.01,
            "best_align_score": hs[0]["align_score"] if hs else None,
            "best_identity": hs[0]["identity"] if hs else None, "top20": hs}


def filt(table=TABLE):
    return S.DomainFilter(Table(table), log=None)


def gids(r):
    return [h["genome_id"] for h in r["top20"]]


# =========================================================================== the decisions
def test_a_contaminant_of_the_minority_domain_is_dropped_and_best_is_recomputed():
    """One archaeal genome with a perfect match against three bacterial species: dropped. best_*
    come from the first KEPT hit (the top score), not the highest identity: the kept hit with the
    highest identity (3.1, 0.995) has a lower score than 1.1."""
    r = rec(hit(1, "9.1", 1.0, 800), hit(2, "1.1", 0.99, 790), hit(3, "2.1", 0.99, 790),
            hit(4, "3.1", 0.995, 700))
    out = filt().apply(r)
    d = out["domain_filter"]
    assert d["decision"] == "filtered" and d["domain"] == BAC and d["dropped_domain"] == ARC
    assert (d["species_bacteria"], d["species_archaea"]) == (3, 1)
    assert (d["hits_in"], d["hits_dropped"]) == (4, 1)
    assert [h["genome_id"] for h in d["dropped_hits"]] == ["9.1"]
    assert gids(out) == ["1.1", "2.1", "3.1"]
    assert out["best_identity"] == 0.99 and out["best_align_score"] == 790
    assert d["best_identity_before"] == 1.0


def test_species_not_genomes_are_counted():
    """Five genomes of ONE bacterial species (two taxids of it) lose to two archaeal species."""
    r = rec(hit(1, "1.1", 0.99), hit(2, "1.2", 0.99), hit(3, "11.1", 0.99), hit(4, "1.3", 0.98),
            hit(5, "11.2", 0.98), hit(6, "9.1", 0.97), hit(7, "10.1", 0.96))
    d = filt().apply(r)["domain_filter"]
    assert (d["species_bacteria"], d["species_archaea"]) == (1, 2)
    assert d["domain"] == ARC and d["hits_dropped"] == 5


def test_a_tie_drops_nothing():
    r = rec(hit(1, "1.1", 0.99), hit(2, "9.1", 0.98))
    out = filt().apply(r)
    assert out["domain_filter"]["decision"] == "tie" and out["domain_filter"]["domain"] is None
    assert gids(out) == ["1.1", "9.1"] and out["domain_filter"]["hits_dropped"] == 0
    sel = S.select_representatives(out)
    assert "domain_filter_tie" in sel["flags"]


def test_two_against_one_is_a_majority():
    out = filt().apply(rec(hit(1, "9.1", 0.99), hit(2, "1.1", 0.98), hit(3, "2.1", 0.97)))
    assert out["domain_filter"]["decision"] == "filtered" and gids(out) == ["1.1", "2.1"]


def test_one_domain_only_drops_nothing():
    r = rec(hit(1, "1.1", 0.99), hit(2, "2.1", 0.98))
    out = filt().apply(r)
    assert out["domain_filter"]["decision"] == "sole_domain"
    assert out["domain_filter"]["domain"] == BAC and out["domain_filter"]["dropped_domain"] is None
    assert {k: v for k, v in out.items() if k != "domain_filter"} == r


def test_no_bacterial_or_archaeal_hit_is_unresolved_and_drops_nothing():
    out = filt().apply(rec(hit(1, "7.1", 0.99), hit(2, "99.1", 0.98)))
    d = out["domain_filter"]
    assert d["decision"] == "unresolved" and d["domain"] is None and d["hits_dropped"] == 0
    assert (d["hits_other_domain"], d["hits_unknown_taxid"]) == (1, 1)
    assert "domain_filter_unresolved" in S.select_representatives(out)["flags"]


def test_a_query_without_hits_is_recorded_and_still_abstains():
    out = filt().apply(rec())
    assert out["domain_filter"]["decision"] == "no_hits"
    sel = S.select_representatives(out)
    assert sel["n_selected"] == 0 and sel["domain_filter"]["decision"] == "no_hits"


def test_third_domain_and_unknown_taxids_are_neither_counted_nor_dropped():
    r = rec(hit(1, "9.1", 0.99), hit(2, "7.1", 0.99), hit(3, "1.1", 0.98), hit(4, "99.1", 0.98),
            hit(5, "2.1", 0.97))
    out = filt().apply(r)
    d = out["domain_filter"]
    assert (d["species_bacteria"], d["species_archaea"]) == (2, 1)
    assert gids(out) == ["7.1", "1.1", "99.1", "2.1"]
    assert (d["hits_other_domain"], d["hits_unknown_taxid"]) == (1, 1)
    # the record's best is now the eukaryote's hit: it is the first kept one
    assert out["best_identity"] == 0.99


def test_a_hit_without_any_taxid_counts_as_unknown():
    h = hit(2, "1.1", 0.98)
    bad = {**hit(1, "1.9", 0.99, species="S"), "taxon_id": None, "genome_id": "abc"}
    d = filt().apply(rec(bad, h))["domain_filter"]
    assert d["hits_unknown_taxid"] == 1 and d["decision"] == "sole_domain"
    assert S.taxid_of_hit({"genome_id": "12.3"}) == 12 and S.taxid_of_hit({"genome_id": "x"}) is None


def test_the_input_is_not_modified_and_cannot_be_filtered_twice():
    r = rec(hit(1, "9.1", 1.0), hit(2, "1.1", 0.99), hit(3, "2.1", 0.99))
    before = copy.deepcopy(r)
    f = filt()
    out = f.apply(r)
    assert r == before
    with pytest.raises(ValueError):
        f.apply(out)


def test_the_counts_of_a_run():
    f = filt()
    hits = {"a": rec(hit(1, "9.1", 1.0), hit(2, "1.1", 0.99), hit(3, "2.1", 0.99)),
            "b": rec(hit(1, "1.1", 0.99), hit(2, "9.1", 0.98)), "c": rec(),
            "d": rec(hit(1, "1.1", 0.99))}
    out = f.filter_hits(hits)
    assert set(out) == set(hits)
    c = f.report()["counts"]
    assert c["queries"] == 4 and c["queries_filtered"] == 1 and c["hits_dropped"] == 1
    assert (c["decision_filtered"], c["decision_tie"], c["decision_no_hits"],
            c["decision_sole_domain"]) == (1, 1, 1, 1)
    assert f.report()["mode"] == "species" and f.report()["rule"] == S.DOMAIN_FILTER_RULE
    f.filter_hits({"d": hits["d"]})          # the counts are the last call's
    assert f.report()["counts"]["queries"] == 1


# =========================================================================== nothing downstream
def test_a_dropped_hit_reaches_no_later_step():
    """Not in decisions, never selected, not a vote or E3 neighbour, not a tied genome."""
    r = rec(hit(1, "9.1", 1.0, 800), hit(2, "1.1", 0.99, 790), hit(3, "2.1", 0.99, 790),
            hit(4, "3.1", 0.99, 790))
    out = filt().apply(r)
    sel = S.select_representatives(out)
    assert "9.1" not in {d["genome_id"] for d in sel["decisions"]}
    assert {s["genome_id"] for s in sel["selected"]} == {"1.1", "2.1", "3.1"}
    assert sel["domain_filter"] == out["domain_filter"]
    assert "domain_filter_dropped:1" in sel["flags"]
    vote_nb = {g for g, _w in CV.vote_neighbours(sel)}
    e3_nb = {g for g, _w in P.neighbours_from_decisions(sel, dedup="species")}
    assert "9.1" not in vote_nb | e3_nb and {"1.1", "2.1", "3.1"} <= vote_nb
    assert "9.1" not in {g for t in FR.tied_genomes({"a": out}).values() for g in t}
    # and without the filter the contaminant is the whole selection
    plain = S.select_representatives(r)
    assert [s["genome_id"] for s in plain["selected"]] == ["9.1"]
    assert "domain_filter" not in plain and not any("domain_filter" in f for f in plain["flags"])


def test_a_query_whose_only_close_hit_was_the_contaminant_newly_abstains():
    r = rec(hit(1, "9.1", 0.99, 790), hit(2, "1.1", 0.80, 600), hit(3, "2.1", 0.80, 600))
    assert S.select_representatives(r)["n_selected"] == 1
    sel = S.select_representatives(filt().apply(r))
    assert sel["n_selected"] == 0 and sel["tier"] == "below"
    assert sel["best_identity"] == 0.80
    assert {"abstain_below_family", "domain_filter_dropped:1",
            "abstain_after_domain_filter"} <= set(sel["flags"])


def test_the_audit_flags():
    assert S.domain_filter_flags({"decision": "tie", "hits_dropped": 0}, []) == ["domain_filter_tie"]
    assert S.domain_filter_flags({"decision": "filtered", "hits_dropped": 2}, [1]) == \
        ["domain_filter_dropped:2"]
    assert S.domain_filter_flags({"decision": "sole_domain", "hits_dropped": 0}, []) == []


# =========================================================================== the domain map
def _dumps(tmp_path, tag="a"):
    d = tmp_path / f"dump_{tag}"
    d.mkdir()
    (d / "nodes.dmp").write_text(f"nodes {tag}\n")
    (d / "names.dmp").write_text(f"names {tag}\n")
    return str(d / "nodes.dmp"), str(d / "names.dmp")


def domain_map(path, table=TABLE, taxdump=None):
    data = {"_meta": {"taxdump": taxdump},
            "taxids": {str(k): list(v) for k, v in table.items() if k != 99}}
    data["taxids"]["99"] = [None, None]
    with open(path, "w") as fh:
        json.dump(data, fh)
    return str(path)


def test_the_map_answers_without_the_taxdump_and_round_trips(tmp_path):
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json")
    res = S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)
    res._taxdb = lambda: pytest.fail("the taxdump was loaded")
    assert res(9) == (ARC, 9) and res(1) == (BAC, 1) and res(99) == (None, None)
    assert res(None) == (None, None) and res.n_unknown_taxid == 2
    assert res.save() == p
    again = S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)
    assert again(10) == (ARC, 10)
    meta = json.load(open(p))["_meta"]
    assert meta["taxdump"]["nodes"]["path"] == n and meta["n_taxids"] == len(TABLE)
    st = again.stamp()
    assert st["taxdump_present"] and not st["taxdump_loaded"] and st["n_from_map"] == len(TABLE)


def test_a_map_of_another_taxdump_is_refused(tmp_path):
    n, m = _dumps(tmp_path, "a")
    p = domain_map(tmp_path / "map.json")
    S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None).save()     # stamped with dump a
    n2, m2 = _dumps(tmp_path, "b-other")                              # another size
    with pytest.raises(SystemExit, match="another NCBI taxdump"):
        S.TaxdumpDomains(nodes=n2, names=m2, cache=p, log=None)
    n3, m3 = _dumps(tmp_path, "c")                                    # same size, other mtime
    st = os.stat(n)
    os.utime(n3, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    os.utime(m3, ns=(os.stat(m).st_atime_ns, os.stat(m).st_mtime_ns))
    with pytest.raises(SystemExit, match="another NCBI taxdump"):
        S.TaxdumpDomains(nodes=n3, names=m3, cache=p, log=None)


def test_the_same_taxdump_through_a_symlink_is_accepted(tmp_path):
    # d100_pipeline.sh links the live tree's dumps into a worktree's root: same files, other path
    n, m = _dumps(tmp_path, "a")
    p = domain_map(tmp_path / "map.json")
    S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None).save()
    tree = tmp_path / "worktree"
    tree.mkdir()
    os.symlink(n, tree / "nodes.dmp")
    os.symlink(m, tree / "names.dmp")
    res = S.TaxdumpDomains(nodes=str(tree / "nodes.dmp"), names=str(tree / "names.dmp"),
                           cache=p, log=None)
    res._taxdb = lambda: pytest.fail("the taxdump was loaded")
    assert res(9) == (ARC, 9) and res.n_from_cache == len(TABLE)


def test_a_run_that_only_reads_the_map_leaves_the_file_alone(tmp_path):
    """save_if_changed (the builders' call): a map the run only read is not rewritten (bytes and
    mtime unchanged, so a shared map stays as it was); a newly resolved taxid, or a map without
    the stamp of this machine's dump, is written."""
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json")
    S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None).save()      # stamped, as a build leaves it
    before = (open(p, "rb").read(), os.stat(p).st_mtime_ns)
    res = S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)
    res._taxdb = lambda: pytest.fail("the taxdump was loaded")
    assert res(9) == (ARC, 9) and res(1) == (BAC, 1)
    assert res.save_if_changed() is None
    assert (open(p, "rb").read(), os.stat(p).st_mtime_ns) == before
    res._resolve = lambda t: [BAC, t]                                 # a taxid the map lacks
    assert res(12345) == (BAC, 12345) and res.save_if_changed() == p
    assert json.load(open(p))["taxids"]["12345"] == [BAC, 12345]
    q = domain_map(tmp_path / "unstamped.json")                       # no taxdump stamp yet
    assert S.TaxdumpDomains(nodes=n, names=m, cache=q, log=None).save_if_changed() == q
    assert json.load(open(q))["_meta"]["taxdump"]["nodes"]["path"] == n
    r = tmp_path / "new.json"                                         # no map file yet
    fresh = S.TaxdumpDomains(nodes=n, names=m, cache=str(r), log=None)
    fresh._resolve = lambda t: [ARC, t]
    fresh(7)
    assert fresh.save_if_changed() == str(r) and os.path.exists(r)


def test_an_unknown_taxid_is_resolved_once(tmp_path):
    n, m = _dumps(tmp_path)
    res = S.TaxdumpDomains(nodes=n, names=m, cache=None, log=None)
    seen = []
    res._resolve = lambda t: seen.append(t) or [BAC, t]
    assert res(5) == (BAC, 5) and res(5) == (BAC, 5) and seen == [5]
    assert res.n_resolved == 1


def test_a_taxdump_that_cannot_be_loaded_stops_the_run_and_saves_nothing(tmp_path):
    """A taxid the map lacks needs the dump; a dump that does not load is NOT read as 'unknown'
    (that would count the hit on neither side, drop nothing under a 'species' stamp, and save the
    wrong entry into the map for every later run)."""
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json")
    S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None).save()
    before = open(p).read()
    res = S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)

    def broken():
        raise FileNotFoundError("nodes.dmp")
    res._taxdb = broken
    dom = S.DomainFilter(res, log=None)
    with pytest.raises(SystemExit, match="cannot be loaded"):
        dom.filter_hits({"q": rec(hit(1, "77.1", 1.0), hit(2, "1.1", 0.99), hit(3, "2.1", 0.99))})
    assert open(p).read() == before and "77" not in res._map


def test_only_a_taxid_the_dump_lacks_is_unknown(tmp_path, monkeypatch):
    import taxopy
    from taxopy.exceptions import TaxidError
    n, m = _dumps(tmp_path)
    res = S.TaxdumpDomains(nodes=n, names=m, cache=None, log=None)
    res._taxdb = lambda: object()

    def taxon(taxid, db):
        raise TaxidError(f"{taxid} not in the dump")
    monkeypatch.setattr(taxopy, "Taxon", taxon)
    assert res(77) == (None, None) and res.n_unknown_taxid == 1


# =========================================================================== options
def ns(**kw):
    base = dict(domain_filter="none", domain_map=None, domain_taxdump=None, selection=None)
    return argparse.Namespace(**{**base, **kw})


def test_option_parsing_and_refusals(tmp_path):
    assert S.domain_filter_from_args(ns()) is None
    with pytest.raises(SystemExit, match="does nothing"):
        S.domain_filter_from_args(ns(domain_map="x.json"))
    with pytest.raises(SystemExit, match="--selection is a selection already made"):
        S.domain_filter_from_args(ns(domain_filter="species", selection="audit.json"))
    n, _m = _dumps(tmp_path)
    f = S.domain_filter_from_args(ns(domain_filter="species", domain_taxdump=os.path.dirname(n),
                                     domain_map=str(tmp_path / "new_map.json")), log=None)
    assert isinstance(f, S.DomainFilter) and f.resolver.nodes == n
    ap = argparse.ArgumentParser()
    BSG.add_selection_args(ap)
    a = ap.parse_args([])
    assert (a.domain_filter, a.domain_map, a.domain_taxdump) == ("none", None, None)
    assert S.DOMAIN_FILTER_DEFAULT == "none"


def test_modes_and_texts():
    assert S.domain_filter_mode(None) == S.domain_filter_mode({}) == "none"
    assert S.domain_filter_mode({"domain_filter": {"mode": "species"}}) == "species"
    assert S.domain_filter_text("none") == S.domain_filter_text(None) == ""
    assert "species-count domain filter" in S.domain_filter_text("species")


def test_a_mixed_audit_is_refused():
    audit = {"a": {"domain_filter": {}}, "b": {}}
    with pytest.raises(SystemExit, match="1 of its 2 records"):
        BSG.check_audit_domain_filter({"domain_filter": {"mode": "species"}}, audit)
    with pytest.raises(SystemExit):
        BSG.check_audit_domain_filter({}, audit)
    assert BSG.check_audit_domain_filter({}, {"b": {}}) == "none"
    assert BSG.check_audit_domain_filter({"domain_filter": {"mode": "species"}},
                                         {"a": {"domain_filter": {}}}) == "species"


def test_the_manifest_stamp_is_added_only_for_a_filtered_selection():
    assert BSG.domain_stamp({"x": 1}, None) == {"x": 1}
    assert BSG.domain_stamp({"x": 1}, {"mode": "species"}) == {"x": 1,
                                                               "domain_filter": {"mode": "species"}}


def test_the_out_dir_guard(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    assert BSG.domain_outdir_guard(str(out), "species") is None          # no manifest yet
    (out / "synthetic_genome_manifest.json").write_text(json.dumps({"_meta": {}}))
    assert BSG.domain_outdir_guard(str(out), "none") == "none"
    with pytest.raises(SystemExit, match="two different hit lists"):
        BSG.domain_outdir_guard(str(out), "species")
    (out / "synthetic_genome_manifest.json").write_text(
        json.dumps({"_meta": {"domain_filter": {"mode": "species"}}}))
    with pytest.raises(SystemExit):
        BSG.domain_outdir_guard(str(out), "none")


# =========================================================================== the builders
#: the world's genomes (1.1, 2.1, 3.1, 6.1; 4.1 empty) plus 9.1, an archaeal genome that is in
#: no cache: a build that tried to use it would have to fetch it, so the filtered runs below
#: prove it was never used
HITS = {
    # filtered: 9.1 (archaeal, perfect) against three bacterial species at 0.99
    "asv_x": rec(hit(1, "9.1", 1.0, 800), hit(2, "1.1", 0.99, 792), hit(3, "2.1", 0.99, 792),
                 hit(4, "3.1", 0.99, 792), hit(5, "6.1", 0.97, 776)),
    # one domain only
    "asv_y": rec(hit(1, "6.1", 0.99, 792), hit(2, "3.1", 0.97, 776)),
    # newly abstains: the contaminant was the only close hit
    "asv_ab": rec(hit(1, "9.1", 0.99, 792), hit(2, "1.1", 0.80, 640), hit(3, "2.1", 0.80, 640)),
}


def hits_world(tmp_path):
    w = TV.make_world(tmp_path)
    hp = w["tmp"] / "hits.json"
    hp.write_text(json.dumps(HITS))
    n, _m = _dumps(w["tmp"])
    w.update(hits=str(hp), dump_dir=os.path.dirname(n),
             map=domain_map(w["tmp"] / "domain_map.json"))
    return w


def run_hits(w, out, monkeypatch, *, parallel, extra=()):
    sel = out.parent / f"{out.name}_selection.json"
    argv = ["build.py", "--hits", w["hits"], "--out-dir", str(out), "--selection-out", str(sel),
            "--gene-cache", w["pgfam"], "--genome-cache-dir", w["cache"], "--pfunc", "kn",
            "--pfunc-pgfam-cache", w["pgfam"], "--pfunc-catalogue", w["catalogue"],
            "--pfunc-no-fetch", "--content", "union",
            "--domain-filter", "species", "--domain-map", w["map"],
            "--domain-taxdump", w["dump_dir"], *extra]
    argv += ["--procs", "2", "--io-workers", "2"] if parallel else ["--no-prefetch", "--workers", "2"]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    (BSGP.main if parallel else BSG.main)()
    return TV.jl(out / "synthetic_genome_manifest.json"), TV.jl(sel)


@pytest.mark.parametrize("parallel", [False, True])
def test_a_filtered_build_from_hits(tmp_path, monkeypatch, parallel):
    w = hits_world(tmp_path)
    man, audit = run_hits(w, w["tmp"] / "out", monkeypatch, parallel=parallel)
    am, mm = audit["_meta"], man["_meta"]
    assert am["domain_filter"]["mode"] == "species"
    assert mm["domain_filter"] == am["domain_filter"]
    c = am["domain_filter"]["counts"]
    assert (c["queries"], c["queries_filtered"], c["hits_dropped"]) == (3, 2, 2)
    assert c["decision_sole_domain"] == 1
    assert {s["genome_id"] for s in audit["asv_x"]["selected"]} == {"1.1", "2.1", "3.1"}
    assert audit["asv_x"]["domain_filter"]["dropped_hits"][0]["genome_id"] == "9.1"
    assert "9.1" not in json.dumps({a: r["decisions"] for a, r in audit.items() if a != "_meta"})
    assert man["asv_x"]["status"] == "built" and man["asv_y"]["status"] == "built"
    assert man["asv_ab"]["status"] == "abstain"
    assert "abstain_after_domain_filter" in man["asv_ab"]["flags"]
    assert not os.path.exists(os.path.join(w["cache"], "9.1.json"))     # never fetched
    prov = TV.jl(w["tmp"] / "out" / "provenance" / "asv_x.json")
    assert "9.1" not in json.dumps(prov)
    # the domain map was written back, stamped with the dump it was checked against
    assert json.load(open(w["map"]))["_meta"]["taxdump"]["nodes"]["path"].startswith(w["dump_dir"])


def test_serial_and_parallel_select_the_same(tmp_path, monkeypatch):
    w = hits_world(tmp_path)
    _m1, a1 = run_hits(w, w["tmp"] / "o1", monkeypatch, parallel=False)
    _m2, a2 = run_hits(w, w["tmp"] / "o2", monkeypatch, parallel=True)
    strip = lambda a: {k: v for k, v in a.items() if k != "_meta"}  # noqa: E731
    assert strip(a1) == strip(a2)
    assert a1["_meta"]["domain_filter"]["counts"] == a2["_meta"]["domain_filter"]["counts"]


@pytest.mark.parametrize("parallel", [False, True])
def test_a_build_from_a_filtered_audit_carries_its_stamp(tmp_path, monkeypatch, parallel):
    w = hits_world(tmp_path)
    _man, audit = run_hits(w, w["tmp"] / "first", monkeypatch, parallel=True)
    selp = w["tmp"] / "first_selection.json"
    out = w["tmp"] / "again"
    argv = ["build.py", "--selection", str(selp), "--out-dir", str(out),
            "--genome-cache-dir", w["cache"], "--pfunc", "kn", "--pfunc-pgfam-cache", w["pgfam"],
            "--pfunc-catalogue", w["catalogue"], "--pfunc-no-fetch", "--content", "union"]
    argv += ["--procs", "2", "--io-workers", "2"] if parallel else []
    monkeypatch.setattr(sys, "argv", argv)
    (BSGP.main if parallel else BSG.main)()
    man = TV.jl(out / "synthetic_genome_manifest.json")
    assert man["_meta"]["domain_filter"] == audit["_meta"]["domain_filter"]
    # the same audit with --domain-filter species is refused: it is a selection already made
    monkeypatch.setattr(sys, "argv", argv[:2] + [str(selp), "--out-dir", str(w["tmp"] / "x"),
                                                 *argv[4:], "--domain-filter", "species"])
    with pytest.raises(SystemExit):
        (BSGP.main if parallel else BSG.main)()


@pytest.mark.parametrize("parallel", [False, True])
def test_a_filtered_selection_is_refused_into_an_unfiltered_build(tmp_path, monkeypatch, parallel):
    w = hits_world(tmp_path)
    out = w["tmp"] / "plain"
    TV.run_cli(w, out, monkeypatch, parallel=parallel, pfunc="kn", content="union")
    with pytest.raises(SystemExit, match="two different hit lists"):
        run_hits(w, out, monkeypatch, parallel=parallel)


@pytest.mark.parametrize("parallel", [False, True])
def test_the_dry_run_lists_the_tied_genomes_of_the_filtered_hits(tmp_path, monkeypatch, parallel,
                                                                 capsys):
    """--content-function-dry-run on --hits with the filter: the role-keyed selection's tied
    genomes are those of the FILTERED hit lists (9.1 is not one of them)."""
    w = hits_world(tmp_path)
    listing = w["tmp"] / "missing.txt"
    argv = ["build.py", "--hits", w["hits"], "--out-dir", str(w["tmp"] / "dry"),
            "--gene-cache", w["pgfam"], "--genome-cache-dir", w["cache"], "--pfunc", "kn",
            "--pfunc-pgfam-cache", w["pgfam"], "--pfunc-catalogue", w["catalogue"],
            "--pfunc-no-fetch", "--content", "vote", "--content-key", "role",
            "--selection-key", "role", "--content-function-dir", w["records"],
            "--content-function-index", w["index"], "--content-function-dry-run", str(listing),
            "--domain-filter", "species", "--domain-map", w["map"],
            "--domain-taxdump", w["dump_dir"]]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    if parallel:
        rc = BSGP.main()
    else:
        with pytest.raises(SystemExit) as e:
            BSG.main()
        rc = e.value.code
    missing = listing.read_text().split()
    assert "9.1" not in missing
    assert "[domain] 3 queries: 2 lose 2 hits" in capsys.readouterr().out
    assert rc in (0, 1)


def test_without_the_option_nothing_is_added(tmp_path, monkeypatch):
    """The default (--domain-filter none): neither the audit nor the manifest has a key of it."""
    w = hits_world(tmp_path)
    hp = w["tmp"] / "hits_plain.json"
    hp.write_text(json.dumps({a: r for a, r in HITS.items() if a == "asv_y"}))
    sel = w["tmp"] / "plain_selection.json"
    argv = ["build.py", "--hits", str(hp), "--out-dir", str(w["tmp"] / "plain"),
            "--selection-out", str(sel), "--gene-cache", w["pgfam"],
            "--genome-cache-dir", w["cache"], "--pfunc", "kn", "--pfunc-pgfam-cache", w["pgfam"],
            "--pfunc-catalogue", w["catalogue"], "--pfunc-no-fetch", "--content", "union",
            "--procs", "2", "--io-workers", "2"]
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.chdir(w["tmp"])
    BSGP.main()
    audit = TV.jl(sel)
    man = TV.jl(w["tmp"] / "plain" / "synthetic_genome_manifest.json")
    assert "domain_filter" not in audit["_meta"] and "domain_filter" not in man["_meta"]
    assert "domain_filter" not in audit["asv_y"]
    assert not any("domain_filter" in f for f in audit["asv_y"]["flags"])


# =========================================================================== provenance, upload
def test_the_provenance_writer_describes_the_filter(tmp_path, monkeypatch):
    W = worktree_module("write_mapping_provenance")
    w = hits_world(tmp_path)
    out = w["tmp"] / "out"
    run_hits(w, out, monkeypatch, parallel=True)
    fasta = w["tmp"] / "asv.fasta"
    fasta.write_text("".join(f">{a}\nACGT\n" for a in HITS))
    monkeypatch.setattr(sys, "argv", [
        "w.py", "--hits", w["hits"], "--selection", str(w["tmp"] / "out_selection.json"),
        "--genome-dir", str(out), "--asv-fasta", str(fasta), "--gene-cache", w["pgfam"],
        "--genome-cache-dir", w["cache"], "--record-depth", "100",
        "--alignment-script", "align_hits.py"])
    W.main()
    prov = TV.jl(out / "mapping_provenance.json")
    st3 = prov["stages"]["3_selection"]
    assert "species-count domain filter" in st3["method"]
    assert st3["domain_filter"]["mode"] == "species"
    assert "abstain_after_domain_filter" in st3["abstain_rules"]
    rows = {r["asv"]: r for r in csv.DictReader(open(out / "asv_mapping_summary.csv"))}
    assert rows["asv_x"]["dropped_genome_ids"] == "9.1" and rows["asv_x"]["domain"] == BAC
    assert rows["asv_y"]["domain_filter_decision"] == "sole_domain"
    md = (out / "abstained_asvs.md").read_text()
    assert "domain filter" in md and "dropped 1 of its 3 hits, those of Archaea" in md


def test_the_parallel_builder_covers_the_filtered_candidates_in_the_pgfam_cache(tmp_path,
                                                                                monkeypatch):
    """With the PGFam key the parallel builder reads a cache warmed on the UNFILTERED hits; the
    filter can make other genomes tie, so it fills the cache for the filtered candidates first,
    as the serial builder does."""
    import prefetch_gene_families as PF
    seen = []
    real = PF.populate_cache
    monkeypatch.setattr(PF, "populate_cache",
                        lambda hits, cache, **kw: seen.append(hits) or real(hits, cache, **kw))
    w = hits_world(tmp_path)
    run_hits(w, w["tmp"] / "out", monkeypatch, parallel=True)
    assert len(seen) == 1
    assert [h["genome_id"] for h in seen[0]["asv_x"]["top20"]] == ["1.1", "2.1", "3.1", "6.1"]


def test_the_abstention_text_of_a_filtered_record_names_the_kept_hits():
    W = worktree_module("write_mapping_provenance")
    r = filt().apply(rec(hit(1, "9.1", 0.873), hit(2, "1.1", 0.8564), hit(3, "2.1", 0.85),
                         hit(4, "3.1", 0.85)))
    sel = S.select_representatives(r)
    assert sel["n_selected"] == 0 and "abstain_below_family" in sel["flags"]
    _cat, why, _st, top = W._explain("q", sel, S.DEFAULT_KNOBS)
    assert "among the hits the domain filter kept is 85.64%" in why
    assert "Before the filter its best hit was at 87.30%" in why and top["genome_id"] == "1.1"
    plain = S.select_representatives(rec(hit(1, "1.1", 0.8564), hit(2, "2.1", 0.85)))
    assert "domain filter" not in W._explain("q", plain, S.DEFAULT_KNOBS)[1]


def test_the_upload_texts_name_the_filter_only_for_a_filtered_selection():
    U = worktree_module("upload_kbase_genomes")
    d = filt().apply(rec(hit(1, "9.1", 1.0), hit(2, "1.1", 0.99), hit(3, "2.1", 0.99)))
    sel_f = S.select_representatives(d)
    sel_p = S.select_representatives(rec(hit(1, "1.1", 0.99)))
    kw = dict(commit="abc123def456", rel_ab=0.01)
    mf = U.ws_meta("a", sel_f, {}, **kw)
    mp = U.ws_meta("a", sel_p, {}, **kw)
    assert mf["selection"].endswith("+ species-count domain filter") and "domain_filter" in mf
    assert "domain filter" not in mp["selection"] and "domain_filter" not in mp
    prov = {"stages": {}, "pipeline": {"git": {}}}
    pf = U.ws_provenance("a", sel_f, prov, "abc", "h.json", "s.json", "/g")
    pp = U.ws_provenance("a", sel_p, prov, "abc", "h.json", "s.json", "/g")
    assert "--domain-filter species" in pf[0]["method"]
    assert pf[0]["method_params"][0]["domain_filter"]["dropped_genome_ids"] == ["9.1"]
    assert "domain" not in pp[0]["method"] and "domain_filter" not in pp[0]["method_params"][0]
    base = {"n_asvs": 3, "abstain": 1, "gene_data": "bvbrc"}
    assert "domain filter" in U.genomeset_description({**base, "domain_filter": {"mode": "species"}},
                                                      2, "abc", "/g")
    assert "domain filter" not in U.genomeset_description(base, 2, "abc", "/g")
