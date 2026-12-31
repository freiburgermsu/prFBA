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

The merged.dmp fix (2026-12-28): a taxid NCBI retired resolves as its current id (one domain, one
species with it), a domain map made before the fix (its stamp lacks ncbi_taxdump's marker) is
refused with or without the dumps on this machine, a map with no stamp at all loses its entries
for retired taxids where the dump is (so the current stamp save() writes launders nothing), the
map's stamp covers all three dump files (and counts the dropped entries only when there are
any), dump files given explicitly and a PRGR_TAXDUMP_DIR without the dump are never 'absent'
(only the default lookup with PRGR_TAXDUMP_DIR unset is), --domain-taxdump needs merged.dmp and
is accepted only with the filter, a default dump without merged.dmp or a wrong PRGR_TAXDUMP_DIR
refuses a --domain-map with 'Nothing was written.', select_references.py --hits repairs the
empty lineages of retired-taxid hits before the filter and the selection and stamps
_meta.lineage_repair, and the union's species-dedup fallback maps retired ids (a wrong
PRGR_TAXDUMP_DIR is an error there too).

The real NCBI taxdump is never loaded: every resolver here is a fixed table, a domain map that
answers every taxid, a test double, or the tiny real-format dump tests/fixtures/taxdump_mini
(taxopy loads it in milliseconds; its README lists the retired ids). PRGR_TAXDUMP_DIR points at
that dump in every test, so nothing reads the live tree's dumps; a test of 'no dump on this
machine' unsets it and points ncbi_taxdump's ROOT and LIVE_TREE at an empty directory
(no_dump_anywhere). The network is never touched.
Run:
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
import ncbi_taxdump as NT  # noqa: E402
import select_references as S  # noqa: E402
import test_consensus_vote_strings as TV  # noqa: E402  (the shared world fixtures)

#: the tiny real-format NCBI dump (tests/fixtures/taxdump_mini/README.md): retired 900001 -> 562
#: (species), 900002 -> 83333 (a strain of 562), 900003 -> 561 (genus), 900004 -> 2173 (archaeon);
#: 900099 is a deleted taxon (in neither file)
MINI = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "taxdump_mini")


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

for _m in (BSG, BSGP, CV, P, FR, S, NT):             # this tree's modules, not the live tree's
    assert os.path.dirname(os.path.abspath(_m.__file__)) == ROOT, _m.__file__


@pytest.fixture(autouse=True)
def _mini_taxdump(monkeypatch):
    """Every test reads the tiny dump, never the live tree's (an explicit --domain-taxdump or
    nodes/names still wins), and starts with select_references' merged map of the species-dedup
    fallback unloaded (restored afterwards, so nothing leaks into other test modules).
    tests/conftest.py does the same for sys.modules['select_references']; this pins THIS
    module's S, which is that module only while no other test module has replaced it."""
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    monkeypatch.setattr(S, "_DEDUP_MERGED", None)


def no_dump_anywhere(tmp_path, monkeypatch):
    """'No dump on this machine' as the default lookup finds it: PRGR_TAXDUMP_DIR unset (a set one
    is explicit, and a directory without the dump is an error, not an absent dump) and this
    tree's root and the live checkout (ncbi_taxdump.ROOT, LIVE_TREE) pointed at an empty
    directory. Returns that directory."""
    assert sys.modules["ncbi_taxdump"] is NT                   # the module S imports lazily
    empty = tmp_path / "no_dumps"
    empty.mkdir(exist_ok=True)
    monkeypatch.delenv("PRGR_TAXDUMP_DIR", raising=False)
    monkeypatch.setattr(NT, "ROOT", str(empty))
    monkeypatch.setattr(NT, "LIVE_TREE", str(empty))
    with pytest.raises(NT.TaxdumpNotFound):                    # the dumps really are absent
        NT.taxdump_paths()
    return empty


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
def _dumps(tmp_path, tag="a", merged=True):
    """A dump trio of dummy files (tagged, so two dumps differ in size or mtime); `merged=False`
    leaves merged.dmp out. The merged.dmp line has no tab, so ncbi_taxdump.load_merged reads it
    as a dump without retired ids."""
    d = tmp_path / f"dump_{tag}"
    d.mkdir()
    (d / "nodes.dmp").write_text(f"nodes {tag}\n")
    (d / "names.dmp").write_text(f"names {tag}\n")
    if merged:
        (d / "merged.dmp").write_text(f"merged {tag}\n")
    return str(d / "nodes.dmp"), str(d / "names.dmp")


_TRIO = object()


def domain_map(path, nodes, table=TABLE, taxdump=_TRIO):
    """A domain map answering every taxid of `table`, stamped as save() stamps one: the full
    current stamp (the three files and the marker of the merged.dmp fix) of the dump trio of
    `nodes` (merged.dmp beside it). taxdump=None writes a map with no stamp (hand-built), any
    other value that stamp."""
    if taxdump is _TRIO:
        taxdump = NT.taxdump_stamp(NT.paths_with_merged(nodes, os.path.join(
            os.path.dirname(nodes), "names.dmp")))
    data = {"_meta": {"taxdump": taxdump},
            "taxids": {str(k): list(v) for k, v in table.items() if k != 99}}
    data["taxids"]["99"] = [None, None]
    with open(path, "w") as fh:
        json.dump(data, fh)
    return str(path)


def test_the_map_answers_without_the_taxdump_and_round_trips(tmp_path):
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json", n)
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
    p = domain_map(tmp_path / "map.json", n)
    S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None).save()     # stamped with dump a
    n2, m2 = _dumps(tmp_path, "b-other")                              # another size
    with pytest.raises(SystemExit, match="another NCBI taxdump"):
        S.TaxdumpDomains(nodes=n2, names=m2, cache=p, log=None)
    n3, m3 = _dumps(tmp_path, "c")                                    # same size, other mtime
    # dump c's names.dmp and merged.dmp get dump a's mtimes (the sizes already match), so ONLY
    # nodes.dmp's mtime differs and the refusal can come from nothing else
    g, g3 = (os.path.join(os.path.dirname(x), "merged.dmp") for x in (n, n3))
    for mine, theirs in ((m3, m), (g3, g)):
        os.utime(mine, ns=(os.stat(theirs).st_atime_ns, os.stat(theirs).st_mtime_ns))
    st = os.stat(n)
    os.utime(n3, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    a, c = (NT.taxdump_stamp(NT.paths_with_merged(x, y)) for x, y in ((n, m), (n3, m3)))
    assert [NT.same_dump({k: a[k]}, {k: c[k]}) for k in ("nodes", "names", "merged")] == \
        [False, True, True]
    with pytest.raises(SystemExit, match="another NCBI taxdump"):
        S.TaxdumpDomains(nodes=n3, names=m3, cache=p, log=None)
    os.utime(n3, ns=(st.st_atime_ns, st.st_mtime_ns))                # the control: now accepted
    assert S.TaxdumpDomains(nodes=n3, names=m3, cache=p, log=None).n_from_cache == len(TABLE)


@pytest.mark.parametrize("link_merged", [True, False])
def test_the_same_taxdump_through_a_symlink_is_accepted(tmp_path, link_merged):
    # d100_pipeline.sh links the live tree's dumps into a worktree's root: same files, other path.
    # It links nodes.dmp and names.dmp; merged.dmp is then the one beside the linked file's real
    # path (link_merged False), or a link too (True)
    n, m = _dumps(tmp_path, "a")
    p = domain_map(tmp_path / "map.json", n)
    S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None).save()
    tree = tmp_path / "worktree"
    tree.mkdir()
    os.symlink(n, tree / "nodes.dmp")
    os.symlink(m, tree / "names.dmp")
    if link_merged:
        os.symlink(os.path.join(os.path.dirname(n), "merged.dmp"), tree / "merged.dmp")
    res = S.TaxdumpDomains(nodes=str(tree / "nodes.dmp"), names=str(tree / "names.dmp"),
                           cache=p, log=None)
    res._taxdb = lambda: pytest.fail("the taxdump was loaded")
    assert res(9) == (ARC, 9) and res.n_from_cache == len(TABLE)
    assert os.path.realpath(res.merged) == os.path.realpath(
        os.path.join(os.path.dirname(n), "merged.dmp"))


def test_a_run_that_only_reads_the_map_leaves_the_file_alone(tmp_path):
    """save_if_changed (the builders' call): a map the run only read is not rewritten (bytes and
    mtime unchanged, so a shared map stays as it was); a newly resolved taxid, or a map without
    the stamp of this machine's dump, is written."""
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json", n)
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
    q = domain_map(tmp_path / "unstamped.json", n, taxdump=None)      # no taxdump stamp yet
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
    p = domain_map(tmp_path / "map.json", n)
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


# =========================================================================== retired taxids
#: the two stamps a map made before the merged.dmp fix can carry: what save() wrote until then
#: (merged None) and the 12-25 trial's (merged named, no taxid_rule marker)
LEGACY_STAMPS = {
    "merged_none": lambda n, m, g: {"nodes": NT.file_stamp(n), "names": NT.file_stamp(m),
                                    "merged": None},
    "no_marker": lambda n, m, g: {"nodes": NT.file_stamp(n), "names": NT.file_stamp(m),
                                  "merged": NT.file_stamp(g)},
}


#: the consequence each legacy stamp's refusal names, and the one it must not claim
LEGACY_CLAUSES = {"merged_none": ("is [None, None] in it", "species of its own"),
                  "no_marker": ("species of its own", "[None, None]")}


@pytest.mark.parametrize("dumps_here", [True, False])
@pytest.mark.parametrize("legacy", sorted(LEGACY_STAMPS))
def test_a_map_built_before_the_merged_fix_is_refused(tmp_path, monkeypatch, legacy, dumps_here):
    """Without merged.dmp its retired taxids are [None, None]; with merged.dmp read but the ids
    not mapped its retired species-rank taxids are species of their own. Either way it is
    refused, whether or not the dumps are on this machine, and the refusal names the
    consequence of its own case only."""
    n, m = _dumps(tmp_path)
    g = os.path.join(os.path.dirname(n), "merged.dmp")
    p = domain_map(tmp_path / "map.json", n, taxdump=LEGACY_STAMPS[legacy](n, m, g))
    before = open(p).read()
    if dumps_here:
        with pytest.raises(SystemExit, match="built before the NCBI merged.dmp fix") as ei:
            S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)
    else:
        no_dump_anywhere(tmp_path, monkeypatch)
        with pytest.raises(SystemExit, match="built before the NCBI merged.dmp fix") as ei:
            S.TaxdumpDomains(cache=p, log=None)
    said, not_said = LEGACY_CLAUSES[legacy]
    msg = str(ei.value.code)
    assert said in msg and not_said not in msg and msg.endswith("Nothing was written.")
    assert open(p).read() == before


def test_a_map_without_any_stamp_is_still_accepted(tmp_path):
    """Hand-built maps (no _meta.taxdump, or no _meta at all) are used. The dummy dump here has
    no retired taxid, so no entry is dropped (the next tests drop the retired ones)."""
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json", n, taxdump=None)
    res = S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)
    res._taxdb = lambda: pytest.fail("the taxdump was loaded")
    assert res(9) == (ARC, 9) and res.n_from_cache == len(TABLE)
    assert res.n_dropped_retired == 0
    data = json.load(open(p))
    del data["_meta"]
    q = tmp_path / "map_no_meta.json"
    q.write_text(json.dumps(data))
    assert S.TaxdumpDomains(nodes=n, names=m, cache=str(q), log=None)(1) == (BAC, 1)


def test_a_current_map_is_used_where_the_dumps_are_absent(tmp_path, monkeypatch):
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json", n)
    no_dump_anywhere(tmp_path, monkeypatch)
    res = S.TaxdumpDomains(cache=p, log=None)
    assert res(9) == (ARC, 9)
    st = res.stamp()
    assert st["taxdump_present"] is False and st["taxdump"] == json.load(open(p))["_meta"]["taxdump"]
    assert st["taxid_rule"] == NT.TAXID_RULE                  # the map carries the marker
    assert "n_dropped_retired" not in st


def test_a_wrong_prgr_taxdump_dir_is_an_error_not_absent(tmp_path, monkeypatch):
    """PRGR_TAXDUMP_DIR set to a directory without the dump is explicit (ncbi_taxdump.taxdump_paths:
    its files are used or the call fails), so it is a misconfiguration, as in the species-dedup
    fallback: TaxdumpNotFound, never 'no dump on this machine'. A current map is not used
    unchecked, a stamp-less map's stale [None, None] entries of retired ids are not used, and
    without a map stamp() and save() raise instead of recording taxdump_present false (save()
    writes nothing)."""
    n, _m = _dumps(tmp_path)
    current = domain_map(tmp_path / "map.json", n)
    stamp_less = _unstamped_mini_map(tmp_path / "stamp_less.json")
    before = {p: open(p).read() for p in (current, stamp_less)}
    typo = tmp_path / "typo"
    typo.mkdir()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(typo))
    for p in (current, stamp_less):
        with pytest.raises(NT.TaxdumpNotFound, match="PRGR_TAXDUMP_DIR"):
            S.TaxdumpDomains(cache=p, log=None)
        assert open(p).read() == before[p]
    new = tmp_path / "new_map.json"
    res = S.TaxdumpDomains(cache=str(new), log=None)
    for call in (res.stamp, res.save):
        with pytest.raises(NT.TaxdumpNotFound, match="PRGR_TAXDUMP_DIR"):
            call()
    assert res.taxdump_present is None and not new.exists()
    # the control: the same calls with PRGR_TAXDUMP_DIR unset and no dump anywhere are 'absent'
    no_dump_anywhere(tmp_path, monkeypatch)
    assert S.TaxdumpDomains(cache=current, log=None).stamp()["taxdump_present"] is False
    assert S.TaxdumpDomains(cache=str(new), log=None).stamp()["taxdump_present"] is False


def _unstamped_mini_map(path):
    """A hand-built map (no stamp) in the tiny dump's world, as one made before the merged.dmp fix
    would hold it: the retired 900001 and 900004 are [None, None], the retired genus 900003 is
    a species of its own; 562 and 2173 (current ids) are right."""
    data = {"_meta": {"taxdump": None},
            "taxids": {"562": [BAC, 562], "2173": [ARC, 2173], "900001": [None, None],
                       "900003": [BAC, "taxid:900003"], "900004": [None, None]}}
    path.write_text(json.dumps(data))
    return str(path)


def test_a_map_without_a_stamp_is_not_laundered_by_the_current_stamp(tmp_path):
    """Where the dump is on this machine, the entries of retired taxids of a stamp-less map are
    dropped on load (and the count logged), resolved again from the dump with merged.dmp, and
    the map save() writes under the current stamp holds no stale entry."""
    p = _unstamped_mini_map(tmp_path / "map.json")
    said = []
    res = S.TaxdumpDomains(cache=p, log=said.append)              # PRGR_TAXDUMP_DIR = the tiny dump
    assert res.n_dropped_retired == 3 and res.n_from_cache == 2
    assert sorted(res._map) == ["2173", "562"]
    assert any("no taxdump stamp: 3 entries" in x for x in said)
    assert res(900001) == (BAC, 562) and res(900004) == (ARC, 2173)   # resolved, not from the map
    assert res(562) == (BAC, 562) and res.n_resolved == 2 and res.n_unknown_taxid == 0
    st = res.stamp()
    assert st["taxid_rule"] == NT.TAXID_RULE and NT.stamp_is_current_rule(st["taxdump"])
    assert st["n_dropped_retired"] == 3                            # the audit keeps the drop
    assert list(st)[-3:] == ["n_from_map", "n_dropped_retired", "n_resolved_now"]
    res.save()
    saved = json.load(open(p))
    assert NT.stamp_is_current_rule(saved["_meta"]["taxdump"])
    assert saved["taxids"] == {"562": [BAC, 562], "900001": [BAC, 562], "2173": [ARC, 2173],
                               "900004": [ARC, 2173]}           # 900003 was not asked: gone
    again = S.TaxdumpDomains(cache=p, log=None)                    # now a current map
    again._taxdb = lambda: pytest.fail("the taxdump was loaded")
    assert again(900001) == (BAC, 562) and again.n_dropped_retired == 0
    assert "n_dropped_retired" not in again.stamp()


def test_a_map_without_a_stamp_keeps_no_stamp_where_no_dump_is(tmp_path, monkeypatch):
    """Where no dump is, a stamp-less map is used as it is (nothing can tell which ids are
    retired), the audit stamp has no taxid_rule, and save() writes no stamp, even when a dump
    is found later in the same process."""
    p = _unstamped_mini_map(tmp_path / "map.json")
    no_dump_anywhere(tmp_path, monkeypatch)
    res = S.TaxdumpDomains(cache=p, log=None)
    assert res.n_dropped_retired == 0 and res.n_from_cache == 5
    assert res(900001) == (None, None)
    st = res.stamp()
    assert "taxid_rule" not in st and st["taxdump"] is None and st["taxdump_present"] is False
    assert "n_dropped_retired" not in st
    res.save()
    assert json.load(open(p))["_meta"]["taxdump"] is None
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)                 # the dump appears: still unchecked
    res.save()
    assert json.load(open(p))["_meta"]["taxdump"] is None and "taxid_rule" not in res.stamp()


def test_a_map_of_another_merged_dmp_is_refused(tmp_path):
    """The same nodes.dmp and names.dmp with another merged.dmp are another taxonomy."""
    n, m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json", n)
    S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)      # accepted as written
    with open(os.path.join(os.path.dirname(n), "merged.dmp"), "a") as fh:
        fh.write("another merged.dmp\n")
    with pytest.raises(SystemExit, match="another NCBI taxdump"):
        S.TaxdumpDomains(nodes=n, names=m, cache=p, log=None)


def test_a_dump_without_merged_dmp_is_an_error_not_absent(tmp_path):
    n, m = _dumps(tmp_path, merged=False)
    res = S.TaxdumpDomains(nodes=n, names=m, log=None)
    with pytest.raises(NT.MergedDmpMissing):
        res.stamp()
    assert res.taxdump_present is None                         # never recorded as 'absent'
    n2, m2 = _dumps(tmp_path, "b")
    p = domain_map(tmp_path / "map.json", n2)
    os.remove(os.path.join(os.path.dirname(n2), "merged.dmp"))
    with pytest.raises(NT.MergedDmpMissing):
        S.TaxdumpDomains(nodes=n2, names=m2, cache=p, log=None)


def test_nodes_and_names_are_given_together_and_merged_only_with_both(tmp_path):
    """nodes and names together (ncbi_taxdump.load_taxdb's rule), merged only with both
    (TaxdumpDomains' own rule: load_taxdb pairs a lone merged= with the default dump's nodes and
    names): a lone half of a dump, or a lone merged.dmp, is never completed from the default
    dump (the given file would be dropped, or paired with another dump, without a word)."""
    n, m = _dumps(tmp_path)
    g = os.path.join(os.path.dirname(n), "merged.dmp")
    for kw in (dict(nodes=n), dict(names=m), dict(merged=g), dict(nodes=n, merged=g),
               dict(names=m, merged=g)):
        with pytest.raises(ValueError, match="give nodes and names together"):
            S.TaxdumpDomains(log=None, **kw)
    res = S.TaxdumpDomains(nodes=n, names=m, merged=g, log=None)
    assert res._paths() == (n, m, g)
    res.names = None                                   # _paths() checks the same rule itself
    with pytest.raises(ValueError, match="give nodes and names together"):
        res._paths()


@pytest.mark.parametrize("where", ["variable set", "no dump anywhere"])
def test_dump_files_given_that_do_not_exist_are_an_error_not_absent(tmp_path, monkeypatch, where):
    """Explicit nodes/names that do not exist raise TaxdumpNotFound naming the missing file
    (not MergedDmpMissing claiming the directory holds them), and are never recorded as 'no
    dump on this machine'; a given merged.dmp that does not exist is MergedDmpMissing. Also with
    PRGR_TAXDUMP_DIR unset and no dump anywhere (the production default with --domain-taxdump),
    where only the paths having been given decides the error."""
    if where == "no dump anywhere":
        no_dump_anywhere(tmp_path, monkeypatch)
    n, m = _dumps(tmp_path)
    gone = str(tmp_path / "gone" / "nodes.dmp")
    res = S.TaxdumpDomains(nodes=gone, names=m, log=None)
    with pytest.raises(NT.TaxdumpNotFound, match="gone/nodes.dmp") as ei:
        res.stamp()
    assert m not in str(ei.value) and not isinstance(ei.value, NT.MergedDmpMissing)
    assert res.taxdump_present is None                         # never recorded as 'absent'
    p = domain_map(tmp_path / "map.json", n)                   # a current map, checked on load
    with pytest.raises(NT.TaxdumpNotFound, match="gone/nodes.dmp"):
        S.TaxdumpDomains(nodes=gone, names=m, cache=p, log=None)
    with pytest.raises(NT.MergedDmpMissing, match="merged.dmp given"):
        S.TaxdumpDomains(nodes=n, names=m, merged=str(tmp_path / "gone" / "merged.dmp"),
                         log=None).stamp()


class _FakeTaxon:
    """taxopy.Taxon over a fixed table, with the calls recorded: 5 is a species, 6 a genus (no
    species rank); any other id (a retired one that was NOT mapped first) is not in the dump."""
    calls = []
    TAXA = {5: ({"domain": BAC, "species": "Sp five"}, {"species": 5}, [5, 2]),
            6: ({"domain": BAC, "genus": "Gen six"}, {"genus": 6}, [6, 2])}

    def __init__(self, taxid, db):
        from taxopy.exceptions import TaxidError
        _FakeTaxon.calls.append(taxid)
        if taxid not in self.TAXA:
            raise TaxidError(f"{taxid} not in the dump")
        self.rank_name_dictionary, self.rank_taxid_dictionary, self.taxid_lineage = \
            self.TAXA[taxid]


def test_a_retired_taxid_resolves_as_its_current_id(tmp_path, monkeypatch):
    """A db whose merged map retires 77 -> 5 and 88 -> 6: the old id has the current id's domain
    and species key (the species-less fallback key is the CURRENT id), the dump is asked for the
    current id, and the map keeps the ids asked for as keys."""
    import taxopy
    n, m = _dumps(tmp_path)
    res = S.TaxdumpDomains(nodes=n, names=m, cache=None, log=None)

    class DB:
        oldtaxid2newtaxid = {77: 5, 88: 6}
    res._taxdb = lambda: DB()
    _FakeTaxon.calls = []
    monkeypatch.setattr(taxopy, "Taxon", _FakeTaxon)
    assert res(77) == res(5) == (BAC, 5)
    assert res(88) == res(6) == (BAC, "taxid:6")
    assert _FakeTaxon.calls == [5, 5, 6, 6]
    assert res._map == {"77": [BAC, 5], "5": [BAC, 5], "88": [BAC, "taxid:6"],
                        "6": [BAC, "taxid:6"]}
    assert res.n_unknown_taxid == 0
    f = S.DomainFilter(res, log=None)
    d = f.apply(rec(hit(1, "77.1", 0.99), hit(2, "5.1", 0.99), hit(3, "88.1", 0.98)))
    assert d["domain_filter"]["species_bacteria"] == 2         # {5, 'taxid:6'}


def test_the_mini_taxdump_resolves_retired_ids_through_merged_dmp(tmp_path):
    """Real taxopy on the tiny dump: retired archaeal 900004 is Archaea with species key 2173,
    retired 900001 and 562 (and the retired strain 900002) are ONE species; the deleted 900099
    stays unknown."""
    res = S.TaxdumpDomains(nodes=os.path.join(MINI, "nodes.dmp"),
                           names=os.path.join(MINI, "names.dmp"),
                           cache=str(tmp_path / "map.json"), log=None)
    assert res.merged is None                                  # found when the dump is used
    assert res(900004) == res(2173) == (ARC, 2173)
    assert res.merged == os.path.join(MINI, "merged.dmp")      # the one beside nodes.dmp
    assert res(900001) == res(562) == res(900002) == res(83333) == (BAC, 562)
    assert res(900003) == res(561) == (BAC, "taxid:561")
    assert res(900099) == (None, None) and res.n_unknown_taxid == 1
    st = res.stamp()
    assert st["taxid_rule"] == NT.TAXID_RULE and NT.stamp_is_current_rule(st["taxdump"])
    # the keys of every stamp that dropped no stale entry (n_dropped_retired only when nonzero)
    assert list(st) == ["source", "taxid_rule", "taxdump", "taxdump_present", "taxdump_loaded",
                        "map_file", "n_taxids", "n_from_map", "n_resolved_now"]
    assert st["taxdump"]["merged"]["path"] == os.path.join(MINI, "merged.dmp")
    assert "merged.dmp" in st["source"] and "no merged.dmp" not in st["source"]
    # one query: two bacterial genomes of 562 (one under the retired id) and their two strains
    # (one retired) are one species against the retired archaeon: 1 vs 1, a tie, nothing
    # unknown. Without merged.dmp 900001/900002/900004 were unknown (Bacteria alone: sole
    # domain); with merged.dmp but unmapped ids 900001 was a second species (2 vs 1: the
    # archaeon dropped)
    f = S.DomainFilter(res, log=None)
    d = f.apply(rec(hit(1, "900001.5", 0.99), hit(2, "562.1", 0.99), hit(3, "83333.2", 0.99),
                    hit(4, "900002.1", 0.98), hit(5, "900004.3", 0.98)))["domain_filter"]
    assert (d["species_bacteria"], d["species_archaea"], d["hits_unknown_taxid"]) == (1, 1, 0)
    assert d["decision"] == "tie" and d["hits_dropped"] == 0
    # the map round-trips with its current stamp, and is answered without the taxdump
    res.save()
    again = S.TaxdumpDomains(nodes=os.path.join(MINI, "nodes.dmp"),
                             names=os.path.join(MINI, "names.dmp"),
                             cache=str(tmp_path / "map.json"), log=None)
    again._taxdb = lambda: pytest.fail("the taxdump was loaded")
    assert again(900004) == (ARC, 2173) and again(900001) == (BAC, 562)


# =========================================================================== options
def ns(**kw):
    base = dict(domain_filter="none", domain_map=None, domain_taxdump=None, selection=None)
    return argparse.Namespace(**{**base, **kw})


def test_option_parsing_and_refusals(tmp_path):
    assert S.domain_filter_from_args(ns()) is None
    with pytest.raises(SystemExit, match="does nothing"):
        S.domain_filter_from_args(ns(domain_map="x.json"))
    # --domain-taxdump without the filter: refused in the help's words (with the filter the
    # lineage repair reads DIR too; without it, PRGR_TAXDUMP_DIR steers the repair)
    with pytest.raises(SystemExit) as ei:
        S.domain_filter_from_args(ns(domain_taxdump=MINI))
    msg = str(ei.value.code)
    assert msg.startswith("[domain] --domain-taxdump is accepted only with --domain-filter species")
    assert "the hit lineage repair then reads the same dump" in msg and "PRGR_TAXDUMP_DIR" in msg
    assert "does nothing" not in msg and msg.endswith("Nothing was written.")
    with pytest.raises(SystemExit, match="--selection is a selection already made"):
        S.domain_filter_from_args(ns(domain_filter="species", selection="audit.json"))
    n, _m = _dumps(tmp_path)
    f = S.domain_filter_from_args(ns(domain_filter="species", domain_taxdump=os.path.dirname(n),
                                     domain_map=str(tmp_path / "new_map.json")), log=None)
    assert isinstance(f, S.DomainFilter) and f.resolver.nodes == n
    assert f.resolver.merged == os.path.join(os.path.dirname(n), "merged.dmp")
    hp = argparse.ArgumentParser()
    S.add_domain_filter_args(hp)
    help_text = " ".join(hp.format_help().split())
    assert "directory holding nodes.dmp, names.dmp and merged.dmp" in help_text
    assert "both builders (--hits) read this directory for the hit lineage repair" in help_text
    ap = argparse.ArgumentParser()
    BSG.add_selection_args(ap)
    a = ap.parse_args([])
    assert (a.domain_filter, a.domain_map, a.domain_taxdump) == ("none", None, None)
    assert S.DOMAIN_FILTER_DEFAULT == "none"


def test_a_domain_taxdump_without_merged_dmp_is_refused(tmp_path):
    """--domain-taxdump DIR needs DIR's merged.dmp (or one beside the real path of its nodes.dmp):
    refused at option time, before any map is read or written."""
    n, _m = _dumps(tmp_path, merged=False)
    mp = tmp_path / "new_map.json"
    with pytest.raises(SystemExit, match="no merged.dmp"):
        S.domain_filter_from_args(ns(domain_filter="species", domain_taxdump=os.path.dirname(n),
                                     domain_map=str(mp)), log=None)
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(SystemExit, match="holds no nodes.dmp / names.dmp"):
        S.domain_filter_from_args(ns(domain_filter="species", domain_taxdump=str(empty),
                                     domain_map=str(mp)), log=None)
    assert not mp.exists()


def _current_map_without_merged(tmp_path):
    """A dump of nodes.dmp and names.dmp only, and a current domain map stamped with it while it
    still had its merged.dmp: (dump dir, map path)."""
    n, _m = _dumps(tmp_path, "nm")
    p = domain_map(tmp_path / "current_map.json", n)
    os.remove(os.path.join(os.path.dirname(n), "merged.dmp"))
    return os.path.dirname(n), p


def test_a_default_dump_without_merged_dmp_refuses_the_domain_map_cleanly(tmp_path, monkeypatch):
    """--domain-filter species with an existing --domain-map, the default dump (PRGR_TAXDUMP_DIR)
    without merged.dmp: the map cannot be checked, and the option parser says so (SystemExit,
    'Nothing was written.') instead of a MergedDmpMissing traceback."""
    d, p = _current_map_without_merged(tmp_path)
    before = open(p).read()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", d)
    with pytest.raises(SystemExit) as ei:
        S.domain_filter_from_args(ns(domain_filter="species", domain_map=p), log=None)
    msg = str(ei.value.code)
    assert msg.startswith("[domain] the domain map") and "MergedDmpMissing" in msg
    assert msg.endswith("Nothing was written.") and open(p).read() == before
    # without an existing map nothing is checked at option time (the filter's first taxid
    # stops the run with 'cannot be loaded'; the CLI's lineage repair stops it before that)
    assert S.domain_filter_from_args(ns(domain_filter="species",
                                        domain_map=str(tmp_path / "new.json")), log=None)


def test_the_cli_refuses_a_default_dump_without_merged_dmp_with_a_domain_map(tmp_path,
                                                                              monkeypatch):
    """The same case through select_references.py: a SystemExit ending 'Nothing was written.',
    as the run without the filter gets from the lineage repair; no audit, the map unchanged."""
    d, p = _current_map_without_merged(tmp_path)
    before = open(p).read()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", d)
    with pytest.raises(SystemExit) as ei:
        run_select(tmp_path, monkeypatch, "--domain-filter", "species", "--domain-map", p)
    assert str(ei.value.code).endswith("Nothing was written.")
    with pytest.raises(SystemExit) as ei:                       # and without the filter
        run_select(tmp_path, monkeypatch)
    assert "cannot check the hit lineages" in str(ei.value.code)
    assert str(ei.value.code).endswith("Nothing was written.")
    assert not list(tmp_path.glob("audit*.json")) and open(p).read() == before


def test_a_wrong_prgr_taxdump_dir_refuses_the_domain_map_cleanly(tmp_path, monkeypatch):
    """--domain-filter species with an existing current --domain-map and PRGR_TAXDUMP_DIR at a
    directory without the dump: the map cannot be checked (a misconfiguration, not an absent
    dump), and the option parser says so ('Nothing was written.', the map unchanged), as does
    select_references.py. With PRGR_TAXDUMP_DIR unset and no dump anywhere the map is used."""
    n, _m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json", n)
    before = open(p).read()
    typo = tmp_path / "typo"
    typo.mkdir()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(typo))
    with pytest.raises(SystemExit) as ei:
        S.domain_filter_from_args(ns(domain_filter="species", domain_map=p), log=None)
    msg = str(ei.value.code)
    assert msg.startswith(f"[domain] the domain map {p} cannot be checked")
    assert "TaxdumpNotFound" in msg and "PRGR_TAXDUMP_DIR" in msg
    assert msg.endswith("Nothing was written.") and open(p).read() == before
    with pytest.raises(SystemExit) as ei:
        run_select(tmp_path, monkeypatch, "--domain-filter", "species", "--domain-map", p)
    assert str(ei.value.code) == msg
    assert not list(tmp_path.glob("audit*.json")) and open(p).read() == before
    no_dump_anywhere(tmp_path, monkeypatch)                    # the control: absent, not wrong
    f = S.domain_filter_from_args(ns(domain_filter="species", domain_map=p), log=None)
    assert f.resolver.taxdump_present is False and f.resolver.n_from_cache == len(TABLE)


@pytest.mark.parametrize("gone, exc", [(0, "TaxdumpNotFound"), (2, "MergedDmpMissing")])
def test_a_domain_taxdump_file_removed_after_the_option_check_is_refused(tmp_path, monkeypatch,
                                                                        gone, exc):
    """The race the except arm of domain_filter_from_args guards: --domain-taxdump DIR passes
    domain_taxdump_paths, then its nodes.dmp (or merged.dmp) is gone when the existing
    --domain-map is checked against it. A SystemExit naming the error, ending 'Nothing was
    written.', the map unchanged; never a traceback, never 'no dump on this machine'."""
    n, _m = _dumps(tmp_path)
    p = domain_map(tmp_path / "map.json", n)
    before = open(p).read()
    checked = S.domain_taxdump_paths

    def racing(args):
        got = checked(args)
        os.remove(got[gone])
        return got
    monkeypatch.setattr(S, "domain_taxdump_paths", racing)
    with pytest.raises(SystemExit) as ei:
        S.domain_filter_from_args(ns(domain_filter="species", domain_taxdump=os.path.dirname(n),
                                     domain_map=p), log=None)
    msg = str(ei.value.code)
    assert msg.startswith(f"[domain] the domain map {p} cannot be checked") and f"{exc}:" in msg
    assert msg.endswith("Nothing was written.") and open(p).read() == before


def test_the_cli_refuses_a_domain_taxdump_without_the_filter(tmp_path, monkeypatch):
    """select_references.py --domain-taxdump DIR without --domain-filter species: refused before
    anything is read or written, in the help's words."""
    with pytest.raises(SystemExit) as ei:
        run_select(tmp_path, monkeypatch, "--domain-taxdump", MINI)
    assert "accepted only with --domain-filter species" in str(ei.value.code)
    assert str(ei.value.code).endswith("Nothing was written.")
    assert not list(tmp_path.glob("audit*.json"))


# =========================================================================== the lineage repair
ECOLI = {"Kingdom": "Pseudomonadati", "Phylum": "Pseudomonadota", "Class": "Gammaproteobacteria",
         "Order": "Enterobacterales", "Family": "Enterobacteriaceae", "Genus": "Escherichia",
         "Species": "Escherichia coli"}


def mini_hit(rank, gid, identity, lineage):
    """A hit of the tiny dump's world; lineage None = the EMPTY lineage the alignment stored for
    a retired taxid before the merged.dmp fix."""
    h = hit(rank, gid, identity, identity * 800)
    h["lineage"] = dict(lineage) if lineage else {r: None for r in NT.RANKS}
    return h


#: 900001.7 is E. coli filed under the retired id 900001, with the empty stored lineage; 562.1 is
#: E. coli under its current id, at the same identity; 28901.1 is Salmonella enterica
MINI_HITS = {"q": rec(
    mini_hit(1, "562.1", 0.99, ECOLI), mini_hit(2, "900001.7", 0.99, None),
    mini_hit(3, "28901.1", 0.99, {**ECOLI, "Genus": "Salmonella", "Species": "Salmonella enterica"}),
    mini_hit(4, "900004.2", 0.97, None))}


def run_select(tmp_path, monkeypatch, *extra):
    hp = tmp_path / "hits.json"
    if not hp.exists():
        hp.write_text(json.dumps(MINI_HITS))
    out = tmp_path / f"audit{len(list(tmp_path.glob('audit*.json')))}.json"
    monkeypatch.setattr(sys, "argv", ["select_references.py", "--hits", str(hp), "--out", str(out),
                                      "--gene-cache", str(tmp_path / "absent.json"), *extra])
    S.main()
    return json.load(open(out)), hp


def test_select_references_repairs_retired_id_hits_before_selection(tmp_path, monkeypatch):
    """The stored empty lineage of 900001.7 is filled from its current id 562 (PRGR_TAXDUMP_DIR =
    the tiny dump), so it is E. coli and de-duplicated into 562.1 instead of being a species of
    its own; the hit file is not modified and the audit stamps a current lineage_repair."""
    raw = copy.deepcopy(MINI_HITS["q"])
    # the fault: unrepaired, the retired-id genome is a second representative of E. coli
    plain = S.select_representatives(raw)
    assert {s["genome_id"] for s in plain["selected"]} == {"562.1", "900001.7", "28901.1"}
    audit, hp = run_select(tmp_path, monkeypatch)
    before = json.dumps(MINI_HITS)
    assert hp.read_text() == before                             # the hit file is untouched
    q = audit["q"]
    assert {s["genome_id"] for s in q["selected"]} == {"562.1", "28901.1"}
    d = {x["genome_id"]: x for x in q["decisions"]}
    assert d["900001.7"]["stage"] == "species_dedup"
    assert (d["900001.7"]["family"], d["900001.7"]["species"]) == ("Enterobacteriaceae",
                                                                   "Escherichia coli")
    rep = audit["_meta"]["lineage_repair"]
    assert NT.repair_is_current(rep)
    assert (rep["n_hits_repaired"], rep["n_retired_taxids"], rep["n_records_repaired"]) == (2, 2, 1)
    assert rep["taxdump"]["merged"]["path"] == os.path.join(MINI, "merged.dmp")
    assert rep["n_hits_empty_lineage_after"] == 0
    assert "domain_filter" not in audit["_meta"]


def test_select_references_repairs_from_the_domain_taxdump(tmp_path, monkeypatch):
    """With --domain-filter species --domain-taxdump DIR the repair reads DIR's dump (the
    environment's dump is absent here), and the filter counts the retired archaeon as Archaea and
    900001.7 as the same species as 562.1: Bacteria 2 species (562, 28901) vs Archaea 1 (2173),
    so the archaeon is dropped. Before the fix 900004 was unknown (Bacteria alone: sole_domain)."""
    empty = tmp_path / "no_dumps"
    empty.mkdir()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(empty))
    mp = tmp_path / "map.json"
    audit, _hp = run_select(tmp_path, monkeypatch, "--domain-filter", "species",
                            "--domain-taxdump", MINI, "--domain-map", str(mp))
    rep = audit["_meta"]["lineage_repair"]
    assert NT.repair_is_current(rep) and rep["taxdump"]["nodes"]["path"] == os.path.join(MINI, "nodes.dmp")
    df = audit["q"]["domain_filter"]
    assert (df["decision"], df["species_bacteria"], df["species_archaea"]) == ("filtered", 2, 1)
    assert [h["genome_id"] for h in df["dropped_hits"]] == ["900004.2"]
    assert {s["genome_id"] for s in audit["q"]["selected"]} == {"562.1", "28901.1"}
    tax = audit["_meta"]["domain_filter"]["taxonomy"]
    assert tax["taxid_rule"] == NT.TAXID_RULE and NT.stamp_is_current_rule(tax["taxdump"])
    assert "n_dropped_retired" not in tax                       # a new map: nothing dropped
    saved = json.load(open(mp))
    assert NT.stamp_is_current_rule(saved["_meta"]["taxdump"])
    assert saved["taxids"]["900001"] == [BAC, 562] and saved["taxids"]["900004"] == [ARC, 2173]
    # the union's species-dedup fallback maps ids through the same merged.dmp as the repair
    assert S._DEDUP_MERGED == NT.load_merged(os.path.join(MINI, "merged.dmp"))


def test_the_audit_counts_the_entries_dropped_from_a_stamp_less_map(tmp_path, monkeypatch):
    """A hand-built --domain-map with no stamp and the stale [None, None] entries of the retired
    900001 and 900004 (PRGR_TAXDUMP_DIR = the tiny dump): the two entries are dropped and
    resolved again (the filter then decides as with a new map), and the audit's
    _meta.domain_filter.taxonomy says so (n_dropped_retired 2); the map is saved with the current
    stamp."""
    mp = tmp_path / "map.json"
    mp.write_text(json.dumps({"_meta": {"taxdump": None},
                              "taxids": {"562": [BAC, 562], "900001": [None, None],
                                         "900004": [None, None]}}))
    audit, _hp = run_select(tmp_path, monkeypatch, "--domain-filter", "species",
                            "--domain-map", str(mp))
    tax = audit["_meta"]["domain_filter"]["taxonomy"]
    assert tax["n_dropped_retired"] == 2 and tax["n_from_map"] == 1
    assert tax["taxid_rule"] == NT.TAXID_RULE
    df = audit["q"]["domain_filter"]
    assert (df["decision"], df["species_bacteria"], df["species_archaea"]) == ("filtered", 2, 1)
    assert df["hits_unknown_taxid"] == 0
    saved = json.load(open(mp))
    assert NT.stamp_is_current_rule(saved["_meta"]["taxdump"])
    assert saved["taxids"]["900001"] == [BAC, 562] and saved["taxids"]["900004"] == [ARC, 2173]


def test_select_references_without_a_dump_is_refused_before_writing(tmp_path, monkeypatch):
    empty = tmp_path / "no_dumps"
    empty.mkdir()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(empty))
    with pytest.raises(SystemExit, match="cannot check the hit lineages"):
        run_select(tmp_path, monkeypatch)
    assert not list(tmp_path.glob("audit*.json"))


def _blank(rank, gid, identity, taxon_id="prefix"):
    """A hit with a family but a blank Species (the union's species-dedup falls back to the
    taxon id)."""
    h = hit(rank, gid, identity, 800)
    h["lineage"] = {"Family": "Enterobacteriaceae", "Genus": None, "Species": None}
    if taxon_id != "prefix":
        h["taxon_id"] = taxon_id
    return h


def test_the_species_dedup_fallback_key_uses_the_current_taxid(tmp_path, monkeypatch):
    """Blank Species: 'taxon:<id>' with a retired id mapped (900003 -> 561), so a genome filed
    under the retired genus id and one under 561 are one species; other ids and non-integer
    taxon ids keep their own keys."""
    r = rec(_blank(1, "561.1", 0.99), _blank(2, "900003.4", 0.99), _blank(3, "590.2", 0.99))
    sel = S.select_representatives(r)
    assert {s["genome_id"] for s in sel["selected"]} == {"561.1", "590.2"}
    d = {x["genome_id"]: x for x in sel["decisions"]}
    assert d["900003.4"]["stage"] == "species_dedup"
    assert S._DEDUP_MERGED == NT.load_merged(os.path.join(MINI, "merged.dmp"))   # loaded once
    two = rec(_blank(1, "1.1", 0.99, taxon_id="abc"), _blank(2, "1.2", 0.99, taxon_id="xyz"))
    assert len(S.select_representatives(two)["selected"]) == 2      # never 'taxon:None'


def test_the_species_dedup_fallback_refuses_a_wrong_prgr_taxdump_dir(tmp_path, monkeypatch):
    """PRGR_TAXDUMP_DIR set to a directory without the dump is a misconfiguration, not an absent
    dump: TaxdumpNotFound, and nothing is cached, so the corrected setting is read next time."""
    empty = tmp_path / "no_dumps"
    empty.mkdir()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(empty))
    r = rec(_blank(1, "561.1", 0.99), _blank(2, "900003.4", 0.99))
    with pytest.raises(NT.TaxdumpNotFound, match="PRGR_TAXDUMP_DIR"):
        S.select_representatives(r)
    assert S._DEDUP_MERGED is None
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    assert {s["genome_id"] for s in S.select_representatives(r)["selected"]} == {"561.1"}


def test_the_species_dedup_fallback_keeps_the_raw_id_without_a_dump(tmp_path, monkeypatch,
                                                                    capsys):
    """PRGR_TAXDUMP_DIR unset and no dump in this tree or the live checkout: the raw id is kept
    (the selection still runs), and that is said once per process on stderr."""
    assert sys.modules["ncbi_taxdump"] is NT                   # the module S imports lazily
    empty = tmp_path / "no_dumps"
    empty.mkdir()
    monkeypatch.delenv("PRGR_TAXDUMP_DIR")
    monkeypatch.setattr(NT, "ROOT", str(empty))
    monkeypatch.setattr(NT, "LIVE_TREE", str(empty))
    with pytest.raises(NT.TaxdumpNotFound):                    # no dump anywhere it looks
        NT.taxdump_paths()
    r = rec(_blank(1, "561.1", 0.99), _blank(2, "900003.4", 0.99))
    for _ in range(2):
        got = {s["genome_id"] for s in S.select_representatives(r)["selected"]}
        assert got == {"561.1", "900003.4"}
    assert S._DEDUP_MERGED == {}
    err = capsys.readouterr().err
    assert err.count("no NCBI taxdump on this machine") == 1 and "raw taxon id" in err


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
             map=domain_map(w["tmp"] / "domain_map.json", n))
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
            "--content-pricing", "q",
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
