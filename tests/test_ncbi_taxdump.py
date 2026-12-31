"""ncbi_taxdump: the taxdump trio, retired ids (merged.dmp), lineages and the hit-lineage repair.

Uses the tiny real dump in tests/fixtures/taxdump_mini (taxopy loads it in milliseconds):
900001 -> 562 (species), 900002 -> 83333 (strain), 900003 -> 561 (genus), 900004 -> 2173
(archaeon); 900099 is a deleted taxon (in neither file).
"""
import copy
import importlib.util
import json
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(HERE)
MINI = os.path.join(HERE, "fixtures", "taxdump_mini")


def _load():
    spec = importlib.util.spec_from_file_location("ncbi_taxdump", os.path.join(TREE, "ncbi_taxdump.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


NT = _load()
assert os.path.dirname(NT.__file__) == TREE   # the worktree's module, never the live tree's

ECOLI = {"Kingdom": "Pseudomonadati", "Phylum": "Pseudomonadota", "Class": "Gammaproteobacteria",
         "Order": "Enterobacterales", "Family": "Enterobacteriaceae", "Genus": "Escherichia",
         "Species": "Escherichia coli"}


@pytest.fixture
def paths():
    return NT.taxdump_paths(MINI)


@pytest.fixture
def db(paths):
    return NT.load_taxdb(*paths)


def hit(gid, rank=1, lineage=None, taxon_id="prefix"):
    t = int(str(gid).split(".")[0]) if taxon_id == "prefix" else taxon_id
    return {"rank": rank, "genome_id": gid, "taxon_id": t, "identity": 0.99, "align_score": 500,
            "aligned_len": 250, "organism": "x",
            "lineage": dict(lineage) if lineage is not None else {r: None for r in NT.RANKS}}


# ------------------------------------------------------------------------------ files
def test_trio_from_one_directory(paths):
    n, m, g = paths
    assert [os.path.basename(p) for p in (n, m, g)] == ["nodes.dmp", "names.dmp", "merged.dmp"]
    assert {os.path.dirname(p) for p in paths} == {MINI}


def test_merged_beside_the_real_path_of_linked_dumps(tmp_path):
    # a worktree links the live dumps: merged.dmp is found beside their real path
    for f in ("nodes.dmp", "names.dmp"):
        os.symlink(os.path.join(MINI, f), tmp_path / f)
    n, m, g = NT.taxdump_paths(str(tmp_path))
    assert os.path.realpath(g) == os.path.join(MINI, "merged.dmp")


def test_dump_without_merged_is_an_error_never_a_two_file_load(tmp_path):
    for f in ("nodes.dmp", "names.dmp"):
        shutil.copy(os.path.join(MINI, f), tmp_path / f)
    with pytest.raises(NT.MergedDmpMissing, match="no merged.dmp"):
        NT.taxdump_paths(str(tmp_path))
    with pytest.raises(NT.MergedDmpMissing):
        NT.load_taxdb(str(tmp_path / "nodes.dmp"), str(tmp_path / "names.dmp"))
    # and it is not a FileNotFoundError (callers read that as 'dump not on this machine')
    assert not issubclass(NT.MergedDmpMissing, FileNotFoundError)


def test_explicit_directory_without_dumps_fails(tmp_path, monkeypatch):
    with pytest.raises(NT.TaxdumpNotFound):
        NT.taxdump_paths(str(tmp_path))
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(tmp_path))
    with pytest.raises(NT.TaxdumpNotFound, match="PRGR_TAXDUMP_DIR"):
        NT.taxdump_paths()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    assert NT.taxdump_paths()[2] == os.path.join(MINI, "merged.dmp")


def test_stamp_marker_and_same_dump(paths, tmp_path):
    s = NT.taxdump_stamp(paths)
    assert NT.stamp_is_current_rule(s) and s["taxid_rule"] == NT.TAXID_RULE
    assert s["merged"]["size"] == os.path.getsize(paths[2])
    assert NT.same_dump(s, NT.taxdump_stamp(paths))
    # a stamp from before the fix: merged None, or merged named but no marker (12-25 trials)
    assert not NT.stamp_is_current_rule({**s, "merged": None})
    assert not NT.stamp_is_current_rule({k: v for k, v in s.items() if k != "taxid_rule"})
    assert not NT.stamp_is_current_rule(None)
    other = {**s, "merged": {**s["merged"], "size": 1}}
    assert not NT.same_dump(s, other)


# ------------------------------------------------------------------------------ retired ids
def test_current_taxid(paths):
    m = NT.load_merged(paths[2])
    assert m == {900001: 562, 900002: 83333, 900003: 561, 900004: 2173}
    assert NT.current_taxid(900001, m) == 562
    assert NT.current_taxid("900002", m) == 83333
    assert NT.current_taxid(562, m) == 562
    assert NT.current_taxid(900099, m) == 900099          # deleted: unknown, kept
    for bad in (None, "", "abc", True, 1.5j):
        assert NT.current_taxid(bad, m) is None
    assert NT.current_taxid({1: 2, 2: 3}.get(0), {1: 2, 2: 3}) is None
    assert NT.current_taxid(1, {1: 2, 2: 3}) == 3        # a chain is followed
    assert NT.current_taxid(1, {1: 2, 2: 1}) in (1, 2)    # and a loop ends
    assert NT.is_retired(900003, m) and not NT.is_retired(561, m)
    assert NT.taxid_of_genome("900001.12") == 900001 and NT.taxid_of_genome("x.1") is None
    assert NT.hit_taxid({"genome_id": "900001.12"}) == 900001
    assert NT.hit_taxid({"genome_id": "562.1", "taxon_id": 900001}) == 900001


# ------------------------------------------------------------------------------ lineage
def test_lineage_of_retired_ids_is_the_current_ids(db):
    assert NT.lineage_or_none(562, db) == ECOLI
    assert NT.lineage_or_none(900001, db) == ECOLI
    assert NT.lineage_or_none(900002, db) == ECOLI           # strain -> its species
    assert NT.lineage_or_none(900003, db) == {**ECOLI, "Species": None}
    assert NT.lineage_or_none(900004, db)["Kingdom"] == "Archaea"
    assert NT.lineage_or_none(900099, db) is None
    assert NT.lineage_or_none(None, db) is None


def test_taxopy_keeps_the_old_id_as_species_key_unless_mapped(db):
    # the reason every taxid-keyed use must map first
    import taxopy
    assert taxopy.Taxon(900001, db).rank_taxid_dictionary["species"] == 900001
    t = NT.current_taxid_in(db, 900001)
    assert taxopy.Taxon(t, db).rank_taxid_dictionary["species"] == 562
    assert NT.current_taxid_in(object(), 900001) == 900001   # a test double has no merged map


def test_resolver_counts_unresolved(db):
    r = NT.LineageResolver(db)
    assert r(900001) == ECOLI and r(900099) == NT.empty_lineage() and r(None) == NT.empty_lineage()
    assert r.unresolved == {900099}


def test_producer_lineage_is_the_shared_one():
    # edlib_biopython_hits writes hit lineages through ncbi_taxdump (same format as the repair)
    src = open(os.path.join(TREE, "edlib_biopython_hits.py")).read()
    assert "ncbi_taxdump" in src and "merged" in src


# ------------------------------------------------------------------------------ repair
def records():
    return {
        "q_clean": {"asv_len": 250, "best_identity": 0.99, "top20": [hit("562.1", 1, ECOLI)]},
        "q_retired": {"asv_len": 250, "best_identity": 0.99, "top20": [
            hit("562.1", 1, ECOLI), hit("900001.5", 2), hit("900003.2", 3), hit("900099.1", 4),
            hit("900004.7", 5, lineage={})]},
    }


def test_repair_fills_only_retired_empty_hits(paths):
    rec = records()
    before = copy.deepcopy(rec)
    rep = NT.LineageRepair(paths=paths, log=None)
    out = rep.repair(rec)
    assert rec == before                                   # input untouched
    assert out["q_clean"] is rec["q_clean"]                # nothing to repair: same object
    hs = out["q_retired"]["top20"]
    assert hs[0] is rec["q_retired"]["top20"][0]
    assert hs[1]["lineage"] == ECOLI and hs[1]["taxon_id"] == 900001   # taxon_id kept
    assert hs[2]["lineage"] == {**ECOLI, "Species": None}
    assert hs[3]["lineage"] == NT.empty_lineage()          # deleted taxon: left as stored
    assert hs[4]["lineage"]["Genus"] == "Methanobrevibacter"   # {} counts as empty
    r = rep.report()
    assert r["n_hits_repaired"] == 3 and r["n_records_repaired"] == 1
    assert r["n_retired_taxids"] == 3 and r["n_hits_empty_lineage_after"] == 1
    assert r["n_records"] == 2 and r["n_hits"] == 6
    assert NT.repair_is_current(r) and r["taxdump"]["merged"]["path"].endswith("merged.dmp")
    json.dumps(r)


def test_repair_without_retired_hits_does_not_load_taxopy(paths):
    rep = NT.LineageRepair(paths=paths, log=None)
    rep._db = lambda: (_ for _ in ()).throw(AssertionError("taxopy loaded"))
    rec = {"q": records()["q_clean"]}
    assert rep.repair(rec) == rec and rep.report()["n_hits_repaired"] == 0


def test_repair_leaves_a_nonempty_lineage_of_a_retired_id(paths):
    h = hit("900001.5", 1, lineage={**NT.empty_lineage(), "Genus": "Kept"})
    out = NT.LineageRepair(paths=paths, log=None).repair({"q": {"top20": [h]}})
    assert out["q"]["top20"][0]["lineage"]["Genus"] == "Kept"


def test_repair_reads_any_topN_list(paths):
    out = NT.LineageRepair(paths=paths, log=None).repair({"q": {"top500": [hit("900001.5")]}})
    assert out["q"]["top500"][0]["lineage"] == ECOLI


def test_retired_empty_hits_reads_merged_only(paths):
    got = NT.retired_empty_hits(records(), NT.load_merged(paths[2]))
    assert [(k, i, t) for k, _, i, t in got] == [("q_retired", 1, 900001), ("q_retired", 2, 900003),
                                                 ("q_retired", 4, 900004)]


def test_repair_is_current_needs_the_marker(paths):
    r = NT.LineageRepair(paths=paths, log=None)
    r.repair({})
    rep = r.report()
    assert NT.repair_is_current(rep)
    assert not NT.repair_is_current({**rep, "taxid_rule": None})
    assert not NT.repair_is_current({**rep, "taxdump": {**rep["taxdump"], "taxid_rule": None}})
    assert not NT.repair_is_current(None)


def test_audit_unrepaired_entries(paths):
    m = NT.load_merged(paths[2])
    audit = {"_meta": {}, "q": {
        "selected": [{"genome_id": "900001.5", "taxon_id": 900001, "family": None, "genus": None,
                      "species": None}],
        "decisions": [{"genome_id": "900003.2", "family": None, "genus": None, "species": None},
                      {"genome_id": "562.1", "family": None, "genus": None, "species": None},
                      {"genome_id": "900004.7", "family": "Methanobacteriaceae", "genus": None,
                       "species": None}]}}
    assert NT.audit_unrepaired_entries(audit, m) == [("q", "900001.5"), ("q", "900003.2")]
