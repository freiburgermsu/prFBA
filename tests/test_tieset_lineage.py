"""deployment_d100/tieset_gene_cache.py runs the build's lineage repair before the tie set (the
merged.dmp fix, 2026-12-28).

main() reads the hits, repairs the stored lineages of hits under a retired NCBI taxon id
(ncbi_taxdump.LineageRepair, as build_synthetic_genomes.repair_hit_lineages does for the build),
points the species-dedup key at the same merged.dmp, and only then computes the tie set; the
repair's report goes into OUT.tieset.json as `lineage_repair`. No dump, or a dump without
merged.dmp, stops it before the hits are read and before anything is written.

Everything runs on tests/fixtures/taxdump_mini (900001 -> 562 E. coli) with a tiny hit file and a
tiny source cache under tmp_path (the script's default --source-cache is the live 5 GB file, so
every run here names its own). tieset_gene_cache.py is this tree's, loaded by path with its
imports (ncbi_taxdump, select_references) pinned to this tree's copies.
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_tieset_lineage.py
"""
import importlib.util
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(HERE)
MINI = os.path.join(HERE, "fixtures", "taxdump_mini")
TRIO = tuple(os.path.join(MINI, f) for f in ("nodes.dmp", "names.dmp", "merged.dmp"))
ECOLI = {"Kingdom": "Pseudomonadati", "Phylum": "Pseudomonadota", "Class": "Gammaproteobacteria",
         "Order": "Enterobacterales", "Family": "Enterobacteriaceae", "Genus": "Escherichia",
         "Species": "Escherichia coli"}
SALMONELLA = {**ECOLI, "Genus": "Salmonella", "Species": "Salmonella enterica"}
NONE = {k: None for k in ECOLI}


def _tree_module(name):
    """This tree's `name`: the module under that name when it is this tree's file, else this
    tree's file loaded by path under a private name (an earlier test may have left another
    tree's copy under the plain name)."""
    path = os.path.join(TREE, name + ".py")
    have = sys.modules.get(name)
    if have is not None and os.path.abspath(getattr(have, "__file__", "") or "") == path:
        return have
    private = f"{name}_worktree_tieset_test"
    if private not in sys.modules:
        spec = importlib.util.spec_from_file_location(private, path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[private] = mod
        spec.loader.exec_module(mod)
    return sys.modules[private]


@pytest.fixture
def T(monkeypatch):
    """tieset_gene_cache.py of this tree, its ncbi_taxdump and select_references this tree's."""
    NT, SR = _tree_module("ncbi_taxdump"), _tree_module("select_references")
    monkeypatch.setitem(sys.modules, "ncbi_taxdump", NT)
    monkeypatch.setitem(sys.modules, "select_references", SR)
    monkeypatch.setattr(SR, "_DEDUP_MERGED", None)            # restored after the test
    spec = importlib.util.spec_from_file_location(
        "tieset_gene_cache_worktree", os.path.join(TREE, "deployment_d100", "tieset_gene_cache.py"))
    mod = importlib.util.module_from_spec(spec)
    monkeypatch.setattr(sys, "path", list(sys.path))          # its sys.path.insert is undone
    spec.loader.exec_module(mod)
    for m in (mod, mod.NT, mod.S):
        assert os.path.abspath(m.__file__).startswith(TREE + os.sep), m.__file__
    assert mod.NT is NT and mod.S is SR and mod.PRFBA == TREE
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    return mod


def _hit(rank, gid, identity, lineage, organism):
    return {"rank": rank, "genome_id": gid, "taxon_id": int(gid.split(".")[0]),
            "organism": organism, "identity": identity, "align_score": round(200 * identity, 1),
            "aligned_len": 100, "edlib_identity": identity, "lineage": dict(lineage)}


def _world(tmp_path, retired=True):
    """asv1: an exact tie of 562.1 (E. coli) and 900001.5 (filed under the retired 900001, stored
    with the empty lineage an alignment without merged.dmp wrote; with retired=False it is the
    current-id genome 562.7, stored with its lineage), and 2173.4 below the tie; asv2: one
    Salmonella hit. The source cache holds three of the four genomes."""
    second = (_hit(2, "900001.5", 1.0, NONE, "Escherichia coli old id") if retired
              else _hit(2, "562.7", 1.0, ECOLI, "Escherichia coli"))
    hits = {"asv1": {"asv_len": 100, "best_identity": 1.0, "midas_taxonomy": None, "rel_ab": 0.5,
                     "top20": [_hit(1, "562.1", 1.0, ECOLI, "Escherichia coli"), second,
                               _hit(3, "2173.4", 0.99, NONE, "Methanobrevibacter smithii")]},
            "asv2": {"asv_len": 100, "best_identity": 0.95, "midas_taxonomy": None, "rel_ab": 0.5,
                     "top20": [_hit(1, "28901.1", 0.95, SALMONELLA, "Salmonella enterica")]}}
    hp = tmp_path / "hits.json"
    hp.write_text(json.dumps(hits))
    src = tmp_path / "source_cache.json"
    src.write_text(json.dumps({"562.1": ["PGF_1", "PGF_2"], "900001.5": ["PGF_1"],
                               "562.7": ["PGF_2"], "2173.4": ["PGF_3"]}))
    return hp, src, second["genome_id"]


def _run(T, monkeypatch, hp, src, out, *extra):
    monkeypatch.setattr(sys, "argv", ["tieset_gene_cache.py", "--hits", str(hp),
                                      "--source-cache", str(src), "--out", str(out), *extra])
    T.main()


def test_main_repairs_the_hits_before_the_tie_set_and_records_it(T, tmp_path, monkeypatch, capsys):
    NT = T.NT
    hp, src, second = _world(tmp_path)
    stored = hp.read_bytes()
    seen, released = [], []
    orig_tie_set, orig_release = T.tie_set, NT.release_taxdb
    monkeypatch.setattr(T, "tie_set", lambda hits, knobs=None: (seen.append(hits),
                                                                orig_tie_set(hits, knobs))[1])
    monkeypatch.setattr(NT, "release_taxdb", lambda: (released.append(1), orig_release())[1])
    out = tmp_path / "gene_families_tieset.json"
    _run(T, monkeypatch, hp, src, out)

    # tie_set() saw the repaired hits; the hit file is unchanged
    (hits,) = seen
    top = hits["asv1"]["top20"]
    assert top[1]["genome_id"] == second and top[1]["lineage"] == ECOLI
    assert top[1]["taxon_id"] == 900001                      # the BV-BRC id is kept
    assert top[2]["lineage"] == NONE                         # not retired: left as stored
    assert hp.read_bytes() == stored
    # the species-dedup key reads the repair's merged.dmp; the repaired genome now dedups into
    # its species' representative instead of standing as a species of its own
    assert T.S._DEDUP_MERGED is NT.load_merged(TRIO[2])
    audit, _ = T.S.build_audit(hits)
    disp = {d["genome_id"]: (d["disposition"], d["stage"]) for d in audit["asv1"]["decisions"]}
    assert disp == {"562.1": ("selected", "included"), second: ("excluded", "species_dedup"),
                    "2173.4": ("excluded", "identity_band")}

    side = json.load(open(str(out) + ".tieset.json"))
    assert side["tieset"] == sorted(["562.1", second, "28901.1"]) and side["n_tieset"] == 3
    rep = side["lineage_repair"]
    assert NT.repair_is_current(rep) and rep["taxdump"] == NT.taxdump_stamp(TRIO)
    assert (rep["n_records"], rep["n_records_repaired"], rep["n_hits"], rep["n_hits_repaired"],
            rep["n_retired_taxids"], rep["n_hits_empty_lineage_after"]) == (2, 1, 4, 1, 1, 1)
    assert list(side)[-1] == "lineage_repair"
    assert json.load(open(out)) == {"562.1": ["PGF_1", "PGF_2"], "900001.5": ["PGF_1"]}
    assert released == [1]                                   # taxopy was loaded, then released
    assert "[lineage] 1 hits of 1 retired taxon ids in 1 records" in capsys.readouterr().out


def test_the_script_runs_on_its_own_tree_s_modules(tmp_path):
    """The pipeline's way to run it ($PY $D/tieset_gene_cache.py, a fresh interpreter): its
    sys.path entry is its own tree, so it imports this tree's ncbi_taxdump (the live tree has
    none) and select_references (_dedup_merged_from), and the repair runs on the mini dump."""
    import subprocess
    hp, src, second = _world(tmp_path)
    out = tmp_path / "gene_families_tieset.json"
    env = {**os.environ, "PRGR_TAXDUMP_DIR": MINI, "PYTHONDONTWRITEBYTECODE": "1"}
    env.pop("PYTHONPATH", None)
    r = subprocess.run([sys.executable, os.path.join(TREE, "deployment_d100", "tieset_gene_cache.py"),
                        "--hits", str(hp), "--source-cache", str(src), "--out", str(out)],
                       cwd=str(tmp_path), env=env, capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stdout + r.stderr
    side = json.load(open(str(out) + ".tieset.json"))
    assert side["tieset"] == sorted(["562.1", second, "28901.1"])
    rep = side["lineage_repair"]
    assert rep["n_hits_repaired"] == 1 and rep["taxid_rule"] == "ncbi-merged-v1"
    assert rep["taxdump"]["merged"]["path"] == TRIO[2]
    assert "[lineage] 1 hits of 1 retired taxon ids" in r.stdout


def test_main_without_a_retired_id_hit_loads_no_taxopy(T, tmp_path, monkeypatch):
    """Hits with no retired-id hit (every alignment made since the fix): merged.dmp is read, no
    TaxDb is loaded or released, and the report says nothing was repaired."""
    NT = T.NT
    hp, src, second = _world(tmp_path, retired=False)
    monkeypatch.setattr(NT, "load_taxdb", lambda *a, **k: pytest.fail("taxopy was loaded"))
    monkeypatch.setattr(NT, "release_taxdb", lambda: pytest.fail("nothing to release"))
    out = tmp_path / "gene_families_tieset.json"
    _run(T, monkeypatch, hp, src, out)
    side = json.load(open(str(out) + ".tieset.json"))
    assert side["tieset"] == sorted(["562.1", "562.7", "28901.1"])
    rep = side["lineage_repair"]
    assert NT.repair_is_current(rep) and rep["n_hits_repaired"] == 0 and rep["n_retired_taxids"] == 0
    assert json.load(open(out)) == {"562.1": ["PGF_1", "PGF_2"], "562.7": ["PGF_2"]}


def test_tie_set_itself_repairs_nothing(T, tmp_path):
    """tie_set() (also called by compare_d20_d100.py) takes the hits as given."""
    hp, _, second = _world(tmp_path)
    hits = json.load(open(hp))
    ids, summary = T.tie_set(hits)
    assert ids == {"562.1", second, "28901.1"} and summary["n_asvs"] == 2
    assert hits["asv1"]["top20"][1]["lineage"] == NONE


@pytest.mark.parametrize("dump", ["no_merged", "none"])
def test_main_refuses_without_merged_before_reading_the_hits(T, tmp_path, monkeypatch, dump):
    """No dump, or one without merged.dmp: exit before the hits are read (the --hits file does
    not even exist here) and before anything is written; an OUT that --force would rebuild, and
    its side file, stay byte-identical with the same mtime."""
    d = tmp_path / "dump"
    if dump == "no_merged":
        d.mkdir()
        for f in ("nodes.dmp", "names.dmp"):
            (d / f).write_text(open(os.path.join(MINI, f)).read())
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(d))
    _, src, _ = _world(tmp_path)
    out = tmp_path / "gene_families_tieset.json"
    out.write_text('{"1.1": ["PGF_9"]}')
    side = tmp_path / "gene_families_tieset.json.tieset.json"
    side.write_text('{"tieset": ["1.1"]}')
    before = {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in tmp_path.iterdir()
              if p.is_file()}
    with pytest.raises(SystemExit) as ei:
        _run(T, monkeypatch, tmp_path / "no_hits_here.json", src, out, "--force")
    msg = ei.value.code
    assert msg.startswith(f"[abort] the hit lineages of {tmp_path / 'no_hits_here.json'} cannot "
                          f"be checked for retired NCBI taxon ids: ")
    assert ("no merged.dmp" if dump == "no_merged" else "no nodes.dmp / names.dmp") in msg
    assert msg.endswith("Nothing was written.")
    assert {p.name: (p.read_bytes(), p.stat().st_mtime_ns) for p in tmp_path.iterdir()
            if p.is_file()} == before
    assert not os.path.exists(str(out) + ".tmp")
