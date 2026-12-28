"""The alignment producers write hit lineages through ncbi_taxdump (the merged.dmp fix, 2026-12-28).

edlib_biopython_hits.enrich_and_write (which align_hits.py calls on both backends) and
gpu_align.run_full resolve every hit's lineage with ONE resolver, edlib_biopython_hits.
lineage_resolver() = ncbi_taxdump.LineageResolver on a TaxDb loaded WITH merged.dmp: a genome that
BV-BRC files under a retired taxon id gets its current id's lineage, a taxon NCBI deleted stays
all-None and is counted, and the hit's taxon_id stays the BV-BRC id. align_hits.py stamps the
dump into method_selection.json (top level only). Every command line that aligns
(edlib_biopython_hits.main, align_hits.main, gpu_align.main --full) checks the trio before any
alignment work or output (exit 2). deployment_stats.py reads ncbi_taxdump.taxdump_paths() of its
own tree with merged.dmp and stamps it into its stats JSON; write_mapping_provenance.py refuses
without merged.dmp and stamps the dump it read; concordance.py refuses a working directory whose
nodes.dmp and names.dmp have no merged.dmp before taxopy loads them, and a TaxDb loaded with no
or an empty merged.dmp.

Everything runs on the tiny real dump tests/fixtures/taxdump_mini (900001 -> 562 species,
900002 -> 83333 strain, 900003 -> 561 genus, 900004 -> 2173 archaeon; 900099 deleted), with the
TAXDUMP_* module globals monkeypatched; nothing reads the 2.7 GB dump or the live tree's data.
    ~/Documents/py_venv/bin/python -m pytest -q tests/test_producer_lineage.py
"""
import ast
import csv
import importlib.util
import json
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(HERE)
MINI = os.path.join(HERE, "fixtures", "taxdump_mini")
sys.path.insert(0, TREE)
import edlib_biopython_hits as P  # noqa: E402
import align_hits as AH  # noqa: E402
import pfunc_estimator as PF  # noqa: E402  pinned while write_mapping_provenance loads
import select_references as SR  # noqa: E402

NT = P.NT
for _m in (P, AH, NT, PF, SR):    # the worktree's modules, never the live tree's
    assert os.path.dirname(os.path.abspath(_m.__file__)) == TREE, _m.__file__
assert AH.P is P

TRIO = tuple(os.path.join(MINI, f) for f in ("nodes.dmp", "names.dmp", "merged.dmp"))
ECOLI = {"Kingdom": "Pseudomonadati", "Phylum": "Pseudomonadota", "Class": "Gammaproteobacteria",
         "Order": "Enterobacterales", "Family": "Enterobacteriaceae", "Genus": "Escherichia",
         "Species": "Escherichia coli"}
NONE = {r: None for r in P.RANKS}
HIT_KEYS = ["rank", "align_score", "identity", "n_matches", "aligned_len", "edlib_distance",
            "edlib_identity", "organism", "genome_id", "taxon_id", "feature_id", "md5",
            "ref_seq_len", "ref_aln_start", "ref_aln_end", "lineage"]
MIDAS_HEADER = "seq,Kingdom,Phylum,Class,Order,Family,Genus,Species,rel_ab\n"


@pytest.fixture
def mini(monkeypatch):
    """The producer's TAXDUMP_* globals on the mini dump (read at call time)."""
    for k, p in zip(("TAXDUMP_NODES", "TAXDUMP_NAMES", "TAXDUMP_MERGED"), TRIO):
        monkeypatch.setattr(P, k, p)
    monkeypatch.setattr(P, "LAST_LINEAGE", None)
    return TRIO


def header(gid, organism):
    return f"fig|{gid}.rna.1|   16S ribosomal RNA   [{organism} | {gid}]"


def rec(idx, score):
    return {"ref_idx": idx, "align_score": score, "identity": 0.99, "n_matches": 99,
            "aligned_len": 100, "ref_aln_start": 0, "ref_aln_end": 100, "edlib_distance": 1,
            "ref_seq_len": 1500}


# ------------------------------------------------------------------------------ the resolver
def test_the_resolver_is_ncbi_taxdump_s_on_a_taxdb_with_merged(mini):
    r = P.lineage_resolver()
    assert isinstance(r, NT.LineageResolver) and r.paths == TRIO
    assert r.taxdb.oldtaxid2newtaxid[900001] == 562          # merged.dmp was loaded
    assert r(562) == ECOLI and r(900001) == ECOLI and r(900002) == ECOLI
    assert r(900003) == {**ECOLI, "Species": None}
    assert r(900004)["Kingdom"] == "Archaea"
    assert r(900099) == NONE and r(None) == NONE
    assert r.unresolved == {900099}


def test_enrich_and_write_gives_retired_ids_their_lineage(mini, tmp_path, capsys):
    gids = [("562.1", "Escherichia coli"), ("900001.5", "Escherichia coli old id"),
            ("900099.1", "Deletedus taxon"), ("900003.2", "Escherichia sp.")]
    md5s = [f"m{i}" for i in range(len(gids))]
    id_db = tmp_path / "ref_id.json"
    id_db.write_text(json.dumps({m: header(g, o) for m, (g, o) in zip(md5s, gids)}))
    midas = tmp_path / "midas.csv"
    midas.write_text(MIDAS_HEADER)
    results = {0: [rec(0, 500.0), rec(1, 499.0), rec(2, 498.0), rec(3, 497.0)],
               1: [rec(1, 500.0), rec(0, 499.0)]}       # q2: the best hit has a retired id
    mapping, rows = P.enrich_and_write(str(tmp_path / "out"), ["q1", "q2"], ["ACGT" * 25] * 2,
                                       md5s, results, id_db_path=str(id_db),
                                       midas_csv=str(midas))
    hits = mapping["q1"]["top20"]
    assert [list(h) for h in hits] == [HIT_KEYS] * 4                     # schema and key order
    assert [h["taxon_id"] for h in hits] == [562, 900001, 900099, 900003]  # BV-BRC ids kept
    assert hits[0]["lineage"] == ECOLI and hits[1]["lineage"] == ECOLI
    assert hits[2]["lineage"] == NONE                                     # a deleted taxon
    assert hits[3]["lineage"] == {**ECOLI, "Species": None}
    assert rows[1]["best_genus"] == "Escherichia" and rows[1]["best_family"] == "Enterobacteriaceae"
    on_disk = json.load(open(tmp_path / "out" / "asv_top20_alignment_hits.json"))
    assert on_disk == json.loads(json.dumps(mapping)) and set(on_disk) == {"q1", "q2"}
    csv_rows = list(csv.DictReader(open(tmp_path / "out" / "asv_alignment_summary.csv")))
    assert csv_rows[1]["best_genus"] == "Escherichia"
    assert P.LAST_LINEAGE == {"taxdump": TRIO, "unresolved": [900099]}
    out = capsys.readouterr().out
    assert "1 taxon ids in neither nodes.dmp nor merged.dmp" in out and "900099" in out


def test_taxdump_files_refuses_a_missing_or_foreign_merged_dmp(mini, monkeypatch, tmp_path):
    assert P.taxdump_files() == TRIO
    other = tmp_path / "other"
    other.mkdir()
    (other / "merged.dmp").write_text(open(TRIO[2]).read())
    for bad in (str(tmp_path / "nowhere" / "merged.dmp"), str(other / "merged.dmp"), None):
        monkeypatch.setattr(P, "TAXDUMP_MERGED", bad)
        with pytest.raises(NT.MergedDmpMissing, match="SAME NCBI dump"):
            P.taxdump_files()
        with pytest.raises(NT.MergedDmpMissing):
            P.lineage_resolver()
    monkeypatch.setattr(P, "TAXDUMP_MERGED", TRIO[2])
    monkeypatch.setattr(P, "TAXDUMP_NAMES", str(tmp_path / "names.dmp"))
    with pytest.raises(NT.TaxdumpNotFound):
        P.taxdump_files()
    # a worktree links the dumps: merged.dmp beside the real path of nodes.dmp is the same dump
    linked = tmp_path / "linked"
    linked.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        os.symlink(os.path.join(MINI, f), linked / f)
    monkeypatch.setattr(P, "TAXDUMP_NODES", str(linked / "nodes.dmp"))
    monkeypatch.setattr(P, "TAXDUMP_NAMES", str(linked / "names.dmp"))
    assert P.taxdump_files()[2] == TRIO[2]


def test_the_old_lineage_closures_are_gone():
    """No producer builds its own TaxDb or catches every exception as an empty lineage."""
    src = open(os.path.join(TREE, "edlib_biopython_hits.py")).read()
    fn = next(n for n in ast.walk(ast.parse(src))
              if isinstance(n, ast.FunctionDef) and n.name == "enrich_and_write")
    body = ast.unparse(fn)
    assert "lineage_resolver()" in body and "TaxDb" not in body and "except Exception" not in body
    assert "import taxopy" not in src and "rank_name_dictionary" not in src


def test_gpu_align_uses_the_same_resolver():
    """gpu_align imports cupy at module level, so it is read, not imported: run_full takes the
    producer's resolver (P.lineage_resolver) and reports its unresolved ids; no TaxDb of its own."""
    src = open(os.path.join(TREE, "gpu_align.py")).read()
    tree = ast.parse(src)
    assert any(isinstance(n, ast.Import) and any(a.name == "edlib_biopython_hits" and a.asname == "P"
                                                 for a in n.names) for n in tree.body)
    fn = next(n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == "run_full")
    calls = {ast.unparse(c.func) for c in ast.walk(fn) if isinstance(c, ast.Call)}
    assert {"P.lineage_resolver", "P.report_unresolved", "P.NT.taxdump_stamp"} <= calls
    assert "import taxopy" not in src and "TaxDb(" not in src and "rank_name_dictionary" not in src
    assert "lineage_for = P.lineage_resolver()" in ast.unparse(fn)
    lineage_values = [ast.unparse(v) for d in ast.walk(fn) if isinstance(d, ast.Dict)
                      for k, v in zip(d.keys, d.values) if getattr(k, "value", None) == "lineage"]
    assert lineage_values == ["lineage_for(tid)"]


# ------------------------------------------------------------------------------ align_hits stamp
def _ref_world(tmp_path):
    """A 4-reference DB (md5 -> seq / header) and one ASV identical to the retired-id genome's."""
    import random
    rnd = random.Random(7)
    seqs = ["".join(rnd.choice("ACGT") for _ in range(120)) for _ in range(4)]
    gids = [("562.1", "Escherichia coli"), ("900001.5", "Escherichia coli old id"),
            ("900099.1", "Deletedus taxon"), ("2173.4", "Methanobrevibacter smithii")]
    md5s = [f"m{i}" for i in range(4)]
    (tmp_path / "ref.json").write_text(json.dumps(dict(zip(md5s, seqs))))
    (tmp_path / "ref_id.json").write_text(json.dumps({m: header(g, o) for m, (g, o) in zip(md5s, gids)}))
    (tmp_path / "asvs.fasta").write_text(f">asv1\n{seqs[1]}\n")
    (tmp_path / "midas.csv").write_text(MIDAS_HEADER)


def _run_align_hits(tmp_path, monkeypatch, out):
    for k in ("DB_MD5_SEQ", "DB_MD5_ID", "TAXONOMY_CSV", "REF_BLOB", "REF_OFF", "REF_LEN"):
        monkeypatch.setattr(P, k, getattr(P, k))             # main() rebinds them: restore after
    monkeypatch.setattr(AH, "detect_hardware",
                        lambda path=".": AH.Hardware(cuda=False, metal=False, n_cores=1,
                                                     free_disk_gb=100.0))
    monkeypatch.setattr(sys, "argv", [
        "align_hits.py", "--force-backend", "cpu", "--workers", "1", "--k2", "4",
        "--prefilter-k", "4", "--min-ref-len", "50", "--fasta", str(tmp_path / "asvs.fasta"),
        "--taxonomy-csv", str(tmp_path / "midas.csv"), "--ref-db", str(tmp_path / "ref.json"),
        "--ref-id-db", str(tmp_path / "ref_id.json"), "--outdir", str(out)])
    AH.main()


def test_align_hits_stamps_the_dump_at_the_top_level(mini, tmp_path, monkeypatch):
    _ref_world(tmp_path)
    out = tmp_path / "out"
    _run_align_hits(tmp_path, monkeypatch, out)
    sel = json.load(open(out / "method_selection.json"))
    assert list(sel)[-2:] == ["taxdump", "lineage_unresolved"]
    assert sel["taxdump"] == NT.taxdump_stamp(TRIO) and NT.stamp_is_current_rule(sel["taxdump"])
    assert sel["lineage_unresolved"] == {"n_taxids": 1, "taxids": [900099]}
    assert "taxdump" not in sel["params"] and "run_stats" in sel
    hits = json.load(open(out / "asv_top20_alignment_hits.json"))
    assert set(hits) == {"asv1"}                               # no meta key in the hits JSON
    top = hits["asv1"]["top20"]
    assert top[0]["genome_id"] == "900001.5" and top[0]["taxon_id"] == 900001
    assert top[0]["lineage"] == ECOLI
    assert {h["genome_id"]: h["lineage"]["Kingdom"] for h in top}["2173.4"] == "Archaea"


def _no_alignment(monkeypatch):
    """Any reference load (the first alignment work of every producer) fails the test."""
    def boom(*a, **k):
        raise AssertionError("alignment work started after a taxdump refusal")
    monkeypatch.setattr(P, "load_references", boom)


def test_align_hits_refuses_before_aligning_without_merged(mini, tmp_path, monkeypatch, capsys):
    """Refused before --outdir is created: no method_selection.json, no hits, no alignment."""
    _ref_world(tmp_path)
    out = tmp_path / "out"
    monkeypatch.setattr(P, "TAXDUMP_MERGED", str(tmp_path / "merged.dmp"))     # not there
    _no_alignment(monkeypatch)
    with pytest.raises(SystemExit) as ei:
        _run_align_hits(tmp_path, monkeypatch, out)
    assert ei.value.code == 2
    assert "No alignment was run" in capsys.readouterr().err
    assert not out.exists()


def test_a_refused_align_hits_rerun_leaves_a_finished_outdir_byte_identical(mini, tmp_path,
                                                                             monkeypatch, capsys):
    """A finished run, then a rerun into the same --outdir whose merged.dmp is missing: exit 2,
    and every file of the finished run (method_selection.json with its run_stats and taxdump
    stamp included) is byte-identical, with the same mtime."""
    _ref_world(tmp_path)
    out = tmp_path / "out"
    _run_align_hits(tmp_path, monkeypatch, out)
    sel = json.load(open(out / "method_selection.json"))
    assert "run_stats" in sel and NT.stamp_is_current_rule(sel["taxdump"])
    before = {f.name: (f.read_bytes(), f.stat().st_mtime_ns) for f in out.iterdir()}
    monkeypatch.setattr(P, "TAXDUMP_MERGED", str(tmp_path / "merged.dmp"))     # not there
    _no_alignment(monkeypatch)
    capsys.readouterr()
    with pytest.raises(SystemExit) as ei:
        _run_align_hits(tmp_path, monkeypatch, out)
    assert ei.value.code == 2 and "No alignment was run" in capsys.readouterr().err
    assert {f.name: (f.read_bytes(), f.stat().st_mtime_ns) for f in out.iterdir()} == before


def test_align_hits_explain_is_not_checked(tmp_path, monkeypatch):
    """--explain resolves no lineage: it runs (and writes its method_selection.json) without a
    taxdump, as before."""
    monkeypatch.setattr(P, "TAXDUMP_MERGED", str(tmp_path / "merged.dmp"))     # not there
    out = tmp_path / "out"
    monkeypatch.setattr(AH, "detect_hardware",
                        lambda path=".": AH.Hardware(cuda=False, metal=False, n_cores=1,
                                                     free_disk_gb=100.0))
    monkeypatch.setattr(sys, "argv", ["align_hits.py", "--force-backend", "cpu", "--explain",
                                      "--outdir", str(out)])
    AH.main()
    sel = json.load(open(out / "method_selection.json"))
    assert "taxdump" not in sel and "run_stats" not in sel


# ------------------------------------------------------------------------------ edlib main, gpu_align
def test_edlib_main_refuses_before_any_alignment_or_output(mini, tmp_path, monkeypatch, capsys):
    out = tmp_path / "out"
    monkeypatch.setattr(P, "TAXDUMP_MERGED", str(tmp_path / "merged.dmp"))     # not there
    _no_alignment(monkeypatch)
    monkeypatch.setattr(sys, "argv", ["edlib_biopython_hits.py", "--outdir", str(out),
                                      "--fasta", str(tmp_path / "none.fasta"), "--workers", "1"])
    with pytest.raises(SystemExit) as ei:
        P.main()
    assert ei.value.code == 2
    err = capsys.readouterr().err
    assert "No alignment was run" in err and "SAME NCBI dump" in err
    assert not out.exists()


def _gpu_align(monkeypatch):
    """gpu_align.py of this tree with a stand-in `cupy` (it compiles a CUDA kernel at import):
    nothing here touches a GPU. Its `edlib_biopython_hits` is this tree's (P)."""
    import types
    cupy = types.ModuleType("cupy")
    cupy.RawModule = lambda **kw: types.SimpleNamespace(get_function=lambda name: None)
    monkeypatch.setitem(sys.modules, "cupy", cupy)
    monkeypatch.setitem(sys.modules, "edlib_biopython_hits", P)
    spec = importlib.util.spec_from_file_location("gpu_align_worktree_nogpu",
                                                  os.path.join(TREE, "gpu_align.py"))
    G = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(G)
    assert os.path.dirname(os.path.abspath(G.__file__)) == TREE
    assert G.P is P and G.cp is cupy
    return G


def test_gpu_align_full_refuses_before_any_alignment(mini, tmp_path, monkeypatch, capsys):
    """--full checks the trio first (exit 2, before the references load or the kernel runs);
    without --full (the self-test, which resolves no lineage) it is not checked."""
    pytest.importorskip("Bio")           # gpu_align.main imports Bio.Align first
    G = _gpu_align(monkeypatch)
    monkeypatch.setattr(P, "TAXDUMP_MERGED", str(tmp_path / "merged.dmp"))     # not there
    _no_alignment(monkeypatch)
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["gpu_align.py", "--full", "--outdir", str(out)])
    with pytest.raises(SystemExit) as ei:
        G.main()
    assert ei.value.code == 2 and "No alignment was run" in capsys.readouterr().err
    assert not out.exists()
    monkeypatch.setattr(sys, "argv", ["gpu_align.py"])
    with pytest.raises(AssertionError, match="alignment work started"):
        G.main()                         # no taxdump check: straight to the references


# ------------------------------------------------------------------------------ deployment_stats
def _deployment_stats():
    path = os.path.join(TREE, "deployment_d100", "deployment_stats.py")
    spec = importlib.util.spec_from_file_location("deployment_stats_worktree", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _no_merged_dump(tmp_path):
    """A directory with the mini dump's nodes.dmp and names.dmp and NO merged.dmp."""
    d = tmp_path / "no_merged"
    d.mkdir()
    for f in ("nodes.dmp", "names.dmp"):
        (d / f).write_text(open(os.path.join(MINI, f)).read())
    return d


def test_deployment_stats_resolves_retired_ids_by_name(monkeypatch):
    """The trio is ncbi_taxdump.taxdump_paths() of deployment_stats' own tree, the dump the
    selection and E3 read (here PRGR_TAXDUMP_DIR = the mini dump)."""
    DS = _deployment_stats()
    assert os.path.dirname(os.path.dirname(os.path.abspath(DS.__file__))) == TREE
    assert DS._ncbi_taxdump() is NT
    assert not hasattr(DS, "TAXDUMP_NODES")              # no pinned live-tree paths any more
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    assert DS.taxdump_files() == TRIO
    recs = {"a": {"selected": [{"genome_id": "900001.5", "taxon_id": 900001},
                               {"genome_id": "900004.1", "taxon_id": 900004},
                               {"genome_id": "900099.1", "taxon_id": 900099}]}}
    lin = DS.Lineages("selection", recs)
    assert lin.taxdump == TRIO and lin.taxdb is NT.load_taxdb(*TRIO)
    assert lin.taxdb.oldtaxid2newtaxid[900001] == 562
    assert lin.lineage("900001.5")["phylum"] == "Pseudomonadota"
    assert lin.lineage("900001.5")["domain"] == "Bacteria"
    assert lin.lineage("900004.1")["domain"] == "Archaea"
    assert lin.lineage("900099.1") is None
    res = DS.cross_phylum({"a": ["900001.5", "900004.1", "900099.1"]}, lin)
    assert res["n>=3"]["resolved"] == 1 and res["all_multi"]["bacteria_archaea"] == 1
    assert res["all_multi"]["partially_resolved"] == 1


def test_deployment_stats_main_counts_a_retired_id_member_and_stamps_the_dump(tmp_path,
                                                                               monkeypatch, capsys):
    """main() on a tiny selection (--taxon-source selection: the default 'index' reads the live
    tree's index.parquet), the dump at PRGR_TAXDUMP_DIR = the mini dump, --out under tmp_path.
    Each multi-genome merge resolves only through a retired id (900001 -> 562 E. coli,
    900004 -> 2173 M. smithii), so before merged.dmp was read both would have left the
    denominator; the stats JSON stamps the dump it read, beside cross_phylum."""
    DS = _deployment_stats()
    assert os.path.dirname(os.path.dirname(os.path.abspath(DS.__file__))) == TREE
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)

    def sel_rec(*gids):
        return {"n_selected": len(gids), "tier": "species" if gids else None, "flags": [],
                "selected": [{"genome_id": g, "taxon_id": int(g.split(".")[0])} for g in gids]}

    sel = tmp_path / "sel.json"
    sel.write_text(json.dumps({"_meta": {}, "a": sel_rec("900001.5", "2173.4"),
                               "b": sel_rec("900004.1", "28901.1", "900099.1"),
                               "c": sel_rec("562.1"), "d": sel_rec()}))
    out = tmp_path / "stats" / "out.json"
    monkeypatch.setattr(sys, "argv", ["deployment_stats.py", "--selection", str(sel),
                                      "--out", str(out), "--taxon-source", "selection"])
    DS.main()
    st = json.load(open(out))
    assert (st["n_asvs"], st["answered"], st["abstained"]) == (4, 3, 1)
    cp = st["cross_phylum"]
    assert (cp["n=2"]["multi_genome_merges"], cp["n=2"]["resolved"], cp["n=2"]["cross_phylum"]) == (1, 1, 1)
    assert (cp["n>=3"]["multi_genome_merges"], cp["n>=3"]["resolved"], cp["n>=3"]["cross_phylum"]) == (1, 1, 1)
    assert cp["all_multi"]["resolved"] == 2 and cp["all_multi"]["unresolved"] == 0
    assert cp["all_multi"]["bacteria_archaea"] == 2 and cp["all_multi"]["partially_resolved"] == 1
    assert st["taxdump"] == NT.taxdump_stamp(TRIO) and NT.stamp_is_current_rule(st["taxdump"])
    keys = list(st)
    assert keys.index("taxdump") == keys.index("cross_phylum") + 1
    assert "xphylum n=2 1/1 (100.0%)" in capsys.readouterr().out


def test_deployment_stats_refuses_a_dump_without_merged_before_writing(tmp_path, monkeypatch):
    DS = _deployment_stats()
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(_no_merged_dump(tmp_path)))
    sel = tmp_path / "sel.json"
    sel.write_text(json.dumps({"_meta": {}, "a": {"n_selected": 0, "selected": [], "tier": None}}))
    out = tmp_path / "stats" / "out.json"
    monkeypatch.setattr(sys, "argv", ["deployment_stats.py", "--selection", str(sel),
                                      "--out", str(out), "--taxon-source", "selection"])
    with pytest.raises(SystemExit) as ei:
        DS.main()
    assert "no merged.dmp" in ei.value.code and ei.value.code.endswith("Nothing was written.")
    assert not out.parent.exists()


def test_deployment_stats_loads_its_own_tree_s_ncbi_taxdump_beside_another(monkeypatch):
    """With ANOTHER tree's ncbi_taxdump holding the name (a mixed process), deployment_stats
    loads this tree's file by path beside it, so taxdump_paths() looks in this tree's root."""
    import types
    other = types.ModuleType("ncbi_taxdump")
    other.__file__ = "/elsewhere/ncbi_taxdump.py"
    monkeypatch.setitem(sys.modules, "ncbi_taxdump", other)
    DS = _deployment_stats()
    name = "_ncbi_taxdump_of_" + re.sub(r"\W", "_", TREE)
    had = name in sys.modules
    try:
        mod = DS._ncbi_taxdump()
        assert mod is not other and mod is sys.modules[name]
        assert os.path.abspath(mod.__file__) == os.path.join(TREE, "ncbi_taxdump.py")
        assert mod.ROOT == TREE and DS._ncbi_taxdump() is mod
    finally:
        if not had:
            sys.modules.pop(name, None)


# ------------------------------------------------------------------------------ write_mapping_provenance
def _write_mapping_provenance(monkeypatch):
    """write_mapping_provenance.py of THIS tree, loaded by path under a private name. In the full
    suite an earlier test (test_af_gate_levels puts the live tree first on sys.path, then
    test_build_e3 imports write_mapping_provenance) leaves the LIVE tree's copy in sys.modules
    under the plain name, so a plain import here would test the live code. Its own imports
    (ncbi_taxdump, pfunc_estimator, select_references) are pinned to this tree's while it loads."""
    for name, mod in (("ncbi_taxdump", NT), ("pfunc_estimator", PF), ("select_references", SR)):
        monkeypatch.setitem(sys.modules, name, mod)
    spec = importlib.util.spec_from_file_location("write_mapping_provenance_worktree",
                                                  os.path.join(TREE, "write_mapping_provenance.py"))
    W = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(W)
    for m in (W, W.NT, W.P, W.S):
        assert os.path.dirname(os.path.abspath(m.__file__)) == TREE, m.__file__
    assert W.NT is NT and W.P is PF and W.S is SR
    return W


def _provenance_world(tmp_path, tag, anchor):
    """hits + selection (asv1's anchor `anchor`, asv2's 28901.1) + a build dir with its manifest;
    the argv of write_mapping_provenance for them."""
    def sel_rec(gid):
        return {"tier": "species", "best_identity": 0.99, "flags": [], "n_selected": 1,
                "asv_len": 4, "decisions": [], "selected": [
                    {"genome_id": gid, "taxon_id": int(gid.split(".")[0]), "organism": "o",
                     "identity": 0.99, "role": "anchor"}]}

    hits = tmp_path / "hits.json"
    hits.write_text(json.dumps({"asv1": {"top20": []}, "asv2": {"top20": []}}))
    sel = tmp_path / f"sel_{tag}.json"
    sel.write_text(json.dumps({"_meta": {}, "asv1": sel_rec(anchor), "asv2": sel_rec("28901.1")}))
    gdir = tmp_path / f"g_{tag}"
    gdir.mkdir()
    (gdir / "synthetic_genome_manifest.json").write_text(json.dumps(
        {"_meta": {}, "asv1": {"status": "built"}, "asv2": {"status": "built"}}))
    argv = ["w.py", "--hits", str(hits), "--selection", str(sel), "--genome-dir", str(gdir),
            "--gene-cache", str(tmp_path / "none.json"), "--genome-cache-dir", str(tmp_path / "none"),
            "--record-depth", "100", "--alignment-script", "align_hits.py"]
    return gdir, argv


def test_mapping_summary_gains_the_current_anchor_taxon_id_only_with_a_retired_anchor(tmp_path,
                                                                                     monkeypatch):
    """asv_mapping_summary.csv keeps anchor_taxon_id (the BV-BRC id) and adds
    anchor_taxon_id_current beside it only when some anchor's id is retired (merged.dmp only).
    mapping_provenance.json stamps the dump whose merged.dmp was read (any anchor with an id)."""
    W = _write_mapping_provenance(monkeypatch)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    cols = {}
    for tag, anchor in (("retired", "900001.5"), ("plain", "562.1")):
        gdir, argv = _provenance_world(tmp_path, tag, anchor)
        monkeypatch.setattr(sys, "argv", argv)
        W.main()
        rows = list(csv.DictReader(open(gdir / "asv_mapping_summary.csv")))
        cols[tag] = list(rows[0])
        if tag == "retired":
            assert [(r["anchor_taxon_id"], r["anchor_taxon_id_current"]) for r in rows] == \
                [("900001", "562"), ("28901", "28901")]
        prov = json.load(open(gdir / "mapping_provenance.json"))
        assert prov["taxdump"] == NT.taxdump_stamp(TRIO) and NT.stamp_is_current_rule(prov["taxdump"])
        assert list(prov).index("taxdump") == list(prov).index("inputs") + 1
    i = cols["retired"].index("anchor_taxon_id")
    assert cols["retired"][i + 1] == "anchor_taxon_id_current"
    assert cols["plain"] == [c for c in cols["retired"] if c != "anchor_taxon_id_current"]


def test_mapping_provenance_without_anchor_ids_reads_no_dump(tmp_path, monkeypatch):
    """No anchor with a taxon id (all abstained): no dump is read, no 'taxdump' key, as before."""
    W = _write_mapping_provenance(monkeypatch)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(tmp_path / "nowhere"))     # would refuse if read
    gdir, argv = _provenance_world(tmp_path, "abst", "562.1")
    sel_path = argv[argv.index("--selection") + 1]
    sel = json.load(open(sel_path))
    for a in ("asv1", "asv2"):
        sel[a].update(n_selected=0, selected=[], tier=None)
    open(sel_path, "w").write(json.dumps(sel))
    monkeypatch.setattr(sys, "argv", argv)
    W.main()
    prov = json.load(open(gdir / "mapping_provenance.json"))
    assert "taxdump" not in prov
    assert "anchor_taxon_id_current" not in next(csv.DictReader(open(gdir / "asv_mapping_summary.csv")))


@pytest.mark.parametrize("dump", ["no_merged", "none"])
def test_mapping_provenance_refuses_without_merged_and_writes_nothing(tmp_path, monkeypatch, dump):
    W = _write_mapping_provenance(monkeypatch)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", str(_no_merged_dump(tmp_path) if dump == "no_merged"
                                               else tmp_path / "nowhere"))
    gdir, argv = _provenance_world(tmp_path, "refused", "900001.5")
    before = sorted(os.listdir(gdir))
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit) as ei:
        W.main()
    msg = ei.value.code
    assert msg.startswith(f"[provenance] REFUSED: {gdir}: ") and msg.endswith("Nothing was written.")
    assert ("no merged.dmp" if dump == "no_merged" else "no nodes.dmp / names.dmp") in msg
    assert sorted(os.listdir(gdir)) == before == ["synthetic_genome_manifest.json"]


# ------------------------------------------------------------------------------ concordance
def _concordance(monkeypatch, tmp_path):
    """concordance.py of this tree, its MiDAS CSV moved into tmp_path (REPO), run in tmp_path."""
    spec = importlib.util.spec_from_file_location("concordance_worktree",
                                                  os.path.join(TREE, "concordance.py"))
    C = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(C)
    assert os.path.dirname(os.path.abspath(C.__file__)) == TREE
    repo = tmp_path / "repo"
    (repo / "model_inputs").mkdir(parents=True)
    (repo / "model_inputs" / "taxonomy.csv").write_text(
        "seq,Genus,Family,Order,Class,Phylum,rel_ab\n"
        "asv1,Escherichia,Enterobacteriaceae,Enterobacterales,Gammaproteobacteria,Proteobacteria,0.5\n")
    monkeypatch.setattr(C, "REPO", repo)
    run = tmp_path / "run"
    run.mkdir()
    (run / "asv_top20_hits.json").write_text(json.dumps(
        {"asv1": {"asv_len": 250, "best_cosine": 0.99,
                  "top20": [{"taxon_id": 900001}, {"taxon_id": 900099}]}}))
    for f in ("nodes.dmp", "names.dmp"):          # never an empty directory: taxopy downloads
        (run / f).write_text(open(os.path.join(MINI, f)).read())
    monkeypatch.chdir(run)
    return C, run


def test_concordance_refuses_a_cwd_without_merged_before_taxopy_loads(tmp_path, monkeypatch):
    """nodes.dmp and names.dmp in the working directory, no merged.dmp: refused before taxopy
    loads anything (its TaxDb is a trap here), worded 'no merged.dmp', nothing written."""
    C, run = _concordance(monkeypatch, tmp_path)
    before = sorted(os.listdir(run))

    def no_load(*a, **k):
        raise AssertionError("taxopy.TaxDb was called before the refusal")
    monkeypatch.setattr(C.taxopy, "TaxDb", no_load)
    with pytest.raises(SystemExit) as ei:
        C.main()
    msg = ei.value.code
    assert msg.startswith("[concordance] REFUSED: ") and msg.endswith("Nothing was written.")
    assert f"no merged.dmp beside them (none in {run}; refused before taxopy loads them)" in msg
    assert "an empty merged.dmp" not in msg
    assert sorted(os.listdir(run)) == before                     # no csv, no json


def test_concordance_refuses_an_empty_merged_dmp_by_name(tmp_path, monkeypatch):
    """An EMPTY merged.dmp beside nodes.dmp and names.dmp: taxopy loads it (an empty retired-id
    map) and the refusal says so, rather than 'no merged.dmp'; nothing written."""
    C, run = _concordance(monkeypatch, tmp_path)
    (run / "merged.dmp").write_text("")
    before = sorted(os.listdir(run))
    with pytest.raises(SystemExit) as ei:
        C.main()
    msg = ei.value.code
    assert f"an empty merged.dmp ({run / 'merged.dmp'}: no retired taxon id in it)" in msg
    assert "no merged.dmp" not in msg and msg.endswith("Nothing was written.")
    assert sorted(os.listdir(run)) == before


def test_concordance_refuses_a_taxdb_loaded_without_merged(tmp_path, monkeypatch):
    """The check after the load (a TaxDb with no merged.dmp, e.g. a download without one): a
    stand-in TaxDb, since the working directory's own files are refused before taxopy runs."""
    import types
    C, run = _concordance(monkeypatch, tmp_path)
    (run / "merged.dmp").write_text(open(TRIO[2]).read())       # passes the check before the load
    monkeypatch.setattr(C.taxopy, "TaxDb", lambda **kw: types.SimpleNamespace(
        _nodes_dmp="N.dmp", _names_dmp="M.dmp", _merged_dmp=None, oldtaxid2newtaxid=None))
    with pytest.raises(SystemExit) as ei:
        C.load_taxdb()
    assert ei.value.code.startswith("[concordance] REFUSED: N.dmp and M.dmp come with no "
                                    "merged.dmp (taxopy loaded them without one)")


def test_concordance_gives_a_retired_id_its_current_lineage(tmp_path, monkeypatch, capsys):
    C, run = _concordance(monkeypatch, tmp_path)
    (run / "merged.dmp").write_text(open(TRIO[2]).read())
    assert C.load_taxdb().oldtaxid2newtaxid[900001] == 562
    C.main()
    row = next(csv.DictReader(open(run / "asv_concordance.csv")))
    assert row["besthit_genus"] == "Escherichia" and row["genus_best_concordant"] == "True"
    assert row["phylum_best_concordant"] == "True"               # Pseudomonadota ~ Proteobacteria
    src = open(os.path.join(TREE, "concordance.py")).read()
    assert "except Exception" not in src and "except TaxidError:" in src
