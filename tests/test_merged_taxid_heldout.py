"""The held-out (self-exclusion) rule of the region-validation benchmark under NCBI's retired
taxon ids (the merged.dmp fix, 2026-12-28).

Pinned here:

* ``_common.current_taxid`` / ``taxid_set`` map a retired id to its current id from merged.dmp
  alone (no taxopy), and all ten ``_common`` copies define the helper identically;
* every taxon-id comparison of the held-out rule maps BOTH sides: score_taxacc
  (filter_self_hits and the three self flags), score_genecap (exclude_self_record,
  best_nonself_identity), diagnose_self_recovery._is_self, prefetch_universe._filtered_hits,
  pfunc_e3_gate_review_recompute.my_exclude, picrust2_comparison depth_probe_eval and
  mag_validation/score_mag.exclude_hits; the inline copies agree with exclude_self_record;
* a record WITHOUT retired ids gives exactly what the raw-id rule gave;
* the frozen panel builders keep the taxdump WITHOUT merged.dmp (select_10k's own TaxDb,
  ``_common._get_taxdb(merged=False)`` for select_kmeans / select_random / two_panel), and always
  the shipped dump (``_common.FROZEN_TAXDUMP_*``), whatever PRGR_TAXDUMP_DIR says;
* ``_common.current_taxid`` reads ids by ncbi_taxdump.as_taxid's rule (integral floats too);
* ``_common.repair_hit_lineages`` gives exactly what ncbi_taxdump.LineageRepair gives, every
  scorer repairs the hits it re-selects from right after loading them (executed for
  prefetch_universe, genecap_tau0995.stream_hits and picrust2_comparison/prfba_selection), and
  build_variant_selection stamps the repair it made;
* ``_common.selection_repair_refusal`` (one helper in every copy) refuses an include selection
  without the lineage-repair stamp or stamped with another dump (ncbi_taxdump.same_dump's rule);
  score_taxacc, score_genecap and diagnose_self_recovery call it before any output is written
  (score_taxacc after checking the dump, score_genecap before the PGFam cache and the hits);
* ``_common`` honours PRGR_TAXDUMP_DIR at import and keys its TaxDb / lineage caches by path;
* every copy of a script family is byte-identical to its master (sha256).

The scripts put the LIVE tree (~/Documents/prFBA) on sys.path and import _common,
score_genecap and select_references by bare name. Every module here is therefore loaded BY FILE
PATH from this worktree with those bare names pre-seeded in sys.modules (worktree copies), each
module's own binding is checked (``__file__`` under the worktree), and sys.path / sys.modules are
restored after every load, so no live module and no leaked entry reaches this or another test.

Only tests/fixtures/taxdump_mini is read: 900001 -> 562 (Escherichia coli, species),
900003 -> 561 (Escherichia), 900004 -> 2173 (an archaeon); 900099 is a deleted taxon;
83333 is the K-12 strain under 562 (a different id, never merged into it).
"""
import ast
import contextlib
import copy
import hashlib
import importlib.util
import inspect
import json
import os
import shutil
import sys
import types

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(HERE)
LIVE = os.path.realpath(os.path.expanduser("~/Documents/prFBA"))
MINI = os.path.join(HERE, "fixtures", "taxdump_mini")

RV_TREES = ("region_validation", "region_validation_d100", "region_validation_d100_legacy",
            "region_validation_kmeans", "region_validation_kmeans_d100",
            "region_validation_kmeans_d100_legacy", "region_validation_random",
            "region_validation_random_d100", "region_validation_random_d100_legacy")
COMMON_COPIES = [f"{t}/scripts/_common.py" for t in RV_TREES] + ["manuscript_figures/rv/_common.py"]
MASTER = "region_validation_d100/scripts/_common.py"

# the bare names the scripts import; emptied before and restored after every load
BARE = ("_common", "select_references", "prefetch_gene_families", "mag_skani_hits",
        "score_genecap", "score_taxacc", "diagnose_self_recovery", "prefetch_universe")


# ------------------------------------------------------------------------------ loading
def _in_tree(mod):
    f = os.path.realpath(mod.__file__)
    assert f.startswith(os.path.realpath(TREE) + os.sep), f"{mod.__name__} came from {f}"
    return mod


_EXECED = []


def _exec(name, relpath):
    """Load TREE/relpath as module `name`, registered in sys.modules first so the scripts'
    bare imports bind it (only inside _isolated, which unregisters it again)."""
    spec = importlib.util.spec_from_file_location(name, os.path.join(TREE, relpath))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    _EXECED.append(name)
    spec.loader.exec_module(mod)
    return _in_tree(mod)


@contextlib.contextmanager
def _isolated():
    """sys.path and the BARE entries of sys.modules as they were, and none of the modules
    loaded inside left registered (the tests keep their own references)."""
    saved_path = list(sys.path)
    saved = {k: sys.modules[k] for k in BARE if k in sys.modules}
    for k in BARE:
        sys.modules.pop(k, None)
    del _EXECED[:]
    try:
        yield
    finally:
        sys.path[:] = saved_path
        for k in set(BARE) | set(_EXECED):
            sys.modules.pop(k, None)
        sys.modules.update(saved)


class _Tree:
    pass


_LOADED = {}


def tree_modules(tree):
    """The worktree modules of one region_validation tree (loaded once per session)."""
    if tree in _LOADED:
        return _LOADED[tree]
    m = _Tree()
    with _isolated():
        m.SR = _exec("select_references", "select_references.py")
        m.PF = _exec("prefetch_gene_families", "prefetch_gene_families.py")
        m.C = _exec("_common", f"{tree}/scripts/_common.py")
        m.SG = _exec("score_genecap", f"{tree}/scripts/score_genecap.py")
        m.ST = _exec("score_taxacc", f"{tree}/scripts/score_taxacc.py")
        m.DG = _exec("diagnose_self_recovery", f"{tree}/scripts/diagnose_self_recovery.py")
        m.PU = _exec("prefetch_universe", f"{tree}/scripts/prefetch_universe.py")
        dp = f"{tree}/picrust2_comparison/scripts/depth_probe_eval.py"
        m.DP = _exec(f"depth_probe_eval__{tree}", dp) if os.path.exists(os.path.join(TREE, dp)) else None
        rr = f"{tree}/scripts/pfunc_e3_gate_review_recompute.py"
        m.RR = (_exec(f"pfunc_e3_gate_review_recompute__{tree}", rr)
                if os.path.exists(os.path.join(TREE, rr)) else None)
    # each script bound the worktree copies, never a live module
    assert m.SG.C is m.C and m.ST.C is m.C and m.DG.C is m.C and m.PU._common is m.C
    assert m.SG.SR is m.SR and m.ST.SR is m.SR and m.PU.S is m.SR and m.PU.PF is m.PF
    if m.DP is not None:
        assert m.DP.C is m.C and m.DP.SG is m.SG and m.DP.ST is m.ST and m.DP.SR is m.SR
    if m.RR is not None:
        assert m.RR.C is m.C and m.RR.S is m.SG and m.RR.SR is m.SR
    _LOADED[tree] = m
    return m


def _with_common(name, relpath, common_tree="region_validation", extra=()):
    """A script that imports region_validation/scripts/_common (and `extra` root modules)."""
    key = (name, relpath)
    if key in _LOADED:
        return _LOADED[key]
    with _isolated():
        _exec("select_references", "select_references.py")
        for e in extra:
            _exec(e, f"{e}.py")
        C = _exec("_common", f"{common_tree}/scripts/_common.py")
        mod = _exec(name, relpath)
    assert mod._common is C
    _LOADED[key] = (mod, C)
    return mod, C


def _nt():
    """This tree's ncbi_taxdump, loaded by file path under its own name (the scripts cannot
    import it: they put the live tree first on sys.path)."""
    if "ncbi_taxdump__wt" not in _LOADED:
        spec = importlib.util.spec_from_file_location("ncbi_taxdump__wt",
                                                      os.path.join(TREE, "ncbi_taxdump.py"))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _LOADED["ncbi_taxdump__wt"] = _in_tree(mod)
    return _LOADED["ncbi_taxdump__wt"]


def _mini_paths():
    return tuple(os.path.join(MINI, n) for n in ("nodes.dmp", "names.dmp", "merged.dmp"))


def _point_at_mini(monkeypatch, C):
    """Point one loaded _common at the mini dump, with fresh merged / TaxDb / lineage caches."""
    monkeypatch.setattr(C, "TAXDUMP_NODES", os.path.join(MINI, "nodes.dmp"))
    monkeypatch.setattr(C, "TAXDUMP_NAMES", os.path.join(MINI, "names.dmp"))
    monkeypatch.setattr(C, "TAXDUMP_MERGED", os.path.join(MINI, "merged.dmp"))
    # the frozen panel path reads its own constants (never PRGR_TAXDUMP_DIR): never the live dump here
    monkeypatch.setattr(C, "FROZEN_TAXDUMP_NODES", os.path.join(MINI, "nodes.dmp"))
    monkeypatch.setattr(C, "FROZEN_TAXDUMP_NAMES", os.path.join(MINI, "names.dmp"))
    monkeypatch.setattr(C, "_MERGED_CACHE", {})
    monkeypatch.setattr(C, "_TAXDB", None)
    monkeypatch.setattr(C, "_TAXDB_NO_MERGED", None)
    monkeypatch.setattr(C, "_LIN_CACHE", {})
    monkeypatch.setattr(C, "_LIN_CACHE_NO_MERGED", {})
    return C


@pytest.fixture(params=["region_validation_d100", "region_validation"])
def rv(request, monkeypatch):
    """d100 and the depth-20 tree (the two prefetch_universe / diagnose / depth_probe copies)."""
    m = tree_modules(request.param)
    _point_at_mini(monkeypatch, m.C)
    return m


@pytest.fixture
def d100(monkeypatch):
    m = tree_modules("region_validation_d100")
    _point_at_mini(monkeypatch, m.C)
    return m


# ------------------------------------------------------------------------------ records
TAU = 0.987
SRC = "562.3"


def H(gid, ident, taxon="prefix"):
    t = int(gid.split(".")[0]) if taxon == "prefix" else taxon
    return {"rank": 0, "genome_id": gid, "taxon_id": t, "identity": ident,
            "align_score": round(ident * 500, 1), "aligned_len": 250, "edlib_identity": ident}


def rec(*hits):
    return {"asv_len": 250, "best_identity": 1.0, "midas_taxonomy": "", "rel_ab": 0.0,
            "top20": [dict(h, rank=i) for i, h in enumerate(hits, 1)]}


# the source genome, its taxon under the current id AND under a retired id, a strain (another
# id, kept), another species, a deleted id; 900001.5 is what the raw-id rule leaked
RETIRED = rec(H("562.3", 1.0), H("562.5", 0.95), H("900001.5", 0.95), H("28901.1", 0.94),
              H("900099.2", 0.93), H("83333.4", 0.92))
KEPT = ["28901.1", "900099.2", "83333.4"]
# no retired id anywhere: a hit without taxon_id, one at tau, one of another archaeal species
RETIRED_FREE = rec(H("562.3", 1.0), H("562.5", 0.99), H("28901.1", 0.987), H("28901.7", 0.95),
                   H("2173.2", 0.94), H("561.9", 0.93, taxon=None), H("83333.4", 0.92))


def gids(hits):
    return [str(h["genome_id"]) for h in hits]


# The raw-id rule as it stood before 2026-12-28 (score_genecap.exclude_self_record and
# score_taxacc.filter_self_hits at a4fc044), the reference for retired-free records.
def raw_genecap_kept(top, src_gid, src_tid, tau=TAU):
    kept = []
    for h in top:
        hid = str(h.get("genome_id")) if h.get("genome_id") is not None else None
        htid = h.get("taxon_id")
        ident = h.get("identity")
        if hid is not None and hid == src_gid:
            continue
        if src_tid is not None and htid is not None and int(htid) == src_tid:
            continue
        if ident is not None and ident >= tau:
            continue
        kept.append(h)
    return kept


def raw_taxacc_kept(top, src_gid, src_tid, tau=TAU):
    return [h for h in top if not (str(h.get("genome_id")) == str(src_gid)
                                   or (src_tid is not None and h.get("taxon_id") == src_tid)
                                   or (h.get("identity") or 0.0) >= tau)]


def raw_best_nonself(top, src_gid, src_tid):
    best = None
    for h in top:
        if str(h.get("genome_id")) == src_gid:
            continue
        if src_tid is not None and h.get("taxon_id") is not None and int(h["taxon_id"]) == src_tid:
            continue
        if h.get("identity") is not None and (best is None or h["identity"] > best):
            best = h["identity"]
    return best


# ------------------------------------------------------------------------------ the helper
def test_modules_are_the_worktree_copies_and_loading_leaks_nothing(d100):
    for mod in (d100.C, d100.SG, d100.ST, d100.DG, d100.PU, d100.DP, d100.RR, d100.SR, d100.PF):
        _in_tree(mod)
    # score_genecap puts the live tree first on sys.path when imported; _isolated undoes it
    before_path, before_mods = list(sys.path), {k: sys.modules.get(k) for k in BARE}
    with _isolated():
        sys.modules["_common"], sys.modules["select_references"] = d100.C, d100.SR
        again = _exec("score_genecap", "region_validation_d100/scripts/score_genecap.py")
        assert os.path.realpath(sys.path[0]) == LIVE and again.C is d100.C
    assert sys.path == before_path and {k: sys.modules.get(k) for k in BARE} == before_mods


def test_current_taxid_and_taxid_set(rv, monkeypatch):
    C = rv.C
    monkeypatch.setitem(sys.modules, "taxopy", None)      # the helper never imports taxopy
    assert C.current_taxid(900001) == 562 and C.current_taxid("900001") == 562
    assert C.current_taxid(" 900003 ") == 561 and C.current_taxid(900004) == 2173
    assert C.current_taxid(562) == 562 and C.current_taxid("562") == 562
    assert C.current_taxid(83333) == 83333               # a strain id is not its species
    assert C.current_taxid(900099) == 900099             # deleted: in neither file, passes
    for bad in (None, True, False, "", "abc", "562.3", "562.0", 562.5, float("nan"),
                float("inf"), [562]):
        assert C.current_taxid(bad) is None, bad
    import numpy as np
    assert C.current_taxid(np.int64(900001)) == 562
    # an integral float is that id (a pandas int column with NaN holds ids as floats)
    assert C.current_taxid(562.0) == 562 and C.current_taxid(900001.0) == 562
    assert C.current_taxid(np.float64(900001.0)) == 562 and C.taxid_set(900001.0) == {562}
    assert C.taxid_set(900001) == {562} and C.taxid_set("900001") == {562}
    assert C.taxid_set(None) == frozenset() and C.taxid_set("abc") == frozenset()
    assert C.taxid_set([900001, 562, None, "x", 28901]) == {562, 28901}
    assert C.taxid_set({900003, 900004}) == {561, 2173}
    assert isinstance(C.taxid_set(562), frozenset)
    assert list(C._MERGED_CACHE) == [os.path.join(MINI, "merged.dmp")]


def test_current_taxid_refuses_a_missing_merged_dmp(d100, monkeypatch, tmp_path):
    C = d100.C
    monkeypatch.setattr(C, "TAXDUMP_MERGED", str(tmp_path / "merged.dmp"))
    with pytest.raises(C.MergedDmpMissing) as e:
        C.current_taxid(562)
    assert not isinstance(e.value, FileNotFoundError)
    with pytest.raises(C.MergedDmpMissing):
        C._get_taxdb()
    with pytest.raises(C.MergedDmpMissing):               # never all-None lineages instead
        C.lineage_for(562)
    with pytest.raises(C.MergedDmpMissing):               # nor a held-out rule on raw ids
        d100.SG.exclude_self_record(RETIRED, SRC, 562)


def test_merged_chains_resolve_once_and_loops_refuse(d100, monkeypatch, tmp_path):
    C = d100.C
    p = tmp_path / "merged.dmp"
    p.write_text("10\t|\t20\t|\n20\t|\t30\t|\n")
    monkeypatch.setattr(C, "TAXDUMP_MERGED", str(p))
    assert C.current_taxid(10) == 30 and C.current_taxid(20) == 30 and C.current_taxid(30) == 30
    q = tmp_path / "loop.dmp"
    q.write_text("10\t|\t20\t|\n20\t|\t10\t|\n")
    monkeypatch.setattr(C, "TAXDUMP_MERGED", str(q))
    with pytest.raises(ValueError):
        C.current_taxid(10)


HELPER_NAMES = ("TAXID_RULE", "MergedDmpMissing", "_require_merged", "_merged_map", "_as_taxid",
                "current_taxid", "taxid_set", "_taxdump_key", "_get_taxdb", "lineage_for",
                "REPAIR_RULE", "_HIT_LIST", "_lineage_is_empty", "_hit_taxid",
                "repair_record_lineages", "repair_hit_lineages", "_file_stamp",
                "lineage_repair_report", "lineage_repair_is_current",
                "_TAXDUMP_DIR", "TAXDUMP_NODES", "TAXDUMP_NAMES", "TAXDUMP_MERGED",
                "FROZEN_TAXDUMP_NODES", "FROZEN_TAXDUMP_NAMES", "_taxdump_stamp", "_DUMP_FILES",
                "_same_dump", "_dump_text", "selection_repair_refusal")


def _segments(rel):
    """{name: source} of the helper's functions, classes and assignments in one _common copy."""
    src = open(os.path.join(TREE, rel)).read()
    out = {}
    for node in ast.parse(src).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in HELPER_NAMES:
            out[node.name] = ast.get_source_segment(src, node)
        elif isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            for t in targets:
                if getattr(t, "id", None) in HELPER_NAMES:
                    out[t.id] = ast.get_source_segment(src, node)
    return out


def _sha_without(rel, prefixes):
    """sha256 of a file with the lines that start with `prefixes` dropped."""
    lines = open(os.path.join(TREE, rel), "rb").read().splitlines(keepends=True)
    return hashlib.sha256(b"".join(l for l in lines if not l.startswith(prefixes))).hexdigest()


def test_every_common_copy_defines_the_same_helper():
    ref = _segments(MASTER)
    assert set(ref) == set(HELPER_NAMES)
    for rel in COMMON_COPIES:
        assert _segments(rel) == ref, rel
    # the default taxdump is the live tree's (PRGR_TAXDUMP_DIR unset), merged.dmp beside nodes.dmp
    assert ref["_TAXDUMP_DIR"] == ('_TAXDUMP_DIR = os.environ.get("PRGR_TAXDUMP_DIR") or '
                                   '"/home/freiburger/Documents/prFBA"')
    # the frozen panel path: the shipped dump, a constant (no PRGR_TAXDUMP_DIR)
    assert ref["FROZEN_TAXDUMP_NODES"] == 'FROZEN_TAXDUMP_NODES = "/home/freiburger/Documents/prFBA/nodes.dmp"'
    assert ref["FROZEN_TAXDUMP_NAMES"] == 'FROZEN_TAXDUMP_NAMES = "/home/freiburger/Documents/prFBA/names.dmp"'


@pytest.mark.parametrize("rel", COMMON_COPIES)
def test_common_copies_are_byte_identical_but_for_their_tree_lines(rel):
    """The whole file, not only the helper: only the tree's own BASE (and the renderers' FIGS)
    line differs from the master."""
    assert _sha_without(rel, (b"BASE = ", b"FIGS = ")) == _sha_without(MASTER, (b"BASE = ", b"FIGS = "))
    lines, ref = open(os.path.join(TREE, rel)).read().splitlines(), open(os.path.join(TREE, MASTER)).read().splitlines()
    assert len(lines) == len(ref)
    assert all(a.startswith(("BASE = ", "FIGS = ")) for a, b in zip(ref, lines) if a != b)


# ------------------------------------------------------------------------------ script families
D20_TREES = ("region_validation", "region_validation_kmeans", "region_validation_random")
D100_TREES = tuple(t for t in RV_TREES if t not in D20_TREES)
PANEL_ORIG = ("region_validation", "region_validation_d100", "region_validation_d100_legacy")
PANEL_KR = tuple(t for t in RV_TREES if t not in PANEL_ORIG)
# (file under each tree, the trees whose copies must be byte-identical; the first is the master)
FAMILIES = [
    ("scripts/score_taxacc.py", ("region_validation_d100",) + tuple(t for t in RV_TREES if t != "region_validation_d100")),
    ("scripts/score_genecap.py", ("region_validation_d100",) + tuple(t for t in RV_TREES if t != "region_validation_d100")),
    ("scripts/select_10k.py", ("region_validation_d100",) + tuple(t for t in RV_TREES if t != "region_validation_d100")),
    ("scripts/strategy_tradeoff.py", ("region_validation_d100",) + tuple(t for t in RV_TREES if t != "region_validation_d100")),
    ("scripts/build_variant_selection.py", ("region_validation_d100",) + tuple(t for t in RV_TREES if t != "region_validation_d100")),
    ("scripts/prefetch_universe.py", D100_TREES),
    ("scripts/prefetch_universe.py", D20_TREES),
    ("scripts/diagnose_self_recovery.py", D100_TREES),
    ("scripts/diagnose_self_recovery.py", D20_TREES),
    ("scripts/build_truth.py", PANEL_ORIG[1:] + PANEL_ORIG[:1]),
    ("scripts/build_truth.py", PANEL_KR),
    ("picrust2_comparison/scripts/depth_probe_eval.py", ("region_validation_d100", "region_validation")),
    ("picrust2_comparison/scripts/prfba_selection.py", ("region_validation_d100", "region_validation")),
]


def _sha(rel):
    return hashlib.sha256(open(os.path.join(TREE, rel), "rb").read()).hexdigest()


@pytest.mark.parametrize("rel, trees", FAMILIES,
                         ids=[f"{r.rsplit('/', 1)[1]}-{len(t)}-{t[0]}" for r, t in FAMILIES])
def test_script_family_copies_are_byte_identical(rel, trees):
    want = _sha(f"{trees[0]}/{rel}")
    for t in trees[1:]:
        assert _sha(f"{t}/{rel}") == want, f"{t}/{rel} differs from {trees[0]}/{rel}"


def test_family_partitions_cover_every_tree_and_share_the_rule():
    """The partitions cover all nine trees, and the two partitions of a split family carry
    the same held-out rule (the functions are identical; only other lines differ)."""
    for name in ("score_taxacc", "score_genecap", "select_10k", "strategy_tradeoff",
                 "build_variant_selection", "prefetch_universe", "diagnose_self_recovery",
                 "build_truth"):
        trees = [t for r, ts in FAMILIES if r == f"scripts/{name}.py" for t in ts]
        assert sorted(trees) == sorted(RV_TREES), name
    for rel, fns in (("scripts/prefetch_universe.py", ("_filtered_hits",)),
                     ("scripts/diagnose_self_recovery.py", ("_taxon", "_is_self"))):
        def fn_src(path):
            src = open(os.path.join(TREE, path)).read()
            return {n.name: ast.get_source_segment(src, n) for n in ast.parse(src).body
                    if isinstance(n, ast.FunctionDef) and n.name in fns}
        assert fn_src(f"region_validation_d100/{rel}") == fn_src(f"region_validation/{rel}")
        assert len(fn_src(f"region_validation/{rel}")) == len(fns)


# ------------------------------------------------------------------------------ held-out rule
@pytest.mark.parametrize("src_tid", [562, "562", 900001, {562}, frozenset({900001, 12345})])
def test_held_out_rule_drops_the_old_id_of_the_source_taxon(rv, src_tid):
    SG, ST = rv.SG, rv.ST
    out, n_removed = SG.exclude_self_record(RETIRED, SRC, src_tid)
    assert gids(out["top20"]) == KEPT and n_removed == 3
    assert [h["rank"] for h in out["top20"]] == [1, 2, 3] and out["best_identity"] == 0.94
    assert RETIRED["top20"][2]["rank"] == 3                  # the input record is untouched
    kept, removed = ST.filter_self_hits(RETIRED, SRC, src_tid, TAU)
    assert gids(kept) == KEPT and gids(removed) == ["562.3", "562.5", "900001.5"]
    sel, nrem = ST.exclude_self_selection(RETIRED, SRC, src_tid, TAU)
    assert nrem == 3 and "900001.5" not in gids(sel.get("selected") or [])
    assert SG.best_nonself_identity(RETIRED, SRC, src_tid) == 0.94
    # what the raw-id rule did with an int source: the retired-id hit survived (the leak)
    assert "900001.5" in gids(raw_genecap_kept(RETIRED["top20"], SRC, 562))
    assert raw_best_nonself(RETIRED["top20"], SRC, 562) == 0.95


def test_no_source_taxon_means_no_taxon_match(rv):
    for src_tid in (None, set(), "MAG"):
        out, n = rv.SG.exclude_self_record(RETIRED, SRC, src_tid)
        assert gids(out["top20"]) == ["562.5", "900001.5", "28901.1", "900099.2", "83333.4"]
        kept, _ = rv.ST.filter_self_hits(RETIRED, SRC, src_tid, TAU)
        assert gids(kept) == ["562.5", "900001.5", "28901.1", "900099.2", "83333.4"]
        assert rv.SG.best_nonself_identity(RETIRED, SRC, src_tid) == 0.95


def test_self_flags_count_the_old_id(rv):
    ST, DG = rv.ST, rv.DG
    only_old = rec(H("900001.5", 0.99), H("28901.1", 0.94))
    sel = {"selected": [{"genome_id": "900001.5", "taxon_id": 900001, "role": "anchor"},
                        {"genome_id": "28901.1", "taxon_id": 28901}], "n_selected": 2}
    for src_tid in (562, {562}):
        assert ST.self_in_top20(only_old, SRC, src_tid)
        assert ST.self_selected(sel, SRC, src_tid)
        assert ST.self_is_anchor(sel, SRC, src_tid) is True
    other = {"selected": [{"genome_id": "28901.1", "taxon_id": 28901}], "n_selected": 1}
    assert not ST.self_in_top20(rec(H("28901.1", 0.94), H("83333.4", 0.9)), SRC, 562)
    assert not ST.self_selected(other, SRC, 562) and ST.self_is_anchor(other, SRC, 562) is False
    assert ST.self_is_anchor(sel, SRC, None) is False and not ST.self_in_top20(only_old, SRC, None)
    assert DG._is_self("900001.5", SRC, 562) and DG._is_self("562.9", SRC, 562)
    assert DG._is_self("562.3", SRC, None)
    assert not DG._is_self("83333.4", SRC, 562) and not DG._is_self("28901.1", SRC, 562)
    assert not DG._is_self("900001.5", SRC, None)


def _parity(m, record, src_gid, src_tid):
    """Every inline copy of the rule against score_genecap.exclude_self_record on one record."""
    excl, n = m.SG.exclude_self_record(record, src_gid, src_tid)
    want = gids(excl["top20"])
    kept, _ = m.ST.filter_self_hits(record, src_gid, src_tid, TAU)
    assert sorted(gids(kept)) == sorted(want)
    key = f"{src_gid}__V4"
    pu = m.PU._filtered_hits({key: record})
    assert sorted(gids(pu[key]["top20"]) if key in pu else []) == sorted(want)
    first = next((i for i, h in enumerate(record["top20"], 1) if str(h["genome_id"]) in set(want)), None)
    if m.DP is not None:
        assert m.DP.first_survivor_rank(record["top20"], src_gid, src_tid, TAU) == first
    if m.RR is not None:
        mk, removed = m.RR.my_exclude(record["top20"], src_gid, m.RR.taxid_prefix(src_gid), TAU)
        assert gids(mk) == want
        assert removed == set(gids(record["top20"])) - set(want)
    return want, n


def test_inline_rule_copies_agree(rv):
    assert _parity(rv, RETIRED, SRC, 562) == (KEPT, 3)
    assert _parity(rv, RETIRED, "900001.5", 900001) == (KEPT, 3)    # the source under its old id
    want, n = _parity(rv, RETIRED_FREE, SRC, 562)
    assert want == ["28901.7", "2173.2", "561.9", "83333.4"] and n == 3
    everything_removed = rec(H("562.3", 1.0), H("900001.2", 0.9))
    assert _parity(rv, everything_removed, SRC, 562) == ([], 2)


def test_retired_free_records_keep_the_raw_rule(rv):
    """Byte-identity of the default: without retired ids the mapped rule is the raw-id rule."""
    m, top = rv, RETIRED_FREE["top20"]
    for src_gid, src_tid in ((SRC, 562), ("28901.1", 28901), ("2173.2", 2173), (SRC, None)):
        out, n = m.SG.exclude_self_record(RETIRED_FREE, src_gid, src_tid)
        raw = raw_genecap_kept(top, src_gid, src_tid)
        assert sorted(gids(out["top20"])) == sorted(gids(raw)) and n == len(top) - len(raw)
        kept, removed = m.ST.filter_self_hits(RETIRED_FREE, src_gid, src_tid, TAU)
        assert gids(kept) == gids(raw_taxacc_kept(top, src_gid, src_tid))
        assert m.SG.best_nonself_identity(RETIRED_FREE, src_gid, src_tid) == \
            raw_best_nonself(top, src_gid, src_tid)
        assert m.ST.self_in_top20(RETIRED_FREE, src_gid, src_tid) == any(
            str(h["genome_id"]) == src_gid or (src_tid is not None and h["taxon_id"] == src_tid)
            for h in top)
        for h in top:
            g = str(h["genome_id"])
            raw_self = g == src_gid or (src_tid is not None and m.DG._taxon(g) == src_tid)
            assert m.DG._is_self(g, src_gid, src_tid) == raw_self


def test_score_genecap_domain_resolves_a_retired_source(d100, monkeypatch):
    monkeypatch.setattr(d100.SG, "_DOMAIN_CACHE", {})
    assert d100.SG.domain_for(900001) == d100.SG.domain_for(562) == "Bacteria"
    assert d100.SG.domain_for(900004) == "Archaea" and d100.SG.domain_for(900099) is None


# ------------------------------------------------------------------------------ lineage paths
def test_lineage_for_merged_default_and_frozen_path(d100):
    C = d100.C
    ecoli = C.lineage_for(562)
    assert ecoli["Species"] == "Escherichia coli" and ecoli["Genus"] == "Escherichia"
    assert C.lineage_for(900001) == ecoli and C.lineage_for("900001") == ecoli
    assert C.lineage_for(900003)["Genus"] == "Escherichia"
    assert set(C.lineage_for(900099).values()) == {None}            # deleted: unresolved
    # the frozen panel path: no merged.dmp, a retired id is all-None, its own TaxDb + cache
    assert set(C.lineage_for(900001, merged=False).values()) == {None}
    assert C.lineage_for(562, merged=False) == ecoli
    assert C._get_taxdb(merged=False) is not C._get_taxdb()
    assert C._get_taxdb(merged=False).oldtaxid2newtaxid is None
    assert C._get_taxdb().oldtaxid2newtaxid[900001] == 562
    assert 900001 in C._LIN_CACHE[C._taxdump_key()]
    assert 900001 in C._LIN_CACHE_NO_MERGED[C._taxdump_key(merged=False)]


def test_frozen_panel_builders_keep_the_no_merged_gate(monkeypatch):
    # select_random (imports region_validation/scripts/_common): a retired id stays inadmissible
    SRND, C = _with_common("select_random__wt", "random_panel/select_random.py")
    _point_at_mini(monkeypatch, C)
    monkeypatch.setattr(SRND, "_LIN", {})
    assert SRND.lineage(900001) is None
    assert SRND.lineage(562)["species"] == "Escherichia coli"
    assert C._TAXDB is None                                         # the merged TaxDb was never built
    # select_kmeans (imports torch: checked by its source) asks for the same frozen TaxDb
    for rel in ("kmeans_panel/select_kmeans.py", "random_panel/select_random.py"):
        fn = next(n for n in ast.parse(open(os.path.join(TREE, rel)).read()).body
                  if isinstance(n, ast.FunctionDef) and n.name == "lineage")
        calls = [c for c in ast.walk(fn) if isinstance(c, ast.Call)
                 and getattr(c.func, "attr", None) == "_get_taxdb"]
        assert len(calls) == 1 and [(k.arg, k.value.value) for k in calls[0].keywords] == [
            ("merged", False)], rel
    # the two_panel scripts re-derive the clustering mask through select_kmeans.lineage
    for rel in ("two_panel/figdata_space.py", "two_panel/knn_density.py"):
        assert "ok = {t for t in tids if SK.lineage(t) is not None}" in open(os.path.join(TREE, rel)).read()


def test_select_10k_keeps_its_own_no_merged_taxdb(d100):
    import taxopy
    for t in RV_TREES:
        rel = f"{t}/scripts/select_10k.py"
        calls = [c for c in ast.walk(ast.parse(open(os.path.join(TREE, rel)).read()))
                 if isinstance(c, ast.Call) and getattr(c.func, "attr", None) == "TaxDb"]
        assert len(calls) == 1 and sorted(k.arg for k in calls[0].keywords) == [
            "names_dmp", "nodes_dmp"], rel
        # the shipped dump's files (verify2#3), never _common.TAXDUMP_* (PRGR_TAXDUMP_DIR)
        assert {k.arg: ast.unparse(k.value) for k in calls[0].keywords} == {
            "nodes_dmp": "_common.FROZEN_TAXDUMP_NODES", "names_dmp": "_common.FROZEN_TAXDUMP_NAMES"}, rel
    with _isolated():
        sys.modules["_common"] = d100.C
        S10 = _exec("select_10k__wt", "region_validation_d100/scripts/select_10k.py")
    assert S10._common is d100.C
    nomerged = taxopy.TaxDb(nodes_dmp=os.path.join(MINI, "nodes.dmp"),
                            names_dmp=os.path.join(MINI, "names.dmp"))
    assert S10.lineage_with_fallback(900001, nomerged, {}) is None   # dropped, as when shipped
    assert S10.lineage_with_fallback(562, nomerged, {})["species"] == "Escherichia coli"
    # the gate matters: with merged.dmp the retired id would have been admitted
    assert S10.lineage_with_fallback(900001, d100.C._get_taxdb(), {}) is not None


class _FakeTaxopy:
    """A stand-in taxopy module whose TaxDb only records the files it was asked for (a test of
    which dump the frozen path opens must never load the real one)."""

    def __init__(self):
        self.calls = []
        fake = self

        class TaxDb:
            def __init__(self, **kw):
                fake.calls.append(kw)
                self.kw = kw
        self.TaxDb = TaxDb


def test_frozen_panel_path_ignores_prgr_taxdump_dir(monkeypatch, tmp_path):
    """verify2#3: with PRGR_TAXDUMP_DIR set, the merged-aware path follows it while the frozen
    panel path (_get_taxdb(merged=False), select_10k's TaxDb) reads the shipped dump."""
    live = ("/home/freiburger/Documents/prFBA/nodes.dmp", "/home/freiburger/Documents/prFBA/names.dmp")
    for env in (str(tmp_path), MINI, None):
        if env:
            monkeypatch.setenv("PRGR_TAXDUMP_DIR", env)
        else:
            monkeypatch.delenv("PRGR_TAXDUMP_DIR", raising=False)
        with _isolated():      # the master (every copy defines these lines identically: above)
            C = _exec("_common", MASTER)
        assert (C.FROZEN_TAXDUMP_NODES, C.FROZEN_TAXDUMP_NAMES) == live, env
        assert C._taxdump_key(merged=False) == live
        if env:
            assert C._taxdump_key()[0] == os.path.join(env, "nodes.dmp")
    # the TaxDb the frozen path builds is of FROZEN_TAXDUMP_* (a fake taxopy: nothing is loaded)
    fake = _FakeTaxopy()
    monkeypatch.setitem(sys.modules, "taxopy", fake)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    with _isolated():
        C = _exec("_common", MASTER)
    db = C._get_taxdb(merged=False)
    assert fake.calls == [{"nodes_dmp": live[0], "names_dmp": live[1]}] and db.kw == fake.calls[0]
    assert C._TAXDB_NO_MERGED[0] == live and C._TAXDB is None
    # repointing the frozen constants (as _point_at_mini does) is what moves it
    monkeypatch.setattr(C, "FROZEN_TAXDUMP_NODES", os.path.join(MINI, "nodes.dmp"))
    monkeypatch.setattr(C, "FROZEN_TAXDUMP_NAMES", os.path.join(MINI, "names.dmp"))
    C._get_taxdb(merged=False)
    assert fake.calls[-1] == {"nodes_dmp": os.path.join(MINI, "nodes.dmp"),
                              "names_dmp": os.path.join(MINI, "names.dmp")}


# ------------------------------------------------------------------------------ other copies
def test_review_recompute_refuses_a_catalogue_without_the_marker(d100):
    RR = d100.RR
    stamp = {"nodes": {"path": "n"}, "names": {"path": "m"}, "merged": {"path": "g"}}
    assert RR.catalogue_taxonomy_refusal({"_meta": {"taxdump": dict(stamp, taxid_rule="ncbi-merged-v1")}}) is None
    for bad in ({}, {"_meta": {}}, {"_meta": {"taxdump": dict(stamp, merged=None)}},
                {"_meta": {"taxdump": stamp}},                                  # 12-25 trial: no marker
                {"_meta": {"taxdump": dict(stamp, merged=None, taxid_rule="ncbi-merged-v1")}},
                {"_meta": {"taxdump": dict(stamp, taxid_rule="ncbi-merged-v0")}}):
        msg = RR.catalogue_taxonomy_refusal(bad)
        assert msg and "Nothing was written." in msg and RR.CATF in msg
        # rebuilt into a new file beside it, never in place, and read through the variable
        new = RR.rebuilt_catalogue_path(RR.CATF)
        assert new != RR.CATF and new.endswith(".ncbi-merged-v1.json")
        assert f"--out {new}" in msg and f"PRGR_PGFAM_CATALOGUE={new}" in msg


def test_score_mag_exclusion_maps_both_sides(monkeypatch):
    SM, C = _with_common("score_mag__wt", "mag_validation/score_mag.py", extra=("mag_skani_hits",))
    _point_at_mini(monkeypatch, C)
    hits = [{"ref": "562.3", "ani": 100.0}, {"ref": "562.5", "ani": 92.0},
            {"ref": "900001.5", "ani": 91.0}, {"ref": "28901.1", "ani": 85.0},
            {"ref": "83333.4", "ani": 96.0}, {"ref": "2173.2", "ani": 80.0}]
    for src_tid in (562, 900001, {562}):
        assert [h["ref"] for h in SM.exclude_hits(hits, "562.3", src_tid)] == ["28901.1", "2173.2"]
    assert [h["ref"] for h in SM.exclude_hits(hits, "562.3", None)] == [
        "562.5", "900001.5", "28901.1", "2173.2"]
    # retired-free: the raw rule
    free = [h for h in hits if h["ref"] != "900001.5"]
    raw = [h for h in free if h["ref"] != "562.3" and SM.src_taxon(h["ref"]) != 562 and h["ani"] < 95]
    assert SM.exclude_hits(free, "562.3", 562) == raw


@pytest.mark.parametrize("rel", ["old_asv_comparison/compare_old_mappings.py",
                                 "old_asv_comparison/expand_comparison.py"])
def test_old_asv_comparison_maps_prefixes_and_refuses_without_merged(rel, tmp_path):
    with _isolated():
        mod = _exec("oldasv__" + os.path.basename(rel)[:-3], rel)
    db = mod.load_taxdb(MINI)
    assert mod.current_prefix("900001", db) == "562" and mod.current_prefix("900003", db) == "561"
    assert mod.current_prefix("562", db) == "562" and mod.current_prefix("900099", db) == "900099"
    assert mod.current_prefix("MAG_1", db) == "MAG_1"
    assert {mod.current_prefix(g.split(".")[0], db) for g in ("562.3", "900001.5")} == {"562"}
    for n in ("nodes.dmp", "names.dmp"):
        shutil.copy(os.path.join(MINI, n), tmp_path / n)
    with pytest.raises(SystemExit) as e:
        mod.load_taxdb(tmp_path)
    assert "merged.dmp" in str(e.value) and "Nothing was written." in str(e.value)


# ------------------------------------------------------------------------------ the id rule, one rule
def test_current_taxid_is_ncbi_taxdumps_rule(rv):
    """_common._as_taxid / current_taxid and ncbi_taxdump.as_taxid / current_taxid agree on
    every kind of value (the two are kept in lockstep), and the markers are one string."""
    import numpy as np
    NT, C = _nt(), rv.C
    merged = NT.load_merged(os.path.join(MINI, "merged.dmp"))
    vals = [None, True, False, "", " ", "abc", "562.3", "562.0", " 900001 ", "900001", 900001, 562,
            83333, 900099, 562.0, 900001.0, 562.5, -1.0, float("nan"), float("inf"),
            np.float64(562.0), np.float64(900001.0), np.float32(562.0), np.float64("nan"),
            np.int64(900001), np.int32(562), [562], b"562", {562}]
    for v in vals:
        assert C._as_taxid(v) == NT.as_taxid(v), v
        assert C.current_taxid(v) == NT.current_taxid(v, merged), v
    assert C.TAXID_RULE == NT.TAXID_RULE
    if rv.RR is not None:
        assert rv.RR.TAXID_RULE == NT.TAXID_RULE


# ------------------------------------------------------------------------------ hit lineage repair
def _lin(**ranks):
    out = {r: None for r in ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")}
    out.update({k.capitalize(): v for k, v in ranks.items()})
    return out


def _repair_records():
    """Every case of the repair rule, on the mini dump's ids."""
    E = _lin()
    return {
        "562.3__V4": {"asv_len": 250, "best_identity": 0.95, "top20": [
            dict(H("900001.5", 0.95), lineage=dict(E)),                    # retired species id
            dict(H("900002.5", 0.94), lineage={}),                         # retired strain id
            H("900003.5", 0.93),                                           # retired genus id, no lineage key
            dict(H("900004.5", 0.92, taxon=None), lineage=None),           # no taxon_id: the prefix
            dict(H("900099.2", 0.91), lineage=dict(E)),                    # deleted, not retired
            dict(H("562.5", 0.90), lineage=dict(E)),                       # current id, empty: kept
            dict(H("900001.7", 0.89), lineage=_lin(species="as stored")),  # retired, not empty: kept
        ], "top100": [dict(H("900004.1", 0.88), lineage={})]},              # any top<N> list
        "28901.1__V4": {"asv_len": 250, "top20": [
            dict(H("28901.1", 1.0), lineage=_lin(species="Salmonella enterica"))]},
        "_meta": {"note": "not a hit record"},
    }


def test_repair_equals_ncbi_taxdump_lineage_repair(d100):
    NT, C = _nt(), d100.C
    recs = _repair_records()
    before = copy.deepcopy(recs)
    lr = NT.LineageRepair(paths=NT.taxdump_paths(MINI), log=None)
    want = lr.repair(recs)
    got = dict(recs)
    n = C.repair_hit_lineages(got)
    assert got == want and n == lr.n_hits_repaired == 5
    assert recs == before                                   # no input object was modified
    assert got["28901.1__V4"] is recs["28901.1__V4"] and got["_meta"] is recs["_meta"]
    db = NT.load_taxdb(*_mini_paths())
    top = got["562.3__V4"]["top20"]
    for h, t in zip(top[:4], (900001, 900002, 900003, 900004)):
        assert h["lineage"] == NT.lineage_or_none(t, db) == C.lineage_for(NT.current_taxid(
            t, NT.load_merged(_mini_paths()[2]))), t
        assert h["lineage"] is not C.lineage_for(NT.current_taxid(t, NT.load_merged(_mini_paths()[2])))
    assert top[0]["lineage"]["Species"] == "Escherichia coli" and top[0]["taxon_id"] == 900001
    assert top[2]["lineage"]["Genus"] == "Escherichia" and top[2]["lineage"]["Species"] is None
    assert top[3]["lineage"]["Kingdom"] == "Archaea" and top[3]["taxon_id"] is None
    assert got["562.3__V4"]["top100"][0]["lineage"]["Species"] == "Methanobrevibacter smithii"
    for i in (4, 5, 6):                                      # deleted / current / not empty: as stored
        assert top[i] is recs["562.3__V4"]["top20"][i]
    # the per-record form (streamed hits) gives the same record and count
    one, k = C.repair_record_lineages(recs["562.3__V4"])
    assert one == got["562.3__V4"] and k == 5 and recs == before
    assert C.repair_record_lineages(recs["28901.1__V4"])[0] is recs["28901.1__V4"]
    assert C.repair_record_lineages("x") == ("x", 0)


def test_repair_leaves_retired_free_records_untouched_without_taxopy(rv, monkeypatch):
    """Byte-identity of the default: with no retired id the records are the same objects, and
    neither taxopy nor the TaxDb is touched (merged.dmp alone is read)."""
    monkeypatch.setitem(sys.modules, "taxopy", None)
    C = rv.C
    recs = {"562.3__V4": RETIRED_FREE, "28901.1__V4": rec(dict(H("28901.1", 0.99), lineage=_lin(species="S e")))}
    got = dict(recs)
    assert C.repair_hit_lineages(got) == 0
    assert all(got[k] is recs[k] for k in recs) and C._TAXDB is None
    assert C.repair_record_lineages(RETIRED_FREE) == (RETIRED_FREE, 0)


def test_repaired_hits_select_one_species_in_the_exclude_reselection(rv, tmp_path):
    """The reviewer's case: the source is Salmonella; an E. coli hit under the current id (lineage
    stored) and one under a retired id (empty lineage). Unrepaired, the re-selection keeps E. coli
    twice; score_genecap.load_hits repairs the hits, and the re-selection keeps it once."""
    ecoli = rv.C.lineage_for(562)
    r = rec(dict(H("562.5", 0.95), lineage=dict(ecoli)), dict(H("900001.5", 0.95), lineage=_lin()))
    sel, _ = rv.ST.exclude_self_selection(r, "28901.1", 28901, TAU)
    assert sorted(gids(sel["selected"])) == ["562.5", "900001.5"]            # the double count
    p = tmp_path / "hits.json"
    p.write_text(json.dumps({"_meta": {"x": 1}, "28901.1__V4": r}))
    hits = rv.SG.load_hits(str(p))
    assert list(hits) == ["28901.1__V4"]
    assert hits["28901.1__V4"]["top20"][1]["lineage"] == ecoli
    assert hits["28901.1__V4"]["top20"][1]["taxon_id"] == 900001
    sel, _ = rv.ST.exclude_self_selection(hits["28901.1__V4"], "28901.1", 28901, TAU)
    assert gids(sel["selected"]) == ["562.5"] and sel["selected"][0]["species"] == "Escherichia coli"
    assert rv.SG.load_hits(str(tmp_path / "absent.json")) == {}


# ------------------------------------------------------------------------------ score_taxacc
def _stamp_cases(NT):
    lr = NT.LineageRepair(paths=NT.taxdump_paths(MINI), log=None)
    lr.repair({})
    good = lr.report()
    bad = [None, {}, {"rule": "x"}, dict(good, taxid_rule="ncbi-merged-v0"),
           dict(good, taxid_rule=None), dict(good, taxdump=None),
           dict(good, taxdump=dict(good["taxdump"], merged=None)),
           dict(good, taxdump=dict(good["taxdump"], taxid_rule=None)), "ncbi-merged-v1"]
    return good, bad


def test_lineage_repair_stamp_is_ncbi_taxdumps_rule(d100):
    NT, C = _nt(), d100.C
    good, bad = _stamp_cases(NT)
    mine = C.lineage_repair_report(4)
    assert mine["n_hits_repaired"] == 4 and mine["rule"] == C.REPAIR_RULE
    assert mine["taxdump"] == NT.taxdump_stamp(_mini_paths())     # the same stamp, the same files
    for r in [good, mine] + bad:
        assert C.lineage_repair_is_current(r) == NT.repair_is_current(r), r
    assert C.lineage_repair_is_current(good) and C.lineage_repair_is_current(mine)


def test_selection_refusal_requires_the_repair_stamp(rv):
    NT, C = _nt(), rv.C
    good, bad = _stamp_cases(NT)
    assert C.selection_repair_refusal({"lineage_repair": good, "knobs": {}}, "sel.json", "x") is None
    for meta in [None, {}, {"knobs": {}}, "ncbi-merged-v1"] + [{"lineage_repair": b} for b in bad]:
        msg = C.selection_repair_refusal(meta, "sel.json", "score_genecap")
        assert msg and msg.startswith("[score_genecap] refusing sel.json") and msg.endswith("Nothing was written.")
    # score_taxacc keeps no copy of its own: the one helper of _common
    assert not hasattr(rv.ST, "selection_repair_refusal")


def _restamp(stamp, **files):
    """A copy of a taxdump stamp with some files' stamps replaced."""
    return dict(stamp, **files)


def test_same_dump_is_ncbi_taxdumps_rule(rv, tmp_path):
    NT, C = _nt(), rv.C
    here = C._taxdump_stamp()
    assert here == NT.taxdump_stamp(_mini_paths())
    n = here["nodes"]
    cases = [here, None, {}, _restamp(here, nodes=dict(n, path="/elsewhere/nodes.dmp")),
             _restamp(here, nodes=dict(n, size=n["size"] + 1)),
             _restamp(here, nodes=dict(n, mtime_ns=n["mtime_ns"] + 1)),
             _restamp(here, merged=None), _restamp(here, merged=here["merged"]["path"]),
             _restamp(here, names=dict(here["names"], size=None)), {"nodes": "a", "names": "b", "merged": "c"}]
    for a in cases:
        for b in cases:
            assert C._same_dump(a, b) == NT.same_dump(a, b), (a, b)
    assert C._same_dump(cases[3], here)                    # another path, the same file content


def test_selection_refusal_requires_the_dump_this_common_reads(rv, monkeypatch, tmp_path):
    """verify1#5 / verify2#2: a stamp made from another dump is refused (both dumps named); a
    stamp of a symlinked copy of the same files is accepted (os.stat follows the link)."""
    NT, C = _nt(), rv.C
    good, _ = _stamp_cases(NT)
    assert C.selection_repair_refusal({"lineage_repair": good}, "sel.json", "score_taxacc") is None
    # 1. the same files through symlinks: accepted
    linked = tmp_path / "linked"
    linked.mkdir()
    for f in ("nodes.dmp", "names.dmp", "merged.dmp"):
        os.symlink(os.path.join(MINI, f), linked / f)
    lr = NT.LineageRepair(paths=NT.taxdump_paths(str(linked)), log=None)
    lr.repair({})
    assert lr.report()["taxdump"]["nodes"]["path"].startswith(str(linked))
    assert C.selection_repair_refusal({"lineage_repair": lr.report()}, "sel.json", "score_taxacc") is None
    # 2. another dump (a copy with another mtime): refused, naming both dumps
    other = tmp_path / "other"
    other.mkdir()
    for f in ("nodes.dmp", "names.dmp", "merged.dmp"):
        shutil.copy(os.path.join(MINI, f), other / f)
    os.utime(other / "merged.dmp", ns=(1, 1))
    lr = NT.LineageRepair(paths=NT.taxdump_paths(str(other)), log=None)
    lr.repair({})
    rep = lr.report()
    assert NT.repair_is_current(rep) and C.lineage_repair_is_current(rep)   # the marker alone passes
    msg = C.selection_repair_refusal({"lineage_repair": rep}, "sel.json", "score_taxacc")
    assert msg.startswith("[score_taxacc] refusing sel.json") and msg.endswith("Nothing was written.")
    assert str(other / "merged.dmp") in msg and os.path.join(MINI, "merged.dmp") in msg
    # 3. the same stamp, with this _common pointed at that dump: accepted
    for a, f in (("TAXDUMP_NODES", "nodes.dmp"), ("TAXDUMP_NAMES", "names.dmp"), ("TAXDUMP_MERGED", "merged.dmp")):
        monkeypatch.setattr(C, a, str(other / f))
    assert C.selection_repair_refusal({"lineage_repair": rep}, "sel.json", "score_taxacc") is None
    # 4. this _common's merged.dmp is missing: an explicit error, never a pass
    monkeypatch.setattr(C, "TAXDUMP_MERGED", str(tmp_path / "absent" / "merged.dmp"))
    with pytest.raises(C.MergedDmpMissing):
        C.selection_repair_refusal({"lineage_repair": rep}, "sel.json", "score_taxacc")


def _paths_into(monkeypatch, C, tmp_path):
    """Every PATHS entry of one _common moved under tmp_path (asserted), so a run() writes only there."""
    names = [a for a, v in vars(C.PATHS).items() if not a.startswith("_") and isinstance(v, str)]
    for a in names:
        monkeypatch.setattr(C.PATHS, a, str(tmp_path / ("p_" + os.path.basename(getattr(C.PATHS, a)))))
    for a in names:
        assert getattr(C.PATHS, a).startswith(str(tmp_path) + os.sep), a
    assert len(names) >= 20 and {"taxacc_jsonl", "taxacc_summary_json", "hits_json"} <= set(names)
    return names


TAXACC_OUTS = ("taxacc_jsonl", "concordance_long_csv", "asv_region_concordance_csv",
               "self_recovery_csv", "confusion_genus_csv", "ambiguity_csv", "taxacc_summary_json")


def test_score_taxacc_run_refuses_before_any_output_is_opened(rv, monkeypatch, tmp_path):
    C, ST = rv.C, rv.ST
    _paths_into(monkeypatch, C, tmp_path)
    truth = {"562.3__V4": {"src_genome_id": "562.3", "src_taxon_id": 562, "region": "V4",
                           "domain": "Bacteria", "truth_lineage": C.lineage_for(562)}}
    open(C.PATHS.truth_json, "w").write(json.dumps(truth))
    open(C.PATHS.hits_json, "w").write(json.dumps({"562.3__V4": RETIRED}))
    # 1. no merged.dmp: refused first, before the selection (not even valid JSON) is read
    open(C.PATHS.selection_out, "w").write("not json")
    monkeypatch.setattr(C, "TAXDUMP_MERGED", str(tmp_path / "no_merged.dmp"))
    with pytest.raises(C.MergedDmpMissing):
        ST.run(force=True)
    assert not any(os.path.exists(getattr(C.PATHS, a)) for a in TAXACC_OUTS)
    monkeypatch.setattr(C, "TAXDUMP_MERGED", os.path.join(MINI, "merged.dmp"))
    # 2. a selection without the stamp (made before the fix): refused, nothing written
    for meta in ({"knobs": {}}, {"lineage_repair": {"taxid_rule": "ncbi-merged-v0"}}):
        open(C.PATHS.selection_out, "w").write(json.dumps({"_meta": meta, "562.3__V4": {"selected": []}}))
        with pytest.raises(SystemExit) as e:
            ST.run(force=True)
        assert str(e.value).endswith("Nothing was written.")
        assert not any(os.path.exists(getattr(C.PATHS, a)) for a in TAXACC_OUTS)


def test_score_taxacc_run_checks_and_repairs_before_its_first_output(rv):
    """In run(): the dump preflight, the stamp refusal and the hit repair all come before the
    first output is opened, and the repair right after the hits are loaded."""
    src = inspect.getsource(rv.ST.run)
    first_out = src.index("open(PATHS.taxacc_jsonl")
    order = [src.index(s) for s in ("C._require_merged()", "C._get_taxdb()",
                                    "json.load(open(PATHS.selection_out))",
                                    "selection_repair_refusal(", "raise SystemExit(refusal)",
                                    "hits = json.load(open(PATHS.hits_json))",
                                    "C.repair_hit_lineages(hits)")]
    assert order == sorted(order) and order[-1] < first_out
    assert src.index("all(done(p) for p in outputs)") < order[0]    # a skip loads nothing


# ------------------------------------------------------------------------------ other scorers
def test_prefetch_universe_takes_no_taxon_match_without_a_source_taxon(rv):
    """As exclude_self_record: a source without a numeric taxon id drops no hit by taxon (a hit
    without a taxon id, or with a non-numeric one, is kept)."""
    r = rec(H("562.5", 0.95, taxon=None), H("28901.1", 0.94, taxon="x"), H("2173.1", 0.93))
    pu = rv.PU._filtered_hits({"MAG_1__V4": r})
    excl, n = rv.SG.exclude_self_record(r, "MAG_1", None)
    assert gids(pu["MAG_1__V4"]["top20"]) == gids(excl["top20"]) == ["562.5", "28901.1", "2173.1"]
    assert n == 0


def test_review_recompute_source_string_and_prefix_taxid_map_retired_ids(d100):
    RR = d100.RR
    top = [dict(H("28901.1", 0.99), lineage=_lin(species="Salmonella enterica")),
           dict(H("900001.5", 0.98), lineage=_lin(species="Escherichia coli")),   # source's taxon, old id
           dict(H("562.3", 0.97), lineage=_lin())]                               # the source, no species
    assert RR.source_species_string(top, "562.3", 562) == "Escherichia coli"
    assert RR.source_species_string(top, "562.3", None) is None      # only the genome matches
    assert RR.source_species_string(top[::-1], "562.3", 562) == "Escherichia coli"
    assert RR.source_species_string([], "562.3", 562) is None
    assert RR.source_species_string(top[:1], "28901.1", 28901) == "Salmonella enterica"
    nb = ["900001.5", "562.9", "83333.4", "28901.1", "MAG_1", "900003.1"]
    assert RR.n_src_prefix_taxid(nb, 562) == 2 and RR.n_src_prefix_taxid(nb, 561) == 1
    assert RR.n_src_prefix_taxid(nb, None) == 0 and RR.n_src_prefix_taxid({}, 562) == 0
    # work() uses them with the mapped source id
    w = inspect.getsource(RR.work)
    assert "src_cur = C.current_taxid(src_tid)" in w
    assert "src_str = source_species_string(top, src, src_cur)" in w
    assert '"nb_src_prefix_taxid": n_src_prefix_taxid(nb_ids, src_cur)' in w
    # main(): the catalogue refusal and merged.dmp before any read, the repair in the parent's feed
    m = inspect.getsource(RR.main)
    pre = max(m.index("sys.exit(refusal)"), m.index("C._require_merged()"))
    assert pre < m.index("gzip.open(CSV") and pre < m.index("open(HITS")
    feed = m[m.index("def feed():"):m.index("with mp.get_context")]
    assert feed.index("C.repair_record_lineages(v)") < feed.index("yield (k, v)")


@pytest.mark.parametrize("rel, load, repair, consumer", [
    ("region_validation_d100/scripts/prefetch_universe.py", "hits = json.load(open(_common.PATHS.hits_json))",
     "_common.repair_hit_lineages(hits)", "PF.candidate_genome_ids(hits"),
    ("region_validation/scripts/prefetch_universe.py", "hits = json.load(open(_common.PATHS.hits_json))",
     "_common.repair_hit_lineages(hits)", "PF.candidate_genome_ids(hits"),
    ("region_validation_d100/scripts/strategy_tradeoff.py", "hits = json.load(open(PATHS.hits_json))",
     "C.repair_hit_lineages(hits)", "GC.exclude_self_record(hr"),
    ("region_validation_d100/picrust2_comparison/scripts/depth_probe_eval.py",
     'hits = {k: v for k, v in hits.items() if k != "_meta" and isinstance(v, dict)}',
     "C.repair_hit_lineages(hits)", "SG.exclude_self_record(hr"),
    ("region_validation_d100/scripts/score_genecap.py", "hits = json.load(fh)",
     "C.repair_hit_lineages(hits)", "return hits"),
    ("region_validation_d100/scripts/build_variant_selection.py",
     'hits = {k: v for k, v in hits.items() if k != "_meta"}', "C.repair_hit_lineages(hits)",
     "SR.build_audit(hits"),
    ("region_validation_d100/scripts/genecap_tau0995.py", "for k, v in stream_items(PATHS.hits_json):",
     "C.repair_record_lineages(v)", "def first_hit_keys"),
    ("region_validation_d100/scripts/pfunc_e3_panel_gate.py", "for k, v in stream_items(PATHS.hits_json):\n            if k == \"_meta\"",
     "C.repair_record_lineages(v)", "yield (k, v)"),
])
def test_every_hit_loader_repairs_before_a_selection_reads(rel, load, repair, consumer):
    src = open(os.path.join(TREE, rel)).read()
    i = src.index(load)
    assert i < src.index(repair, i) < src.index(consumer, i), rel


def test_streamed_gate_scripts_read_hits_only_through_the_repair():
    tau = open(os.path.join(TREE, "region_validation_d100/scripts/genecap_tau0995.py")).read()
    assert tau.count("stream_items(PATHS.hits_json)") == 2        # stream_hits + first_hit_keys (keys only)
    assert tau.count("in stream_hits()") == 2
    gate = open(os.path.join(TREE, "region_validation_d100/scripts/pfunc_e3_panel_gate.py")).read()
    assert gate.count("stream_items(PATHS.hits_json)") == 2        # feed + first_hit_keys (keys only)
    # the provenance names the rule of score_genecap.exclude_self_record as it is now
    assert ('"hit_exclusion": "score_genecap.exclude_self_record: genome == source OR current NCBI "\n'
            '                         "taxid (merged.dmp) of the hit == current taxid of the source prefix OR "\n'
            '                         "identity >= tau",') in gate
    assert "prefix taxid == " not in gate
    assert "taxon_id == source" not in tau and "current NCBI taxid (merged.dmp)" in tau


def test_build_variant_selection_repairs_and_stamps_what_score_taxacc_requires(d100, monkeypatch, tmp_path):
    NT = _nt()
    with _isolated():
        sys.modules["_common"], sys.modules["select_references"] = d100.C, d100.SR
        BV = _exec("build_variant_selection__wt", "region_validation_d100/scripts/build_variant_selection.py")
    assert BV.C is d100.C and BV.SR is d100.SR
    ecoli = d100.C.lineage_for(562)
    r = rec(dict(H("562.5", 0.95), lineage=dict(ecoli)), dict(H("900001.5", 0.95), lineage=_lin()))
    hp, out = tmp_path / "hits.json", tmp_path / "sel.json"
    hp.write_text(json.dumps({"28901.1__V4": r}))
    monkeypatch.setattr(sys, "argv", ["build_variant_selection.py", "--hits", str(hp), "--out", str(out),
                                      "--window", "1.0", "--species-dedup"])
    BV.main()
    sel = json.load(open(out))
    rep = sel["_meta"]["lineage_repair"]
    assert rep["n_hits_repaired"] == 1 and NT.repair_is_current(rep)
    assert d100.C.selection_repair_refusal(sel["_meta"], str(out), "score_taxacc") is None
    assert gids(sel["28901.1__V4"]["selected"]) == ["562.5"]     # one E. coli, not two
    assert json.loads(hp.read_text()) == {"28901.1__V4": r}       # the hit file is not touched


# ------------------------------------------------------------------------------ the dump and caches
def test_common_reads_prgr_taxdump_dir_at_import(monkeypatch, tmp_path):
    for env, want in ((str(tmp_path), str(tmp_path)), (None, "/home/freiburger/Documents/prFBA")):
        if env:
            monkeypatch.setenv("PRGR_TAXDUMP_DIR", env)
        else:
            monkeypatch.delenv("PRGR_TAXDUMP_DIR", raising=False)
        with _isolated():
            C = _exec("_common", "region_validation_d100/scripts/_common.py")
        assert (C.TAXDUMP_NODES, C.TAXDUMP_NAMES, C.TAXDUMP_MERGED) == tuple(
            os.path.join(want, n) for n in ("nodes.dmp", "names.dmp", "merged.dmp"))
        if env:      # a directory without the dump is an error at first use, never the live dump
            with pytest.raises(C.MergedDmpMissing):
                C.current_taxid(562)
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI)
    with _isolated():
        C = _exec("_common", "region_validation_d100/scripts/_common.py")
    assert C.current_taxid(900001) == 562 and C.lineage_for(900003)["Genus"] == "Escherichia"


def test_taxdb_and_lineage_caches_follow_the_taxdump_paths(d100, monkeypatch, tmp_path):
    """A TaxDb and a lineage are never served for other files than TAXDUMP_* name now."""
    C = d100.C
    assert C.lineage_for(900001)["Species"] == "Escherichia coli"
    db = C._get_taxdb()
    assert C._TAXDB[0] == _mini_paths()
    empty = tmp_path / "merged.dmp"
    empty.write_text("")
    monkeypatch.setattr(C, "TAXDUMP_MERGED", str(empty))
    assert C.current_taxid(900001) == 900001
    assert set(C.lineage_for(900001).values()) == {None}          # not the cached E. coli lineage
    assert C._get_taxdb() is not db and C._get_taxdb().oldtaxid2newtaxid in (None, {})
    assert C.lineage_for(562)["Species"] == "Escherichia coli"
    monkeypatch.setattr(C, "TAXDUMP_MERGED", os.path.join(MINI, "merged.dmp"))
    assert C.lineage_for(900001)["Species"] == "Escherichia coli"
    nm = C._get_taxdb(merged=False)
    assert C._get_taxdb(merged=False) is nm and C._TAXDB_NO_MERGED[0] == _mini_paths()[:2]


def test_score_taxacc_run_scores_the_repaired_hits(rv, monkeypatch, tmp_path):
    """A whole run() on one amplicon, every path under tmp_path: the stamped include selection is
    accepted, and the exclude re-selections read the repaired hits. The source is a Salmonella;
    two tied E. coli neighbours remain, one under the retired id 900001 (empty stored lineage)
    and the K-12 strain id: one species, so the re-selection keeps one of them."""
    NT, C, ST, SR = _nt(), rv.C, rv.ST, rv.SR
    _paths_into(monkeypatch, C, tmp_path)
    sal = C.lineage_for(28901)
    r = rec(dict(H("28901.1", 0.99), lineage=dict(sal)),
            dict(H("900001.5", 0.95), lineage=_lin()),          # E. coli under the retired id
            dict(H("83333.4", 0.95), lineage=dict(C.lineage_for(83333))))   # tied with it
    key = "28901.9__V4"
    open(C.PATHS.hits_json, "w").write(json.dumps({key: r}))
    lr = NT.LineageRepair(paths=NT.taxdump_paths(MINI), log=None)
    repaired = lr.repair({key: r})
    inc = SR.select_representatives(repaired[key])
    open(C.PATHS.selection_out, "w").write(json.dumps({"_meta": {"lineage_repair": lr.report()}, key: inc}))
    open(C.PATHS.truth_json, "w").write(json.dumps({key: {
        "src_genome_id": "28901.9", "src_taxon_id": 28901, "region": "V4", "domain": "Bacteria",
        "truth_lineage": sal}}))
    ST.run(force=True)
    assert all(os.path.exists(getattr(C.PATHS, a)) for a in TAXACC_OUTS)
    row = json.loads(open(C.PATHS.taxacc_jsonl).readline())
    for sm in ("exclude_0.987", "exclude_0.995"):
        blk = row["self_modes"][sm]
        assert blk["n_removed_self"] == 1 and blk["n_selected"] == 1          # E. coli once
        assert blk["anchor"]["genome_id"] in ("83333.4", "900001.5")
        assert blk["anchor"]["lineage"]["Species"] == "Escherichia coli"
    assert json.loads(open(C.PATHS.hits_json).read()) == {key: r}     # the hit file is not touched
    # the control: the same run without the repair keeps E. coli twice (the double count)
    monkeypatch.setattr(C, "repair_hit_lineages", lambda hits: 0)
    ST.run(force=True)
    row = json.loads(open(C.PATHS.taxacc_jsonl).readline())
    assert row["self_modes"]["exclude_0.987"]["n_selected"] == 2


# ------------------------------------------------------------------------------ include-selection readers
def _salmonella_case(C):
    """The reviewer's case on one amplicon: the source is a Salmonella (28901.9); its own taxon
    (28901.1), then two tied E. coli neighbours, one under the retired id 900001 with an EMPTY
    stored lineage and the K-12 strain id 83333: one species once repaired, two unrepaired."""
    sal = C.lineage_for(28901)
    r = rec(dict(H("28901.1", 0.99), lineage=dict(sal)),
            dict(H("900001.5", 0.95), lineage=_lin()),
            dict(H("83333.4", 0.95), lineage=dict(C.lineage_for(83333))))
    return "28901.9__V4", r, sal


def _stamped_include(NT, SR, key, r):
    """The include selection the fixed select_references CLI makes: repaired hits, stamped."""
    lr = NT.LineageRepair(paths=NT.taxdump_paths(MINI), log=None)
    inc = SR.select_representatives(lr.repair({key: r})[key])
    return {"_meta": {"lineage_repair": lr.report()}, key: inc}


GENECAP_OUTS = ("genecap_cells_csv", "gene_capture_long_csv", "genecap_summary_json")


def _other_dump_stamp(NT, tmp_path):
    other = tmp_path / "other_dump"
    other.mkdir()
    for f in ("nodes.dmp", "names.dmp", "merged.dmp"):
        shutil.copy(os.path.join(MINI, f), other / f)
    os.utime(other / "nodes.dmp", ns=(1, 1))
    lr = NT.LineageRepair(paths=NT.taxdump_paths(str(other)), log=None)
    lr.repair({})
    return lr.report()


def test_score_genecap_run_refuses_before_loading_or_writing(rv, monkeypatch, tmp_path):
    """verify2#0 / verify1#1: score_genecap.run refuses an include selection without the stamp, or
    stamped with another dump, before the PGFam cache and the hits are loaded and before any write."""
    NT, C, SG = _nt(), rv.C, rv.SG
    _paths_into(monkeypatch, C, tmp_path)
    key, r, _ = _salmonella_case(C)
    open(C.PATHS.hits_json, "w").write(json.dumps({key: r}))

    def loaded(*a, **k):
        raise AssertionError("loaded before the stamp check")
    monkeypatch.setattr(SG, "load_hits", loaded)
    monkeypatch.setattr(SG, "load_cache_keys", loaded)
    monkeypatch.setattr(SG.SR, "bvbrc_gene_provider", loaded)
    for meta in ({"knobs": {}}, {"lineage_repair": {"taxid_rule": "ncbi-merged-v0"}},
                 {"lineage_repair": _other_dump_stamp(NT, tmp_path)}):
        open(C.PATHS.selection_out, "w").write(json.dumps({"_meta": meta, key: {"selected": []}}))
        with pytest.raises(SystemExit) as e:
            SG.run(force=True)
        msg = str(e.value)
        assert msg.startswith(f"[score_genecap] refusing {C.PATHS.selection_out}")
        assert msg.endswith("Nothing was written.")
        assert not any(os.path.exists(getattr(C.PATHS, a)) for a in GENECAP_OUTS)
    # in run(): the done() check, then the stamp, then every load and the first write
    src = inspect.getsource(SG.run)
    order = [src.index(s) for s in ("if not C.done(PATHS.selection_out)", "C.selection_repair_refusal(",
                                    "raise SystemExit(refusal)", "load_cache_keys(", "bvbrc_gene_provider(",
                                    "load_hits(", "write_cells_csv(")]
    assert order == sorted(order)


def test_score_genecap_run_scores_a_stamped_selection(rv, monkeypatch, tmp_path):
    """A whole run() on one amplicon, every path under tmp_path: the stamped include selection is
    accepted, and the exclude re-selection reads the repaired hits (E. coli once)."""
    NT, C, SG, SR = _nt(), rv.C, rv.SG, rv.SR
    _paths_into(monkeypatch, C, tmp_path)
    key, r, _ = _salmonella_case(C)
    open(C.PATHS.hits_json, "w").write(json.dumps({key: r}))
    open(C.PATHS.selection_out, "w").write(json.dumps(_stamped_include(NT, SR, key, r)))
    fams = {"28901.9": ["A", "B", "C"], "28901.1": ["A", "B"], "900001.5": ["A", "D"],
            "83333.4": ["A", "E"]}
    open(C.PATHS.pgfam_cache, "w").write(json.dumps(fams))

    def cache_only(path):            # never the network: every genome asked for is in the cache
        def provider(gid):
            return set(fams[str(gid)])
        return provider
    monkeypatch.setattr(SG.SR, "bvbrc_gene_provider", cache_only)

    def cells():
        SG.run(force=True)
        import csv
        with open(C.PATHS.genecap_cells_csv) as fh:
            return {row["self_mode"]: row for row in csv.DictReader(fh)}
    got = cells()
    assert all(os.path.exists(getattr(C.PATHS, a)) for a in GENECAP_OUTS)
    assert got["include"]["n_selected"] == "1"
    assert got["exclude_0.987"]["n_selected"] == "1" and got["exclude_0.987"]["n_removed_self"] == "1"
    assert json.loads(open(C.PATHS.hits_json).read()) == {key: r}       # the hit file is not touched
    # the control: without the repair the exclude re-selection keeps E. coli twice
    monkeypatch.setattr(C, "repair_hit_lineages", lambda hits: 0)
    assert cells()["exclude_0.987"]["n_selected"] == "2"


def test_diagnose_self_recovery_refuses_an_unstamped_audit_before_writing(rv, monkeypatch, tmp_path):
    """verify1#2: the audit's stored anchor ranks are only compared with the truth when the audit
    carries the stamp of this dump; otherwise run() exits before writing anything."""
    NT, C, DG = _nt(), rv.C, rv.DG
    _paths_into(monkeypatch, C, tmp_path)
    data = tmp_path / "data"
    data.mkdir()
    monkeypatch.setattr(C, "DATA", str(data))              # run() writes under C.DATA
    ecoli = C.lineage_for(562)
    key = "562.3__V4"
    open(C.PATHS.truth_json, "w").write(json.dumps({key: {"truth_lineage": ecoli}}))
    # the source's own taxon under the retired id was dropped by the species dedup, and the
    # K-12 strain kept: a self-recovery failure whose anchor still holds the species
    audit_rec = {"tier": "species", "n_selected": 1,
                 "decisions": [{"genome_id": "900001.5", "stage": "species_dedup", "identity": 0.99},
                               {"genome_id": "83333.4", "stage": "included", "identity": 0.99}],
                 "selected": [{"genome_id": "83333.4", "species": ecoli["Species"],
                               "genus": ecoli["Genus"], "family": ecoli["Family"]}]}
    outs = (data / "self_recovery_diagnosis.json", data / "self_recovery_failures.csv")
    for meta in ({"knobs": {}}, {"lineage_repair": _other_dump_stamp(NT, tmp_path)}):
        open(C.PATHS.selection_out, "w").write(json.dumps({"_meta": meta, key: audit_rec}))
        with pytest.raises(SystemExit) as e:
            DG.run()
        assert str(e.value).startswith("[diag] refusing ") and str(e.value).endswith("Nothing was written.")
        assert not any(p.exists() for p in outs)
    good, _ = _stamp_cases(NT)
    open(C.PATHS.selection_out, "w").write(json.dumps({"_meta": {"lineage_repair": good}, key: audit_rec}))
    DG.run()
    diag = json.load(open(outs[0]))
    assert diag["n_failures"] == 1 and diag["terminal_stage_x_salvage"] == {"species_dedup": {"species": 1}}


def test_prefetch_universe_main_enumerates_from_repaired_hits(rv, monkeypatch, tmp_path):
    """verify1#4: main() repairs the loaded hits before BOTH candidate enumerations (the include
    one and the _filtered_hits exclude one). Every path under tmp_path; nothing is fetched."""
    C, PU = rv.C, rv.PU
    _paths_into(monkeypatch, C, tmp_path)
    key, r, _ = _salmonella_case(C)
    ecoli = C.lineage_for(562)
    open(C.PATHS.hits_json, "w").write(json.dumps({key: r}))
    open(C.PATHS.pgfam_cache, "w").write(json.dumps(
        {g: ["A"] for g in ("28901.9", "28901.1", "900001.5", "83333.4")}))
    seen, orig = [], PU.PF.candidate_genome_ids

    def recorder(hits, **kw):
        seen.append(copy.deepcopy(hits))
        return orig(hits, **kw)

    def never(*a, **k):
        raise AssertionError("fetched or rewrote the cache")
    monkeypatch.setattr(PU.PF, "candidate_genome_ids", recorder)
    monkeypatch.setattr(PU.PF, "fetch_pgfams", never)
    monkeypatch.setattr(PU.PF, "save_cache", never)
    monkeypatch.setattr(sys, "argv", ["prefetch_universe.py"])
    PU.main()
    assert len(seen) == 2                                   # include, then the exclude-self record
    full, filtered = seen[0][key]["top20"], seen[1][key]["top20"]
    assert gids(full) == ["28901.1", "900001.5", "83333.4"] and full[1]["lineage"] == ecoli
    assert gids(filtered) == ["900001.5", "83333.4"] and filtered[0]["lineage"] == ecoli
    assert filtered[0]["taxon_id"] == 900001 and filtered[0]["rank"] == 1
    assert json.loads(open(C.PATHS.hits_json).read()) == {key: r}       # the hit file is not touched


def _genecap_tau(d100):
    if "genecap_tau0995__wt" not in _LOADED:
        with _isolated():
            sys.modules.update({"_common": d100.C, "score_genecap": d100.SG,
                                "select_references": d100.SR, "prefetch_gene_families": d100.PF})
            GT = _exec("genecap_tau0995__wt", "region_validation_d100/scripts/genecap_tau0995.py")
        assert GT.C is d100.C and GT.S is d100.SG and GT.SR is d100.SR and GT.PF is d100.PF
        assert GT.PATHS is d100.C.PATHS
        _LOADED["genecap_tau0995__wt"] = GT
    return _LOADED["genecap_tau0995__wt"]


def test_genecap_tau0995_streams_repaired_hit_records(d100, monkeypatch, tmp_path):
    """verify1#4: every record stream_hits yields carries the repair (a retired-id hit gets its
    current id's lineage); a record without one is yielded as stored; --limit keys too."""
    C = d100.C
    GT = _genecap_tau(d100)
    key, r, _ = _salmonella_case(C)
    free_key = "562.3__V4"
    p = tmp_path / "hits.json"
    p.write_text(json.dumps({"_meta": {"x": 1}, key: r, free_key: RETIRED_FREE}))
    monkeypatch.setattr(C.PATHS, "hits_json", str(p))
    monkeypatch.setattr(GT, "LIMIT_KEYS", None)
    got = dict(GT.stream_hits())
    assert list(got) == [key, free_key]
    assert got[key]["top20"][1]["lineage"] == C.lineage_for(562)
    assert got[key]["top20"][1]["taxon_id"] == 900001
    assert got[free_key] == RETIRED_FREE
    monkeypatch.setattr(GT, "LIMIT_KEYS", [key])
    assert [k for k, _ in GT.stream_hits()] == [key]
    assert set(GT.first_hit_keys(5)) == {key, free_key}


def test_genecap_tau0995_refuses_an_unstamped_selection_before_writing(d100, monkeypatch, tmp_path):
    """The include cells score the selection's stored reps while the exclude cells re-select from
    repaired hits, so main() refuses a selection made before the fix (or stamped with another
    dump) as score_genecap.run does: from the file's first item, before any directory is made or
    the selection is streamed. A stamped selection passes the check."""
    NT, C = _nt(), d100.C
    GT = _genecap_tau(d100)
    _paths_into(monkeypatch, C, tmp_path)
    work = tmp_path / "work"
    for a, v in (("WORK", work), ("SUPP", work / "s.json"), ("REPRO", work / "repro_0987")):
        monkeypatch.setattr(GT, a, str(v))
    key, r, _ = _salmonella_case(C)

    class Streamed(Exception):
        pass

    def streamed():
        raise Streamed
    monkeypatch.setattr(GT, "load_selection_slim", streamed)
    monkeypatch.setattr(sys, "argv", ["genecap_tau0995.py"])
    for meta in ({"knobs": {}}, {"lineage_repair": {"taxid_rule": "ncbi-merged-v0"}},
                 {"lineage_repair": _other_dump_stamp(NT, tmp_path)}):
        open(C.PATHS.selection_out, "w").write(json.dumps({"_meta": meta, key: {"selected": []}}))
        with pytest.raises(SystemExit) as e:
            GT.main()
        assert str(e.value).startswith(f"[genecap_tau0995] refusing {C.PATHS.selection_out}")
        assert str(e.value).endswith("Nothing was written.")
        assert not work.exists()
    open(C.PATHS.selection_out, "w").write(json.dumps({key: {"selected": []}}))   # no _meta first
    with pytest.raises(SystemExit):
        GT.main()
    assert not work.exists()
    open(C.PATHS.selection_out, "w").write(json.dumps(_stamped_include(NT, d100.SR, key, r)))
    for a in ("hits_json", "pgfam_cache"):                  # main() records the input sizes
        open(getattr(C.PATHS, a), "w").write("{}")
    with pytest.raises(Streamed):
        GT.main()
    assert (work / "repro_0987").is_dir()


def _prfba_selection(m):
    tree = os.path.basename(os.path.dirname(os.path.dirname(m.C.__file__)))
    name = f"prfba_selection__{tree}"
    if name not in _LOADED:
        with _isolated():
            sys.modules.update({"_common": m.C, "score_genecap": m.SG, "select_references": m.SR})
            PS = _exec(name, f"{tree}/picrust2_comparison/scripts/prfba_selection.py")
        assert PS.C is m.C and PS.SG is m.SG and PS.SR is m.SR and PS.PATHS is m.C.PATHS
        _LOADED[name] = PS
    return _LOADED[name]


class _SerialPool:
    """multiprocessing's Pool for prfba_selection.main, run in this process (no fork in a test)."""

    def __init__(self, n):
        assert n == 1

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def imap_unordered(self, fn, chunks):
        return map(fn, chunks)


def test_prfba_selection_selects_both_regimes_from_repaired_hits(rv, monkeypatch, tmp_path):
    """verify1#0 / verify2#1: picrust2_comparison/prfba_selection.py repairs the hits right after
    loading them, before the include and the exclude selections (executed: load_hits, then
    main() with one worker run in this process, every path under tmp_path)."""
    C, SG = rv.C, rv.SG
    PS = _prfba_selection(rv)

    def get_context(method):
        assert method == "fork"
        return types.SimpleNamespace(Pool=_SerialPool)
    monkeypatch.setattr(PS, "get_context", get_context)
    key, r, _ = _salmonella_case(C)
    p = tmp_path / "in_hits.json"
    p.write_text(json.dumps({"_meta": {"x": 1}, key: r, "bad": [1]}))
    hits, n = PS.load_hits(str(p))
    assert n == 1 and list(hits) == [key]
    assert hits[key]["top20"][1]["lineage"] == C.lineage_for(562)
    # main(): the include and exclude_0.987 reference sets of the PICRUSt2 comparison
    _paths_into(monkeypatch, C, tmp_path)
    open(C.PATHS.hits_json, "w").write(json.dumps({key: r}))
    open(C.PATHS.truth_json, "w").write(json.dumps({key: {"src_taxon_id": 28901}}))
    open(C.PATHS.pgfam_cache, "w").write(json.dumps(
        {g: ["A"] for g in ("28901.9", "28901.1", "900001.5", "83333.4")}))
    out = tmp_path / "prfba_selection.json"

    def run():
        monkeypatch.setattr(sys, "argv", ["prfba_selection.py", "--out", str(out), "--workers", "1"])
        PS.main()
        return json.load(open(out))[key]
    got = run()
    assert got[SG.MODE_INCLUDE]["reps"] == ["28901.1"]
    exc = got[SG.MODE_EXCLUDE]
    assert exc["n_removed_self"] == 1 and len(exc["reps"]) == 1           # E. coli once
    assert exc["reps"][0] in ("900001.5", "83333.4")
    assert json.loads(open(C.PATHS.hits_json).read()) == {key: r}         # the hit file is not touched
    # the control: without the repair the exclude selection keeps E. coli twice
    monkeypatch.setattr(C, "repair_hit_lineages", lambda hits: 0)
    assert sorted(run()[SG.MODE_EXCLUDE]["reps"]) == ["83333.4", "900001.5"]
