"""The step-7 length study (mag_pipeline/validation/length_study): genome-level exclusion (the
literal rule, its AF-gated variant and the matched genus / V4 rules), V4 hit-record neighbours,
stratified sampling, scorer fidelity against real V4 exclude_0.987 cells, outcome classes,
genome-level pairing, the bootstrap and its minimum-pairs rule, the L* rule, and a toy
end-to-end study (score + report, every variant) from a handcrafted minimap2 PAF. Reads only the
committed fixture; writes only to tmp dirs.

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_length_study.py
"""
import gzip
import importlib.util
import json
import os
import sys

import numpy as np
import pytest

from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline.validation.length_study import report as R
from mag_pipeline.validation.length_study import scorer as S
from mag_pipeline.validation.length_study import study as ST

FIXTURE = os.path.join(os.path.dirname(S.__file__), "fixtures", "v4_fidelity.json.gz")
TREE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# the tests' tiny NCBI dump (nodes.dmp, names.dmp, merged.dmp): never the live 2.7 GB one
MINI_TAXDUMP = os.path.join(TREE, "tests", "fixtures", "taxdump_mini")

# the bare module names scorer.genecap() binds (region_validation/scripts' score_genecap and _common)
_GENECAP_BARE = ("_common", "score_genecap")


@pytest.fixture(autouse=True)
def _this_trees_score_genecap(monkeypatch):
    """scorer.genecap() must bind THIS tree's region_validation/scripts score_genecap and _common.
    It imports them by bare name, so in a full run an earlier test can hand it other copies:
    tests/test_af_gate_levels.py loads mag_validation/af_gate_counterfactual.py, which imports
    the LIVE tree's mag_validation/score_mag and through it the live _common, and leaves the live
    region_validation/scripts on sys.path. For each test here those two sys.modules entries are
    hidden, this tree's directory goes first on sys.path and scorer._SG is reset; all three are
    restored afterwards. PRGR_TAXDUMP_DIR names tests/fixtures/taxdump_mini before that fresh
    import (_common reads it at import), so no test here reads the live tree's dump (this
    directory has no conftest that pins it). select_references' process-wide map of retired ids
    (_DEDUP_MERGED, which score_genecap's selection fills from the dump it finds) starts unloaded
    and is restored afterwards, so the mini dump's four entries never serve a later test.
    Test isolation only: the scorer's code is unchanged."""
    monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)
    saved = {k: sys.modules.pop(k) for k in _GENECAP_BARE if k in sys.modules}
    sr = sys.modules.get("select_references")
    if sr is not None and hasattr(sr, "_DEDUP_MERGED"):
        monkeypatch.setattr(sr, "_DEDUP_MERGED", None)
    monkeypatch.setattr(S, "_SG", None)
    monkeypatch.syspath_prepend(S.GENECAP_SCRIPTS)
    try:
        yield
    finally:
        for k in _GENECAP_BARE:
            sys.modules.pop(k, None)
        sys.modules.update(saved)
        now = sys.modules.get("select_references")
        if now is not None and now is not sr and hasattr(now, "_DEDUP_MERGED"):
            now._DEDUP_MERGED = None      # first imported here: its map came from the mini dump


def _under_tree(path):
    return os.path.realpath(path).startswith(os.path.realpath(TREE) + os.sep)


# --------------------------------------------------------------------------- exclusion
def test_exclusion_table_literal_af15_and_tsv_round_trip(tmp_path):
    lin = {"10.1": {"Species": "A a"}, "10.2": {"Species": "A a"}, "11.1": {"Species": "A b"},
           "12.1": {"Species": "B c"}, "13.1": {"Species": "B d"}, "10.3": {"Species": None}}
    panel = set(lin) | {"14.1"}
    n500 = {"10.1": [("10.1", 100.0, 100.0, 100.0),      # the source's own row
                     ("12.1", 97.0, 2.0, 1.5),           # ANI >= 95 over 2% (a shared element)
                     ("13.1", 96.0, 40.0, 35.0),         # ANI >= 95, AF >= 15
                     ("11.1", 90.0, 80.0, 80.0),         # below 95: not excluded
                     ("99.9", 99.0, 90.0, 90.0)]}        # not a panel genome: ignored
    rows = ST.exclusion_table(["10.1"], n500, lin, panel)
    assert {r["gid"]: r["reasons"] for r in rows} == {
        "10.1": ["self"], "12.1": ["ani95"], "13.1": ["ani95"], "10.2": ["species", "taxid"],
        "10.3": ["taxid"]}
    lit = ST.exclusion_sets(rows, "literal")["10.1"]
    assert lit == {"10.1", "10.2", "10.3", "12.1", "13.1"}
    assert ST.exclusion_sets(rows, "af15")["10.1"] == lit - {"12.1"}
    p = str(tmp_path / "exclusion.tsv")
    C.write_tsv(p, rows, ST.EXCL_COLS)
    back = C.read_tsv(p)
    for rule in ("literal", "af15"):
        assert ST.exclusion_sets(back, rule) == ST.exclusion_sets(rows, rule)


def test_exclusion_genus_and_v4_rules_widen_the_literal_set(tmp_path):
    lin = {"10.1": dict(Genus="A", Species="A a"), "10.2": dict(Genus="A", Species="A a"),
           "11.1": dict(Genus="A", Species="A b"), "12.1": dict(Genus="B", Species="B c"),
           "13.1": dict(Genus="B", Species="B d"), "20.1": dict(Genus=None, Species="X y"),
           "21.1": dict(Genus=None, Species="X z")}
    panel = set(lin)
    n500 = {"10.1": [("12.1", 97.0, 2.0, 1.5)]}           # ANI >= 95 at AF 2: literal, not af15
    v4n = {"10.1": [("13.1", 0.99), ("11.1", 0.995), ("99.9", 0.999)],     # 99.9: not panel
           "20.1": [("21.1", 0.988)]}
    rows = ST.exclusion_table(["10.1", "20.1"], n500, lin, panel, v4n)
    assert {(r["src"], r["gid"]): (r["reasons"], r["v4_identity"]) for r in rows} == {
        ("10.1", "10.1"): (["self"], None), ("10.1", "12.1"): (["ani95"], None),
        ("10.1", "10.2"): (["species", "taxid", "genus"], None),
        ("10.1", "11.1"): (["genus", "v4"], 0.995), ("10.1", "13.1"): (["v4"], 0.99),
        ("20.1", "20.1"): (["self"], None), ("20.1", "21.1"): (["v4"], 0.988)}
    sets = {rule: ST.exclusion_sets(rows, rule) for rule in ST.EXCLUSION_RULES}
    assert sets["literal"]["10.1"] == {"10.1", "10.2", "12.1"}     # genus / v4 rows never literal
    assert sets["af15"]["10.1"] == {"10.1", "10.2"}
    assert sets["genus"]["10.1"] == {"10.1", "10.2", "12.1", "11.1"}
    assert sets["v4"]["10.1"] == {"10.1", "10.2", "12.1", "11.1", "13.1"}
    assert sets["literal"]["20.1"] == sets["genus"]["20.1"] == {"20.1"}  # no genus: literal set
    assert sets["v4"]["20.1"] == {"20.1", "21.1"}
    p = str(tmp_path / "exclusion.tsv")
    C.write_tsv(p, rows, ST.EXCL_COLS)
    back = C.read_tsv(p)
    for rule in ST.EXCLUSION_RULES:
        assert ST.exclusion_sets(back, rule) == sets[rule]
    summ = ST.exclusion_summary(rows, ["10.1", "20.1"])
    assert summ["literal"] == dict(n_genomes=4, median_per_source=3, max_per_source=3)
    assert summ["v4"] == dict(n_genomes=7, median_per_source=5, max_per_source=5)
    with pytest.raises(ValueError):
        ST.exclusion_sets(rows, "family")


def test_v4_panel_neighbours_reads_records_and_flags_saturation(tmp_path):
    """What V4 exclude_0.987 removed, per source, from a tiny hit-record JSON in the d100 file's
    shape (one object keyed by ampliconKey, records with top20 hits)."""
    sat = [dict(genome_id=f"{500 + i}.1", identity=0.99) for i in range(ST.V4_DEPTH)]
    recs = {"10.1__V4": dict(asv_len=253, top20=[
                dict(genome_id="10.1", identity=1.0),             # the source itself
                dict(genome_id="11.1", identity=0.99), dict(genome_id="11.1", identity=0.995),
                dict(genome_id="12.1", identity=0.987),           # at tau: removed by V4
                dict(genome_id="13.1", identity=0.986),           # below tau: kept by V4
                dict(genome_id="99.1", identity=0.999)]),         # not a panel genome
            "20.1__V4": dict(asv_len=253, top20=sat),
            "30.1__V4": dict(asv_len=253, top20=sat[:-1] + [dict(genome_id="7.1", identity=0.98)])}
    path = str(tmp_path / "hits.json")
    with open(path, "w") as fh:
        json.dump(recs, fh)
    cells = {g: dict(ampliconKey=f"{g}__V4") for g in ("10.1", "20.1", "30.1", "40.1")}
    cells["50.1"] = {}                                             # no V4 cell key at all
    panel = {"10.1", "11.1", "12.1", "13.1", "20.1", "500.1", "501.1", "30.1"}
    got = ST.v4_panel_neighbours(["10.1", "20.1", "30.1", "40.1", "50.1"], cells, panel, path)
    assert got["10.1"] == dict(record_hits=6, n_ge_tau=5, saturated=False, missing=False,
                               nbrs=[("11.1", 0.995), ("12.1", 0.987)])
    assert got["20.1"]["saturated"] and got["20.1"]["n_ge_tau"] == ST.V4_DEPTH
    assert got["20.1"]["nbrs"] == [("500.1", 0.99), ("501.1", 0.99)]
    assert not got["30.1"]["saturated"] and got["30.1"]["record_hits"] == ST.V4_DEPTH
    for g in ("40.1", "50.1"):                                     # no record: nothing removed
        assert got[g] == dict(record_hits=0, n_ge_tau=0, saturated=False, missing=True, nbrs=[])


def test_stratified_sample_is_proportional_and_deterministic():
    gids = [f"{i}.1" for i in range(100)]

    def phylum(g):
        i = int(g.split(".")[0])
        return "P1" if i < 60 else ("P2" if i < 90 else None)
    s1, alloc = ST.stratified_sample(gids, phylum, 10)
    assert s1 == ST.stratified_sample(list(reversed(gids)), phylum, 10)[0] and len(s1) == 10
    assert alloc == {"P1": (60, 6), "P2": (30, 3), "unknown": (10, 1)}
    assert ST.stratified_sample(gids, phylum, 10, seed_key="other")[0] != s1
    assert len(ST.stratified_sample(gids, phylum, 1000)[0]) == 100
    _, alloc = ST.stratified_sample(gids, phylum, 7)      # 4.2 / 2.1 / 0.7: largest remainder
    assert alloc == {"P1": (60, 4), "P2": (30, 2), "unknown": (10, 1)}


# ---------------------------------------------------------------------- scorer fidelity
def test_scorer_reproduces_real_v4_exclude_cells():
    """13 real V4 exclude_0.987 cells (every outcome class; fixtures/v4_fidelity.json.gz, built
    by build_fidelity_fixture.py from region_validation_d100's hit records and the BV-BRC PGFam
    cache) are re-selected as score_genecap does and scored through scorer.score_selection; every
    published field must come back exactly."""
    import select_references as SR
    SG = S.genecap()
    # this tree's score_genecap and _common, whatever an earlier test left in sys.modules
    assert _under_tree(SG.__file__) and _under_tree(SG.C.__file__), (SG.__file__, SG.C.__file__)
    assert os.path.realpath(SG.C.__file__) == os.path.realpath(
        os.path.join(S.GENECAP_SCRIPTS, "_common.py"))
    # imported under the fixture's PRGR_TAXDUMP_DIR: the mini dump, never the live one
    assert (SG.C.TAXDUMP_NODES, SG.C.TAXDUMP_NAMES, SG.C.TAXDUMP_MERGED) == tuple(
        os.path.join(MINI_TAXDUMP, f) for f in ("nodes.dmp", "names.dmp", "merged.dmp"))
    with gzip.open(FIXTURE, "rt") as fh:
        fx = json.load(fh)
    pgf = {g: frozenset(v) for g, v in fx["pgfams"].items()}
    assert not fx["missing_pgfams"] and len(fx["cells"]) == 13
    strata = set()
    for c in fx["cells"]:
        src = c["src_genome_id"]
        rec, n_removed = SG.exclude_self_record(fx["records"][c["ampliconKey"]], src,
                                                SG._src_taxon_id(src))
        sel = SR.select_representatives(rec, gene_provider=lambda g: pgf.get(g, frozenset()))
        got = S.score_selection(c["ampliconKey"], src, sel, pgf, label="V4", mode=S.V4_MODE)
        got["n_removed_self"] = n_removed
        for k in ("tier", "n_selected", "n_removed_self", "truth_size", "pred_size",
                  "intersection", "recall", "precision", "f1", "jaccard", "outcome"):
            assert str(SG._fmt(got[k])) == c[k], (c["ampliconKey"], k, got[k], c[k])
        # the panel PGFam index (what the study scores with) has the V4 cell's truth size
        assert fx["panel_truth_sizes"][src] == int(c["truth_size"])
        strata.add(c["stratum"])
    assert strata == {"ok_n1", "ok_n2_4", "ok_n5plus", "abstained", "pred_empty", "truth_empty"}


def _sel(*gids):
    return {"selected": [{"genome_id": g} for g in gids], "tier": "species",
            "n_selected": len(gids), "best_identity": 0.99}


def test_score_selection_outcome_classes_and_truth_check():
    pgf = {"1.1": frozenset(range(10)), "2.1": frozenset(range(5)), "3.1": frozenset(),
           "4.1": frozenset(range(100, 110))}
    c = S.score_selection("f", "1.1", _sel("2.1"), pgf)
    assert (c["outcome"], c["recall"], c["precision"]) == ("ok", 0.5, 1.0)
    assert c["f1"] == pytest.approx(2 * 5 / 15) and c["jaccard"] == pytest.approx(0.5)
    c = S.score_selection("f", "1.1", _sel("2.1", "4.1"), pgf)      # union of the PGFam sets
    assert (c["pred_size"], c["intersection"]) == (15, 5)
    c = S.score_selection("f", "1.1", None, pgf)                     # no hit = abstention
    assert (c["outcome"], c["f1"], c["recall"]) == ("abstained", 0.0, 0.0)
    assert S.score_selection("f", "1.1", _sel("3.1"), pgf)["outcome"] == "pred_empty"
    assert S.score_selection("f", "1.1", _sel("9.9"), pgf)["outcome"] == "pgfam_missing"
    assert S.score_selection("f", "3.1", _sel("2.1"), pgf)["outcome"] == "truth_empty"
    assert S.score_selection("f", "8.1", _sel("2.1"), pgf)["outcome"] == "pgfam_missing"
    v4 = {"1.1": {"truth_size": 10}, "2.1": {"truth_size": 4}, "7.1": {"truth_size": 3}}
    assert S.check_truth_sizes(["1.1", "2.1", "7.1"], pgf, v4) == [("2.1", 5, 4), ("7.1", None, 3)]


# ----------------------------------------------------------------- genome level, pairs
def test_genome_table_and_pairs():
    base = dict(engine="e1", variant="primary", L="500")
    cells = [dict(base, src="A", outcome="ok", f1="0.6"), dict(base, src="A", outcome="ok", f1="0.8"),
             dict(base, src="A", outcome="abstained", f1="0.0"),
             dict(base, src="B", outcome="abstained", f1="0.0"),
             dict(base, src="B", outcome="pred_empty", f1="0.0"),
             dict(base, src="C", outcome="truth_empty", f1=""),
             dict(base, src="D", outcome="ok", f1="0.5"),
             dict(base, src="E", outcome="pgfam_missing", f1=""),
             dict(base, src="E", outcome="ok", f1="0.3"),
             dict(base, L="1000", src="A", outcome="ok", f1="0.9")]
    g = S.genome_table(cells)
    a = g[("e1", "primary", 500, "A")]
    assert a["n_windows"] == 3 and a["n_ok"] == 2 and a["n_scorable"] == 3 and a["answered"]
    assert a["cond_f1"] == pytest.approx(0.7) and a["pop_f1"] == pytest.approx(1.4 / 3)
    b = g[("e1", "primary", 500, "B")]
    assert not b["answered"] and b["pop_f1"] == 0.0 and b["cond_f1"] is None
    c = g[("e1", "primary", 500, "C")]
    assert c["n_scorable"] == 0 and c["pop_f1"] is None and not c["answered"]
    assert g[("e1", "primary", 500, "E")]["pop_f1"] == pytest.approx(0.3)   # undefined dropped
    v4 = {"A": dict(outcome="ok", f1=0.65), "B": dict(outcome="ok", f1=0.5),
          "C": dict(outcome="ok", f1=0.4), "D": dict(outcome="abstained", f1=None),
          "E": dict(outcome="truth_empty", f1=None)}
    cond, pop = S.pairs_for(g, v4, "e1", "primary", 500)
    assert [(x, round(f, 6), v) for x, f, v in cond] == [("A", 0.7, 0.65)]
    assert [(x, round(f, 6), v) for x, f, v in pop] == [("A", round(1.4 / 3, 6), 0.65),
                                                         ("B", 0.0, 0.5), ("D", 0.5, 0.0)]
    assert S.pairs_for(g, v4, "e1", "primary", 1000)[0] == [("A", 0.9, 0.65)]


# ------------------------------------------------------------------ bootstrap and L*
def test_bootstrap_ci_and_paired_stats():
    x = np.random.default_rng(5).normal(0.1, 0.2, 200)
    lo, hi = S.bootstrap_mean_ci(x)
    assert (lo, hi) == S.bootstrap_mean_ci(x)                     # fixed seed: reproducible
    assert lo < x.mean() < hi
    assert hi - lo == pytest.approx(2 * 1.96 * x.std(ddof=1) / np.sqrt(200), rel=0.15)
    assert S.bootstrap_mean_ci([0.3] * 10) == (pytest.approx(0.3), pytest.approx(0.3))
    assert S.bootstrap_mean_ci([1.0]) == (None, None)
    big = np.random.default_rng(1).random(5000)                   # chunked resampling path
    lo, hi = S.bootstrap_mean_ci(big, B=500)
    assert lo < big.mean() < hi and hi - lo < 0.03
    ok = [(f"g{i}", 0.5 + d, 0.5) for i, d in enumerate(np.linspace(-0.01, 0.03, 50))]
    st = S.paired_stats(ok)
    assert st["n"] == 50 and st["mean_diff"] == pytest.approx(0.01) and st["holds"]
    assert st["ci_lo"] > -0.02 and st["ci_lo"] < 0.01 < st["ci_hi"]
    bad = [(f"g{i}", 0.5 + d, 0.5) for i, d in enumerate(np.linspace(-0.2, 0.1, 50))]
    st = S.paired_stats(bad)
    assert st["mean_diff"] == pytest.approx(-0.05) and not st["holds"]
    assert S.paired_stats([("g", 0.9, 0.1)])["holds"] is False    # n < 2 never holds
    assert S.paired_stats([])["n"] == 0 and S.paired_stats([])["holds"] is False
    st = S.paired_stats([("a", 0.6, 0.5), ("b", 0.5, 0.5), ("c", 0.4, 0.5)])
    assert (st["wins"], st["losses"], st["ties"]) == (1, 1, 1)


def test_paired_stats_needs_min_pairs():
    """With n = 3 every bootstrap resample is all-minimum with probability 1/27 > 2.5%, so the
    percentile CI's lower bound IS the smallest difference: one loss of 0.019 among three
    genomes would pass a -0.02 margin. A cell needs S.MIN_PAIRS (20) pairs to hold."""
    three = [("a", 0.481, 0.5), ("b", 0.55, 0.5), ("c", 0.56, 0.5)]
    st = S.paired_stats(three)
    assert st["ci_lo"] == pytest.approx(-0.019) and not st["estimable"] and not st["holds"]
    assert S.paired_stats(three, min_pairs=2)["holds"]           # what n >= 2 used to allow
    assert S.MIN_PAIRS == 20
    n20 = [(f"g{i}", 0.55, 0.5) for i in range(20)]
    st = S.paired_stats(n20)
    assert st["estimable"] and st["holds"] and st["ci_lo"] == pytest.approx(0.05)
    st = S.paired_stats(n20[:19])
    assert not st["estimable"] and not st["holds"] and st["ci_lo"] == pytest.approx(0.05)
    assert S.l_star({1000: True, 5000: S.paired_stats(n20[:19])["holds"]}) is None


def test_l_star_rule():
    assert S.l_star({150: True, 300: True, 500: True, 1000: True}) == 150
    assert S.l_star({150: False, 300: False, 500: True, 1000: True}) == 500
    # must hold at L and at every longer L: an isolated pass at 150 does not count
    assert S.l_star({150: True, 300: False, 500: True, 1000: True}) == 500
    assert S.l_star({150: True, 300: True, 500: True, 1000: False}) is None
    assert S.l_star({}) is None


# ---------------------------------------------------------------- toy end-to-end study
LIN = {"100.1": dict(Family="Fa", Genus="Ga", Species="Ga alpha"),
       "100.2": dict(Family="Fa", Genus="Ga", Species="Ga alpha"),
       "200.1": dict(Family="Fb", Genus="Gb", Species="Gb beta"),
       "250.1": dict(Family="Fb", Genus="Gb", Species="Gb delta"),
       "300.1": dict(Family="Fc", Genus="Gc", Species="Gc gamma"),
       "400.1": dict(Family="Fa", Genus="Ga", Species="Ga zeta")}
PGF = {"100.1": range(0, 100), "100.2": range(5, 100), "200.1": range(50, 150),
       "250.1": range(60, 160), "300.1": range(100, 200)}


def _paf(q, qlen, target, ident, AS, s1, tp="S"):
    m = int(round(ident * qlen))
    return "\t".join(map(str, [q, qlen, 0, qlen, "+", target, 1000000, 0, qlen, m, qlen, 60,
                               f"NM:i:{qlen - m}", f"tp:A:{tp}", f"AS:i:{AS}", f"ms:i:{AS}",
                               f"s1:i:{s1}"])) + "\n"


@pytest.fixture
def toy_work(tmp_path):
    w = str(tmp_path / "study")
    os.makedirs(os.path.join(w, "e1"))
    srcs = ["100.1", "200.1", "300.1"]
    targets = ["100.1", "100.2", "200.1", "250.1", "300.1"]          # 400.1 is not a target
    C.write_json(os.path.join(w, "config.json"), dict(
        pilot=True, ladder=[1000, 5000], windows_per_genome=1, n_genomes=3, n_targets=5,
        targets_all_panel=False, variants=ST.VARIANTS))
    v4 = {"100.1": ("ok", 0.45), "200.1": ("ok", 0.55), "300.1": ("abstained", None)}
    C.write_tsv(os.path.join(w, "genomes.tsv"), [
        dict(gid=g, phylum="P", v4_outcome=v4[g][0], v4_f1=v4[g][1], v4_truth_size=100,
             role="source") for g in srcs], ST.GENOME_COLS)
    wins = [("100.1", 1000), ("100.1", 5000), ("200.1", 1000), ("200.1", 5000), ("300.1", 1000)]
    C.write_tsv(os.path.join(w, "windows.tsv"), [
        dict(fragment=ST.fragment_id(g, L, 0), src=g, L=L, window=0, contig=f"{g}|c", start=0,
             end=L, bp=L, acgt_bp=L) for g, L in wins], ST.WINDOW_COLS)
    C.write_tsv(os.path.join(w, "shortfall.tsv"), [
        dict(src="300.1", L=5000, n_requested=1, n_realized=0, n_eligible_contigs=0,
             reason="no_contig_ge_L")], ST.SHORTFALL_COLS)
    n500 = {"200.1": [("250.1", 96.0, 5.0, 4.0)]}       # ANI >= 95 over 5%: literal only
    C.write_tsv(os.path.join(w, "exclusion.tsv"),
                ST.exclusion_table(srcs, n500, LIN, set(targets)), ST.EXCL_COLS)
    C.write_json(os.path.join(w, "lineages.json"), LIN)
    with open(os.path.join(w, "targets.txt"), "w") as fh:
        fh.write("".join(f"/panel/{g}.fna\n" for g in targets))
    with gzip.open(os.path.join(w, "e1", "hits.paf.gz"), "wt") as fh:
        q = "100.1__L1000__w0"
        fh.write(_paf(q, 1000, "100.1|c", 1.0, 2000, 990, tp="P"))
        fh.write(_paf(q, 1000, "100.2|c", 0.99, 1960, 900))        # same species: excluded
        fh.write(_paf(q, 1000, "400.1|c", 0.95, 1850, 800))        # not a target: ignored
        fh.write(_paf(q, 1000, "250.1|c", 0.90, 1600, 300))        # shadowed by the source
        fh.write(_paf("100.1__L5000__w0", 5000, "100.1|c", 1.0, 10000, 4990, tp="P"))
        q = "200.1__L1000__w0"
        fh.write(_paf(q, 1000, "200.1|c", 1.0, 2000, 1000, tp="P"))
        fh.write(_paf(q, 1000, "250.1|c", 0.97, 1880, 850))
        fh.write(_paf(q, 1000, "300.1|c", 0.85, 1300, 200))        # < 0.5 x 250.1's chain
        q = "300.1__L1000__w0"
        fh.write(_paf(q, 1000, "300.1|c", 1.0, 2000, 1000, tp="P"))
        fh.write(_paf(q, 1000, "100.2|c", 0.82, 1240, 150))
        # 200.1__L5000__w0 has no row at all: it must be scored as an abstention
    C.write_json(os.path.join(w, "e1", "map.json"), dict(extra=list(F.STUDY_MM_EXTRA)))
    pg = str(tmp_path / "pgfam_panel.json")
    C.write_json(pg, {"genomes": {g: list(v) for g, v in PGF.items()}})
    return w, pg


def test_toy_study_score_and_report(toy_work):
    w, pg = toy_work
    ST.main(["score", "--work", w, "--engines", "e1", "--pgfams", pg])
    cells = {(c["variant"], c["fragment"]): c for c in C.read_tsv(os.path.join(w, "cells.tsv.gz"))}
    assert {v for v, _ in cells} == set(ST.VARIANTS)            # e1 runs every variant
    assert len(cells) == 5 * len(ST.VARIANTS)
    c = cells[("primary", "100.1__L1000__w0")]
    assert (c["outcome"], c["selected"], c["tier"]) == ("ok", "250.1", "genus")
    assert (c["n_hits_raw"], c["n_hits_excluded"], c["n_hits"], c["capped"]) == ("3", "2", "1", "0")
    assert float(c["f1"]) == pytest.approx(0.4)
    c = cells[("primary", "100.1__L5000__w0")]                  # only the source hit
    assert (c["outcome"], c["n_hits_raw"], c["n_hits"]) == ("abstained", "1", "0")
    c = cells[("primary", "200.1__L5000__w0")]                  # no PAF row
    assert (c["outcome"], c["n_hits_raw"]) == ("abstained", "0")
    c = cells[("primary", "200.1__L1000__w0")]                  # 250.1 excluded (ANI 96)
    assert (c["selected"], float(c["f1"])) == ("300.1", pytest.approx(0.5))
    c = cells[("excl_af15", "200.1__L1000__w0")]                # 250.1 kept at AF 5 < 15
    assert (c["selected"], float(c["f1"])) == ("250.1", pytest.approx(0.9))
    assert cells[("no_emulation", "200.1__L1000__w0")]["selected"] == "300.1"
    c = cells[("primary", "300.1__L1000__w0")]
    assert (c["selected"], c["tier"], c["outcome"], float(c["f1"])) == ("100.2", "family", "ok", 0.0)
    rep = R.write_report(w, png=True)
    for f in ("report.json", "REPORT.md"):
        assert os.path.getsize(os.path.join(w, f)) > 0
    if importlib.util.find_spec("matplotlib") is not None:
        assert os.path.getsize(os.path.join(w, "curves.png")) > 0
    prim = rep["engines"]["e1"]["primary"]
    r1000, r5000 = prim["ladder"]
    assert (r1000["L"], r1000["cond"]["n"], r1000["pop"]["n"]) == (1000, 2, 3)
    assert r1000["cond"]["mean_diff"] == pytest.approx(-0.05) and not r1000["cond"]["holds"]
    assert r1000["window_resolve_rate"] == 1.0 and r1000["genome_answer_rate"] == 1.0
    assert (r5000["cond"]["n"], r5000["pop"]["n"], r5000["genome_answer_rate"]) == (0, 2, 0.0)
    assert r5000["pop"]["mean_diff"] == pytest.approx(-0.5)
    assert prim["l_star"] is None
    assert not r1000["cond"]["estimable"] and rep["meta"]["min_pairs"] == S.MIN_PAIRS
    # one window per genome: a genome's single-window rate is 0 or 1
    assert r1000["single_window_resolve_rate"] == 1.0 and r5000["single_window_resolve_rate"] == 0.0
    # the common set (windows at every L): 300.1 has no 5-kb window
    cm = prim["common"]
    assert (rep["meta"]["n_common"], cm["n_genomes"], cm["l_star"]) == (2, 2, None)
    c1000 = cm["ladder"][0]
    assert (c1000["L"], c1000["n_genomes_with_windows"], c1000["cond"]["n"], c1000["pop"]["n"]) \
        == (1000, 2, 2, 2)
    assert set(rep["engines"]["e1"]) == set(ST.VARIANTS)
    md = open(os.path.join(w, "REPORT.md")).read()
    assert f"n<{S.MIN_PAIRS}" in md and "not reached" in md
    assert rep["shortfall"]["5000"] == {"no_contig_ge_L": 1}
    assert rep["v4_sample"]["n_ok"] == 2 and rep["v4_sample"]["cond_f1"] == pytest.approx(0.5)
    assert json.load(open(os.path.join(w, "report.json")))["meta"]["pilot"] is True


def test_toy_study_matched_exclusion_variants(toy_work):
    """excl_genus / excl_v4 reach the score stage: rebuild exclusion.tsv with 250.1 in 100.1's
    genus (exclusion lineages only) and with 100.2 among what V4 removed for 300.1."""
    w, pg = toy_work
    lin = dict(LIN, **{"250.1": dict(Family="Fa", Genus="Ga", Species="Ga delta")})
    rows = ST.exclusion_table(["100.1", "200.1", "300.1"], {"200.1": [("250.1", 96.0, 5.0, 4.0)]},
                              lin, {"100.1", "100.2", "200.1", "250.1", "300.1"},
                              {"300.1": [("100.2", 0.99)]})
    C.write_tsv(os.path.join(w, "exclusion.tsv"), rows, ST.EXCL_COLS)
    ST.main(["score", "--work", w, "--engines", "e1", "--pgfams", pg])
    cells = {(c["variant"], c["fragment"]): c for c in C.read_tsv(os.path.join(w, "cells.tsv.gz"))}
    assert cells[("primary", "100.1__L1000__w0")]["selected"] == "250.1"
    c = cells[("excl_genus", "100.1__L1000__w0")]                 # 100.2 and 250.1: genus Ga
    assert (c["outcome"], c["n_hits_excluded"], c["n_hits"]) == ("abstained", "3", "0")
    assert cells[("excl_v4", "100.1__L1000__w0")]["selected"] == "250.1"
    assert cells[("primary", "300.1__L1000__w0")]["selected"] == "100.2"
    c = cells[("excl_v4", "300.1__L1000__w0")]                    # V4 removed 100.2
    assert (c["outcome"], c["n_hits_excluded"], c["n_hits"]) == ("abstained", "2", "0")
    assert cells[("excl_genus", "300.1__L1000__w0")]["selected"] == "100.2"
    for v in ("excl_genus", "excl_v4"):                           # never narrower than literal
        assert cells[(v, "200.1__L1000__w0")]["selected"] == "300.1"
    rep = R.write_report(w, png=False)
    st = rep["engines"]["e1"]
    assert st["excl_genus"]["ladder"][0]["window_outcomes"] == {"abstained": 1, "ok": 2}
    assert st["excl_v4"]["ladder"][0]["window_outcomes"] == {"abstained": 1, "ok": 2}


def test_toy_study_refuses_a_truth_size_mismatch(toy_work):
    w, pg = toy_work
    rows = C.read_tsv(os.path.join(w, "genomes.tsv"))
    rows[0]["v4_truth_size"] = "99"
    C.write_tsv(os.path.join(w, "genomes.tsv"), rows, ST.GENOME_COLS)
    with pytest.raises(SystemExit):
        ST.main(["score", "--work", w, "--engines", "e1", "--pgfams", pg])
    ST.main(["score", "--work", w, "--engines", "e1", "--pgfams", pg, "--allow-truth-mismatch"])
    assert C.read_json(os.path.join(w, "score.json"))["truth_size_mismatches"] == [["100.1", 100, 99]]
