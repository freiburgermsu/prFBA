"""Tests for cluster_pgenome.py (analysis/cluster_pgenome/RULE.md): scoring, selection window,
iterativeID roots and numbering.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_cluster_pgenome.py
"""
import collections

import pytest

from mag_pipeline import cluster_pgenome as P


def test_accumulate_and_score_length_weighted():
    acc = collections.defaultdict(dict)
    # a 1,000 bp contig hits g1 (900 matched / 950 columns) and g2 (500 / 600);
    # a 300 bp pair hits g2 (290 / 300) only
    P.accumulate(acc, 7, {"g1": (0, 900, 950), "g2": (0, 500, 600)})
    P.accumulate(acc, 7, {"g2": (0, 290, 300)})
    sc = P.score_cluster(acc[7], bp=1300)
    assert [s[0] for s in sc] == ["g1", "g2"]
    g1, g2 = sc
    assert g1[1] == pytest.approx(900 / 1300) and g1[2] == pytest.approx(900 / 950)
    assert g2[1] == pytest.approx(790 / 1300) and g2[2] == pytest.approx(790 / 900)
    assert g2[3] == pytest.approx(900 / 1300) and g2[4] == 2


def test_score_ties_by_identity_then_gid():
    sc = P.score_cluster({"b": [10, 10, 1], "a": [10, 10, 1], "c": [10, 20, 1]}, bp=100)
    assert [s[0] for s in sc] == ["a", "b", "c"]


def test_select_window_and_cap():
    scored = [(f"g{i}", s, 0.9, 0.5, 1) for i, s in enumerate([1.0, 0.6, 0.5, 0.49, 0.9, 0.8, 0.7])]
    scored.sort(key=lambda t: -t[1])
    got = P.select(scored)
    assert [g for g, *_ in got] == ["g0", "g4", "g5", "g6", "g1"]          # >= 0.5, at most 5
    assert P.select([]) == []
    assert P.select([("g", 0.0, 0, 0, 0)]) == []


def test_iterative_root():
    assert P.iterative_root({"gtdb_Genus": "Marinobacterium_E", "gtdb_Family": "X"}) == "Marinobacterium_E"
    assert P.iterative_root({"gtdb_Genus": "UBA10364", "gtdb_Family": "Schleiferiaceae"}) == "Schleiferiaceae"
    assert P.iterative_root({"gtdb_Genus": "", "gtdb_Family": "D2472", "Order": "Flavobacteriales"}) == "Flavobacteriales"
    assert P.iterative_root({"Kingdom": "Pseudomonadati"}) == "Pseudomonadati"
    assert P.iterative_root({}) == "Unclassified"
    assert P.iterative_root({"gtdb_Genus": "Candidatus Foo"}) == "Candidatus_Foo"


def test_assign_iterative_ids():
    ids = P.assign_iterative_ids([("k1", "Pelagibacter"), ("k2", "HIMB59"), ("k3", "Pelagibacter")])
    assert ids == {"k1": "Pelagibacter.1_c", "k2": "HIMB59.1_c", "k3": "Pelagibacter.2_c"}


def test_select_score_floor():
    sc = [("g0", 0.005, 0.9, 0.01, 3), ("g1", 0.004, 0.9, 0.01, 2)]
    assert P.select(sc, min_score=0.01) == []
    assert [g for g, *_ in P.select(sc)] == ["g0", "g1"]
    assert [g for g, *_ in P.select([("g", 0.01, 0.9, 0.1, 1)], min_score=0.01)] == ["g"]
