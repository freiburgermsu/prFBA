"""Tests for taxfold.py (analysis/taxfold/RULE.md): rank caps, matching, splitting, the fold
records and the binned-pair attribution on a tiny fake campaign.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_taxfold.py
"""
import json
import os

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from mag_pipeline import taxfold as T


def lin(f, g, s):
    return {"family": f, "genus": g, "species": s}


def test_credited_matches_cluster():
    from mag_pipeline import cluster
    assert T.CREDITED == cluster.CREDITED


def test_clean_name():
    assert T.clean_name(" UBA10364 ") == "UBA10364"
    for v in (None, "", "nan", "NA", "None"):
        assert T.clean_name(v) is None


def test_gtdb_lineages(tmp_path):
    p = tmp_path / "lineages.tsv"
    p.write_text("gid\tGenus\tgtdb_Family\tgtdb_Genus\tgtdb_Species\n"
                 "1.1\tFoo\tFam\tGen\tGen sp1\n"
                 "2.2\tBar\t\t\t\n")
    L = T.gtdb_lineages(str(p))
    assert L == {"1.1": lin("Fam", "Gen", "Gen sp1")}         # no GTDB lineage: absent, never NCBI


def test_allowed_ranks():
    assert T.allowed_ranks("species") == ("species", "genus", "family")
    assert T.allowed_ranks("genus") == ("genus", "family")
    assert T.allowed_ranks("family") == ("family",)
    assert T.allowed_ranks("below") == ()
    assert T.allowed_ranks(None) == ()


def test_match_finest_rank_and_cap():
    top = lin("F", "G", "G sp1")
    targets = {"A": [lin("F", "G", "G sp1")], "B": [lin("F", "G", "G sp2")],
               "C": [lin("F", "H", "H sp1")]}
    assert T.match(top, targets, T.allowed_ranks("species")) == ("species", ["A"])
    assert T.match(top, targets, T.allowed_ranks("genus")) == ("genus", ["A", "B"])
    assert T.match(top, targets, T.allowed_ranks("family")) == ("family", ["A", "B", "C"])
    assert T.match(top, targets, ()) == (None, [])
    assert T.match(None, targets, T.RANKS) == (None, [])


def test_match_empty_names_never_match():
    top = lin("F", None, None)
    targets = {"A": [lin("F", None, None)], "B": [lin(None, None, None)], "C": [None]}
    assert T.match(top, targets, T.RANKS) == ("family", ["A"])


def test_match_any_reference_of_a_target():
    top = lin("F", "G", "G sp2")
    targets = {"A": [lin("F", "G", "G sp1"), lin("F", "G", "G sp2")]}
    assert T.match(top, targets, T.RANKS) == ("species", ["A"])


def test_split():
    assert T.split(10.0, ["a", "b"], {"a": 3, "b": 1}) == {"a": 7.5, "b": 2.5}
    assert T.split(10.0, ["a", "b"], {}) == {"a": 5.0, "b": 5.0}
    assert T.split(10.0, [], {"a": 1}) == {}


def test_fold_records_and_reasons():
    L = {"r1": lin("F", "G", "G sp1"), "r2": lin("F", "G", "G sp2"), "r3": lin("X", "Y", "Y sp"),
         "r4": lin("F", "G", "G sp9"), "m1": lin("F", "G", "G sp1"), "m2": lin("F", "G", "G sp3"),
         "n1": lin("X", "Y", "Y sp")}
    clusters = [
        dict(cluster=0, outcome="FAILED_QC", tier="species", top="r1", n_sampled=10),   # species
        dict(cluster=1, outcome="NOT_ASSESSABLE", tier="species", top="r2", n_sampled=4),  # genus
        dict(cluster=2, outcome="too_small", tier="below", top="r1", n_sampled=3),      # below
        dict(cluster=3, outcome="FAILED_QC", tier="genus", top="r3", n_sampled=2),      # nonpool
        dict(cluster=4, outcome="FAILED_QC", tier="genus", top="zz", n_sampled=5),      # no lineage
        dict(cluster=5, outcome="POOLED_MQ", tier="species", top="r1", n_sampled=99),   # not in scope
        dict(cluster=6, outcome="FAILED_QC", tier="family", top="r4", n_sampled=1),     # family cap
    ]
    targets = {"A": ["m1"], "B": ["m2"]}
    nonpool = {"N": ["n1"]}
    own = {"A": 30.0, "B": 10.0}
    recs, folded = T.fold(clusters, L, targets, nonpool, own, scale=2.0, fold_ranks=T.RANKS)   # pre-12-09
    by = {r["cluster"]: r for r in recs}
    assert 5 not in by
    assert (by[0]["fold_rank"], by[0]["fold_targets"]) == ("species", ["A"])
    assert (by[1]["fold_rank"], by[1]["fold_targets"]) == ("genus", ["A", "B"])
    assert by[2]["reason"] == "tier_below"
    assert by[3]["reason"] == "nonpool_only" and by[3]["nonpool_match"] == "genus:N"
    assert by[4]["reason"] == "no_gtdb_lineage"
    assert (by[6]["fold_rank"], by[6]["fold_targets"]) == ("family", ["A", "B"])
    assert folded["A"]["species"] == pytest.approx(20.0)
    assert folded["A"]["genus"] == pytest.approx(8.0 * 0.75)
    assert folded["B"]["genus"] == pytest.approx(8.0 * 0.25)
    assert folded["A"]["family"] == pytest.approx(2.0 * 0.75)
    total = sum(sum(v.values()) for v in folded.values())
    assert total == pytest.approx((10 + 4 + 1) * 2.0)


def test_binned_pairs(tmp_path):
    cd = str(tmp_path)
    n = 6
    # pairs 0..5; pair 5 is unassembled (ignored even with a row on a binned contig)
    un = np.zeros(n, bool)
    un[5] = True
    np.save(os.path.join(cd, "S.unassembled.mask.npy"), np.packbits(un))
    with open(os.path.join(cd, "S.unassembled.json"), "w") as fh:
        json.dump({"pairs": n, "unassembled_pairs": 1}, fh)
    with open(os.path.join(cd, "S.assembly.mappings.meta.json"), "w") as fh:
        json.dump({"contigs": ["assembly::c0", "assembly::c1", "assembly::c2"]}, fh)
    # c0 -> M1, c1 -> M2, c2 unbinned
    rows = [  # (read_ordinal, contig_id, score)
        (0, 0, 50), (0, 1, 40),          # best binned row on M1
        (1, 0, 30), (1, 1, 30),          # tie -> split
        (2, 2, 90), (2, 1, 10),          # a binned row at all -> binned (to M2)
        (3, 2, 60),                      # unbinned only
        (5, 0, 99),                      # unassembled
    ]                                    # pair 4: assembled without rows
    t = pa.table({"read_ordinal": pa.array([r[0] for r in rows], pa.int64()),
                  "contig_id": pa.array([r[1] for r in rows], pa.int32()),
                  "score": pa.array([r[2] for r in rows], pa.int32())})
    pq.write_table(t, os.path.join(cd, "S.assembly.mappings.parquet"), row_group_size=3)
    per_mag, stats, binned = T.binned_pairs(cd, "S", {"c0": "M1", "c1": "M2"}, ["M1", "M2"])
    assert per_mag.tolist() == pytest.approx([1.5, 1.5])
    assert binned.tolist() == [True, True, True, False, False, False]
    assert stats["binned_pairs"] == 3
    assert stats["assembled_without_rows"] == 1


def test_read_ordinal_of():
    assert T.read_ordinal_of("R2A_B_H2O__reads|12345") == 12345


def test_cap_lineage_and_mag_tier_in_fold():
    L = {"r1": lin("F", "G", "G sp1"), "m1": lin("F", "G", "G sp1")}
    assert T.cap_lineage(L["m1"], "genus") == lin("F", "G", None)
    assert T.cap_lineage(L["m1"], "family") == lin("F", None, None)
    assert T.cap_lineage(L["m1"], None) == L["m1"]
    clusters = [dict(cluster=0, outcome="FAILED_QC", tier="species", top="r1", n_sampled=1)]
    # a genus-tier MAG's reference is another species: no species fold through it
    recs, _ = T.fold(clusters, L, {"A": ["m1"]}, {}, {"A": 1.0}, 1.0, tiers={"A": "genus"})
    assert recs[0]["fold_rank"] == "genus"
    recs, _ = T.fold(clusters, L, {"A": ["m1"]}, {}, {"A": 1.0}, 1.0, tiers={"A": "species"})
    assert recs[0]["fold_rank"] == "species"


def _fake_cluster_run(tmp_path):
    rd = tmp_path / "run"
    (rd / "clusters").mkdir(parents=True)
    (rd / "pool").mkdir()
    (rd / "clusters" / "clusters.tsv").write_text(
        "cluster\ttop_gids\ttier\tgenome_key\tstatus\n"
        "0\tr1;r2\tspecies\tS__cluster.0000\tbuilt\n"
        "1\tr3\tgenus\tS__cluster.0001\ttoo_small\n")
    (rd / "pool" / "cluster_qc.tsv").write_text("cluster\toutcome\tbuilt_refs\ttier\n0\tFAILED_QC\tr1\tspecies\n")
    frags = ["S__reads|1", "S__reads|2", "S__reads|3", "S__reads|4", "S__unbinned|c9"]
    t = pa.table({"fragment": frags, "kind": ["read_pair"] * 4 + ["contig"],
                  "cluster": pa.array([0, 0, 1, None, 0], pa.float64()),
                  "status": ["clustered"] * 3 + ["no_hit", "clustered"]})
    pq.write_table(t, rd / "clusters" / "fragment_clusters.parquet")
    return str(rd)


def test_load_clusters_drops_now_credited_pairs(tmp_path):
    rd = _fake_cluster_run(tmp_path)
    cl, qc, rp, fc = T.load_clusters(rd, "clusters")
    assert {c["cluster"]: c["n_sampled"] for c in cl} == {0: 2, 1: 1}
    assert [c["outcome"] for c in cl] == ["FAILED_QC", "too_small"]
    assert cl[0]["top"] == "r1"
    assert fc["read_pair|clustered_now_credited"] == 0
    cl, qc, rp, fc = T.load_clusters(rd, "clusters", np.array([2, 3, 99], np.int64))
    assert {c["cluster"]: c["n_sampled"] for c in cl} == {0: 1, 1: 0}
    assert fc["read_pair|clustered_now_credited"] == 2


def test_credited_pairs_with_credit_tier(tmp_path):
    p = tmp_path / "ra.parquet"
    pq.write_table(pa.table({
        "read_ordinal": pa.array([5, 1, 3, 7], pa.int64()),
        "mag": ["M1", "M1", "M2", None],
        "status": ["RECRUITED", "RECRUITED", "LOW_IDENTITY", "UNCLASSIFIED"],
        "credit_tier": ["P", "L", None, None]}), p)
    cp = T.credited_pairs(str(p))
    assert cp["per_mag"] == {"M1": 1.0}             # P only
    assert cp["per_mag_l"] == {"M1": 1.0}           # L kept apart
    assert cp["credit_tiers"] == {"P": 1, "L": 1}
    assert cp["credited_ordinals"].tolist() == [1, 5]
    assert cp["low_mag"].to_dict() == {3: "M2"}
    assert cp["rows"] == 4


def test_nonpool_fold_amendment6():
    L = {"r1": lin("F", "G", "G sp1"), "r3": lin("X", "Y", "Y sp"), "m1": lin("F", "G", "G sp1"),
         "n1": lin("X", "Y", "Y sp"), "n2": lin("X", "Y", "Y sp2"), "p1": lin("F", "G", "G sp1")}
    clusters = [dict(cluster=0, outcome="FAILED_QC", tier="species", top="r1", n_sampled=4),
                dict(cluster=1, outcome="FAILED_QC", tier="species", top="r3", n_sampled=3)]
    targets, nonpool = {"A": ["m1"]}, {"N": ["n1"], "M": ["n2"], "P": ["p1"]}
    own = {"A": 1.0, "N": 3.0, "M": 1.0, "P": 5.0}
    recs, folded = T.fold(clusters, L, targets, nonpool, own, 2.0)          # default: off
    by = {r["cluster"]: r for r in recs}
    assert by[1]["reason"] == "nonpool_only" and by[1]["fold_kind"] is None
    recs, folded = T.fold(clusters, L, targets, nonpool, own, 2.0, nonpool_fold=True)
    by = {r["cluster"]: r for r in recs}
    # a pool target always wins over a non-pool MAG of the same species (P is not used)
    assert (by[0]["fold_kind"], by[0]["fold_targets"]) == ("pool", ["A"])
    assert "P" not in folded
    assert (by[1]["fold_kind"], by[1]["fold_rank"], by[1]["fold_targets"]) == ("nonpool", "species", ["N"])
    assert by[1]["reason"] is None and by[1]["nonpool_match"] == "species:N"
    assert folded["N"]["species"] == pytest.approx(6.0)


def test_genus_only_default_2026_12_09():
    """Andrew 2026-12-09: fold at genus or finer only; a family-only match stays unfolded ('above_genus')."""
    L = {"r1": lin("F", "G", "G sp1"), "r4": lin("F", "H", "H sp9"), "r5": lin("F", "K", "K sp"),
         "m1": lin("F", "G", "G sp1"), "n1": lin("F", "K", "K sp")}
    clusters = [
        dict(cluster=0, outcome="FAILED_QC", tier="species", top="r1", n_sampled=2),   # species fold kept
        dict(cluster=1, outcome="FAILED_QC", tier="species", top="r4", n_sampled=3),   # family only -> separate
        dict(cluster=2, outcome="FAILED_QC", tier="family", top="r1", n_sampled=1),    # family tier -> separate
        dict(cluster=3, outcome="FAILED_QC", tier="genus", top="r5", n_sampled=4),     # genus on a non-pool MAG
    ]
    targets, nonpool, own = {"A": ["m1"]}, {"N": ["n1"]}, {"A": 1.0, "N": 1.0}
    assert T.FOLD_RANKS == ("species", "genus")
    recs, folded = T.fold(clusters, L, targets, nonpool, own, 1.0, nonpool_fold=True)
    by = {r["cluster"]: r for r in recs}
    assert (by[0]["fold_rank"], by[0]["fold_targets"]) == ("species", ["A"])
    assert by[1]["fold_rank"] is None and by[1]["reason"] == "above_genus"
    assert by[1]["above_genus_match"] == "pool:family:A"
    assert by[2]["fold_rank"] is None and by[2]["reason"] == "above_genus"
    # before 12-09 the pool target's family match won; now the non-pool MAG's genus match folds it
    assert (by[3]["fold_kind"], by[3]["fold_rank"], by[3]["fold_targets"]) == ("nonpool", "genus", ["N"])
    assert all(v["family"] == 0 for v in folded.values())
    old, _ = T.fold(clusters, L, targets, nonpool, own, 1.0, nonpool_fold=True, fold_ranks=T.RANKS)
    ob = {r["cluster"]: r for r in old}
    assert [ob[i]["fold_rank"] for i in range(4)] == ["species", "family", "family", "family"]
    assert "above_genus" in T.REASONS
