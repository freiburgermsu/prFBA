"""Steps 8-9 (cluster.py) and the cluster_sim simulator on toy data.

Covers: top-hit sets and the pair (sum over mates) aggregation from a hand-written PAF, the
no_hit / uninformative / capped rules and the cap-truncation bound (hand-written cases and three
real-minimap2 probes), the PAF checks (query length, target genomes, import flags, split
prefix, query count, target binding, job query sha256), the pool (step-6 / step-7 union by
original id, routes, the pyarrow read filter), the partial-step-7 refusal and the step-7
summary keys, idf vectors, the k range, k0 = 0 (unclustered), the exact cosine silhouette
(against sklearn), k selection on separable toy clusters, consensus support / order / tier /
eligibility and the float32 tier tolerance, the output schema of a whole run on tiny random
genomes (real minimap2, no build), resume and refusal on changed settings, the memory guard,
the PAF import route (stop after pool, map elsewhere, import: identical outputs), per-key genome
builds (a failing key, resume after an interruption: the progress.jsonl journal, its compaction
and a torn last line; partial builds; the reuse rule), the calibration label's binding to the
rule, cluster.py and fragsearch.py, the target-list CLI helpers, the launcher, and simulator
determinism. Step-8 rule candidates (W6c): names and constants, every rule on synthetic top hits
(one organism split across three relatives at ANI 88-91; two organisms kept apart; tau 80
joining them), cohit thresholds, refset keys and ties, the nbhd-post merge order, components and
the max projection, the ANI tau / AF rule, the skani triangle parser on captured real output,
reference_ani's cache and memory guard (a fake skani) and a real skani run, the 'ani' stage and
rule switches in run(), a partial build through run(), the resume of 'genome' runs made before
the rule candidates (toy records and the stored pilot fingerprints, read-only), per-rule
calibration, the CLI --rule, and 'genome' reproducing the pilot's outputs (a copy). cluster_sim (README section 2, A1-A6): the literal-plus-reverse exclusion, the
confusable-group choice and protected relatives, the separation statistic on synthetic labels
(over-split vs merged), the majority answers rule, the pre-registration record and its
refusals, the verdict log and calibration gate, and the stamped-input sha256 check.
Run: ~/Documents/py_venv/bin/python -m pytest mag_pipeline/tests/test_cluster.py (from prFBA/)
"""
import gzip
import json
import os
import shutil
import sys

import numpy as np
import pytest

from mag_pipeline import cluster as CL
from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline.validation.cluster_sim import prereg as PR
from mag_pipeline.validation.cluster_sim import score as SC
from mag_pipeline.validation.cluster_sim import sim as SM
from mag_pipeline.validation.cluster_sim import simulate as SIM
from mag_pipeline.validation.length_study import study as ST


@pytest.fixture(autouse=True)
def _plenty_of_memory(monkeypatch):
    """The memory guard reads /proc/meminfo; tests must not depend on FM's load."""
    monkeypatch.setattr(CL, "_mem_available_gb", lambda: 1000.0)


# ------------------------------------------------------------------------------ PAF helpers
def paf_row(q, qlen, qs, qe, target, matches, blen, AS, tp="P", strand="+", tlen=100000,
            ts=0):
    te = ts + (qe - qs)
    return "\t".join(map(str, [q, qlen, qs, qe, strand, target, tlen, ts, te, matches, blen, 60,
                               f"tp:A:{tp}", f"AS:i:{AS}", f"ms:i:{AS}", "s1:i:100"])) + "\n"


def write_paf(path, rows):
    with gzip.open(path, "wt") as fh:
        fh.writelines(rows)


# ----------------------------------------------------------------------------- top hits
def test_decide_tophits_ratio_order_and_statuses():
    hits = {"1.1": (100.0, 95.0, 100.0), "2.1": (95.0, 96.0, 100.0), "3.1": (89.0, 80.0, 100.0),
            "4.1": (90.0, 99.0, 100.0)}
    st, n, bg, bid, top = CL.decide_tophits(hits)
    assert st == CL.TH_OK and n == 3                       # 3.1 is below 0.9 x 100
    assert [g for g, _, _ in top] == ["1.1", "2.1", "4.1"]
    assert bg == "1.1" and bid == pytest.approx(0.95)
    assert top[1][1] == pytest.approx(0.95) and top[2][1] == pytest.approx(0.90)
    # exact score tie: identity, then genome id decides the best
    st, n, bg, bid, top = CL.decide_tophits({"9.1": (50.0, 45, 50), "8.1": (50.0, 45, 50)})
    assert bg == "8.1" and n == 2
    assert CL.decide_tophits({})[0] == CL.TH_NO_HIT
    assert CL.decide_tophits({"1.1": (0.0, 0, 0)})[0] == CL.TH_NO_HIT
    many = {f"{i}.1": (100.0, 99, 100) for i in range(51)}
    st, n, bg, bid, top = CL.decide_tophits(many)
    assert st == CL.TH_UNINFORMATIVE and n == 51 and top == [] and bg == "0.1"
    st, n, *_ = CL.decide_tophits(dict(list(many.items())[:50]))
    assert st == CL.TH_OK and n == 50


def test_tophits_from_pafs_pairs_and_contigs(tmp_path):
    cp, rp = str(tmp_path / "c.paf.gz"), str(tmp_path / "r.paf.gz")
    write_paf(cp, [
        # c0: two blocks on genome 1.1 (one overlapping a better block: dropped), one on 2.1
        paf_row("c0", 1000, 0, 600, "1.1|a", 580, 600, 1100),
        paf_row("c0", 1000, 590, 1000, "1.1|a", 400, 410, 780),
        paf_row("c0", 1000, 0, 600, "1.1|b", 500, 600, 600, tp="S"),
        paf_row("c0", 1000, 0, 1000, "2.1|x", 900, 1000, 1700, tp="S"),
        paf_row("c2", 500, 0, 500, "3.1|z", 450, 500, 800),
    ])
    write_paf(rp, [
        # pair 0: mate 1 hits A and B equally, mate 2 only A -> A best, B = 150/300 < 0.9
        paf_row("r0/1", 150, 0, 150, "10.1|a", 148, 150, 150),
        paf_row("r0/1", 150, 0, 150, "11.1|b", 147, 150, 150, tp="S"),
        paf_row("r0/2", 150, 0, 150, "10.1|a", 149, 150, 150),
        # pair 1: only mate 2 aligned, to two genomes within 0.9
        paf_row("r1/2", 150, 0, 150, "10.1|a", 140, 150, 100),
        paf_row("r1/2", 150, 0, 150, "12.1|c", 141, 150, 95, tp="S"),
        # pair 2: no row; pair 3: both mates hit B and C -> sums
        paf_row("r3/1", 150, 0, 150, "11.1|b", 150, 150, 160),
        paf_row("r3/1", 150, 0, 150, "12.1|c", 145, 150, 150, tp="S"),
        paf_row("r3/2", 150, 0, 140, "11.1|b", 140, 140, 150),
        paf_row("r3/2", 150, 0, 150, "12.1|c", 150, 150, 150, tp="S"),
    ])
    th = CL.tophits_from_pafs(3, 4, cp, rp)
    vocab = list(th["vocab"])
    st = th["status"]
    assert list(st) == [CL.TH_OK, CL.TH_NO_HIT, CL.TH_OK, CL.TH_OK, CL.TH_OK, CL.TH_NO_HIT,
                        CL.TH_OK]

    def top(row):
        a, b = th["indptr"][row], th["indptr"][row + 1]
        return {vocab[g]: (float(w), float(i)) for g, w, i in
                zip(th["gidx"][a:b], th["w"][a:b], th["ident"][a:b])}
    # c0: 1.1 score 1100 + 780 = 1880 (overlap 10 bp <= 10% kept); 2.1 1700 -> 0.904 x best
    t0 = top(0)
    assert set(t0) == {"1.1", "2.1"}
    assert t0["2.1"][0] == pytest.approx(1700 / 1880, rel=1e-6)
    assert t0["1.1"][1] == pytest.approx((580 + 400) / (600 + 410), rel=1e-6)
    assert vocab[th["best_g"][0]] == "1.1"
    # pair 0 (row 3): 10.1 = 150 + 150, 11.1 = 150 -> only 10.1; identity (148+149)/300
    t3 = top(3)
    assert set(t3) == {"10.1"} and t3["10.1"][1] == pytest.approx(297 / 300, rel=1e-6)
    assert th["n_top"][3] == 1
    # pair 1 (row 4): one mate, two genomes (95/100 >= 0.9)
    assert set(top(4)) == {"10.1", "12.1"}
    # pair 3 (row 6): 11.1 = 310, 12.1 = 300 -> both; identity sums over both mates
    t6 = top(6)
    assert set(t6) == {"11.1", "12.1"}
    assert t6["11.1"][1] == pytest.approx(290 / 290, rel=1e-6)
    assert t6["12.1"][1] == pytest.approx(295 / 300, rel=1e-6)
    assert t6["12.1"][0] == pytest.approx(300 / 310, rel=1e-6)
    assert not th["capped"].any()


def test_tophits_capped_and_order_checks(tmp_path):
    rp = str(tmp_path / "r.paf.gz")
    rows = [paf_row("r0/1", 150, 0, 150, "1.1|a", 150, 150, 300)]
    rows += [paf_row("r0/1", 150, 0, 150, f"{i + 2}.1|a", 150, 150, 300, tp="S")
             for i in range(50)]
    write_paf(rp, rows)
    th = CL.tophits_from_pafs(0, 1, None, rp, cap_read=50)
    assert th["capped"][0] and th["status"][0] == CL.TH_UNINFORMATIVE and th["n_top"][0] == 51
    assert not CL.tophits_from_pafs(0, 1, None, rp)["capped"][0]      # step 8's default cap is 1000
    bad = str(tmp_path / "bad.paf.gz")
    write_paf(bad, [paf_row("r1/1", 150, 0, 150, "1.1|a", 150, 150, 300),
                    paf_row("r0/1", 150, 0, 150, "1.1|a", 150, 150, 300)])
    with pytest.raises(ValueError):
        CL.tophits_from_pafs(0, 2, None, bad)


def test_tophits_length_and_target_checks(tmp_path):
    cp, rp = str(tmp_path / "c.paf.gz"), str(tmp_path / "r.paf.gz")
    write_paf(cp, [paf_row("c0", 100, 0, 100, "1.1|a", 99, 100, 190)])
    write_paf(rp, [paf_row("r0/1", 150, 0, 150, "1.1|a", 150, 150, 300),
                   paf_row("r0/2", 150, 0, 150, "2.1|a", 150, 150, 300)])
    ok = CL.tophits_from_pafs(1, 1, cp, rp, contig_len=[100], pair_len=[300],
                              allowed_genomes={"1.1", "2.1"})
    assert list(ok["status"]) == [CL.TH_OK, CL.TH_OK]
    with pytest.raises(ValueError, match="pool's c0"):
        CL.tophits_from_pafs(1, 0, cp, None, contig_len=[99])
    with pytest.raises(ValueError, match="add up to"):
        CL.tophits_from_pafs(0, 1, None, rp, pair_len=[302])
    with pytest.raises(ValueError, match="longer than"):
        CL.tophits_from_pafs(0, 1, None, rp, pair_len=[149])
    with pytest.raises(ValueError, match="not in the target list"):
        CL.tophits_from_pafs(0, 1, None, rp, allowed_genomes={"1.1"})
    # the -N of an imported run sets the capped count; a capped mate whose dropped genomes
    # could tie the best (all six at AS 300) leaves the pair uninformative (cap rule)
    rows = [paf_row("r0/1", 150, 0, 150, f"{i + 1}.1|a", 150, 150, 300, tp="P" if i == 0 else "S")
            for i in range(6)]
    write_paf(rp, rows)
    th = CL.tophits_from_pafs(0, 1, None, rp)
    assert not th["capped"][0] and th["status"][0] == CL.TH_OK
    th = CL.tophits_from_pafs(0, 1, None, rp, cap_read=5)
    assert th["capped"][0] and th["cap_trunc"][0] and th["status"][0] == CL.TH_UNINFORMATIVE
    assert th["n_top"][0] == 6 and th["indptr"][-1] == 0
    off = CL.tophits_from_pafs(0, 1, None, rp, cap_read=5, cap_rule=None)
    assert off["capped"][0] and not off["cap_trunc"][0] and off["status"][0] == CL.TH_OK


def test_paf_import_record_flags(tmp_path):
    d = tmp_path / "job"
    d.mkdir()
    paf = str(d / "hits.paf.gz")
    write_paf(paf, [paf_row("r0/1", 150, 0, 150, "1.1|a", 150, 150, 300)])
    run_ = ("[M::main::1.0*1.0] loaded/built the index for 9 target sequence(s)\n"
            "[M::worker_pipeline::2.0*1.0] mapped 6 sequences\n"
            "[M::main::3.0*1.0] loaded/built the index for 4 target sequence(s)\n"
            "[M::worker_pipeline::4.0*1.0] mapped 6 sequences\n"
            "[M::worker_pipeline::5.0*1.0] mapped 6 sequences\n")
    good = (run_ + "[M::main] Version: 2.28-r1209\n[M::main] CMD: minimap2 -x sr -c -N 1000 "
            "-p 0.2 --secondary=yes --frag=no -t 32 -I 4G --split-prefix tmp/part - query.gz\n"
            "[M::main] Real time: 5.1 sec; CPU: 9.0 sec; Peak RSS: 1.0 GB\n")
    (d / "minimap2.log").write_text(good)
    rec = CL.paf_import_record(paf, "read_pair")
    assert rec["n_cap"] == 1000 and rec["split_index"] == "4G" and rec["preset"] == "sr"
    assert rec["n_index_parts"] == 2 and rec["n_sequences_mapped"] == 18
    assert rec["job_query_sha256"] == "unverified" and rec["targets_binding"] is None
    # 6 queries over 2 parts + the merge: 18 logged; another count is another query file
    assert CL.paf_import_record(paf, "read_pair", n_queries=6)["n_sequences_mapped"] == 18
    with pytest.raises(ValueError, match="mapped 18 sequences"):
        CL.paf_import_record(paf, "read_pair", n_queries=8)
    # map_fragments appends runs to one log: only the last finished run counts
    (d / "minimap2.log").write_text(good.replace("mapped 6", "mapped 4") + good)
    assert CL.paf_import_record(paf, "read_pair", n_queries=6)["n_sequences_mapped"] == 18
    for bad in (good.replace(" --secondary=yes", ""), good.replace("-N 1000", "-N 5"),
                good.replace("-N 1000", "-N 50"),      # step 8's cap before 2026-12-10: refused
                good.replace("-p 0.2", "-p 0.5"),      # step 8's -p before 2026-12-11: refused
                good.replace("-x sr", "-x map-ont"), good.replace(" --split-prefix tmp/part", "")):
        (d / "minimap2.log").write_text(bad)
        with pytest.raises(ValueError):
            CL.paf_import_record(paf, "read_pair")
    (d / "minimap2.log").write_text(good.replace("-x sr", "-x map-ont").replace("-p 0.2", "-p 0.5"))
    with pytest.raises(ValueError, match=r"-p 0.5 \(want 0.2\)"):   # contigs at -p 0.2 since 2026-12-11 too
        CL.paf_import_record(paf, "contig")
    (d / "minimap2.log").write_text(good.replace("-x sr", "-x map-ont"))
    assert CL.paf_import_record(paf, "contig")["preset"] == "map-ont"
    os.remove(d / "minimap2.log")
    with pytest.raises(FileNotFoundError):
        CL.paf_import_record(paf, "contig")


# ---------------------------------------------------------------------------------- pool
def test_pool_contigs_union_and_routes():
    ca = [dict(contig="S__unbinned|a", length="1000", status="UNCLASSIFIED"),
          dict(contig="S__unbinned|b", length="1000", status="RECRUITED"),
          dict(contig="S__unbinned|c", length="1000", status="LOW_IDENTITY"),
          dict(contig="S__unbinned|d", length="1000", status="AMBIGUOUS"),
          dict(contig="S__unbinned|e|x", length="1000", status="DECOY")]
    rt = [dict(fragment="S__unbinned|b", length="1000", route="pool", genome_key=""),
          dict(fragment="S__unbinned|c", length="1000", route="own_genome", genome_key="k1"),
          dict(fragment="S__unbinned|d", length="1000", route="pool", genome_key=""),
          dict(fragment="S__mag1|e|x", length="1000", route="weird", genome_key=""),
          dict(fragment="S__unbinned|f", length="1200", route="pool", genome_key=""),
          dict(fragment="S__unbinned|g", length="1300", route="own_genome", genome_key="k2")]
    names, exp, info = CL.pool_contigs(ca, rt)
    # step-6 order first, then step-7-only rows; matched by original id ('e|x' via S__mag1)
    assert names == ["S__unbinned|a", "S__unbinned|d", "S__unbinned|e|x", "S__unbinned|f"]
    assert exp["S__unbinned|f"] == "1200"
    assert (info["n_credited"], info["n_routed_own_genome"], info["n_pool"]) == (1, 1, 4)
    r = info["routing"]
    assert r["by_route"] == {"pool": 3, "own_genome": 2, "weird": 1}
    assert r["unknown_routes"] == {"weird": 1}
    assert r["n_step7_only_pooled"] == 1
    assert r["n_step7_only_by_route"] == {"pool": 1, "own_genome": 1}
    assert r["n_credited_in_step6_but_routed"] == 1
    names2, _, info2 = CL.pool_contigs(ca, None)
    assert names2 == ["S__unbinned|a", "S__unbinned|c", "S__unbinned|d", "S__unbinned|e|x"]
    assert info2["routing"] is None
    with pytest.raises(ValueError):
        CL.pool_contigs(ca + [dict(contig="M__x|a", length="1", status="DECOY")], None)
    with pytest.raises(ValueError):
        CL.pool_contigs(ca, rt + [dict(fragment="S__mag2|d", route="pool")])


def test_read_pool_ordinals(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    p = str(tmp_path / "ra.parquet")
    pq.write_table(pa.table({
        "read_ordinal": pa.array([5, 1, 2, 9, 7, 3], pa.int64()),
        "status": pa.array(["UNCLASSIFIED", "RECRUITED", None, "CLUSTER_CREDIT", "DECOY",
                            "UNCLASSIFIED"])}), p, row_group_size=2)
    assert pq.ParquetFile(p).num_row_groups == 3
    ords, counts, n, n_cred = CL.read_pool_ordinals(p)
    assert list(ords) == [2, 3, 5, 7] and (n, n_cred) == (6, 2)
    assert counts == {"UNCLASSIFIED": 2, "RECRUITED": 1, "": 1, "CLUSTER_CREDIT": 1, "DECOY": 1}


# ------------------------------------------------------------------------------ vectors
def test_tfidf_rows_idf_and_norms():
    # rows: {0,1}, {1}, {1,2}; genome 1 is in every row -> idf 0
    indptr = np.array([0, 2, 3, 5])
    gidx = np.array([0, 1, 1, 1, 2])
    w = np.array([1.0, 0.9, 1.0, 1.0, 0.95])
    X, idf, df, n_fb = CL.tfidf_rows(indptr, gidx, w, 3)
    assert list(df) == [1, 3, 1]
    assert idf == pytest.approx([np.log(3), 0.0, np.log(3)])
    assert n_fb == 1                              # row 1 ({1} only) falls back to raw W
    norms = np.sqrt(np.asarray(X.multiply(X).sum(axis=1)).ravel())
    assert norms == pytest.approx([1, 1, 1])
    dense = X.toarray()
    assert dense[0] == pytest.approx([1, 0, 0]) and dense[1] == pytest.approx([0, 1, 0])
    assert dense[2] == pytest.approx([0, 0, 1])


def test_k_candidates():
    assert CL.k_candidates(0, 100) == []
    assert CL.k_candidates(1, 100) == [2]
    assert CL.k_candidates(5, 100) == [3, 4, 5, 6, 7, 8, 9, 10]
    assert CL.k_candidates(5, 6) == [3, 4, 5]               # clamped to n - 1
    g = CL.k_candidates(300, 100000, grid_max=24)
    assert len(g) <= 25 and g[0] == 150 and g[-1] == 600 and 300 in g
    assert CL.k_candidates(3, 2) == []


def test_silhouette_matches_sklearn():
    import scipy.sparse as sp
    from sklearn.metrics import silhouette_samples
    rng = np.random.default_rng(3)
    dense = rng.random((60, 12)) * (rng.random((60, 12)) < 0.4)
    dense[dense.sum(axis=1) == 0, 0] = 1.0
    dense /= np.linalg.norm(dense, axis=1, keepdims=True)
    X = sp.csr_matrix(dense)
    labels = rng.integers(0, 4, 60)
    labels[7] = 4                                           # a singleton cluster
    mine = CL.silhouette_values(X, labels)
    ref = silhouette_samples(dense, labels, metric="cosine")
    assert mine == pytest.approx(ref, abs=1e-6)
    assert CL.silhouette_values(X, np.zeros(60, dtype=int)) is None


def _toy_groups(n_per=40, seed=0):
    """Four groups of fragments; each group's top-hit sets are subsets of its own 3 genomes,
    with one shared 'conserved' genome (index 12) in a few fragments of every group."""
    rng = np.random.default_rng(seed)
    indptr, gidx, w, ident, truth = [0], [], [], [], []
    for grp in range(4):
        own = [grp * 3, grp * 3 + 1, grp * 3 + 2]
        for _ in range(n_per):
            k = rng.integers(1, 4)
            gs = sorted(rng.choice(own, size=k, replace=False).tolist())
            if rng.random() < 0.1:
                gs.append(12)
            gidx += gs
            w += [1.0] + [float(rng.uniform(0.9, 1.0)) for _ in gs[1:]]
            ident += [0.9 + 0.02 * grp] * len(gs)
            indptr.append(len(gidx))
            truth.append(grp)
    return (np.array(indptr), np.array(gidx), np.array(w), np.array(ident, dtype=np.float32),
            np.array(truth))


def test_choose_k_on_separable_groups():
    from sklearn.metrics import adjusted_rand_score
    indptr, gidx, w, _, truth = _toy_groups()
    X, *_ = CL.tfidf_rows(indptr, gidx, w, 13)
    # k0 = 4 groups x ~3 best-hit genomes; the range [k0/2, 2 k0] holds 4
    k, curve, m = CL.choose_k(X, 6)
    assert m == len(truth) and [c["k"] for c in curve] == list(range(3, 13))
    assert k == 4
    labels = CL.spherical_kmeans(X, k)
    assert adjusted_rand_score(truth, labels) == pytest.approx(1.0)
    assert np.bincount(labels).tolist() == sorted(np.bincount(labels).tolist(), reverse=True)
    # fixed seed: same labels again
    assert (CL.spherical_kmeans(X, k) == labels).all()


def _th_from(indptr, gidx, w, ident, n_genomes):
    n = len(indptr) - 1
    best_g = np.array([gidx[indptr[i]] for i in range(n)], dtype=np.int32)
    return dict(status=np.zeros(n, np.int8), n_top=np.diff(indptr).astype(np.int32),
                best_g=best_g, best_id=np.full(n, 0.9, np.float32),
                capped=np.zeros(n, bool), indptr=np.asarray(indptr, np.int64),
                gidx=np.asarray(gidx, np.int32), w=np.asarray(w, np.float32),
                ident=np.asarray(ident, np.float32),
                vocab=np.array([f"{i + 1}.1" for i in range(n_genomes)], dtype=object))


def test_cluster_tophits_end_to_end_toy():
    indptr, gidx, w, ident, truth = _toy_groups()
    th = _th_from(indptr, gidx, w, ident, 13)
    rec, arr = CL.cluster_tophits(th, rule="genome", threads=1)
    assert 4 <= rec["k0"] <= 12 and rec["k"] == 4 and rec["n_clusters"] == 4
    assert rec["silhouette_full"] > 0.5
    from sklearn.metrics import adjusted_rand_score
    assert adjusted_rand_score(truth[arr["rows"]], arr["labels"]) == pytest.approx(1.0)


# ---------------------------------------------------------------------------- consensus
def test_consensus_support_order_tier_and_eligibility():
    # cluster 0: 20 members; genome A in 20, B in 12 (support .6), C in 10 (.5), D in 9 (.45)
    # B and E tie on support (.6): E has the higher mean identity -> E before B
    rows_g, rows_i = [], []
    for i in range(20):
        g, idn = [0], [0.96]
        if i < 12:
            g.append(1); idn.append(0.90)
            g.append(4); idn.append(0.93)
        if i < 10:
            g.append(2); idn.append(0.88)
        if i < 9:
            g.append(3); idn.append(0.87)
        rows_g.append(g); rows_i.append(idn)
    # cluster 1: 3 members of 3 kb each (9 kb >= 5 kb): genome F at 0.83 -> family tier
    # cluster 2: 2 members of 150 bp -> too small; cluster 3: 25 members at 0.79 -> below
    for _ in range(3):
        rows_g.append([5]); rows_i.append([0.83])
    for _ in range(2):
        rows_g.append([6]); rows_i.append([0.99])
    for _ in range(25):
        rows_g.append([7]); rows_i.append([0.79])
    indptr = np.cumsum([0] + [len(g) for g in rows_g])
    th = _th_from(indptr, sum(rows_g, []), np.ones(indptr[-1]), sum(rows_i, []), 8)
    labels = np.array([0] * 20 + [1] * 3 + [2] * 2 + [3] * 25)
    rows = np.arange(len(labels))
    lengths = np.array([150] * 20 + [3000] * 3 + [150] * 2 + [150] * 25)
    out = CL.consensus_clusters(th, rows, labels, lengths)
    c0, c1, c2, c3 = out
    assert [r["genome_id"] for r in c0["refs"]] == ["1.1", "5.1", "2.1", "3.1"]
    assert [round(r["support"], 3) for r in c0["refs"]] == [1.0, 0.6, 0.6, 0.5]
    assert c0["refs"][1]["mean_identity"] == pytest.approx(0.93)
    assert c0["tier"] == "species" and c0["eligible"] and c0["top_identity"] == pytest.approx(0.96)
    assert c1["eligible"] and c1["bp"] == 9000 and c1["tier"] == "family"
    assert not c2["eligible"] and c2["n_members"] == 2
    assert c3["eligible"] and c3["tier"] == "below"
    assert CL.tier_of(0.95) == "species" and CL.tier_of(0.8499) == "family"
    assert CL.tier_of(0.85) == "genus" and CL.tier_of(None) == "below"
    rec = CL.selection_record("S__cluster.0000", c0, lambda g: {"Family": "Fam", "Genus": "G",
                                                                "Species": f"sp {g}"})
    assert rec["n_selected"] == 4 and rec["tier"] == "species"
    assert [s["genome_id"] for s in rec["selected"]] == ["1.1", "5.1", "2.1", "3.1"]
    assert rec["cluster"]["supports"]["5.1"] == pytest.approx(0.6)
    assert rec["consensus_family"] == "Fam" and "uncalibrated" in rec["flags"]


def test_consensus_caps_at_five():
    rows_g = [[0, 1, 2, 3, 4, 5, 6]] * 20
    indptr = np.cumsum([0] + [7] * 20)
    th = _th_from(indptr, sum(rows_g, []), np.ones(140), [0.9] * 140, 7)
    out = CL.consensus_clusters(th, np.arange(20), np.zeros(20, int), np.full(20, 300))
    assert [r["genome_id"] for r in out[0]["refs"]] == ["1.1", "2.1", "3.1", "4.1", "5.1"]


# ------------------------------------------------------------------- whole run (tiny data)
def _random_genome(rng, n):
    return "".join(rng.choice(list("ACGT"), size=n))


def _mutate(seq, rate, rng):
    a = np.frombuffer(seq.encode(), dtype=np.uint8).copy()
    SIM.substitute(a.reshape(1, -1), rng, rate)
    return a.tobytes().decode()


@pytest.fixture
def toy_run(tmp_path):
    """Six 30-kb target genomes (101.1 .. 106.1; 102 is 101 at 4% divergence, 104 of 103, 106
    of 105) and three organisms (2% from 101, 103, 105). A fake run directory holds their
    contigs (assembly + step-6 table + routing) and read pairs (FASTQ + read table)."""
    rng = np.random.default_rng(11)
    tdir = tmp_path / "targets"
    tdir.mkdir()
    base = {101: _random_genome(rng, 30000), 103: _random_genome(rng, 30000),
            105: _random_genome(rng, 30000)}
    genomes = {}
    for b, s in base.items():
        genomes[f"{b}.1"] = s
        genomes[f"{b + 1}.1"] = _mutate(s, 0.04, rng)
    targets = []
    for g, s in genomes.items():
        p = str(tdir / f"{g}.fna")
        C.write_fasta(p, [(f"{g}|ctg1", s)])
        targets.append(p)
    rd = tmp_path / "run"
    (rd / "inputs").mkdir(parents=True)
    contigs, ca_rows, rt_rows, r1, r2, truth = [], [], [], [], [], {}
    for k, b in enumerate(base):
        org = _mutate(base[b], 0.02, rng)
        for i in range(8):
            L = 1500
            st = int(rng.integers(0, 30000 - L))
            name = f"o{b}_f{i}"
            contigs.append((name, org[st:st + L]))
            full = f"S__unbinned|{name}"
            status = "UNCLASSIFIED"
            if i == 0:
                status = "RECRUITED"
            if i == 1:
                status = "CLUSTER_CREDIT"
            ca_rows.append(dict(contig=full, length=L, status=status, reason="toy"))
            rt_rows.append(dict(fragment=full, length=L, engine="e1", resolved=1, tier="species",
                                n_selected=1, genome_key=("S__frag.x" if i == 2 else ""),
                                route=("own_genome" if i == 2 else "pool"), reason="toy"))
            truth[full] = b
        a, bb, _ = SIM.simulate_pairs([("c", org)], 120, rng)
        r1 += a
        r2 += bb
    names = [f"p{j}" for j in range(len(r1))]
    SIM.write_fastq_pairs(str(rd / "inputs" / "r1.fq.gz"), str(rd / "inputs" / "r2.fq.gz"),
                          r1, r2, names)
    C.write_fasta(str(rd / "inputs" / "assembly.fa"), contigs)
    C.write_json(str(rd / "run.json"), {"sample": "S", "inputs": {
        "sample": "S", "assembly": str(rd / "inputs" / "assembly.fa"),
        "reads1": str(rd / "inputs" / "r1.fq.gz"), "reads2": str(rd / "inputs" / "r2.fq.gz")}})
    C.write_tsv(str(rd / "recruit" / "contig_assignments.tsv"), ca_rows,
                ("contig", "length", "mag", "identity", "aln_frac", "runner_up_identity", "tnf_z",
                 "cov_z", "status", "reason"))
    C.write_tsv(str(rd / "fragments" / "routing.tsv"), rt_rows,
                ("fragment", "length", "engine", "resolved", "tier", "n_selected", "genome_key",
                 "route", "reason"))
    import pyarrow as pa
    import pyarrow.parquet as pq
    n = len(r1)
    st = ["RECRUITED" if j % 50 == 0 else "UNCLASSIFIED" for j in range(n)]
    pq.write_table(pa.table({"read_ordinal": pa.array(np.arange(n), pa.int64()),
                             "mag": pa.array([""] * n), "identity": pa.array([None] * n, pa.float64()),
                             "tier": pa.array([""] * n), "status": pa.array(st)}),
                   str(rd / "recruit" / "read_assignments.parquet"))
    return dict(run_dir=str(rd), targets=targets, n_pairs=n, read_status=st)


def test_run_outputs_schema_resume_and_refusal(toy_run, monkeypatch, tmp_path):
    import pyarrow.parquet as pq
    # Isolate the run from the package's live validation/cluster_sim/CALIBRATION.json: run()
    # looks calibration_label up as a module global, and the real function is kept, so a run
    # without a calibration record must still come out 'uncalibrated'.
    real_label = CL.calibration_label
    monkeypatch.setattr(CL, "calibration_label", lambda path=None, rule=CL.DEFAULT_RULE:
                        real_label(path=str(tmp_path / "no_CALIBRATION.json"), rule=rule))
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    lin = {g: {"Family": "F", "Genus": "G", "Species": f"sp{g[:3]}"} for g in
           [os.path.basename(t)[:-4] for t in targets]}
    s = CL.run(rd, targets=targets, lineage_fn=lin.get, threads=2, split_index="40k",
               build=False)
    out = os.path.join(rd, "clusters")
    t = pq.read_table(os.path.join(out, "fragment_clusters.parquet"))
    assert tuple(t.schema.names) == CL.FRAGMENT_COLUMNS
    assert [str(x) for x in t.schema.types] == ["string", "string", "int64", "int32", "int32",
                                                 "string", "double", "string"]
    df = t.to_pandas()
    # credited / routed contigs and credited pairs are not in the pool
    assert not any(f.endswith(("_f0", "_f1", "_f2")) for f in df.fragment)
    n_cred = sum(1 for x in toy_run["read_status"] if x == "RECRUITED")
    assert (df.kind == "read_pair").sum() == toy_run["n_pairs"] - n_cred
    assert (df.kind == "contig").sum() == 3 * 5
    assert set(df.status) <= {"clustered", "no_hit", "uninformative"}
    assert df.loc[df.status == "clustered", "cluster"].notna().all()
    assert df.loc[df.status != "clustered", "cluster"].isna().all()
    assert (df.loc[df.kind == "read_pair", "length"] == 300).all()
    assert df.fragment[df.kind == "read_pair"].str.match(r"^S__reads\|\d+$").all()
    with open(os.path.join(out, "clusters.tsv")) as fh:
        assert fh.readline().rstrip("\n").split("\t") == list(CL.CLUSTER_COLUMNS)
    rows = C.read_tsv(os.path.join(out, "clusters.tsv"))
    # three organisms -> three clusters, each anchored on its closest genome at species tier
    big = [r for r in rows if r["status"] == "not_built"]
    assert sorted(r["top_gids"].split(";")[0] for r in big) == ["101.1", "103.1", "105.1"]
    assert all(r["tier"] == "species" for r in big)
    assert s["clustering"]["k"] >= 3 and s["calibration"] == "uncalibrated"
    assert s["pool"]["contigs"]["n_credited"] == 6 and s["pool"]["contigs"]["n_routed_own_genome"] == 3
    # resume: every stage reused, identical outputs
    before = open(os.path.join(out, "clusters.tsv")).read()
    CL.run(rd, targets=targets, lineage_fn=lin.get, threads=2, split_index="40k", build=False)
    assert open(os.path.join(out, "clusters.tsv")).read() == before
    # other targets: the map stage refuses until --redo map
    with pytest.raises(RuntimeError):
        CL.run(rd, targets=targets[:4], lineage_fn=lin.get, threads=2, split_index="40k",
               build=False)
    CL.run(rd, targets=targets, lineage_fn=lin.get, threads=2, split_index="40k", build=False,
           redo="cluster")


def test_paf_import_route_equals_local_mapping(toy_run, tmp_path):
    """stop after the pool, map the queries 'elsewhere' (here, with the module's own flags and
    a log holding the CMD line), import: the outputs equal a normal run's; a PAF that hits a
    genome outside the target list is refused."""
    import pyarrow.parquet as pq
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    lin = {}
    CL.run(rd, targets=targets, lineage_fn=lin.get, threads=2, split_index="40k", build=False)
    ref_tsv = open(os.path.join(rd, "clusters", "clusters.tsv")).read()
    ref = pq.read_table(os.path.join(rd, "clusters", "fragment_clusters.parquet"))
    rd2 = str(tmp_path / "run2")
    shutil.copytree(rd, rd2, ignore=shutil.ignore_patterns("clusters"))
    res = CL.run(rd2, targets=targets, lineage_fn=lin.get, threads=2, split_index="40k",
                 build=False, stop_after="pool")
    assert res["stopped_after"] == "pool" and res["queries"]["reads_sha256"]
    assert not os.path.exists(os.path.join(rd2, "clusters", "clusters.tsv"))
    def map_ext(name, tl):
        out = {}
        for k, kind in (("reads", "read_pair"), ("contigs", "contig")):
            os.makedirs(tmp_path / name / k)
            out[k] = str(tmp_path / name / k / "hits.paf.gz")
            CL.map_queries(res["queries"][k], tl, out[k], kind=kind, threads=2,
                           split_index="40k")
        return out
    pafs = map_ext("ext", targets)
    run_import = dict(lineage_fn=lin.get, threads=2, split_index="40k", build=False)
    # no record of what the PAFs were mapped against: refused
    with pytest.raises(FileNotFoundError, match="no record of the targets"):
        CL.run(rd2, targets=targets, reads_paf=pafs["reads"], contigs_paf=pafs["contigs"],
               **run_import)
    for k in pafs:
        CL.save_targets_listing(pafs[k] + ".targets.tsv", targets)
    s2 = CL.run(rd2, targets=targets, reads_paf=pafs["reads"], contigs_paf=pafs["contigs"],
                **run_import)
    assert open(os.path.join(rd2, "clusters", "clusters.tsv")).read() == ref_tsv
    assert pq.read_table(os.path.join(rd2, "clusters", "fragment_clusters.parquet")).equals(ref)
    imp = s2["mapping"]["reads"]["imported"]
    assert imp["n_cap"] == 1000 and imp["targets_binding"]["how"] == "listing"
    assert imp["n_sequences_mapped"] == 2 * 352 * (imp["n_index_parts"] + 1)
    assert C.read_tsv(os.path.join(rd2, "clusters", "work", "targets.tsv"))[0]["gid"] == "101.1"
    # resuming without the imports refuses (the map stage pins them) until --redo map
    with pytest.raises(RuntimeError):
        CL.run(rd2, targets=targets, **run_import)
    # PAFs mapped against 5 of the 6 targets (all their hits are in the target list): refused
    sub = map_ext("ext5", targets[1:])
    for k in sub:
        CL.save_targets_listing(sub[k] + ".targets.tsv", targets[1:])
    rd3 = str(tmp_path / "run3")
    shutil.copytree(rd, rd3, ignore=shutil.ignore_patterns("clusters"))
    with pytest.raises(ValueError, match="1 missing"):
        CL.run(rd3, targets=targets, reads_paf=sub["reads"], contigs_paf=sub["contigs"],
               **run_import)
    # ... and the full PAFs against a target list without 101.1: refused by the binding
    with pytest.raises(ValueError, match="not this run's"):
        CL.run(rd3, targets=targets[1:], reads_paf=pafs["reads"], contigs_paf=pafs["contigs"],
               **run_import)
    # refdb.poplar_script's targets.json: digest and gid order bind the PAF
    jd = tmp_path / "job"
    jd.mkdir()
    for f in ("hits.paf.gz", "hits.paf.gz.log"):
        shutil.copy(os.path.join(os.path.dirname(pafs["reads"]), f), jd / f)
    os.rename(jd / "hits.paf.gz.log", jd / "minimap2.log")
    gsha = __import__("hashlib").sha256("\n".join(
        C.fasta_stem(t) for t in targets).encode()).hexdigest()
    C.write_json(str(jd / "targets.json"), {"cluster_targets_digest": CL.targets_digest(targets),
                                           "gids_sha256": gsha})
    rec = CL.paf_import_record(str(jd / "hits.paf.gz"), "read_pair", n_queries=2 * 352,
                               targets=targets)
    assert rec["targets_binding"]["how"] == "targets.json"
    with pytest.raises(ValueError, match="other targets"):
        CL.paf_import_record(str(jd / "hits.paf.gz"), "read_pair", targets=targets[1:])
    # a job that recorded its query's sha256: must be the pool's query (this pool's file: a
    # rebuilt pool's gzip differs in its header even with the same reads)
    C.write_json(str(jd / "done.json"), {"seconds": 1, "query_sha256": "0" * 64})
    rd4 = str(tmp_path / "run4")
    shutil.copytree(rd, rd4, ignore=shutil.ignore_patterns("clusters"))
    qsha = C.sha256_file(CL.run(rd4, targets=targets, stop_after="pool",
                                **run_import)["queries"]["reads"])
    with pytest.raises(ValueError, match="mapped a query with sha256"):
        CL.run(rd4, targets=targets, reads_paf=str(jd / "hits.paf.gz"),
               contigs_paf=pafs["contigs"], **run_import)
    C.write_json(str(jd / "done.json"), {"seconds": 1, "query_sha256": qsha})
    s4 = CL.run(rd4, targets=targets, reads_paf=str(jd / "hits.paf.gz"),
                contigs_paf=pafs["contigs"], **run_import)
    assert s4["mapping"]["reads"]["imported"]["job_query_sha256"] == qsha
    assert open(os.path.join(rd4, "clusters", "clusters.tsv")).read() == ref_tsv


def test_missing_routing_needs_flag(toy_run):
    os.remove(os.path.join(toy_run["run_dir"], "fragments", "routing.tsv"))
    with pytest.raises(FileNotFoundError):
        CL.run(toy_run["run_dir"], targets=toy_run["targets"], threads=1, split_index="40k",
               build=False)


def test_extract_pairs(tmp_path):
    names = [f"q{i}" for i in range(5)]
    r1 = [b"A" * 10, b"C" * 10, b"G" * 10, b"T" * 10, b"A" * 9]
    r2 = [b"T" * 10, b"G" * 10, b"C" * 10, b"A" * 10, b"T" * 9]
    p1, p2 = str(tmp_path / "1.fq.gz"), str(tmp_path / "2.fq.gz")
    SIM.write_fastq_pairs(p1, p2, r1, r2, names)
    out = str(tmp_path / "q.fa")
    ords, lens = CL.extract_pairs(p1, p2, [4, 1, 1], out)
    assert list(ords) == [1, 4] and list(lens) == [20, 18]
    recs = [(n, s) for n, _, s in C.read_fasta(out)]
    assert recs == [("r0/1", "C" * 10), ("r0/2", "G" * 10), ("r1/1", "A" * 9), ("r1/2", "T" * 9)]
    with pytest.raises(ValueError):
        CL.extract_pairs(p1, p2, [5], out)


# ---------------------------------------------------------------------------- simulator
def test_simulator_deterministic_and_correct():
    rng0 = np.random.default_rng(5)
    genome = _random_genome(rng0, 5000)
    contigs = [("c1", genome), ("c2", genome[:1000])]
    a = SIM.simulate_pairs(contigs, 200, SIM.rng_for("k", "g"))
    b = SIM.simulate_pairs(contigs, 200, SIM.rng_for("k", "g"))
    c = SIM.simulate_pairs(contigs, 200, SIM.rng_for("k", "other"))
    assert a[0] == b[0] and a[1] == b[1] and (a[2]["start"] == b[2]["start"]).all()
    assert a[0] != c[0]
    # without errors the mates are the fragment's ends on the drawn strand
    r1, r2, t = SIM.simulate_pairs(contigs, 100, SIM.rng_for("x"), sub_rate=0.0)
    for i in range(100):
        seq = contigs[t["contig"][i]][1]
        frag = seq[t["start"][i]:t["start"][i] + t["insert"][i]]
        if t["strand"][i]:
            frag = SIM.revcomp(frag)
        assert r1[i].decode() == frag[:150]
        assert r2[i].decode() == SIM.revcomp(frag[-150:])
        assert 160 <= t["insert"][i] and len(r1[i]) == 150
    # substitution rate close to 0.5%
    r1, r2, t = SIM.simulate_pairs([("c", genome)], 2000, SIM.rng_for("err"))
    assert 0.003 < t["n_sub"] / (2000 * 300) < 0.007
    ls = SIM.fragment_lengths(1000, SIM.rng_for("L"))
    assert ls.min() >= 300 and ls.max() <= 2000


def test_simulate_fragments_deterministic(tmp_path):
    rng0 = np.random.default_rng(9)
    g = _random_genome(rng0, 8000)
    fa = str(tmp_path / "9.1.fna")
    C.write_fasta(fa, [("9.1|a", g)])
    contigs = [("9.1|a", g)]
    a = SIM.simulate_fragments(fa, contigs, 20, "key", SIM.rng_for("f"))
    b = SIM.simulate_fragments(fa, contigs, 20, "key", SIM.rng_for("f"))
    assert [x["seq"] for x in a] == [x["seq"] for x in b] and len(a) == 20
    for x in a:
        s = g[x["start"]:x["end"]]
        assert x["seq"] == (SIM.revcomp(s) if x["strand"] == "-" else s)
        assert len(x["seq"]) == x["L"]


# ------------------------------------------------------------------- cap rule (review #1)
def test_cap_upper_bound_cases():
    A = {"a": (300.0, 0, 0)}
    # no capped query: no bound
    assert CL.cap_upper_bound([(A, False, 300.0)]) is None
    # one capped query (a contig, or a pair with one mate): its lowest kept AS
    assert CL.cap_upper_bound([(A, True, 120.0)]) == 120.0
    # mate 1 capped (lowest 150), mate 2 complete: a genome only on mate 2 could add 150 on
    # mate 1; a genome reported nowhere scored at most 150
    m1 = {"a": (300.0, 0, 0), "b": (150.0, 0, 0)}
    m2 = {"a": (300.0, 0, 0), "c": (280.0, 0, 0)}
    assert CL.cap_upper_bound([(m1, True, 150.0), (m2, False, 280.0)]) == 150.0 + 280.0
    # both capped: a genome on one mate only adds the other's lowest kept AS
    assert CL.cap_upper_bound([(m1, True, 150.0), (m2, True, 280.0)]) == 280.0 + 150.0


def test_cap_rule_hand_written(tmp_path):
    """-N 5 (cap_read / cap_contig = 5): steep drops below the capped rows stay informative,
    a dropped genome that could reach 0.9 x best makes the fragment uninformative."""
    def mate(q, top, rest_as, gids, tp0="P"):
        rows = [paf_row(q, 150, 0, 150, f"{gids[0]}|a", 150, 150, top, tp=tp0)]
        rows += [paf_row(q, 150, 0, 150, f"{g}|a", 140, 150, rest_as, tp="S") for g in gids[1:]]
        return rows
    rp = str(tmp_path / "r.paf.gz")
    rows = []
    # r0: mate 1 capped with a steep drop (300 -> 150), mate 2 complete: kept (bound 150 < 540)
    rows += mate("r0/1", 300, 150, ["1.1", "2.1", "3.1", "4.1", "5.1", "6.1"])
    rows += mate("r0/2", 300, 0, ["1.1"])
    # r1: both mates capped at 290 under a 300 best: a genome dropped from mate 2 can reach
    # 290 + 290 = 580 >= 0.9 x 600 -> uninformative
    rows += mate("r1/1", 300, 290, ["1.1", "2.1", "3.1", "4.1", "5.1", "6.1"])
    rows += mate("r1/2", 300, 290, ["1.1", "7.1", "8.1", "9.1", "10.1", "11.1"])
    # r2: mate 1 capped, flat (all 300), mate 2 complete and only on 1.1: the genomes of
    # mate 1 sum to 300 < 540, a dropped genome to <= 300 -> kept, top set {1.1}
    rows += mate("r2/1", 300, 300, ["1.1", "2.1", "3.1", "4.1", "5.1", "6.1"])
    rows += mate("r2/2", 300, 0, ["1.1"])
    write_paf(rp, rows)
    th = CL.tophits_from_pafs(0, 3, None, rp, cap_read=5)
    assert list(th["capped"]) == [True, True, True]
    assert list(th["cap_trunc"]) == [False, True, False]
    assert list(th["status"]) == [CL.TH_OK, CL.TH_UNINFORMATIVE, CL.TH_OK]
    cp = str(tmp_path / "c.paf.gz")
    crows = [paf_row("c0", 1000, 0, 1000, "1.1|a", 990, 1000, 1000)]
    crows += [paf_row("c0", 1000, 0, 1000, f"{i}.1|a", 900, 1000, 500, tp="S")
              for i in range(2, 7)]                     # steep drop: kept
    crows += [paf_row("c1", 1000, 0, 1000, "1.1|a", 990, 1000, 1000)]
    crows += [paf_row("c1", 1000, 0, 1000, f"{i}.1|a", 980, 1000, 950, tp="S")
              for i in range(2, 7)]                     # 950 >= 900: may be truncated
    write_paf(cp, crows)
    tc = CL.tophits_from_pafs(2, 0, cp, None, cap_contig=5)
    assert list(tc["capped"]) == [True, True] and list(tc["cap_trunc"]) == [False, True]
    assert list(tc["status"]) == [CL.TH_OK, CL.TH_UNINFORMATIVE]
    counts = CL._tophit_counts(dict(tc, vocab=tc["vocab"]), 2)
    assert counts["contig"]["cap_uninformative"] == 1 and counts["contig"]["capped_kept"] == 1


N50_READ_EXTRA = (*F.PRODUCTION_MM_EXTRA, "--secondary=yes", "--frag=no")


def _probe(tmp_path, name, genomes, recs):
    d = tmp_path / name
    d.mkdir()
    targets = []
    for g, s in genomes.items():
        p = str(d / f"{g}.fna")
        C.write_fasta(p, [(f"{g}|ctg1", s)])
        targets.append(p)
    q = str(d / "q.fa")
    C.write_fasta(q, recs)
    paf = str(d / "N50.paf.gz")
    # the cap rule's stress case: -N 50 (step 8's cap before 2026-12-10; the rule takes any cap)
    F.map_fragments(q, targets, paf, preset="sr", threads=2, split_index="1M", extra=N50_READ_EXTRA)
    return targets, q, paf


def _pairs_from(base, n, rng, err=0.0):
    recs = []
    for j in range(n):
        st = int(rng.integers(0, len(base) - 320))
        frag = _mutate(base[st:st + 320], err, rng) if err else base[st:st + 320]
        recs += [(f"r{j}/1", frag[:150]), (f"r{j}/2", SIM.revcomp(frag[-150:]))]
    return recs


def test_cap_rule_real_minimap2_probes(tmp_path):
    """Real minimap2 with the read flags at -N 50 (step 8's cap before 2026-12-10). A: 120 strains 2% from the reads'
    source; B: a 7-copy element shared by 120 genomes (each mate's 51 rows can name only 8
    genomes, so a distinct-genome count misses it); both must leave every pair uninformative.
    C: 120 strains at 0.5-12% divergence, so the cap is reached while the 0.9 x best band is
    narrow: the rule must keep most capped pairs, and uncapped pairs' sets must equal -N 1000's
    (an uncapped list is complete). The rule is a detector, not a guarantee: C's kept capped
    pairs are not asserted equal to -N 1000 (DESIGN 9 note)."""
    rng = np.random.default_rng(7)
    base = _random_genome(rng, 3000)
    gA = {f"{1000 + i}.1": _random_genome(rng, 1000) + _mutate(base, 0.02, rng)
          + _random_genome(rng, 1000) for i in range(120)}
    _, _, pafA = _probe(tmp_path, "A", gA, _pairs_from(base, 40, rng))
    thA = CL.tophits_from_pafs(0, 40, None, pafA, cap_read=50)
    assert thA["capped"].all() and (thA["status"] == CL.TH_UNINFORMATIVE).all()
    offA = CL.tophits_from_pafs(0, 40, None, pafA, cap_read=50, cap_rule=None)
    assert (offA["status"] == CL.TH_OK).sum() >= 30          # what the old rule clustered
    elem = _random_genome(rng, 1500)
    gB = {}
    for i in range(120):
        e = _mutate(elem, 0.003, rng)
        parts = [_random_genome(rng, 2000)]
        for _ in range(7):
            parts += [e, _random_genome(rng, 2000)]
        gB[f"{3000 + i}.1"] = "".join(parts)
    _, _, pafB = _probe(tmp_path, "B", gB, _pairs_from(elem, 40, rng))
    thB = CL.tophits_from_pafs(0, 40, None, pafB, cap_read=50)
    assert thB["capped"].all() and (thB["status"] == CL.TH_UNINFORMATIVE).all()
    base = _random_genome(rng, 4000)
    divs = rng.permutation(np.linspace(0.005, 0.12, 120))
    gC = {f"{5000 + i}.1": _random_genome(rng, 1000) + _mutate(base, float(dv), rng)
          + _random_genome(rng, 1000) for i, dv in enumerate(divs)}
    targets, q, pafC = _probe(tmp_path, "C", gC, _pairs_from(base, 120, rng, err=0.005))
    thC = CL.tophits_from_pafs(0, 120, None, pafC, cap_read=50)
    n_cap = int(thC["capped"].sum())
    assert n_cap >= 30 and int(thC["cap_trunc"].sum()) <= 0.1 * n_cap
    big = str(tmp_path / "C" / "N1000.paf.gz")
    F.map_fragments(q, targets, big, preset="sr", threads=2, split_index="1M",
                    extra=("-c", "-N", "1000", "-p", "0.5", "--secondary=yes", "--frag=no"))
    tk = CL.tophits_from_pafs(0, 120, None, big, cap_read=1000)

    def sets(th):
        v = th["vocab"]
        return [frozenset(v[th["gidx"][th["indptr"][i]:th["indptr"][i + 1]]]) for i in range(120)]
    s50, s1k = sets(thC), sets(tk)
    unc = [i for i in range(120) if not thC["capped"][i]]
    assert unc and all(s50[i] == s1k[i] for i in unc)


# ---------------------------------------------------------------- k0 = 0 (review #2)
def test_k0_zero_leaves_fragments_unclustered(tmp_path):
    # 15 informative fragments, each the best hit of a different genome: k0 = 0
    indptr = np.arange(16)
    th = _th_from(indptr, list(range(15)), np.ones(15), [0.9] * 15, 15)
    rec, arr = CL.cluster_tophits(th, rule="genome", threads=1)
    assert rec["k0"] == 0 and rec["k"] == 0 and rec["n_clusters"] == 0
    assert rec["n_unclustered"] == 15 and "k0 = 0" in rec["not_clustered_reason"]
    assert len(arr["rows"]) == 0
    pool = dict(contig_names=[f"c{i}" for i in range(15)], contig_len=np.full(15, 2000),
                read_ordinal=np.zeros(0, np.int64), read_len=np.zeros(0, np.int64))
    path = str(tmp_path / "f.parquet")
    CL.write_fragment_table(path, pool, th, arr["rows"], arr["labels"], "S")
    import pyarrow.parquet as pq
    df = pq.read_table(path).to_pandas()
    assert set(df.status) == {"unclustered"} and df.cluster.isna().all()
    # one genome best for >= 10 fragments: k0 = 1 and the fragments are clustered
    th1 = _th_from(np.arange(16), [0] * 10 + list(range(1, 6)), np.ones(15), [0.9] * 15, 6)
    rec1, arr1 = CL.cluster_tophits(th1, rule="genome", threads=1)
    assert rec1["k0"] == 1 and len(arr1["rows"]) == 15 and rec1["n_unclustered"] == 0


# ----------------------------------------------------------- tier tolerance (review #6)
@pytest.mark.parametrize("n", [1, 3, 7, 10, 33, 100, 1000])
def test_tier_float32_tolerance(n):
    indptr = np.arange(n + 1)
    th = _th_from(indptr, [0] * n, np.ones(n), [0.95] * n, 1)
    assert th["ident"].dtype == np.float32 and float(th["ident"][0]) < 0.95
    out = CL.consensus_clusters(th, np.arange(n), np.zeros(n, int), np.full(n, 300))
    assert out[0]["tier"] == "species"
    th = _th_from(indptr, [0] * n, np.ones(n), [0.85] * n, 1)
    assert CL.consensus_clusters(th, np.arange(n), np.zeros(n, int),
                                 np.full(n, 300))[0]["tier"] == "genus"
    assert CL.tier_of(0.9499) == "genus" and CL.tier_of(0.95 - 2e-6) == "genus"


# ------------------------------------------------------------- memory guard (review #8)
def test_memory_guard_refuses_and_records(toy_run, monkeypatch):
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    monkeypatch.setattr(CL, "_mem_available_gb", lambda: 15.0)
    with pytest.raises(RuntimeError, match="20 GB must stay free"):
        CL.run(rd, targets=targets, threads=1, split_index="40k", build=False)
    assert not os.path.exists(os.path.join(rd, "clusters", "work", "map.json"))
    monkeypatch.setattr(CL, "_mem_available_gb", lambda: 60.0)
    s = CL.run(rd, targets=targets, threads=1, split_index="40k", build=False)
    mg = s["mapping"]["reads"]["memory_guard"]
    assert mg["available_gb"] == 60.0 and mg["keep_free_gb"] == 20 and 0.39 < mg["need_gb"] < 2
    # the model: one 4G part of REFDB is 0.4 + 7.2 x 4 GB, a full read batch 10 GB more
    assert CL.map_need_gb("read_pair", 41e9, "4G", 2e9) == pytest.approx(39.2)
    assert CL.map_need_gb("contig", 0.4e9, "200M", 50e6) == pytest.approx(0.4 + 1.44 + 0.2)


def test_memory_guard_off(toy_run, monkeypatch):
    monkeypatch.setattr(CL, "_mem_available_gb", lambda: 1.0)
    s = CL.run(toy_run["run_dir"], targets=toy_run["targets"], threads=1, split_index="40k",
               build=False, mem_guard=False)
    assert s["mapping"]["contigs"]["memory_guard"] is None


# ------------------------------------------------------ partial step 7 (review #4, #5)
def test_partial_step7_refused_and_summary_keys(toy_run):
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    fs = os.path.join(rd, "fragments", "summary.json")
    keys = dict(pilot=True, pilot_restrictions={"max_fragments": 10, "refdb_subset_n": None},
                floors={"e1": {"min_len": 3000}, "e2": {"min_len": None}},
                floor_source="user", study_report={"path": "x"}, transfer_assumption="t",
                reads={"status": "too_short"}, warnings=[], other="not copied")
    C.write_json(fs, keys)
    with pytest.raises(RuntimeError, match="says pilot"):
        CL.run(rd, targets=targets, threads=1, split_index="40k", build=False)
    s = CL.run(rd, targets=targets, threads=1, split_index="40k", build=False,
               allow_partial_step7=True)
    s7 = s["step7"]
    assert s7["partial"] and s7["allow_partial_step7"] and "says pilot" in s7["partial_reasons"][0]
    assert s7["summary"] == {k: v for k, v in keys.items() if k != "other"}
    # a full step 7 whose pool.json lists more contigs than routing.tsv routed: refused too
    C.write_json(fs, dict(keys, pilot=False))
    C.write_json(os.path.join(rd, "fragments", "pool.json"), {"n_pool": 99, "n_sampled": 99})
    with pytest.raises(RuntimeError, match="routing.tsv has 24 rows"):
        CL.run(rd, targets=targets, threads=1, split_index="40k", build=False, redo="pool")
    C.write_json(os.path.join(rd, "fragments", "pool.json"), {"n_pool": 24, "n_sampled": 24})
    s = CL.run(rd, targets=targets, threads=1, split_index="40k", build=False, redo="pool")
    assert not s["step7"]["partial"] and s["step7"]["summary"]["floor_source"] == "user"
    assert s["step7"]["n_routing"] == 24 and s["step7"]["note"] is None


# --------------------------------------------------------- per-key builds (review #9)
def _fake_builder(calls, fail=(), stop=(), partial=(), probe=None):
    """synth.build's signature. The entry's 'genomes' are the key's selected references, as
    build_for_asv records the genomes it loaded; for keys in `partial` the last one is missing
    (build_for_asv says 'built' once one reference loads). probe(key) runs before each build."""
    def build(selection, synth_dir, keys):
        (k,) = keys
        calls.append(k)
        if probe is not None:
            probe(k)
        if k in stop:
            raise KeyboardInterrupt
        if k in fail:
            raise RuntimeError(f"no genome for {k}")
        os.makedirs(os.path.join(synth_dir, "provenance"), exist_ok=True)
        gf, pf = f"{k}.genome.json", os.path.join("provenance", f"{k}.json")
        C.write_json(os.path.join(synth_dir, gf), {"id": k})
        C.write_json(os.path.join(synth_dir, pf), {"id": k})
        gids = [s["genome_id"] for s in selection[k]["selected"]]
        got = gids[:-1] if k in partial else gids
        return {k: {"status": "built", "genome_file": gf, "provenance_file": pf,
                    "n_genomes": len(got), "genomes": got,
                    "failed": [g for g in gids if g not in got]}}, {f"g{k}": "d"}, set()
    return build


def _selection(n=4, refs=1):
    return {f"S__cluster.{i:04d}": {"selected": [{"genome_id": f"{i}.{j + 1}"}
                                                 for j in range(refs)],
                                    "cluster": {"cluster": i}} for i in range(n)}


def test_build_cluster_genomes_per_key(tmp_path):
    sel = _selection(4)
    sd = str(tmp_path / "synth")
    os.makedirs(sd)
    calls = []
    with pytest.raises(KeyboardInterrupt):        # interrupted at the third key
        CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls, stop={"S__cluster.0002"}))
    log = os.path.join(sd, "progress.jsonl")      # one fsynced line per key built
    assert [json.loads(x)["genome_key"] for x in open(log)] == ["S__cluster.0000",
                                                                 "S__cluster.0001"]
    assert not os.path.exists(os.path.join(sd, "progress.json"))   # compacted at start / end
    calls.clear()
    seen = {}

    def probe(k):           # before the first build the journal was folded into progress.json
        if not seen:
            seen["json"] = sorted(C.read_json(os.path.join(sd, "progress.json"))["entries"])
            seen["jsonl"] = os.path.exists(log)
    ent = CL.build_cluster_genomes(sel, sd, builder=_fake_builder(
        calls, fail={"S__cluster.0003"}, probe=probe))
    assert seen == {"json": ["S__cluster.0000", "S__cluster.0001"], "jsonl": False}
    assert calls == ["S__cluster.0002", "S__cluster.0003"]        # 0 and 1 were kept
    assert ent["S__cluster.0003"]["status"] == "build_failed"
    assert "no genome" in ent["S__cluster.0003"]["error"]
    assert [ent[k]["status"] for k in sorted(ent)[:3]] == ["built"] * 3
    man = C.read_json(os.path.join(sd, "manifest.json"))
    assert man["_meta"]["failed"] == ["S__cluster.0003"]
    assert man["_meta"]["kept"] == ["S__cluster.0000", "S__cluster.0001"]
    assert man["_meta"]["partial"] == [] and man["_meta"]["partial_missing_refs"] == {}
    assert not os.path.exists(os.path.join(sd, "progress.json")) and not os.path.exists(log)
    prov = C.read_json(os.path.join(sd, "provenance", "S__cluster.0000.json"))
    assert prov["cluster"]["cluster"] == 0 and prov["cluster"]["status"] == "built"
    assert prov["cluster"]["built_refs"] == ["0.1"] and prov["cluster"]["missing_refs"] == []
    # the failed key is built again by the next call, alone
    calls.clear()
    ent = CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
    assert calls == ["S__cluster.0003"] and ent["S__cluster.0003"]["status"] == "built"


def test_build_progress_torn_line_rebuilds_that_key(tmp_path):
    sel = _selection(4)
    sd = str(tmp_path / "synth")
    os.makedirs(sd)
    calls = []
    with pytest.raises(KeyboardInterrupt):
        CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls, stop={"S__cluster.0002"}))
    log = os.path.join(sd, "progress.jsonl")
    raw = open(log, "rb").read()
    second = raw.index(b"\n") + 1
    with open(log, "wb") as fh:                   # a crash while the second line was written
        fh.write(raw[:second + 25])
    calls.clear()
    ent = CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
    assert calls == ["S__cluster.0001", "S__cluster.0002", "S__cluster.0003"]
    assert all(e["status"] == "built" for e in ent.values())
    assert C.read_json(os.path.join(sd, "manifest.json"))["_meta"]["kept"] == ["S__cluster.0000"]
    # an unreadable progress.json counts as empty: its keys are built again
    calls.clear()
    os.remove(os.path.join(sd, "manifest.json"))
    with open(os.path.join(sd, "progress.json"), "w") as fh:
        fh.write('{"entries": {"S__cluster.00')
    CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
    assert calls == sorted(sel) and not os.path.exists(os.path.join(sd, "progress.json"))


def test_build_partial_is_recorded_and_rebuilt(tmp_path):
    sel = _selection(3, refs=3)
    sd = str(tmp_path / "synth")
    calls = []
    ent = CL.build_cluster_genomes(sel, sd, builder=_fake_builder(
        calls, partial={"S__cluster.0001"}))
    e = ent["S__cluster.0001"]
    assert e["status"] == "partial"
    assert e["selected_refs"] == e["consensus_gids"] == ["1.1", "1.2", "1.3"]
    assert e["built_refs"] == ["1.1", "1.2"] and e["missing_refs"] == ["1.3"]
    assert ent["S__cluster.0000"]["status"] == "built" and ent["S__cluster.0000"]["missing_refs"] == []
    man = C.read_json(os.path.join(sd, "manifest.json"))
    assert man["_meta"]["partial"] == ["S__cluster.0001"] and man["_meta"]["failed"] == []
    assert man["_meta"]["partial_missing_refs"] == {"S__cluster.0001": ["1.3"]}
    assert man["S__cluster.0001"]["status"] == "partial"
    prov = C.read_json(os.path.join(sd, "provenance", "S__cluster.0001.json"))["cluster"]
    assert (prov["status"], prov["built_refs"], prov["missing_refs"]) == (
        "partial", ["1.1", "1.2"], ["1.3"])
    assert [s["genome_id"] for s in prov["consensus"]] == ["1.1", "1.2", "1.3"]
    # the next call builds the partial key again, and only it
    calls.clear()
    ent = CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
    assert calls == ["S__cluster.0001"]
    assert ent["S__cluster.0001"]["status"] == "built" and ent["S__cluster.0001"]["missing_refs"] == []
    man = C.read_json(os.path.join(sd, "manifest.json"))
    assert man["_meta"]["partial"] == [] and man["_meta"]["kept"] == ["S__cluster.0000",
                                                                       "S__cluster.0002"]


def test_build_reuse_needs_same_references_and_genome_file(tmp_path):
    sel = _selection(5, refs=2)
    sd = str(tmp_path / "synth")
    calls = []
    CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
    assert len(calls) == 5
    man_path = os.path.join(sd, "manifest.json")
    man = C.read_json(man_path)
    man["S__cluster.0000"]["genomes"] = ["0.1", "9.9"]       # built from other genomes
    del man["S__cluster.0003"]["genomes"]                     # no record of what it loaded
    C.write_json(man_path, man)
    sel2 = json.loads(json.dumps(sel))
    sel2["S__cluster.0001"]["selected"][1]["genome_id"] = "1.9"   # its consensus changed
    os.remove(os.path.join(sd, "S__cluster.0002.genome.json"))   # its genome file is gone
    calls.clear()
    ent = CL.build_cluster_genomes(sel2, sd, builder=_fake_builder(calls))
    assert calls == ["S__cluster.0000", "S__cluster.0001", "S__cluster.0002", "S__cluster.0003"]
    assert ent["S__cluster.0001"]["consensus_gids"] == ["1.1", "1.9"]
    assert C.read_json(man_path)["_meta"]["kept"] == ["S__cluster.0004"]
    calls.clear()                                 # same order of the same references: kept
    sel3 = json.loads(json.dumps(sel2))
    CL.build_cluster_genomes(sel3, sd, builder=_fake_builder(calls))
    assert calls == []


def test_build_source_digests_survive_a_crash_before_the_manifest(tmp_path, monkeypatch):
    """Review W6c-A (9:05 PM CST; the code before W6c had the same gap): a call that dies after
    every key is built but before manifest.json is written leaves its source digests in the
    progress state only; the next call builds nothing and must still write them
    (pfunc/source_digests.json and _meta.source_digests)."""
    import build_synthetic_genomes as BSG
    sel = _selection(3)
    want = {f"g{k}": "d" for k in sel}            # what _fake_builder reports per key

    def crash(*a, **k):
        raise KeyboardInterrupt

    def check(sd, calls):
        calls.clear()
        CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
        assert calls == []                        # every key was kept
        meta = C.read_json(os.path.join(sd, "manifest.json"))["_meta"]
        assert meta["source_digests"]["n_genomes"] == 3 and meta["rebuilt"] == []
        assert meta["kept"] == sorted(sel)
        assert C.read_json(os.path.join(sd, BSG.PFUNC_DIR, BSG.SOURCE_DIGESTS)) == want
        assert not os.path.exists(os.path.join(sd, "progress.json"))
        assert not os.path.exists(os.path.join(sd, "progress.jsonl"))
    calls = []
    # (a) every key built and compacted into progress.json, then a crash writing the digests
    sd = str(tmp_path / "a")
    real = BSG.write_source_digests
    monkeypatch.setattr(BSG, "write_source_digests", crash)
    with pytest.raises(KeyboardInterrupt):
        CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
    assert os.path.isfile(os.path.join(sd, "progress.json")) and len(calls) == 3
    assert not os.path.exists(os.path.join(sd, "manifest.json"))
    monkeypatch.setattr(BSG, "write_source_digests", real)
    check(sd, calls)
    # (b) a crash after the last journal line, before the end-of-build compaction
    sd = str(tmp_path / "b")
    real_compact = CL._compact_build_progress
    monkeypatch.setattr(CL, "_compact_build_progress", crash)
    calls.clear()
    with pytest.raises(KeyboardInterrupt):
        CL.build_cluster_genomes(sel, sd, builder=_fake_builder(calls))
    assert len(open(os.path.join(sd, "progress.jsonl")).readlines()) == 3
    monkeypatch.setattr(CL, "_compact_build_progress", real_compact)
    check(sd, calls)


# ------------------------------------------------------- calibration label (review #12)
def test_calibration_label_bound_to_rule(tmp_path):
    p = str(tmp_path / "CALIBRATION.json")
    assert CL.calibration_label(p) == CL.UNCALIBRATED
    b = CL.rule_binding()
    good = {"passed": True, "date": "2026-12-03", "rule_constants": b["constants"],
            "cluster_py_sha256": b["cluster_py_sha256"],
            "fragsearch_py_sha256": b["fragsearch_py_sha256"], "tier": "not_certified"}
    C.write_json(p, good)
    assert CL.calibration_label(p) == "cluster_sim_pass 2026-12-03 (tier not certified)"
    C.write_json(p, dict(good, tier="certified"))
    assert CL.calibration_label(p) == "cluster_sim_pass 2026-12-03"
    C.write_json(p, dict(good, rule_constants=dict(CL.rule_constants(), tophit_ratio=0.8)))
    assert CL.calibration_label(p) == CL.UNCALIBRATED
    C.write_json(p, dict(good, cluster_py_sha256="0" * 64))
    assert CL.calibration_label(p) == CL.UNCALIBRATED
    C.write_json(p, dict(good, fragsearch_py_sha256="0" * 64))
    assert CL.calibration_label(p) == CL.UNCALIBRATED
    C.write_json(p, {k: v for k, v in good.items() if k != "fragsearch_py_sha256"})
    assert CL.calibration_label(p) == CL.UNCALIBRATED
    C.write_json(p, dict(good, passed=False))
    assert CL.calibration_label(p) == CL.UNCALIBRATED
    with open(p, "w") as fh:
        fh.write("{not json")
    assert CL.calibration_label(p) == CL.UNCALIBRATED


# ------------------------------------------------------------- CLI helpers, launcher
def test_read_targets_list_forms_and_default_targets(toy_run, tmp_path):
    targets = toy_run["targets"]
    plain = tmp_path / "plain.txt"
    plain.write_text("# comment\n" + "\n".join(reversed(targets)) + "\n")
    assert CL.read_targets_list(str(plain)) == sorted(targets)
    listing = str(tmp_path / "launcher.sh.targets.tsv")      # refdb.poplar_script's columns
    C.write_tsv(listing, [{"gid": C.fasta_stem(t), "path": t} for t in targets], ("gid", "path"))
    assert CL.read_targets_list(listing) == sorted(targets)
    saved = str(tmp_path / "targets.tsv")
    CL.save_targets_listing(saved, targets)
    assert CL.read_targets_list(saved) == sorted(targets)
    rd = toy_run["run_dir"]
    CL.run(rd, targets=targets, threads=1, split_index="40k", build=False)

    class FakeRefdb:
        @staticmethod
        def targets():
            return targets[:2]
    tl, src = CL.default_targets(rd, None, FakeRefdb)
    assert tl == sorted(targets) and src.endswith(os.path.join("clusters", "work", "targets.tsv"))
    tl, src = CL.default_targets(rd, "map", FakeRefdb)
    assert tl == targets[:2] and src == "refdb.targets()"


def test_launcher_script(toy_run, tmp_path):
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    with pytest.raises(FileNotFoundError, match="stop-after pool"):
        CL.launcher(rd, str(tmp_path / "l.sh"), targets=targets, targets_source="t")
    CL.run(rd, targets=targets, threads=1, split_index="40k", build=False, stop_after="pool")
    path, est = CL.launcher(rd, str(tmp_path / "l.sh"), threads=8, targets=targets,
                            targets_source="t", reads_paf=str(tmp_path / "hits.paf.gz"))
    text = open(path).read()
    for want in ("systemd-run --user", "--nice=10", "LimitNOFILE=1048576", "MemorySwapMax=0",
                 f"MemoryMax={est['memory_max_gb']}G", f"-lt {est['memory_max_gb'] + CL.KEEP_FREE_GB}",
                 "--reads-paf", "mag_pipeline cluster"):
        assert want in text
    assert est["mapped_here"] == ["contig"] and os.access(path, os.X_OK)


# ============================================== cluster_sim design and scoring (review 10-16)
def _toy_panel():
    """Toy hits_n500 / lineages: source 11.1 with a forward ANI >= 95 relative (12.1), a
    reverse-only one (13.1: its own row against 11.1 is 95.5, the forward row 94.0), a genus
    relative at 85 (14.1), a same-species genome (15.1); genus G2 with three species (21.1,
    22.1, 23.1) sharing the 80-95% relative 24.1; 26.1 is at ANI 96 to 24.1."""
    lin = {g: {"Phylum": "P1", "Genus": "G9", "Species": f"G9 s{g}"} for g in
           ("12.1", "13.1", "16.1", "24.1", "25.1", "26.1")}
    lin.update({"11.1": {"Phylum": "P1", "Genus": "G1", "Species": "G1 x"},
                "15.1": {"Phylum": "P1", "Genus": "G1", "Species": "G1 x"},
                "14.1": {"Phylum": "P1", "Genus": "G1", "Species": "G1 y"},
                "21.1": {"Phylum": "P2", "Genus": "G2", "Species": "G2 a"},
                "22.1": {"Phylum": "P2", "Genus": "G2", "Species": "G2 b"},
                "23.1": {"Phylum": "P2", "Genus": "G2", "Species": "G2 c"}})
    n500 = {"11.1": [("12.1", 97.0, 50.0, 50.0), ("14.1", 85.0, 30.0, 30.0),
                     ("13.1", 94.0, 20.0, 20.0)],
            "13.1": [("11.1", 95.5, 21.0, 19.0)],
            "21.1": [("24.1", 88.0, 30.0, 30.0), ("25.1", 84.0, 20.0, 20.0)],
            "22.1": [("24.1", 87.0, 25.0, 25.0), ("25.1", 83.0, 18.0, 18.0)],
            "23.1": [("24.1", 86.0, 20.0, 20.0)],
            "26.1": [("24.1", 96.0, 60.0, 60.0), ("21.1", 82.0, 16.0, 16.0)]}
    panel = set(lin)
    sizes = {g: 2_000_000 for g in panel}
    return n500, lin, panel, sizes


def test_exclusion_literal_plus_reverse():
    n500, lin, panel, sizes = _toy_panel()
    raw = ST.exclusion_table(["11.1"], n500, lin, panel)
    assert any(r["gid"] == "14.1" and r["reasons"] == ["genus"] for r in raw)   # variant row
    rev = SM.read_rev95(n500)
    rows = SM.exclusion_rows(["11.1"], n500, rev, lin, panel)
    got = {r["gid"]: r["reasons"] for r in rows}
    assert got == {"11.1": ["self"], "12.1": ["ani95"], "15.1": ["species"],
                   "13.1": ["ani95_rev"]}
    r13 = next(r for r in rows if r["gid"] == "13.1")
    assert (r13["ani"], r13["af_query"], r13["af_ref"]) == (95.5, 19.0, 21.0)
    sel = SM.Selector(n500, rev, lin, panel, sizes)
    assert sel.excl("11.1") == set(got)
    assert sel.relatives("11.1") == ["14.1"]


def test_confusable_group_and_protection():
    n500, lin, panel, sizes = _toy_panel()
    sel = SM.Selector(n500, SM.read_rev95(n500), lin, panel, sizes)
    groups = SM.choose_groups(sorted(panel), sel, lin, n_groups=2, group_max=3, seed_key="k")
    assert len(groups) == 1 and groups[0]["taxon"] == "G2"
    assert groups[0]["members"] == ["21.1", "22.1", "23.1"]
    assert all("24.1" in v for v in groups[0]["shared"].values())
    assert "24.1" in sel.protected
    assert sel.conflict("26.1")             # its ANI >= 95 exclusion would remove 24.1
    sel2 = SM.Selector(n500, SM.read_rev95(n500), lin, panel, sizes)
    assert not sel2.conflict("26.1")
    # a pair that excludes each other cannot share a group
    n500b = dict(n500, **{"22.1": [("24.1", 87.0, 25.0, 25.0), ("23.1", 95.2, 40.0, 40.0)]})
    sel3 = SM.Selector(n500b, SM.read_rev95(n500b), lin, panel, sizes)
    g3 = SM.choose_groups(sorted(panel), sel3, lin, n_groups=1, group_max=3, seed_key="k")
    assert len(g3) == 1 and not {"22.1", "23.1"} <= set(g3[0]["members"])


def test_separation_statistic_synthetic():
    import pandas as pd
    crit = dict(sep_share=0.5, sep_groups_frac=0.8, sep_groups_min=1)
    grp = [dict(id="g1", members=["A", "B"], valid=True)]

    def run(src, lab):
        cl = pd.DataFrame(dict(src=src, cluster=lab, length=[150] * len(src)))
        return SC.separation(grp, SC.cluster_tables(cl), cl, crit)
    # over-split but pure (2 sources, 3 pure clusters each): separated, while ARI ~ 0.33
    s = run(["A"] * 300 + ["B"] * 300, [i // 100 for i in range(600)])
    assert s["holds"] and s["groups"][0]["separated"] and s["groups"][0]["ari"] < 0.5
    # fully merged at 4:1: purity 0.80 would pass C2's threshold, separation fails
    s = run(["A"] * 400 + ["B"] * 100, [0] * 500)
    assert s["groups"][0]["purity"] == pytest.approx(0.8) and not s["groups"][0]["separated"]
    assert s["groups"][0]["lead_share"] == {"A": 1.0, "B": 0.0} and not s["holds"]
    # strays: B has 10% of its fragments in A's cluster
    s = run(["A"] * 400 + ["B"] * 90 + ["B"] * 10, [0] * 400 + [1] * 90 + [0] * 10)
    assert s["groups"][0]["separated"]
    # half merged: exactly 0.5 is not a majority
    s = run(["A"] * 400 + ["B"] * 50 + ["B"] * 50, [0] * 400 + [1] * 50 + [0] * 50)
    assert not s["groups"][0]["separated"]
    # an invalid group (shared relatives lost) or one member clustered: not evaluable
    s = SC.separation([dict(id="g1", members=["A", "B"], valid=False)],
                      SC.cluster_tables(pd.DataFrame(dict(src=["A", "B"], cluster=[0, 1],
                                                          length=[1, 1]))),
                      pd.DataFrame(dict(src=["A", "B"], cluster=[0, 1], length=[1, 1])), crit)
    assert s["n_evaluable"] == 0 and not s["holds"]


def test_source_view_majority_rule():
    import pandas as pd
    # S2 holds 21 of 200 fragments of cluster 0 (a stray answer under the original rule)
    cl = pd.DataFrame(dict(src=["S1"] * 179 + ["S2"] * 21, cluster=[0] * 200,
                           length=[150] * 200))
    crows = {0: dict(status="built", tier="genus", top_gids="9.1", n_members="200")}

    def cell(c, s_):
        return dict(outcome="ok", f1=0.5, recall=0.5, precision=0.5)
    t = SC.cluster_tables(cl)
    v1 = SC.source_view(["S1", "S2"], t, crows, cell, majority=None)
    v2 = SC.source_view(["S1", "S2"], t, crows, cell, majority=0.5)
    assert v1["S2"]["answered"] and not v2["S2"]["answered"]
    assert v2["S2"]["outcome"] == "not_majority" and v2["S1"]["answered"]


def _fake_inputs(tmp_path):
    d = tmp_path / "in"
    (d / "hits").mkdir(parents=True)
    (d / "contigs").mkdir()
    paths = {}
    for k in PR.STAMPED_FILES:
        paths[k] = str(d / f"{k}.txt")
        open(paths[k], "w").write(k)
    for i in range(2):
        open(d / "hits" / f"b{i}.tsv", "w").write(f"row{i}\n")
        open(d / "contigs" / f"{i}.1.fna", "w").write(f">x\nACGT{i}\n")
    paths.update(hits_n500=str(d / "hits"), contigs=str(d / "contigs"))
    return paths


def _design():
    return PR.design_entry(criterion=SM.CRITERION, sizes=SM.FULL, strata=SM.STRATA,
                           seed_key=SM.SEED_KEY, sigma=SM.SIGMA, sample=SM.SAMPLE,
                           simulator=SM.simulator_constants())


def test_preregistration_record_and_refusals(tmp_path):
    import types
    paths = _fake_inputs(tmp_path)
    design, inputs = _design(), PR.inputs_entry(paths)
    rec_path = str(tmp_path / "PREREGISTRATION.json")
    readme = str(tmp_path / "README.md")
    shutil.copy(PR.README, readme)
    rec = PR.build_record(design=design, inputs=inputs, readme=readme)
    PR.write_record(rec, rec_path)
    assert PR.check_against(rec, design=design, inputs=inputs, readme=readme) == []
    bad = PR.check_against(rec, design=dict(design, sizes=dict(SM.FULL, n_pairs=1)),
                           inputs=inputs, readme=readme)
    assert any(x.startswith("design.sizes.n_pairs") for x in bad)
    crit2 = dict(SM.CRITERION, purity_min=0.7)
    d2 = PR.design_entry(criterion=crit2, sizes=SM.FULL, strata=SM.STRATA, seed_key=SM.SEED_KEY,
                         sigma=SM.SIGMA, sample=SM.SAMPLE, simulator=SM.simulator_constants())
    bad = PR.check_against(rec, design=d2, inputs=inputs, readme=readme)
    assert any("purity_min" in x for x in bad) and any("criterion_sha256" in x for x in bad)
    open(os.path.join(paths["hits_n500"], "b0.tsv"), "a").write("more\n")
    open(os.path.join(paths["contigs"], "9.1.fna"), "w").write(">y\nA\n")
    bad = PR.check_against(rec, design=design, inputs=PR.inputs_entry(paths), readme=readme)
    assert any(x.startswith("inputs.hits_n500") for x in bad)
    assert any(x.startswith("inputs.contigs") for x in bad)
    with open(readme, "a") as fh:
        fh.write("\nedited\n")             # appended to the last section, not 1 or 2
    assert PR.check_against(rec, design=design, inputs=inputs, readme=readme) == []
    text = open(readme).read().replace("**PASS** when", "**PASS** if")
    open(readme, "w").write(text)
    assert any(x.startswith("readme.2") for x in
               PR.check_against(rec, design=design, inputs=inputs, readme=readme))
    with pytest.raises(SystemExit, match="--supersede"):
        PR.write_record(rec, rec_path)
    PR.write_record(rec, rec_path, supersede=True)
    assert len(open(PR.history_path(rec_path)).read().splitlines()) == 1
    # a full prepare refuses without a record or on a difference; --plan-only only reports
    a = types.SimpleNamespace(pilot=False, plan_only=False, prereg=str(tmp_path / "none.json"),
                              seed_key=SM.SEED_KEY, sigma=SM.SIGMA)
    with pytest.raises(SystemExit, match="no pre-registration record"):
        SM.preregistration_check(a, dict(SM.FULL), inputs)
    a.plan_only = True
    assert SM.preregistration_check(a, dict(SM.FULL), inputs)["matches"] is False
    a.plan_only, a.prereg = False, rec_path
    with pytest.raises(SystemExit, match="differs from the pre-registration"):
        SM.preregistration_check(a, dict(SM.FULL, n_related=5), inputs)
    a.pilot = True
    assert SM.preregistration_check(a, dict(SM.PILOT), inputs) is None


def test_verdict_log_and_calibration_gate(tmp_path, monkeypatch):
    paths = _fake_inputs(tmp_path)
    rec_path = str(tmp_path / "PREREGISTRATION.json")
    rec = PR.build_record(design=_design(), inputs=PR.inputs_entry(paths))
    PR.write_record(rec, rec_path)
    work = tmp_path / "w"
    work.mkdir()
    open(work / "score.json", "w").write("{}")
    cfg = dict(criterion=SM.CRITERION, design=rec["design"],
               preregistration=dict(sha256=PR.record_sha256(rec_path)))
    summ = dict(rule=CL.rule_binding())
    res = dict(created="now", verdict=dict(passed=True), verdict_v1_as_declared={},
               provenance={})
    cal = str(tmp_path / "CALIBRATION.json")
    log = os.path.join(str(tmp_path), "VERDICTS.jsonl")

    def go(cfg_=cfg, summ_=summ, res_=res, prereg=rec_path, cal_=cal):
        SC._record_verdict(str(work), cfg_, summ_, res_, prereg=prereg, calibration_path=cal_,
                           write_calibration=True, verdict_log=log)
    go(res_=dict(res, verdict=dict(passed=False)))
    assert not os.path.exists(cal)
    go(summ_=dict(rule=dict(CL.rule_binding(), cluster_py_sha256="0" * 64)))
    assert not os.path.exists(cal)
    go(cfg_=dict(cfg, preregistration=dict(sha256="0" * 64)))
    assert not os.path.exists(cal)
    go()
    c = C.read_json(cal)
    assert c["tier"] == "not_certified" and c["rule_constants"] == CL.rule_constants()
    assert CL.calibration_label(cal).endswith("(tier not certified)")
    lines = [json.loads(x) for x in open(log)]
    assert [x["preregistration"]["matched"] for x in lines] == [True, False, False, True]
    assert [x["verdict"]["passed"] for x in lines] == [False, True, True, True]
    # the canonical CALIBRATION.json only against the canonical record (no private --prereg)
    canon = str(tmp_path / "canonical_CALIBRATION.json")
    monkeypatch.setattr(CL, "CALIBRATION_FILE", canon)
    monkeypatch.setattr(PR, "RECORD", str(tmp_path / "canonical_PREREGISTRATION.json"))
    go(cal_=canon)
    assert not os.path.exists(canon)
    assert "not the canonical record" in json.loads(open(log).read().splitlines()[-1])[
        "preregistration"]["reasons"][-1]
    monkeypatch.setattr(PR, "RECORD", rec_path)
    go(cal_=canon)
    assert os.path.exists(canon)


def test_stamped_input_checks_sha(tmp_path):
    p = tmp_path / "v4.csv"
    p.write_text("a")
    cfg = {"inputs": {"v4_cells": C.file_stamp(str(p))}}
    assert SC.stamped_input(cfg, "v4_cells") == str(p)
    p.write_text("b")
    with pytest.raises(SystemExit, match="differs from config.json"):
        SC.stamped_input(cfg, "v4_cells")
    with pytest.raises(SystemExit, match="no sha256 stamp"):
        SC.stamped_input({"inputs": {}}, "pgfams")


# ===================================================== step-8 rule candidates (W6c, 2026-12-03)
# Synthetic top hits: organism X split across three relatives 1.1, 2.1, 3.1 (pairwise skani ANI
# 88-91), organism Y across 4.1, 5.1, 6.1 (89.5-92). Each relative is the sole best hit of 30
# fragments; 12 fragments of X hold 1.1 + 2.1 and 12 hold 2.1 + 3.1; for Y 9 hold 4.1 + 5.1
# (below COHIT_MIN) and 12 hold 5.1 + 6.1. Two more ANI rows: 3.1-4.1 at 86 % with AF 12 %
# (fails NBHD_AF_MIN) and 1.1-6.1 at 81 % with AF 31 % (only tau 80 joins X and Y).
SPLIT_EDGES = [("1.1", "2.1", 89.0, 50.0, 52.0), ("2.1", "3.1", 91.0, 55.0, 57.0),
               ("1.1", "3.1", 88.0, 48.0, 50.0), ("4.1", "5.1", 90.5, 60.0, 61.0),
               ("5.1", "6.1", 92.0, 63.0, 64.0), ("4.1", "6.1", 89.5, 58.0, 59.0),
               ("3.1", "4.1", 86.0, 10.0, 12.0), ("1.1", "6.1", 81.0, 30.0, 31.0)]


def _sets_th(sets, n_genomes, ident=0.9):
    """_th_from over top-hit sets given as [(genome index, weight), ...], best hit first."""
    indptr = np.cumsum([0] + [len(s) for s in sets])
    gidx = [g for s in sets for g, _ in s]
    return _th_from(indptr, gidx, [x for s in sets for _, x in s],
                    ident if isinstance(ident, list) else [ident] * len(gidx), n_genomes)


def _split_organism(a, n=30, pair1=12, pair2=12):
    b, c = a + 1, a + 2
    return ([[(a, 1.0)]] * n + [[(b, 1.0)]] * n + [[(c, 1.0)]] * n
            + [[(a, 1.0), (b, 0.95)]] * pair1 + [[(b, 1.0), (c, 0.95)]] * pair2)


def _two_organisms():
    x, y = _split_organism(0), _split_organism(3, pair1=9)
    return _sets_th(x + y, 6), np.array([0] * len(x) + [1] * len(y))


def test_rule_names_constants_and_spec():
    assert CL.RULES == ("genome", "nbhd-pre-90", "nbhd-pre-85", "nbhd-pre-80", "nbhd-post-85",
                        "cohit", "refset")
    assert CL.DEFAULT_RULE == "nbhd-pre-85" and CL.SEED == 1729   # TUNE_DECISION.json, 2026-12-04
    assert CL.NBHD_TAU == {"nbhd-pre-90": 90.0, "nbhd-pre-85": 85.0, "nbhd-pre-80": 80.0,
                           "nbhd-post-85": 85.0}
    assert (CL.NBHD_AF_MIN, CL.COHIT_MIN, CL.COHIT_JACCARD) == (15.0, CL.K0_MIN_BEST, 0.10)
    assert CL.STAGES == ("pool", "map", "tophits", "ani", "cluster", "consensus")
    assert [CL.rule_spec(r)["kind"] for r in CL.RULES] == [
        "genome", "nbhd-pre", "nbhd-pre", "nbhd-pre", "nbhd-post", "cohit", "refset"]
    assert [r for r in CL.RULES if CL.rule_spec(r)["ani"]] == [
        "nbhd-pre-90", "nbhd-pre-85", "nbhd-pre-80", "nbhd-post-85"]
    with pytest.raises(ValueError, match="unknown clustering rule"):
        CL.rule_spec("nbhd-pre-95")
    g = CL.rule_constants("genome")
    assert g["rule"] == "genome" and g["rule_params"] == {}
    assert CL.rule_constants() == CL.rule_constants(CL.DEFAULT_RULE) != g
    c = CL.rule_constants("cohit")
    assert c["rule_params"]["cohit_min"] == 10 and c["rule_params"]["cohit_jaccard"] == 0.1
    assert {k: v for k, v in c.items() if k not in ("rule", "rule_params")} == \
        {k: v for k, v in g.items() if k not in ("rule", "rule_params")}
    assert CL.rule_constants("refset")["rule_params"] == {"refset_key": "best_score_ties",
                                                          "kmeans": False}
    th, _ = _two_organisms()
    with pytest.raises(ValueError, match="needs ani_edges"):
        CL.cluster_tophits(th, rule="nbhd-pre-85", threads=1)


def test_one_organism_split_across_relatives():
    """One organism whose fragments split their best hits across three relatives at ANI 88-91:
    'genome' gives it several clusters, 'nbhd-pre-85' one."""
    th = _sets_th(_split_organism(0), 3)
    _, lab_g, rec_g = CL.cluster_with_rule(th, "genome", threads=1)
    assert rec_g["k0"] == 3 and rec_g["n_clusters"] >= 2 and len(set(lab_g.tolist())) >= 2
    rows, lab, rec = CL.cluster_with_rule(th, "nbhd-pre-85", ani_edges=SPLIT_EDGES[:3],
                                          threads=1)
    assert rec["n_neighbourhoods"] == 1 and rec["k0"] == 1
    assert rec["n_clusters"] == 1 and len(rows) == 114 and set(lab.tolist()) == {0}
    assert rec["neighbourhoods"]["groups"] == [["1.1", "2.1", "3.1"]]
    assert rec["idf"]["columns"] == "neighbourhoods"


@pytest.mark.parametrize("rule", CL.RULES)
def test_rules_on_two_split_organisms(rule):
    from sklearn.metrics import adjusted_rand_score
    th, org = _two_organisms()
    rows, lab, rec = CL.cluster_with_rule(th, rule, ani_edges=SPLIT_EDGES, threads=1)
    assert rec["rule"] == rule and rec["rule_params"] == CL.rule_params(rule)
    assert np.array_equal(rows, np.arange(len(org)))
    pure = all(len(set(org[lab == c].tolist())) == 1 for c in np.unique(lab))
    ari = adjusted_rand_score(org, lab)
    nb = rec["neighbourhoods"]
    xy = [["1.1", "2.1", "3.1"], ["4.1", "5.1", "6.1"]]
    if rule == "genome":                         # each organism is split over several clusters
        assert nb is None and rec["n_neighbourhoods"] is None
        assert rec["n_clusters"] > 2 and pure and ari < 1
    elif rule == "nbhd-pre-85":                  # two organisms, two neighbourhoods, kept apart
        assert rec["n_neighbourhoods"] == 2 and nb["groups"] == xy and rec["k0"] == 2
        assert nb["edges"] == {"n_pairs_reported": 8, "n_pairs_ani_ge_tau": 7, "n_edges": 6}
        assert rec["n_clusters"] == 2 and ari == pytest.approx(1.0)
    elif rule == "nbhd-post-85":                 # 'genome' clusters merged by lead neighbourhood
        _, lab_g, rec_g = CL.cluster_with_rule(th, "genome", threads=1)
        assert rec["merge"]["n_clusters_kmeans"] == rec_g["n_clusters"] > 2
        assert all(len(set(lab[lab_g == c].tolist())) == 1 for c in np.unique(lab_g))
        assert rec["k0"] == rec_g["k0"] and nb["groups"] == xy
        assert rec["n_clusters"] == 2 and rec["merge"]["n_clusters_merged"] == 2
        assert ari == pytest.approx(1.0)
    elif rule == "nbhd-pre-90":                  # 1.1 is 88-89 % from its relatives
        assert rec["n_neighbourhoods"] == 3 and nb["n_singletons"] == 1
        assert nb["groups"] == [["4.1", "5.1", "6.1"], ["2.1", "3.1"]] and pure
    elif rule == "nbhd-pre-80":                  # the 81 % pair 1.1-6.1 joins X and Y
        assert rec["n_neighbourhoods"] == 1 and nb["edges"]["n_edges"] == 7
        assert rec["n_clusters"] == 1
    elif rule == "cohit":                        # 4.1 + 5.1 share only 9 fragments
        assert nb["groups"] == [["1.1", "2.1", "3.1"], ["5.1", "6.1"]] and nb["n_singletons"] == 1
        assert nb["edges"] == {"n_pairs_co_min": 3, "n_edges": 3} and pure
    elif rule == "refset":                       # one cluster per best genome here (no ties)
        assert rec["k0"] is None and rec["curve"] == [] and rec["n_tied_keys"] == 0
        assert rec["n_clusters"] == rec["k"] == 6 and pure
        assert np.bincount(lab).tolist() == [42, 42, 42, 39, 30, 30]
    out = CL.consensus_with_status(th, rows, lab, np.full(len(org), 300))
    assert [c["cluster"] for c in out] == list(range(rec["n_clusters"]))
    assert all(c["status"] == CL.unbuilt_status(c) for c in out)
    assert {c["status"] for c in out} <= {"not_built", "too_small"}    # 300-bp toy fragments
    assert [c["status"] for c in out if c["n_members"] >= CL.MIN_MEMBERS] == \
        ["not_built"] * sum(c["n_members"] >= CL.MIN_MEMBERS for c in out)


def test_cohit_pairs_thresholds():
    sets = ([[0, 1]] * 10 + [[0]] * 45 + [[1]] * 45      # co 10, J = 10 / 100: joined
            + [[2, 3]] * 9                                # co 9 (J = 1): not joined
            + [[4, 5]] * 10 + [[4]] * 46 + [[5]] * 45)   # co 10, J = 10 / 101: not joined
    sub_indptr = np.cumsum([0] + [len(s) for s in sets])
    gcol = np.array([g for s in sets for g in s])
    pairs, counts = CL.cohit_pairs(sub_indptr, gcol, 6)
    assert pairs == [(0, 1)] and counts == {"n_pairs_co_min": 2, "n_edges": 1}
    assert CL.cohit_pairs(np.zeros(1, np.int64), np.zeros(0, np.int64), 3)[0] == []


def test_components_and_projection():
    comp, n = CL.components([1, 2, 4, 5], [(4, 1), (5, 6), (2, 2)], 7)
    assert n == 3 and comp.tolist() == [-1, 0, 1, -1, 0, 2, -1]  # (5, 6): 6 is not a node
    indptr, cols, w = CL.project_rows(np.array([0, 3, 4, 6]), np.array([0, 1, 2, 2, 3, 0]),
                                      np.array([1.0, 0.95, 0.92, 1.0, 1.0, 0.91]),
                                      np.array([0, 0, 1, 1]), 2)
    assert indptr.tolist() == [0, 2, 3, 5] and cols.tolist() == [0, 1, 1, 0, 1]
    assert w.tolist() == [1.0, 0.92, 1.0, 0.91, 1.0]            # max over each neighbourhood


def test_ani_pairs_tau_and_af():
    vocab = np.array(["a", "b", "c", "d", "e"], dtype=object)
    edges = [("a", "b", 95.0, 10.0, 14.9), ("a", "c", 85.0, 14.9, 15.0),
             ("c", "d", 84.99, 90.0, 90.0), ("d", "x", 99.0, 99.0, 99.0),
             ("e", "a", 99.0, 99.0, 99.0)]               # x: not in vocab; e: not a node
    pairs, counts = CL.ani_pairs(vocab, [0, 1, 2, 3], edges, 85.0)
    assert pairs == [(0, 2)]
    assert counts == {"n_pairs_reported": 3, "n_pairs_ani_ge_tau": 2, "n_edges": 1}


def test_refset_keys_ties_and_labels():
    below = float(np.float32(0.99999994))         # the float32 below 1: not a tie
    assert below < 1.0
    sets = ([[(0, 1.0), (1, 1.0), (2, 0.95)]] * 3     # key {1.1, 2.1}
            + [[(1, 1.0), (0, 1.0)]] * 2              # the same key, entries in another order
            + [[(0, 1.0), (1, below)]] * 4            # key {1.1}
            + [[(2, 1.0)]] * 5                        # key {3.1}
            + [[(3, 1.0)]] * 4)                       # key {4.1}
    th = _sets_th(sets, 4)
    rows, lab, rec = CL.cluster_with_rule(th, "refset")
    # sizes 5, 5, 4, 4: ties go to the earliest member
    assert lab.tolist() == [0] * 5 + [2] * 4 + [1] * 5 + [3] * 4
    assert rec["n_clusters"] == 4 and rec["n_tied_keys"] == 5 and rec["k0"] is None
    assert rec["silhouette_full"] is None and np.isnan(CL.cluster_silhouettes(lab, np.full(
        len(lab), np.nan))).all()
    out = CL.consensus_with_status(th, rows, lab, np.full(len(sets), 300))
    assert [c["refs"][0]["genome_id"] for c in out] == ["1.1", "3.1", "1.1", "4.1"]
    th["status"][[0, 9]] = CL.TH_NO_HIT          # uninformative rows are not clustered
    rows, lab, rec = CL.cluster_with_rule(th, "refset")
    assert len(rows) == len(sets) - 2 and 0 not in rows and 9 not in rows


def test_merge_by_lead_order_and_union():
    # c0: 20 rows, all hold 1.1, half hold 2.1 too (lead 1.1); c1: 15 rows, all hold 2.1, a
    # third 1.1 (lead 2.1); c2: 12 rows hold 3.1 (identity 0.90) and 4.1 (0.95): support tie,
    # lead 4.1 by mean identity; c3: 10 rows hold 5.1; c4: 8 rows hold 6.1 and 3.1 with equal
    # support and identity: lead 3.1 by genome id. Neighbourhoods {1.1, 2.1, 6.1}, {3.1},
    # {4.1, 5.1}: c0 + c1 and c2 + c3 merge; c4 stays alone (a lead 6.1 would join c0 + c1,
    # and a lead 3.1 for c2 would join c4).
    sets = ([[(0, 1.0), (1, 1.0)]] * 10 + [[(0, 1.0)]] * 10
            + [[(1, 1.0), (0, 1.0)]] * 5 + [[(1, 1.0)]] * 10
            + [[(2, 1.0), (3, 1.0)]] * 12 + [[(4, 1.0)]] * 10 + [[(5, 1.0), (2, 1.0)]] * 8)
    ident = []
    for s in sets:
        ident += [0.95 if g == 3 else 0.90 for g, _ in s]
    th = _sets_th(sets, 6, ident=ident)
    labels = np.repeat([0, 1, 2, 3, 4], [20, 15, 12, 10, 8])
    comp = np.array([0, 0, 1, 2, 2, 0])
    merged, rec = CL.merge_by_lead(th, np.arange(len(sets)), labels, comp)
    assert merged.tolist() == [0] * 35 + [1] * 22 + [2] * 8
    assert (rec["n_clusters_kmeans"], rec["n_clusters_merged"], rec["n_merge_groups"]) == (5, 3, 2)
    assert [g["leads"] for g in rec["merge_groups"]] == [["1.1", "2.1"], ["4.1", "5.1"]]


SKANI_CAPTURE = (
    "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query"
    "\tRef_name\tQuery_name\n"
    "mag_validation/contigs/2149.3.fna\tmag_validation/contigs/219745.3.fna\t88.11\t51.05\t51.12"
    "\t2149.3|CP024411\t219745.3|CP024969\n"
    "mag_validation/contigs/2149.3.fna\tmag_validation/contigs/81459.3.fna\t85.36\t34.49\t34.59"
    "\t2149.3|CP024411\t81459.3|CP024964\n"
    "mag_validation/contigs/2149.3.fna\tmag_validation/contigs/2151.16.fna\t89.36\t53.23\t54.34"
    "\t2149.3|CP024411\t2151.16|CP022506\n"
    "mag_validation/contigs/2149.3.fna\tmag_validation/contigs/324078.3.fna\t94.62\t75.90\t80.41"
    "\t2149.3|CP024411\t324078.3|CP024968\n"
    "mag_validation/contigs/219745.3.fna\tmag_validation/contigs/81459.3.fna\t84.58\t28.00\t28.05"
    "\t219745.3|CP024969\t81459.3|CP024964\n"
    "mag_validation/contigs/219745.3.fna\tmag_validation/contigs/324078.3.fna\t87.95\t49.65\t52.53"
    "\t219745.3|CP024969\t324078.3|CP024968\n"
    "mag_validation/contigs/2151.16.fna\tmag_validation/contigs/81459.3.fna\t85.42\t31.62\t31.07"
    "\t2151.16|CP022506\t81459.3|CP024964\n"
    "mag_validation/contigs/2151.16.fna\tmag_validation/contigs/219745.3.fna\t88.26\t52.32\t51.32"
    "\t2151.16|CP022506\t219745.3|CP024969\n"
    "mag_validation/contigs/2151.16.fna\tmag_validation/contigs/324078.3.fna\t90.63\t56.23\t58.36"
    "\t2151.16|CP022506\t324078.3|CP024968\n"
    "mag_validation/contigs/324078.3.fna\tmag_validation/contigs/81459.3.fna\t84.97\t35.60\t33.71"
    "\t324078.3|CP024968\t81459.3|CP024964\n")


def test_parse_skani_triangle_capture(tmp_path):
    """skani 0.3.2 `triangle -E --min-af 0 -t 2` on five Mesoplasma genomes (captured on FM)."""
    lines = SKANI_CAPTURE.splitlines()
    edges = CL.parse_skani_triangle(lines)
    assert len(edges) == 10 and edges == sorted(edges)
    assert ("219745.3", "2149.3", 88.11, 51.12, 51.05) in edges     # g = query, h = ref
    p = tmp_path / "t.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(SKANI_CAPTURE)
    assert CL.parse_skani_triangle(str(p)) == edges
    vocab = np.array(sorted({g for e in edges for g in e[:2]}), dtype=object)
    all5 = [sorted(vocab.tolist())]
    for tau, want in ((90.0, [["2149.3", "2151.16", "324078.3"], ["219745.3"], ["81459.3"]]),
                      (85.0, all5), (80.0, all5)):
        pairs, _ = CL.ani_pairs(vocab, np.arange(5), edges, tau)
        comp, n = CL.components(np.arange(5), pairs, 5)
        assert sorted(sorted(vocab[comp == x].tolist()) for x in range(n)) == sorted(want)
    head = lines[0]
    assert CL.parse_skani_triangle([head]) == [] and CL.parse_skani_triangle([]) == []
    selfrow = "\t".join(["x/a.fna", "x/a.fna", "100", "100", "100", "a|1", "a|1"])
    assert CL.parse_skani_triangle([head, selfrow]) == []
    with pytest.raises(ValueError, match="not skani triangle -E output"):
        CL.parse_skani_triangle(["Ref_file\tQuery_file\tANI", "a\tb\t99"])
    with pytest.raises(ValueError, match="fields"):
        CL.parse_skani_triangle([head, "x/a.fna\tx/b.fna\t99"])


FAKE_SKANI = r'''#!{python}
import itertools, json, os, sys
args = sys.argv[1:]
if args[:1] == ["--version"]:
    print("skani 0.0-fake")
    sys.exit(0)
with open(os.environ["FAKE_SKANI_CALLS"], "a") as fh:
    fh.write(" ".join(args) + "\n")
lst, out = args[args.index("-l") + 1], args[args.index("-o") + 1]
ani = json.loads(os.environ.get("FAKE_SKANI_ANI") or "{}")
paths = [x.strip() for x in open(lst) if x.strip()]
stem = lambda p: os.path.basename(p).rsplit(".", 1)[0]
rows = ["Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name"]
for p, q in itertools.combinations(paths, 2):
    v = ani.get(stem(p) + "|" + stem(q), ani.get(stem(q) + "|" + stem(p)))
    if v is not None:
        rows.append("\t".join([p, q, str(v), "60.0", "50.0", stem(p) + "|c", stem(q) + "|c"]))
with open(out, "w") as fh:
    fh.write("\n".join(rows) + "\n")
'''


@pytest.fixture
def fake_skani(tmp_path, monkeypatch):
    """common.SKANI replaced by a script that logs its calls and reports the ANI pairs given to
    set_ani (as Ref = the earlier listed genome, AF_ref 60, AF_query 50)."""
    exe = tmp_path / "fake_skani"
    exe.write_text(FAKE_SKANI.replace("{python}", sys.executable))
    exe.chmod(0o755)
    log = tmp_path / "fake_skani.calls"
    monkeypatch.setattr(C, "SKANI", str(exe))
    monkeypatch.setenv("FAKE_SKANI_CALLS", str(log))

    class Fake:
        @staticmethod
        def set_ani(pairs):
            monkeypatch.setenv("FAKE_SKANI_ANI", json.dumps(
                {f"{a}|{b}": v for (a, b), v in pairs.items()}))

        @staticmethod
        def calls():
            return log.read_text().splitlines() if log.exists() else []
    Fake.set_ani({})
    return Fake


def test_reference_ani_cache_and_guard(tmp_path, fake_skani, monkeypatch):
    gdir = tmp_path / "genomes"
    gdir.mkdir()
    path_of = {}
    for g in ("a", "b", "c"):
        (gdir / f"{g}.fna").write_text(f">{g}|1\nACGT\n")
        path_of[g] = str(gdir / f"{g}.fna")
    fake_skani.set_ani({("a", "b"): 96.0})
    cd = str(tmp_path / "ani")
    edges, rec = CL.reference_ani(["c", "a", "b"], path_of, threads=2, cache_dir=cd)
    assert edges == [("b", "a", 96.0, 50.0, 60.0)] and not rec["cached"]
    assert len(fake_skani.calls()) == 1
    assert fake_skani.calls()[0].startswith("triangle -t 2 -E --min-af 0 -l ")
    assert rec["n_genomes"] == 3 and rec["n_pairs"] == 1 and rec["threads"] == 2
    assert rec["ani"] == {"tool": "skani triangle", "version": "skani 0.0-fake",
                          "options": ["-E", "--min-af", "0"]}
    assert rec["memory_guard"]["need_gb"] == 1.0 and rec["memory_guard"]["keep_free_gb"] == 20
    assert 0 < rec["peak_rss_gb"] < 1 and rec["seconds"] >= 0 and "triangle" in rec["cmd"]
    assert rec["output"]["path"].endswith(".tsv.gz") and os.path.isfile(rec["output"]["path"])
    # the same genomes (any order, repeated, other threads): the cache, no skani run
    e2, r2 = CL.reference_ani(["a", "b", "c", "a"], path_of, threads=4, cache_dir=cd)
    assert e2 == edges and r2["cached"] and r2["key"] == rec["key"]
    assert len(fake_skani.calls()) == 1
    # a FASTA touched, another genome set, a changed cached table: computed again
    st = os.stat(path_of["b"])
    os.utime(path_of["b"], ns=(st.st_atime_ns, st.st_mtime_ns + 10 ** 9))
    assert not CL.reference_ani(["a", "b", "c"], path_of, cache_dir=cd)[1]["cached"]
    assert len(fake_skani.calls()) == 2
    e3, r3 = CL.reference_ani(["a", "b"], path_of, cache_dir=cd)
    assert e3 == edges and not r3["cached"] and len(fake_skani.calls()) == 3
    with gzip.open(r3["output"]["path"], "at") as fh:
        fh.write("x/y.fna\tx/z.fna\t99\t99\t99\ty|1\tz|1\n")
    e4, r4 = CL.reference_ani(["a", "b"], path_of, cache_dir=cd)
    assert e4 == edges and not r4["cached"] and len(fake_skani.calls()) == 4
    # one genome: an empty table, no run
    e5, r5 = CL.reference_ani(["c"], path_of, cache_dir=cd)
    assert e5 == [] and r5["n_pairs"] == 0 and r5["cmd"] is None
    assert len(fake_skani.calls()) == 4
    # the memory guard refuses before skani starts; --no-mem-guard runs it
    monkeypatch.setattr(CL, "_mem_available_gb", lambda: 15.0)
    with pytest.raises(RuntimeError, match="skani triangle: only 15 GB"):
        CL.reference_ani(["b", "c"], path_of, cache_dir=cd)
    assert len(fake_skani.calls()) == 4
    e6, r6 = CL.reference_ani(["b", "c"], path_of, cache_dir=cd, mem_guard=False)
    assert e6 == [] and r6["memory_guard"] is None and len(fake_skani.calls()) == 5
    assert CL.ani_need_gb(0.3e9) == 1.0 and CL.ani_need_gb(10e9) == pytest.approx(5.76)
    # force: skani runs although the cache holds a valid table (--redo ani), and the cache is
    # rewritten with the same key
    monkeypatch.setattr(CL, "_mem_available_gb", lambda: 1000.0)
    e7, r7 = CL.reference_ani(["c", "a", "b"], path_of, threads=2, cache_dir=cd, force=True)
    assert e7 == edges and not r7["cached"] and len(fake_skani.calls()) == 6
    e8, r8 = CL.reference_ani(["a", "b", "c"], path_of, cache_dir=cd)
    assert e8 == edges and r8["cached"] and r8["key"] == r7["key"]
    assert len(fake_skani.calls()) == 6


MESO_FASTA = {g: os.path.join(C.PRFBA, "mag_validation", "contigs", f"{g}.fna")
              for g in ("2149.3", "219745.3", "81459.3", "2151.16", "324078.3")}


@pytest.mark.skipif(not os.access(C.SKANI, os.X_OK)
                    or not all(os.path.isfile(p) for p in MESO_FASTA.values()),
                    reason="skani or the five Mesoplasma FASTAs are missing")
def test_reference_ani_real_skani_matches_capture(tmp_path):
    edges, rec = CL.reference_ani(list(MESO_FASTA), MESO_FASTA, threads=2,
                                  cache_dir=str(tmp_path / "ani"))

    def by_pair(es):          # orientation-free: ANI and each genome's aligned fraction
        return {frozenset((g, h)): (ani, {g: afq, h: afr}) for g, h, ani, afq, afr in es}
    assert by_pair(edges) == by_pair(CL.parse_skani_triangle(SKANI_CAPTURE.splitlines()))
    assert rec["n_pairs"] == 10 and rec["ani"]["version"].startswith("skani ")
    assert rec["peak_rss_gb"] < 1


def test_genome_rule_resumes_runs_without_ani_record(toy_run):
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    out = os.path.join(rd, "clusters")
    work = os.path.join(out, "work")
    s = CL.run(rd, targets=targets, threads=2, split_index="40k", build=False, rule="genome")
    assert s["ani"] == {"needed": False, "rule": "genome"}
    assert not os.path.exists(os.path.join(work, "ani.json"))
    assert not os.path.exists(os.path.join(work, "ani"))
    cl = C.read_json(os.path.join(work, "cluster.json"))
    assert sorted(cl["params"]) == sorted(("tophits", "seed", "sample_max", "grid_max",
                                           "k0_min_best", "n_init", "batch", "k0_zero_policy"))
    assert CL._fingerprint(CL.cluster_stage_params(cl["params"]["tophits"], "genome")) == \
        cl["fingerprint"]
    assert s["clustering"]["rule"] == "genome" and s["clustering"]["rule_params"] == {}
    assert s["clustering"]["n_neighbourhoods"] is None
    assert s["settings"]["rule"] == "genome" and \
        s["rule"]["constants"] == CL.rule_constants("genome")
    sel = C.read_json(os.path.join(work, "selection.json"))
    assert sel and all(v["cluster"]["clustering_rule"] == "genome" for v in sel.values())
    # the records as the code before the rule candidates wrote them (no rule keys, no partial)
    for k in ("rule", "rule_params", "n_neighbourhoods", "neighbourhoods"):
        del cl[k]
    C.write_json(os.path.join(work, "cluster.json"), cl)
    co = C.read_json(os.path.join(work, "consensus.json"))
    del co["partial"]
    C.write_json(os.path.join(work, "consensus.json"), co)
    files = ("clusters.tsv", "fragment_clusters.parquet")
    before = {f: open(os.path.join(out, f), "rb").read() for f in files}
    s2 = CL.run(rd, targets=targets, threads=2, split_index="40k", build=False, rule="genome")
    assert C.read_json(os.path.join(work, "cluster.json")) == cl          # reused as it was
    assert C.read_json(os.path.join(work, "consensus.json")) == co
    assert {f: open(os.path.join(out, f), "rb").read() for f in files} == before
    assert s2["clustering"]["rule_params"] == {} and s2["consensus"]["partial"] == []
    assert s2["clustering"]["k"] == s["clustering"]["k"] and s2["ani"] == s["ani"]
    assert CL.run(rd, targets=targets, threads=2, split_index="40k", build=False, rule="genome",
                  stop_after="ani") == {"stopped_after": "ani", "run_dir": rd,
                                        "ani": {"needed": False, "rule": "genome"}}


def test_rule_switch_runs_ani_stage_and_needs_redo(toy_run, fake_skani):
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    out = os.path.join(rd, "clusters")
    work = os.path.join(out, "work")
    kw = dict(targets=targets, threads=2, split_index="40k", build=False)
    CL.run(rd, rule="genome", **kw)
    tsv0 = open(os.path.join(out, "clusters.tsv")).read()
    close = [("101.1", "102.1"), ("103.1", "104.1"), ("105.1", "106.1")]
    fake_skani.set_ani({p: 96.0 for p in close})
    st = CL.run(rd, rule="nbhd-pre-85", stop_after="ani", **kw)
    th = CL._load_npz(os.path.join(work, "tophits.npz"))
    th["vocab"] = np.asarray([str(x) for x in th["vocab"]], dtype=object)
    vg = CL.vocab_genomes(th)
    joined = [p for p in close if p[0] in vg and p[1] in vg]
    assert st["stopped_after"] == "ani" and st["ani"]["n_genomes"] == len(vg) >= 3
    assert len(fake_skani.calls()) == 1 and st["ani"]["n_pairs"] == len(joined) >= 1
    with pytest.raises(RuntimeError, match="stage 'cluster' exists with other settings"):
        CL.run(rd, rule="nbhd-pre-85", **kw)
    s = CL.run(rd, rule="nbhd-pre-85", redo="cluster", **kw)
    assert len(fake_skani.calls()) == 1                       # the ani stage was reused
    assert s["ani"]["needed"] and s["ani"]["n_pairs"] == len(joined)
    assert s["ani"]["fingerprint"] == C.read_json(os.path.join(work, "ani.json"))["fingerprint"]
    assert s["clustering"]["rule"] == "nbhd-pre-85"
    assert s["clustering"]["n_neighbourhoods"] == len(vg) - len(joined)
    assert s["settings"]["rule"] == "nbhd-pre-85"
    assert s["rule"]["constants"]["rule_params"]["nbhd_tau"] == 85.0
    assert s["rule"]["constants"]["rule_params"]["ani"]["version"] == "skani 0.0-fake"
    cl = C.read_json(os.path.join(work, "cluster.json"))
    assert cl["params"]["rule"] == "nbhd-pre-85" and cl["params"]["ani"] == s["ani"]["fingerprint"]
    sel = C.read_json(os.path.join(work, "selection.json"))
    assert sel and all(v["cluster"]["clustering_rule"] == "nbhd-pre-85" for v in sel.values())
    # a vocab genome without its FASTA is an error of the ani stage
    th_rec = C.read_json(os.path.join(work, "tophits.json"))
    w2 = os.path.join(rd, "w2")
    with pytest.raises(ValueError, match="no target FASTA"):
        CL.ani_stage(w2, th, th_rec, targets[:1])
    assert not os.path.exists(w2)
    # back to 'genome': refused until --redo cluster, then the first outputs again
    with pytest.raises(RuntimeError, match="stage 'cluster' exists with other settings"):
        CL.run(rd, rule="genome", **kw)
    s0 = CL.run(rd, rule="genome", redo="cluster", **kw)
    assert open(os.path.join(out, "clusters.tsv")).read() == tsv0
    assert s0["ani"] == {"needed": False, "rule": "genome"}


def test_rule_switch_refused_before_skani_and_redo_ani_reruns_it(toy_run, fake_skani,
                                                                  monkeypatch):
    """Review W6c-A (9:05 PM CST): the cluster stage's settings are known before the ani stage,
    so a run clustered under another rule is refused before skani runs; --stop-after ani is
    never refused; --redo ani runs skani again instead of reading its content-keyed cache."""
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    work = os.path.join(rd, "clusters", "work")
    kw = dict(targets=targets, threads=2, split_index="40k", build=False)
    CL.run(rd, rule="genome", **kw)                           # clustered under 'genome'
    fake_skani.set_ani({("101.1", "102.1"): 96.0, ("103.1", "104.1"): 96.0})
    with pytest.raises(RuntimeError, match="stage 'cluster' exists with other settings"):
        CL.run(rd, rule="nbhd-pre-85", **kw)
    assert fake_skani.calls() == []                           # refused before skani
    assert not os.path.exists(os.path.join(work, "ani.json"))
    assert not os.path.exists(os.path.join(work, "ani"))
    st = CL.run(rd, rule="nbhd-pre-85", stop_after="ani", **kw)   # stops before the cluster stage
    assert st["stopped_after"] == "ani" and len(fake_skani.calls()) == 1
    with pytest.raises(RuntimeError, match="rerun with --redo cluster"):
        CL.run(rd, rule="cohit", stop_after="consensus", **kw)
    s = CL.run(rd, rule="nbhd-pre-85", redo="ani", **kw)      # skani again, not the cache
    assert len(fake_skani.calls()) == 2 and s["ani"]["cached"] is False
    assert s["ani"]["fingerprint"] == st["ani"]["fingerprint"]   # same settings, same table
    s2 = CL.run(rd, rule="nbhd-pre-85", redo="cluster", **kw)  # the ani stage is reused
    assert len(fake_skani.calls()) == 2 and s2["ani"]["n_pairs"] == s["ani"]["n_pairs"]
    cl = C.read_json(os.path.join(work, "cluster.json"))
    assert cl["params"]["ani"] == s["ani"]["fingerprint"]
    # an ani input changed on a finished nbhd run (here skani's version): the ani stage's own
    # refusal (--redo ani, which reclusters too) comes first, before skani and before the
    # cluster stage's (whose --redo cluster would only lead to it; advisor check, 10:35 PM CST)
    monkeypatch.setattr(CL, "skani_version", lambda: "skani 0.0-fake2")
    with pytest.raises(RuntimeError, match="stage 'ani' exists with other settings") as ei:
        CL.run(rd, rule="nbhd-pre-85", **kw)
    assert str(ei.value).endswith("rerun with --redo ani") and len(fake_skani.calls()) == 2
    s3 = CL.run(rd, rule="nbhd-pre-85", redo="ani", **kw)
    assert len(fake_skani.calls()) == 3 and s3["ani"]["fingerprint"] != s["ani"]["fingerprint"]
    cl = C.read_json(os.path.join(work, "cluster.json"))
    assert cl["params"]["ani"] == s3["ani"]["fingerprint"]


def test_run_partial_build_is_reported_and_rebuilt(toy_run, monkeypatch):
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    out = os.path.join(rd, "clusters")
    orig, calls, use = CL.build_cluster_genomes, [], {}
    monkeypatch.setattr(CL, "build_cluster_genomes",
                        lambda sel, sd, **kw: orig(sel, sd, builder=use["b"], **kw))
    key0 = CL.genome_key("S", 0)
    use["b"] = _fake_builder(calls, partial={key0})
    kw = dict(targets=targets, threads=2, split_index="40k", build=True, rule="genome")
    s = CL.run(rd, **kw)
    sel = C.read_json(os.path.join(out, "work", "selection.json"))
    assert key0 in sel and sorted(calls) == sorted(sel)
    rows = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(out, "clusters.tsv"))}
    assert rows[0]["status"] == "build_failed" and rows[0]["genome_key"] == ""
    assert s["consensus"]["partial"] == [key0]
    assert s["consensus"]["partial_missing_refs"] == {key0: [sel[key0]["selected"][-1][
        "genome_id"]]}
    assert key0 not in s["consensus"]["built_keys"]
    assert len(s["consensus"]["built_keys"]) == len(sel) - 1
    assert len(s["warnings"]) == 1 and "only part of their consensus references" in s[
        "warnings"][0]
    man = C.read_json(os.path.join(out, "synth", "manifest.json"))
    assert man[key0]["status"] == "partial" and man["_meta"]["rule"] == "genome"
    # the same command again: the consensus stage is entered again and builds only that key
    calls.clear()
    use["b"] = _fake_builder(calls)
    s2 = CL.run(rd, **kw)
    assert calls == [key0] and s2["consensus"]["partial"] == [] and s2["warnings"] == []
    assert key0 in s2["consensus"]["built_keys"]
    rows = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(out, "clusters.tsv"))}
    assert rows[0]["status"] == "built" and rows[0]["genome_key"] == key0
    calls.clear()                                  # nothing failed: the record is reused
    CL.run(rd, **kw)
    assert calls == []


def test_run_plain_build_failure_kept_until_redo_consensus(toy_run, monkeypatch):
    """A record with plain build failures only (no partial build) is reused as before; --redo
    consensus builds the failed key again and keeps the built ones."""
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    out = os.path.join(rd, "clusters")
    orig, calls, use = CL.build_cluster_genomes, [], {}
    monkeypatch.setattr(CL, "build_cluster_genomes",
                        lambda sel, sd, **kw: orig(sel, sd, builder=use["b"], **kw))
    key0 = CL.genome_key("S", 0)
    use["b"] = _fake_builder(calls, fail={key0})
    kw = dict(targets=targets, threads=2, split_index="40k", build=True)
    s = CL.run(rd, **kw)
    n_sel = len(calls)
    assert s["consensus"]["partial"] == [] and len(s["warnings"]) == 1
    assert "failed to build" in s["warnings"][0] and "--redo consensus" in s["warnings"][0]
    calls.clear()
    use["b"] = _fake_builder(calls)
    s2 = CL.run(rd, **kw)                        # the same command: the record is reused
    assert calls == [] and s2["warnings"] == s["warnings"]
    rows = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(out, "clusters.tsv"))}
    assert rows[0]["status"] == "build_failed" and rows[0]["genome_key"] == ""
    s3 = CL.run(rd, redo="consensus", **kw)
    assert calls == [key0] and s3["warnings"] == []
    assert len(s3["consensus"]["built_keys"]) == n_sel


def test_run_each_rule_writes_its_outputs(toy_run, fake_skani):
    """refset, cohit and nbhd-post-85 through run() (cluster.json, clusters.tsv, the parquet,
    selection.json, summary.json), switched with --redo cluster on one run directory."""
    import pyarrow.parquet as pq
    rd, targets = toy_run["run_dir"], toy_run["targets"]
    out = os.path.join(rd, "clusters")
    fake_skani.set_ani({("101.1", "102.1"): 96.0, ("103.1", "104.1"): 96.0,
                        ("105.1", "106.1"): 96.0})
    kw = dict(targets=targets, threads=2, split_index="40k", build=False)
    CL.run(rd, **kw)
    for rule in ("refset", "cohit", "nbhd-post-85"):
        s = CL.run(rd, rule=rule, redo="cluster", **kw)
        assert s["clustering"]["rule"] == s["settings"]["rule"] == rule
        assert s["rule"]["constants"]["rule"] == rule
        assert s["ani"]["needed"] == (rule == "nbhd-post-85")
        cl = C.read_json(os.path.join(out, "work", "cluster.json"))
        assert cl["params"]["rule"] == rule and cl["rule"] == rule
        with open(os.path.join(out, "clusters.tsv")) as fh:
            assert fh.readline().rstrip("\n").split("\t") == list(CL.CLUSTER_COLUMNS)
        rows = C.read_tsv(os.path.join(out, "clusters.tsv"))
        assert len(rows) == s["clustering"]["n_clusters"] == s["consensus"]["n_clusters"] >= 1
        df = pq.read_table(os.path.join(out, "fragment_clusters.parquet")).to_pandas()
        assert (df.status == "clustered").sum() == s["clustering"]["n_informative"]
        assert sorted(df.loc[df.status == "clustered", "cluster"].unique().tolist()) == \
            list(range(len(rows)))
        sel = C.read_json(os.path.join(out, "work", "selection.json"))
        assert sel and all(v["cluster"]["clustering_rule"] == rule for v in sel.values())
        if rule == "refset":                     # no k0, curve or silhouette
            assert s["clustering"]["k0"] is None and s["clustering"]["curve"] == []
            assert s["clustering"]["n_tied_keys"] is not None
            assert all(r["k0"] == "" and r["silhouette"] == "" for r in rows)
        else:
            assert s["clustering"]["k0"] >= 1
            assert all(r["k0"] == str(s["clustering"]["k0"]) for r in rows)
            assert s["clustering"]["n_neighbourhoods"] >= 1
        if rule == "nbhd-post-85":
            m = s["clustering"]["merge"]
            assert m["n_clusters_merged"] == s["clustering"]["n_clusters"] <= m["n_clusters_kmeans"]
        else:
            assert s["clustering"]["merge"] is None


@pytest.mark.parametrize("rule", ["genome", "nbhd-pre-85", "nbhd-post-85", "cohit", "refset"])
def test_cluster_with_rule_uses_its_seed(rule, monkeypatch):
    """The harness's seeds (1729-1733) reach every k-means fit (the k selection and the final)."""
    seen, orig = [], CL.spherical_kmeans

    def spy(X, k, seed=CL.SEED, **kw):
        seen.append(seed)
        return orig(X, k, seed, **kw)
    monkeypatch.setattr(CL, "spherical_kmeans", spy)
    th, _ = _two_organisms()
    rows, lab, rec = CL.cluster_with_rule(th, rule, seed=1731, ani_edges=SPLIT_EDGES, threads=1)
    if rule == "refset":
        assert seen == []                        # no k-means
    else:
        assert len(seen) == len(rec["curve"]) + 1 and set(seen) == {1731}


PILOT_WORK = os.path.join(C.PKG, "validation", "cluster_sim", "work")


@pytest.mark.parametrize("name", ["pilot", "pilot2"])
def test_stored_genome_runs_keep_their_cluster_fingerprint(name):
    """Read-only: the cluster stage of a run made before the rule candidates has the fingerprint
    the 'genome' rule computes now, so it resumes without an 'ani' record."""
    work = os.path.join(PILOT_WORK, name, "run", "clusters", "work")
    p = os.path.join(work, "cluster.json")
    if not os.path.isfile(p):
        pytest.skip(f"{p} is not present")
    rec = C.read_json(p)
    params = CL.cluster_stage_params(rec["params"]["tophits"], "genome")
    assert CL._jsonable(params) == rec["params"]
    assert CL._fingerprint(params) == rec["fingerprint"]
    assert not os.path.exists(os.path.join(work, "ani.json"))
    assert CL._fingerprint(CL.cluster_stage_params(rec["params"]["tophits"], "cohit")) != \
        rec["fingerprint"]


@pytest.mark.skipif(not os.path.isfile(os.path.join(PILOT_WORK, "pilot", "run", "clusters", "work",
                                                    "clustering.npz")),
                    reason="the cluster_sim pilot run is not present")
def test_genome_rule_reproduces_pilot_outputs(tmp_path):
    """Regression (the slowest test: 22 s on FM with OMP_NUM_THREADS=4; the pilot's own cluster
    stage took 149-163 s at 4 threads under load): 'genome' on a COPY of the pilot's top hits gives
    its clustering, clusters.tsv and fragment_clusters.parquet exactly. A fixture only (read,
    copied); nothing is chosen from it."""
    import pyarrow.parquet as pq
    src = os.path.join(PILOT_WORK, "pilot", "run")
    run = tmp_path / "run"
    shutil.copytree(os.path.join(src, "clusters", "work"), run / "clusters" / "work",
                    ignore=shutil.ignore_patterns("*.paf.gz", "*.paf.gz.log", "queries_*"))
    for f in ("clusters.tsv", "fragment_clusters.parquet"):
        shutil.copy2(os.path.join(src, "clusters", f), run / "clusters" / f)
    shutil.copy2(os.path.join(src, "run.json"), run / "run.json")
    work = str(run / "clusters" / "work")
    th = CL._load_npz(os.path.join(work, "tophits.npz"))
    th["vocab"] = np.asarray([str(x) for x in th["vocab"]], dtype=object)
    rec, arr = CL.cluster_tophits(th, rule="genome", threads=4)
    ref = CL._load_npz(os.path.join(work, "clustering.npz"))
    for k in ("rows", "labels", "sil"):
        np.testing.assert_array_equal(arr[k], ref[k])
    stored = C.read_json(os.path.join(work, "cluster.json"))
    assert [rec[k] for k in ("k0", "k", "n_clusters", "curve")] == \
        [stored[k] for k in ("k0", "k", "n_clusters", "curve")]
    pool = CL.load_pool(work)
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]])
    co = C.read_json(os.path.join(work, "consensus.json"))
    crow = CL.cluster_rows(CL.consensus_clusters(th, arr["rows"], arr["labels"], lengths),
                           rec["k0"], CL.cluster_silhouettes(arr["labels"], arr["sil"]),
                           {int(c): s for c, s in co["statuses"].items()},
                           {int(c): k for c, k in co["keys"].items()})
    C.write_tsv(str(tmp_path / "clusters.tsv"), crow, CL.CLUSTER_COLUMNS)
    assert (tmp_path / "clusters.tsv").read_bytes() == \
        (run / "clusters" / "clusters.tsv").read_bytes()
    sample = C.read_json(str(run / "run.json"))["sample"]
    CL.write_fragment_table(str(tmp_path / "f.parquet"), pool, th, arr["rows"], arr["labels"],
                            sample)
    assert pq.read_table(str(tmp_path / "f.parquet")).equals(
        pq.read_table(str(run / "clusters" / "fragment_clusters.parquet")))


def test_calibration_label_per_rule(tmp_path, monkeypatch):
    monkeypatch.setattr(CL, "skani_version", lambda: "skani 0.3.2")
    p = str(tmp_path / "CALIBRATION.json")
    for rule in ("cohit", "nbhd-pre-85", "refset"):
        b = CL.rule_binding(rule)
        assert b["constants"]["rule"] == rule
        C.write_json(p, {"passed": True, "date": "2026-12-03", "rule_constants": b["constants"],
                         "cluster_py_sha256": b["cluster_py_sha256"],
                         "fragsearch_py_sha256": b["fragsearch_py_sha256"],
                         "tier": "not_certified"})
        assert CL.calibration_label(p, rule=rule) == \
            "cluster_sim_pass 2026-12-03 (tier not certified)"
        assert all(CL.calibration_label(p, rule=r) == CL.UNCALIBRATED
                   for r in CL.RULES if r != rule)
        assert CL.calibration_label(p) == (                   # the default rule
            CL.calibration_label(p, rule=rule) if rule == CL.DEFAULT_RULE else CL.UNCALIBRATED)
    b = CL.rule_binding("nbhd-pre-85")                         # bound to skani's version too
    C.write_json(p, {"passed": True, "date": "2026-12-03", "rule_constants": b["constants"],
                     "cluster_py_sha256": b["cluster_py_sha256"],
                     "fragsearch_py_sha256": b["fragsearch_py_sha256"]})
    monkeypatch.setattr(CL, "skani_version", lambda: "skani 0.3.3")
    assert CL.calibration_label(p, rule="nbhd-pre-85") == CL.UNCALIBRATED


def test_cli_rule_option():
    import argparse
    ap = argparse.ArgumentParser()
    CL.add_cli(ap.add_subparsers(dest="cmd"))
    a = ap.parse_args(["cluster", "--run-dir", "r"])
    assert a.rule == CL.DEFAULT_RULE == "nbhd-pre-85"
    a = ap.parse_args(["cluster", "--run-dir", "r", "--rule", "nbhd-pre-85", "--redo", "ani",
                       "--stop-after", "ani"])
    assert (a.rule, a.redo, a.stop_after) == ("nbhd-pre-85", "ani", "ani")
    for r in CL.RULES:
        assert ap.parse_args(["cluster", "--run-dir", "r", "--rule", r]).rule == r
    with pytest.raises(SystemExit):
        ap.parse_args(["cluster", "--run-dir", "r", "--rule", "nbhd-pre-95"])


def test_pool_contigs_pools_gate_reverted_rows():
    """recruit-qc's gate turns the RECRUITED rows of a MAG it reverts into GATE_REVERTED
    (recruit.py item 6): not credited, so step 8 pools them like any other non-credited step-6
    row (unless step 7 routed them to their own genome), while RECRUITED and CLUSTER_CREDIT rows
    stay out of the pool."""
    ca = [dict(contig="S__unbinned|a", length="1000", mag="S__m1", status="RECRUITED"),
          dict(contig="S__unbinned|b", length="1100", mag="S__m2", status="GATE_REVERTED"),
          dict(contig="S__unbinned|c", length="1200", mag="S__m1;S__m3",
               status="CLUSTER_CREDIT"),
          dict(contig="S__unbinned|d", length="1300", mag="S__m2", status="GATE_REVERTED"),
          dict(contig="S__unbinned|e", length="1400", status="UNCLASSIFIED")]
    names, exp, info = CL.pool_contigs(ca, None)
    assert names == ["S__unbinned|b", "S__unbinned|d", "S__unbinned|e"]
    assert exp["S__unbinned|b"] == "1100" and info["n_credited"] == 2
    assert info["status_counts"] == {"RECRUITED": 1, "GATE_REVERTED": 2, "CLUSTER_CREDIT": 1,
                                     "UNCLASSIFIED": 1}
    assert "GATE_REVERTED" not in CL.CREDITED
    rt = [dict(fragment="S__unbinned|b", length="1100", route="pool", genome_key=""),
          dict(fragment="S__unbinned|d", length="1300", route="own_genome", genome_key="k1")]
    names, _, info = CL.pool_contigs(ca, rt)
    assert names == ["S__unbinned|b", "S__unbinned|e"] and info["n_routed_own_genome"] == 1
    assert info["routing"]["n_credited_in_step6_but_routed"] == 0
