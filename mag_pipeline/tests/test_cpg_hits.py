"""cpg_hits: target dedup, expansion to carrier genomes, structural ties, mate merging."""
import gzip
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
from mag_pipeline import cpg_hits as H  # noqa: E402
from mag_pipeline import fragsearch as F  # noqa: E402


def _genes():
    # genome A: genes s1, s2; genome B: s1 (shared, lower case), s3
    return [("A", 0, "A_1", 1.0, "ATGAAACCC"), ("A", 1, "A_2", 0.5, "ATGGGG"),
            ("B", 0, "B_1", 1.0, "ATGAAACCC"), ("B", 1, "B_2", 1.0, "ATGTTTT")]


def _tmap(tmp_path):
    m, counts = H.build_targets(iter(_genes()), str(tmp_path / "t.fa"))
    return H.TargetMap(m["u"], m["g"], m["pos"], m["keys"]), counts, m


def _blk(t, qs, qe, AS, matches, tp="P"):
    return F.Block(target=t, genome=t, qs=qs, qe=qe, strand="+", ts=0, te=qe - qs, matches=matches,
                   blen=qe - qs, mapq=60, tp=tp, AS=AS, ms=AS, s1=AS)


def test_targets_dedup(tmp_path):
    tm, counts, m = _tmap(tmp_path)
    assert counts["n_unique"] == 3 and counts["n_genes"] == 4 and counts["n_genomes"] == 2
    fa = (tmp_path / "t.fa").read_text().split()
    assert fa == [">u0", "ATGAAACCC", ">u1", "ATGGGG", ">u2", "ATGTTTT"]
    assert sorted(tm.carriers(0)) == [("A", 0), ("B", 0)]
    assert tm.carriers(2) == [("B", 1)]


def test_shared_gene_ties_and_unique_best(tmp_path):
    tm, _, _ = _tmap(tmp_path)
    # a hit on the shared gene only: A and B tie
    bh = H.best_hits(H.K.genome_hits(H.expand([_blk("u0", 0, 100, 150, 95)], tm)))
    assert bh["n_top"] == 2 and set(bh["top"]) == {"A", "B"}
    # plus a non-overlapping hit on A's own gene: A is the unique best
    bh = H.best_hits(H.K.genome_hits(H.expand([_blk("u0", 0, 100, 150, 95), _blk("u1", 100, 150, 80, 50)], tm)))
    assert bh["n_top"] == 1 and bh["best"] == "A" and bh["matches"] == 145


def test_mates_merge_and_cap(tmp_path):
    tm, _, _ = _tmap(tmp_path)
    paf = tmp_path / "r.paf.gz"
    rows = [
        "r0/1\t150\t0\t100\t+\tu0\t9\t0\t9\t95\t100\t60\ttp:A:P\tAS:i:150",
        "r0/2\t150\t0\t100\t+\tu2\t7\t0\t7\t90\t100\t60\ttp:A:P\tAS:i:140",
        "r3/1\t150\t0\t100\t+\tu1\t6\t0\t6\t99\t100\t60\ttp:A:P\tAS:i:190",
    ]
    with gzip.open(paf, "wt") as fh:
        fh.write("\n".join(rows) + "\n")
    got = {j: (bh, capped) for j, bh, capped, _ in H.iter_fragment_hits(str(paf), "read_pair", tm, 1)}
    assert got[0][0]["best"] == "B" and got[0][0]["n_top"] == 1      # u0 (A,B) + u2 (B): B 290 vs A 150
    assert got[3][0]["best"] == "A" and got[3][1] is False
