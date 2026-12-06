"""Tests for clearinghouse.py: step 7's call rule, unions, length strata, the export of step 8's no-hit
contigs and pairs (fake run dir), the skani script and the summary.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_clearinghouse.py
"""
import gzip
import os

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from mag_pipeline import clearinghouse as CH
from mag_pipeline import common as C


def test_call_rule():
    b = CH.best_hits([("q1", 97.0, 60.0), ("q1", 99.0, 20.0), ("q2", 90.0, 10.0), ("q3", 86.0, 50.0),
                      ("q4", 81.0, 70.0), ("q5", 79.0, 90.0)])
    assert b["q1"] == [97.0, 99.0]                     # the best ANI among covering hits sets the tier
    assert CH.call(b["q1"]) == "species"
    assert CH.call(b["q2"]) == "low_coverage"
    assert CH.call(b["q3"]) == "genus" and CH.call(b["q4"]) == "family" and CH.call(b["q5"]) == "low_identity"
    assert CH.call(None) == "no_hit"
    m = CH.merge({"q2": [0.0, 90.0]}, {"q2": [96.0, 96.0], "q9": [85.0, 85.0]})
    assert CH.call(m["q2"]) == "species" and CH.call(m["q9"]) == "genus"


def test_strata():
    assert CH.stratum(1500) == "1-2 kb" and CH.stratum(2000) == "2-3 kb" and CH.stratum(25000) == ">= 20 kb"
    assert CH.stratum(999) == "< 1 kb"


def test_read_skani(tmp_path):
    p = tmp_path / "h.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n")
        fh.write("r.fna\tq.fa\t96.5\t1.2\t55.0\tref one\tS__unbinned|n1 extra\n")
    assert list(CH.read_skani(str(p))) == [("S__unbinned|n1", 96.5, 55.0)]


@pytest.fixture
def fake_run(tmp_path):
    rd = tmp_path / "run"
    work = rd / "clusters" / "work"
    os.makedirs(work)
    names = np.array(["S__unbinned|a", "S__unbinned|b", "S__unbinned|c"])
    np.savez(work / "pool.npz", contig_names=names, contig_len=np.array([4, 6, 2]),
             read_ordinal=np.array([7, 11]), read_len=np.array([8, 8]))
    C.write_fasta(str(work / "queries_contigs.fa"), [("c0", "ACGT"), ("c1", "GGGCCC"), ("c2", "AT")])
    with gzip.open(work / "queries_reads.fa.gz", "wt") as fh:
        fh.write(">r0/1\nAAAA\n>r0/2\nCCCC\n>r1/1\nGGGG\n>r1/2\nTTTT\n")
    t = pa.table({"fragment": ["S__unbinned|a", "S__unbinned|b", "S__unbinned|c", "S__reads|7", "S__reads|11"],
                  "kind": ["contig", "contig", "contig", "read_pair", "read_pair"],
                  "length": [4, 6, 2, 8, 8], "status": ["no_hit", "clustered", "no_hit", "clustered", "no_hit"]})
    pq.write_table(t, str(rd / "clusters" / "fragment_clusters.parquet"))
    C.write_json(str(rd / "run.json"), {"sample": "S"})
    return rd


def test_export_and_summary(fake_run):
    info = CH.export(str(fake_run))
    assert info["contigs"]["n"] == 2 and info["read_pairs"]["n"] == 1 and info["read_pairs"]["of_subsample"] == 2
    q = {n: s for n, _, s in C.read_fasta(str(fake_run / "clearinghouse" / "contigs" / "queries.fa"))}
    assert q == {"S__unbinned|a": "ACGT", "S__unbinned|c": "AT"}
    r1 = gzip.open(fake_run / "clearinghouse" / "reads" / "nohit_1.fa.gz", "rt").read()
    r2 = gzip.open(fake_run / "clearinghouse" / "reads" / "nohit_2.fa.gz", "rt").read()
    assert r1 == ">S__reads|11/1\nGGGG\n" and r2 == ">S__reads|11/2\nTTTT\n"
    sh = open(fake_run / "clearinghouse" / "contigs" / "run_skani.sh").read()
    assert "--qi --short-header" in sh and "--min-af 0" in sh and "hits_gtdb_r232.tsv.gz" in sh
    assert "hits_novel_reps.tsv.gz" in sh
    s = CH.summarize(str(fake_run))
    assert s["contigs"]["pending"] and s["reads"]["pending"]
    for k, rows in (("gtdb_r232", ["S__unbinned|a\t96\t60"]), ("novel_reps", ["S__unbinned|c\t88\t70"])):
        with gzip.open(fake_run / "clearinghouse" / "contigs" / f"hits_{k}.tsv.gz", "wt") as fh:
            fh.write("ANI\tAlign_fraction_query\tQuery_name\n")
            for r in rows:
                q_, a_, f_ = r.split("\t")
                fh.write(f"{a_}\t{f_}\t{q_}\n")
    s = CH.summarize(str(fake_run))
    sets = s["contigs"]["sets"]
    assert sets["gtdb_r232"]["calls"] == {"species": 1, "no_hit": 1}
    assert sets["clearinghouse"]["calls"] == {"species": 1, "genus": 1}
    rows = C.read_tsv(str(fake_run / "clearinghouse" / "contig_calls.tsv"))
    assert {r["contig"]: r["clearinghouse"] for r in rows} == {"S__unbinned|a": "species", "S__unbinned|c": "genus"}


def test_export_refuses_length_mismatch(fake_run):
    C.write_fasta(str(fake_run / "clusters" / "work" / "queries_contigs.fa"), [("c0", "ACG"), ("c1", "GGGCCC"),
                                                                               ("c2", "AT")])
    with pytest.raises(ValueError):
        CH.export(str(fake_run))


def test_reexport_keeps_hits_only_for_the_same_queries(fake_run):
    """Hit tables and the reads profile belong to the queries they were made from: an export with the same
    queries keeps them, one with other queries (the clusters changed) deletes them."""
    CH.export(str(fake_run))
    od = fake_run / "clearinghouse" / "contigs"
    rd = fake_run / "clearinghouse" / "reads"
    (od / "hits_gtdb_r232.tsv.gz").write_bytes(b"x")
    (rd / "profile_gtdb_r232.tsv").write_text("x")
    CH.export(str(fake_run))
    assert (od / "hits_gtdb_r232.tsv.gz").exists() and (rd / "profile_gtdb_r232.tsv").exists()
    t = pq.read_table(str(fake_run / "clusters" / "fragment_clusters.parquet")).to_pydict()
    t["status"] = ["no_hit", "no_hit", "no_hit", "clustered", "no_hit"]       # contig b now has no hit
    pq.write_table(pa.table(t), str(fake_run / "clusters" / "fragment_clusters.parquet"))
    CH.export(str(fake_run))
    assert not (od / "hits_gtdb_r232.tsv.gz").exists()
    assert (rd / "profile_gtdb_r232.tsv").exists()                              # the no-hit pairs did not change
    t["status"] = ["no_hit", "no_hit", "no_hit", "no_hit", "no_hit"]            # read pair 7 too
    pq.write_table(pa.table(t), str(fake_run / "clusters" / "fragment_clusters.parquet"))
    CH.export(str(fake_run))
    assert not (rd / "profile_gtdb_r232.tsv").exists()
