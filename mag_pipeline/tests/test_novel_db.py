"""novel_db: the class rule of analysis/novel_mags/RULE.md, and a self-annotated genome built from
a tiny Prodigal output."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
from mag_pipeline import novel_db as N  # noqa: E402

AMAP = {"GCA_000000001.1": {"bvbrc_genome_id": "123.4"}, "GCA_000000002.1": {"bvbrc_genome_id": ""}}


def test_class_c_needs_no_hit_at_83_with_af_15():
    assert N.classify_hits([], AMAP)[0] == "C"
    # ANI 82.99 or AF 14.99 is not a reference (step 1's abstention test)
    assert N.classify_hits([("gtdb_r232", "GCA_000000001.1", 82.99, 90.0, 90.0),
                            ("gtdb_r232", "GCA_000000001.1", 99.0, 14.99, 90.0)], AMAP)[0] == "C"


def test_class_a_and_b():
    a = N.classify_hits([("gtdb_r232", "GCA_000000001.1", 84.0, 20.0, 20.0)], AMAP)
    assert a[0] == "A" and a[2] == "123.4"
    # mapped hit further down the list still makes it A; the best qualifying hit stays first
    a2 = N.classify_hits([("novel_reps", "SPIRE_x", 97.0, 60.0, 60.0),
                          ("gtdb_r232", "GCA_000000001.1", 86.0, 40.0, 40.0)], AMAP)
    assert a2[0] == "A" and a2[1][0][1] == "SPIRE_x"
    assert N.classify_hits([("gtdb_r232", "GCA_000000002.1", 96.0, 80.0, 80.0)], AMAP)[0] == "B"
    assert N.classify_hits([("gtdb_r232", "GCA_999999999.1", 96.0, 80.0, 80.0)], AMAP)[0] == "B"
    assert N.classify_hits([("novel_reps", "MGYG000000001", 99.0, 90.0, 90.0)], AMAP)[0] == "B"
    assert N.classify_hits([("novel_reps", "1234.5", 99.0, 90.0, 90.0)], AMAP)[2] == "1234.5"


def test_tiers():
    assert [N.tier(x) for x in (95.0, 94.99, 85.0, 83.0, 82.9)] == ["species", "genus", "genus", "family", "below"]


def test_ref_id():
    assert N._ref_id("/db/GCA/000/008/085/GCA_000008085.1_genomic.fna.gz") == "GCA_000008085.1"
    assert N._ref_id("/x/1234.5.fna") == "1234.5"


def test_build_genome(tmp_path):
    out = str(tmp_path)
    sha = "ab" * 32
    os.makedirs(os.path.join(out, "query_fasta"))
    os.makedirs(os.path.join(out, "annot", sha))
    with open(os.path.join(out, "query_fasta", f"{sha}.fa"), "w") as fh:
        fh.write(">S__b|c1\n" + "ATGGCC" * 50 + "\n>S__b|c2\n" + "GGGCCC" * 20 + "\n")
    with open(os.path.join(out, "annot", sha, "genes.gff"), "w") as fh:
        fh.write("##gff-version  3\n")
        fh.write("S__b|c1\tProdigal_v2.6.3\tCDS\t1\t90\t1\t+\t0\tID=1_1\n")
        fh.write("S__b|c1\tProdigal_v2.6.3\tCDS\t100\t180\t1\t-\t0\tID=1_2\n")
        fh.write("S__b|c2\tProdigal_v2.6.3\tCDS\t3\t62\t1\t+\t0\tID=2_1\n")
    with open(os.path.join(out, "annot", sha, "genes.faa"), "w") as fh:
        fh.write(">S__b|c1_1 # 1 # 90\nMAAA*\n>S__b|c1_2 # 100 # 180\nMKKK*\n>S__b|c2_1 # 3 # 62\nMGGG\n")
    rast = {N.md5("MAAA"): "Function one", N.md5("MGGG"): "Function two / Function three"}
    g, info = N.build_genome({"sha256": sha, "mag": "S__b"}, out, rast,
                             "d__Archaea;p__Halobacteriota;c__;o__;f__;g__;s__")
    assert info == {"genome_id": "nmag_" + sha[:16], "n_features": 3, "n_with_function": 2}
    f1, f2, f3 = g["features"]
    assert f1["location"] == [["S__b|c1", 1, "+", 90]] and f1["functions"] == ["Function one"]
    assert f2["location"] == [["S__b|c1", 180, "-", 81]] and f2["functions"] == [] and f2["ontology_terms"] == {}
    assert f3["protein_translation"] == "MGGG" and f3["probability"] == 1.0
    assert g["domain"] == "Archaea" and g["scientific_name"] == "Halobacteriota"
    assert g["dna_size"] == 420 and g["num_contigs"] == 2 and len(g["cdss"]) == 3
    assert g["source"] == N.SOURCE and g["source_id"] == "S__b"
    assert not any("fig|" in str(a) for f in g["features"] for a in f["aliases"])
