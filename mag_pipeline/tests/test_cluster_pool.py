"""Tests for cluster_pool.py (decision 8): flags, outcomes, the pool and an end-to-end run on a tiny
fake run dir with CheckM2 and GUNC replaced by fakes that write their report files.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_cluster_pool.py
"""
import csv
import json
import os

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from mag_pipeline import cluster_pool as CP
from mag_pipeline import common as C
from mag_pipeline import qc as Q


def test_mag_reference_hits_and_same_refs():
    groups = {"g1": "S__bin.1", "g2": "S__bin.2"}
    assert CP.mag_reference_hits(["g9", "g2", "g1"], groups) == ["S__bin.1", "S__bin.2"]
    assert CP.mag_reference_hits([""], groups) == []
    mag_refs = {"S__bin.1": ["g1"], "S__bin.2": ["g2", "g3"]}
    assert CP.same_reference_mags(["g1"], mag_refs) == ["S__bin.1"]
    assert CP.same_reference_mags(["g2"], mag_refs) == []          # a subset is not the same set
    assert CP.same_reference_mags(["g3", "g2"], mag_refs) == ["S__bin.2"]
    assert CP.same_reference_mags([], mag_refs) == []


def test_outcome():
    assert CP.outcome(0, None) == "NOT_ASSESSABLE"
    assert CP.outcome(3, {"keep": True, "hq": True}) == "POOLED_HQ"
    assert CP.outcome(3, {"keep": True, "hq": False}) == "POOLED_MQ"
    assert CP.outcome(3, {"keep": False, "hq": False}) == "FAILED_QC"
    with pytest.raises(ValueError):
        CP.outcome(3, None)


def test_members_and_reads():
    fr = [("a", "contig", 10, 1), ("b", "contig", 5, 1), ("c", "contig", 7, None), ("r|1", "read_pair", 300, 1),
          ("r|2", "read_pair", 300, 2)]
    assert dict(CP.member_contigs(fr)) == {1: [("a", 10), ("b", 5)]}
    assert dict(CP.read_pair_counts(fr)) == {1: 1, 2: 1}


def test_pool_entries_keeps_only_keep_mags_and_passing_clusters():
    mags = {"S__bin.1": {"keep": True, "hq": True, "genomes": ["g1"]},
            "S__bin.2": {"keep": False, "hq": False, "genomes": []}}
    rows = [dict(outcome=o, genome_key=f"S__cluster.{i}", cluster=i, tier="species", flags=[], on_mag_reference=[],
                 same_references_as=[], checkm2_completeness=60.0, checkm2_contamination=1.0, checkm2_model="general",
                 gunc_pass=True, n_contigs=1, contig_bp=1, genome_path="x", genome_object_path="z",
                 built_refs=["g2", "g3"], evidence_fasta="y")
            for i, o in enumerate(CP.OUTCOMES)]
    pool = CP.pool_entries(mags, rows)
    assert set(pool) == {"S__bin.1", "S__cluster.0", "S__cluster.1"}
    assert pool["S__cluster.0"]["hq"] and not pool["S__cluster.1"]["hq"]
    assert pool["S__bin.1"]["source"] == "mag" and pool["S__cluster.0"]["source"] == "cluster_genome"


def _tsv(path, rows, cols):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


@pytest.fixture
def fake_run(tmp_path):
    rd = tmp_path / "run"
    seqs = {"S__unbinned|n1": "ACGT" * 50, "S__unbinned|n2": "GGCC" * 30, "S__unbinned|n3": "AT" * 40}
    os.makedirs(rd / "fragments")
    C.write_fasta(str(rd / "fragments" / "pool.fa"), list(seqs.items()))
    # n3 is only in the assembly, under its bare name
    os.makedirs(rd / "asm")
    C.write_fasta(str(rd / "asm" / "contigs.fa"), [("n3", seqs["S__unbinned|n3"])])
    seqs_pool = dict(seqs)
    del seqs_pool["S__unbinned|n3"]
    C.write_fasta(str(rd / "fragments" / "pool.fa"), list(seqs_pool.items()))
    C.write_json(str(rd / "run.json"), {"sample": "S", "inputs": {"assembly": str(rd / "asm" / "contigs.fa")}})
    C.write_json(str(rd / "recruit" / "plan.json"), {"groups": {"g1": "S__bin.1"}})
    _tsv(str(rd / "final" / "refine_summary.tsv"),
         [dict(mag="S__bin.1", status="CONVERGED", keep_final="1", hq_final="0", checkm2_completeness_final="70",
               checkm2_contamination_final="2", gunc_pass_final="1")],
         ["mag", "status", "keep_final", "hq_final", "checkm2_completeness_final", "checkm2_contamination_final",
          "gunc_pass_final"])
    C.write_json(str(rd / "final" / "manifest.json"),
                 {"_meta": {}, "S__bin.1": {"genomes": ["g1"], "genome_path": "/x/bin1.json",
                                            "genome_object_path": "/x/go/bin1.json"}})
    _tsv(str(rd / "clusters" / "clusters.tsv"),
         [dict(cluster="0", n_members="3", top_gids="g1", tier="species", genome_key="S__cluster.0000", status="built"),
          dict(cluster="1", n_members="2", top_gids="g7;g8", tier="genus", genome_key="S__cluster.0001", status="built"),
          dict(cluster="2", n_members="1", top_gids="g9", tier="genus", genome_key="S__cluster.0002", status="built"),
          dict(cluster="3", n_members="1", top_gids="g1", tier="species", genome_key="", status="too_small")],
         ["cluster", "n_members", "top_gids", "tier", "genome_key", "status"])
    C.write_json(str(rd / "clusters" / "synth" / "manifest.json"), {
        "_meta": {},
        "S__cluster.0000": {"status": "built", "built_refs": ["g1"], "genome_path": "/x/c0.json",
                            "genome_object_path": "/x/go/c0.json"},
        "S__cluster.0001": {"status": "built", "built_refs": ["g7", "g8"], "genome_path": "/x/c1.json",
                            "genome_object_path": "/x/go/c1.json"},
        "S__cluster.0002": {"status": "built", "built_refs": ["g9"], "genome_path": "/x/c2.json",
                            "genome_object_path": "/x/go/c2.json"}})
    t = pa.table({"fragment": ["S__unbinned|n1", "S__unbinned|n2", "S__unbinned|n3", "S__R|5", "S__R|6"],
                  "kind": ["contig", "contig", "contig", "read_pair", "read_pair"],
                  "length": [200, 120, 80, 300, 300],
                  "cluster": [0.0, 0.0, 1.0, 0.0, 2.0]})
    pq.write_table(t, str(rd / "clusters" / "fragment_clusters.parquet"))
    return rd


def test_run_end_to_end(fake_run, monkeypatch):
    calls = {}

    def fake_checkm2(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        calls["checkm2"] = names
        res = {"S__cluster.0000": ("55.0", "40.0", "Gradient Boost (General Model)", "3.0"),   # MQ
               "S__cluster.0001": ("20.0", "18.0", "Gradient Boost (General Model)", "0.5")}   # fails
        _tsv(os.path.join(out, "out", "quality_report.tsv"),
             [dict(Name=n, Completeness_General=res[n][0], Completeness_Specific=res[n][1],
                   Completeness_Model_Used=res[n][2], Contamination=res[n][3]) for n in names],
             ["Name", "Completeness_General", "Completeness_Specific", "Completeness_Model_Used", "Contamination"])

    def fake_gunc(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        _tsv(os.path.join(out, "GUNC.progenomes_2.1.maxCSS_level.tsv"),
             [{"genome": n, "pass.GUNC": "True", "clade_separation_score": "0.1", "contamination_portion": "0",
               "reference_representation_score": "0.9", "taxonomic_level": "kingdom"} for n in names],
             ["genome", "pass.GUNC", "clade_separation_score", "contamination_portion",
              "reference_representation_score", "taxonomic_level"])

    monkeypatch.setattr(Q, "run_checkm2", fake_checkm2)
    monkeypatch.setattr(Q, "run_gunc", fake_gunc)
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"stub": True})
    s = CP.run(str(fake_run), threads=1)
    assert calls["checkm2"] == ["S__cluster.0000", "S__cluster.0001"]      # cluster 2 is reads only
    b0 = C.read_fasta(str(fake_run / "pool" / "cluster_bins" / "S__cluster.0000.fa"))
    assert [n for n, _, _ in b0] == ["S__unbinned|n1", "S__unbinned|n2"]
    b1 = list(C.read_fasta(str(fake_run / "pool" / "cluster_bins" / "S__cluster.0001.fa")))
    assert b1[0][2] == "AT" * 40                                          # found in the assembly by bare name
    rows = {r["genome_key"]: r for r in C.read_tsv(str(fake_run / "pool" / "cluster_qc.tsv"))}
    assert rows["S__cluster.0000"]["outcome"] == "POOLED_MQ"
    assert rows["S__cluster.0000"]["on_mag_reference"] == "S__bin.1"
    assert rows["S__cluster.0000"]["same_references_as"] == "S__bin.1"
    assert rows["S__cluster.0001"]["outcome"] == "FAILED_QC"
    assert rows["S__cluster.0002"]["outcome"] == "NOT_ASSESSABLE"
    assert rows["S__cluster.0000"]["n_read_pairs"] == "1"
    man = C.read_json(str(fake_run / "pool" / "manifest.json"))
    assert set(k for k in man if k != "_meta") == {"S__bin.1", "S__cluster.0000"}
    c0 = man["S__cluster.0000"]
    assert c0["source"] == "cluster_genome" and "on_mag_reference:S__bin.1" in c0["flags"]
    assert "same_references_as:S__bin.1" in c0["flags"] and c0["genome_path"] == "/x/c0.json"
    # MAG and cluster entries describe their probabilistic genome the same way
    b1 = man["S__bin.1"]
    for e, gp, go in ((c0, "/x/c0.json", "/x/go/c0.json"), (b1, "/x/bin1.json", "/x/go/bin1.json")):
        assert (e["genome_path"], e["genome_object_path"], e["genomes"], e["n_references"]) == (gp, go, ["g1"], 1)
    assert s["pool_clusters"] == 1 and s["pool_clusters_on_mag_reference"] == 1
    assert s["outcomes"] == {"POOLED_HQ": 0, "POOLED_MQ": 1, "FAILED_QC": 1, "NOT_ASSESSABLE": 1}
    assert not os.path.exists(fake_run / "final" / "pool")                # nothing written outside pool/
    # the same clusters: QC reused; other clusters (a member moved): QC rerun, old bins gone
    calls.clear()
    CP.run(str(fake_run), threads=1)
    assert "checkm2" not in calls
    t = pq.read_table(str(fake_run / "clusters" / "fragment_clusters.parquet")).to_pydict()
    t["cluster"] = [0.0, 1.0, 1.0, 0.0, 2.0]                             # n2 moves to cluster 1
    pq.write_table(pa.table(t), str(fake_run / "clusters" / "fragment_clusters.parquet"))
    CP.run(str(fake_run), threads=1)
    assert calls["checkm2"] == ["S__cluster.0000", "S__cluster.0001"]
    b0 = [n for n, _, _ in C.read_fasta(str(fake_run / "pool" / "cluster_bins" / "S__cluster.0000.fa"))]
    assert b0 == ["S__unbinned|n1"]


def test_write_bins_refuses_length_mismatch(tmp_path):
    C.write_fasta(str(tmp_path / "p.fa"), [("S__unbinned|n1", "ACGT")])
    with pytest.raises(ValueError):
        CP.write_bins({"k": [("S__unbinned|n1", 5)]}, [str(tmp_path / "p.fa")], "S", str(tmp_path / "out"))
    with pytest.raises(FileNotFoundError):
        CP.write_bins({"k": [("S__unbinned|nX", 4)]}, [str(tmp_path / "p.fa")], "S", str(tmp_path / "out"))


def test_final_mags_resolve_the_verified_dna_version(fake_run, tmp_path, monkeypatch):
    """'use the sequence-containing versions from now' (2026-12-10): a MAG whose final/ object has an
    accepted DNA rebuild of that very object resolves to it; final/ itself is untouched."""
    from mag_pipeline import gene_seqs as G
    G._REBUILT.clear()
    root = tmp_path / "dna"
    (root / "S" / "genome_objects").mkdir(parents=True)
    gp, op = root / "S" / "S__bin.1.json", root / "S" / "genome_objects" / "S__bin.1.json"
    gp.write_text("{}")
    op.write_text("{}")
    entry = {"status": "accepted", "original": {"genome_path": "/x/bin1.json", "genome_object_path": "/x/go/bin1.json"},
             "genome_path": str(gp), "genome_object_path": str(op)}
    (root / "S" / "manifest.json").write_text(json.dumps({"_meta": {}, "S__bin.1": entry}))
    before = (fake_run / "final" / "manifest.json").read_text()
    assert CP._final_mags(str(fake_run))["S__bin.1"]["gene_dna"] == "none"   # suite default: no rebuilds root
    monkeypatch.setattr(C, "GENE_DNA_REBUILDS", str(root))
    m = CP._final_mags(str(fake_run))["S__bin.1"]
    assert (m["genome_path"], m["genome_object_path"], m["gene_dna"]) == (str(gp), str(op), "rebuilt")
    assert m["final_genome_object_path"] == "/x/go/bin1.json"
    assert (fake_run / "final" / "manifest.json").read_text() == before
    # a rebuild of another object (final/ changed since) does not resolve
    G._REBUILT.clear()
    entry["original"]["genome_object_path"] = "/x/go/older.json"
    (root / "S" / "manifest.json").write_text(json.dumps({"_meta": {}, "S__bin.1": entry}))
    assert CP._final_mags(str(fake_run))["S__bin.1"]["gene_dna"] == "none"
    # a final/ genome built with DNA is 'built' and keeps its own paths
    man = json.loads(before)
    man["S__bin.1"]["gene_dna"] = {"coverage": {"features": 3, "dna": 3, "protein": 3}}
    (fake_run / "final" / "manifest.json").write_text(json.dumps(man))
    m = CP._final_mags(str(fake_run))["S__bin.1"]
    assert (m["genome_path"], m["gene_dna"]) == ("/x/bin1.json", "built")
