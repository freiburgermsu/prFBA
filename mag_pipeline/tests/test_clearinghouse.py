"""Tests for clearinghouse.py: step 7's call rule, unions, length strata, the export of step 8's no-hit
contigs and pairs (fake run dir), the skani script and the summary; landing 2 (2026-12-16): export version 2 (the
A1 route column, the every-no-hit sha, hit tables kept as a subset), import-hits, the two sylph read profiles
(GTDB-only and joint), the reference tables (self_derived, r232 twins) and the contig and read taxonomy.

Run (from prFBA/): ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_clearinghouse.py
"""
import argparse
import gzip
import hashlib
import importlib.util
import os
import shutil
import subprocess

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from mag_pipeline import clearinghouse as CH
from mag_pipeline import common as C

SKANI_HEAD = "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
GTDB_SK = "/srv/x/release232/skani/gtdb_genomes_reps_r232/database/GCA/000/000/{n:03d}/GCA_000000{n:03d}.1_genomic.fna.gz"
NOVEL_SK = "/scratch/kbdl/jobs/ad1c/inputs/{g}.fasta"
POP = "/scratch/afreiburger/novel_reps_sylph/run/fasta"
PROFILE_HEAD = ("Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tTrue_cov\t"
                "ANI_5-95_percentile\tEff_lambda\tLambda_5-95_percentile\tMedian_cov\tMean_cov_geq1\tContainment_ind\t"
                "Naive_ANI\tkmers_reassigned\tContig_name\n")
LIN = "d__Bacteria;p__P1;c__C1;o__O1;f__F{f};g__G{g};s__G{g} {s}"


def _gt(n):
    return f"gtdb_genomes_reps_r232/database/GCA/000/000/{n:03d}/GCA_000000{n:03d}.1_genomic.fna.gz"


def _prow(path, seq_ab, ani, contig="k141_1 some header text"):
    return f"s.sylsp\t{path}\t1.0\t{seq_ab}\t{ani}\t1\tNA-NA\tHIGH\tNA-NA\t1\t1\t10/100\t{ani}\t0\t{contig}\n"


def _gz(path, header, rows):
    with gzip.open(path, "wt") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return str(path)


@pytest.fixture(autouse=True)
def toy_refs(tmp_path, monkeypatch):
    """Toy reference tables and r232 taxonomy (never the real ones): GTDB reps GCA_000000001.1 (F1/G1 alpha),
    GCA_000000002.1 (F2/G2 beta, self-derived), GCA_000000003.1 (F3/G3 gamma); novel reps spire_mag_1 (SPIRE,
    self-derived, beyond r232), spire_mag_2 (SPIRE, r232 twin of G2 beta through a non-rep genome), MGYG1 (MGnify,
    unchecked, unresolved), SAMN9 (ATB), 12.3 (BV-BRC, r232 twin of G3 gamma)."""
    d = tmp_path / "refs"
    os.makedirs(d)
    ref = _gz(d / "self.tsv.gz", ("genome_id", "db", "source", "self_derived", "salterns_sample", "how"), [
        ("GCA_000000001.1", "gtdb_r232", "GTDB", "unchecked", "", "x"),
        ("GCA_000000002.1", "gtdb_r232", "GTDB", "1", "R2_A_D1", "x"),
        ("GCA_000000003.1", "gtdb_r232", "GTDB", "0", "", "x"),
        ("spire_mag_1", "novel_reps", "SPIRE", "1", "R2_A_D1", "x"),
        ("spire_mag_2", "novel_reps", "SPIRE", "0", "", "x"),
        ("MGYG1", "novel_reps", "MGnify", "unchecked", "", "x"),
        ("SAMN9", "novel_reps", "ATB", "0", "", "x"),
        ("12.3", "novel_reps", "BV-BRC", "unchecked", "", "x")])
    cols = ("genome_id", "r232_twin_status", "r232_twin_genome", "r232_twin_species", "r232_twin_species_rep",
            "twin_ani", "census_gtdb_genome", "accession_match", "unresolved_reason", "criterion")
    twin = _gz(d / "twins.tsv.gz", cols, [
        ("spire_mag_1", "beyond_r232", "", "", "", "", "", "", "", "c"),
        ("spire_mag_2", "r232_twin", "GCA_000000099.1", "s__G2 beta", "GCA_000000002.1", "97.5", "GCA_000000099.1",
         "exact", "", "c"),
        ("MGYG1", "unresolved", "", "", "", "96.1", "GCA_000000777.1", "", "census genome not in GTDB r232", "c"),
        ("SAMN9", "beyond_r232", "", "", "", "", "", "", "", "c"),
        ("12.3", "r232_twin", "GCA_000000003.1", "s__G3 gamma", "GCA_000000003.1", "99.0", "GCF_000000003.1",
         "gca_gcf_pair", "", "c")])
    tax = d / "gtdb_taxonomy.tsv"
    tax.write_text("".join(f"GB_GCA_000000{n:03d}.1\t{LIN.format(f=n, g=n, s=s)}\n"
                           for n, s in ((1, "alpha"), (2, "beta"), (3, "gamma"))))
    monkeypatch.setattr(CH, "REF_TABLE", ref)
    monkeypatch.setattr(CH, "TWIN_TABLE", twin)
    monkeypatch.setattr(CH, "GTDB_R232_TAXONOMY", str(tax))
    return d


# ------------------------------------------------------------------------------------- call rule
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


def test_best_refs_is_the_reference_that_sets_the_tier():
    rows = [("q1", 97.0, 60.0, "r2"), ("q1", 99.0, 20.0, "r9"), ("q1", 97.0, 70.0, "r1"), ("q2", 90.0, 10.0, "r3")]
    b = CH.best_refs(rows)
    assert b == {"q1": (97.0, "r1")}                   # r9 does not cover; the ANI tie goes to the smaller id
    assert CH.best_refs(list(reversed(rows))) == b
    assert CH.best_hits(r[:3] for r in rows)["q1"][0] == b["q1"][0]


def test_strata():
    assert CH.stratum(1500) == "1-2 kb" and CH.stratum(2000) == "2-3 kb" and CH.stratum(25000) == ">= 20 kb"
    assert CH.stratum(999) == "< 1 kb"


def test_read_skani(tmp_path):
    p = tmp_path / "h.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(SKANI_HEAD)
        fh.write(f"{GTDB_SK.format(n=5)}\tq.fa\t96.5\t1.2\t55.0\tref one\tS__unbinned|n1 extra\n")
        fh.write(f"{NOVEL_SK.format(g='spire_mag_01844038')}\tq.fa\t91.0\t1.2\t65.0\tk141_3\tS__unbinned|n2\n")
    assert list(CH.read_skani(str(p))) == [("S__unbinned|n1", 96.5, 55.0), ("S__unbinned|n2", 91.0, 65.0)]
    assert list(CH.read_skani(str(p), with_ref=True)) == [("S__unbinned|n1", 96.5, 55.0, "GCA_000000005.1"),
                                                          ("S__unbinned|n2", 91.0, 65.0, "spire_mag_01844038")]


def test_genome_ids_of_the_four_reference_path_forms():
    """skani Ref_file (GTDB absolute, novel /inputs/<gid>.fasta) and sylph Genome_file (GTDB relative, novel
    /fasta/<archive>/<gid>.fa.gz, the four archive families); anything else in a profile is refused."""
    assert CH.skani_ref_id(GTDB_SK.format(n=7)) == "GCA_000000007.1"
    assert CH.skani_ref_id(NOVEL_SK.format(g="1094492.3")) == "1094492.3"
    assert CH.sylph_genome(_gt(565)) == ("gtdb_r232", "GCA_000000565.1")
    assert CH.sylph_genome("gtdb_genomes_reps_r232/database/GCF/000/016/525/GCF_000016525.1_genomic.fna.gz") == \
        ("gtdb_r232", "GCF_000016525.1")
    for arch, g in (("spire_novel_001342", "spire_mag_00520707"), ("mgnify_novel_src_3", "MGYG000001"),
                    ("novel_all_atbbvbrc_src_1", "SAMN01"), ("novel_all_atbbvbrc_src_1", "1520.366"),
                    ("rep_mgnify_extra", "MGYG000002")):
        assert CH.sylph_genome(f"{POP}/{arch}/{g}.fa.gz") == ("novel_reps", g)
    for bad in (f"{POP}/other_archive/x.fa.gz", "/srv/x/gtdb_genomes_reps_r232/database/GCA/1/2/3/GCA_1.1_genomic.fna.gz",
                "genomes/GCA_000000001.1.fna.gz"):
        with pytest.raises(ValueError):
            CH.sylph_genome(bad)


# ------------------------------------------------------------------------------------------ export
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


def _with_routes(rd):
    """rd's clusters/ table with the no-hit route column, as a shadow written with the no-hit rules has it (every
    no_hit row residual, nothing credited): an export version 2 of the same queries."""
    p = str(rd / "clusters" / "fragment_clusters.parquet")
    t = pq.read_table(p)
    t = t.drop([c for c in t.column_names if c == "nohit_route"])
    routes = ["residual" if st == "no_hit" else None for st in t.column("status").to_pylist()]
    pq.write_table(t.append_column("nohit_route", pa.array(routes, pa.string())), p)


@pytest.fixture
def route_run(fake_run):
    """fake_run whose clusters/ table has the route column (_with_routes): its export is version 2."""
    _with_routes(fake_run)
    return fake_run


def _hits(path, rows):
    """A skani table: rows (query, ani, af_query, ref path)."""
    with gzip.open(path, "wt") as fh:
        fh.write(SKANI_HEAD)
        for q, a, f, ref in rows:
            fh.write(f"{ref}\tqueries.fa\t{a}\t1.0\t{f}\tctg\t{q}\n")


def test_export_and_summary(route_run):
    fake_run = route_run
    info = CH.export(str(fake_run))
    assert info["contigs"]["n"] == 2 and info["read_pairs"]["n"] == 1 and info["read_pairs"]["of_subsample"] == 2
    assert info["export_version"] == 2 and info["rule"]["route_column"] is True       # nothing credited: every no-hit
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
    assert s["reads"]["version"] == 2 and s["reads"]["joint"]["pending"] == "no joint sylph profile yet"
    _hits(fake_run / "clearinghouse" / "contigs" / "hits_gtdb_r232.tsv.gz", [("S__unbinned|a", 96, 60, GTDB_SK.format(n=1))])
    _hits(fake_run / "clearinghouse" / "contigs" / "hits_novel_reps.tsv.gz",
          [("S__unbinned|c", 88, 70, NOVEL_SK.format(g="spire_mag_1"))])
    s = CH.summarize(str(fake_run))
    sets = s["contigs"]["sets"]
    assert sets["gtdb_r232"]["calls"] == {"species": 1, "no_hit": 1}
    assert sets["clearinghouse"]["calls"] == {"species": 1, "genus": 1}
    rows = C.read_tsv(str(fake_run / "clearinghouse" / "contig_calls.tsv"))
    assert {r["contig"]: r["clearinghouse"] for r in rows} == {"S__unbinned|a": "species", "S__unbinned|c": "genus"}
    assert {r["contig"]: r["taxonomy_status"] for r in rows} == {"S__unbinned|a": "gtdb_r232",
                                                                 "S__unbinned|c": "novel_rep:lineage_unavailable"}
    assert s["contigs"]["taxonomy"]["status"] == {"gtdb_r232": 1, "novel_rep:lineage_unavailable": 1}


def test_a_clusters_table_without_the_route_column_is_a_version_1_export(fake_run, monkeypatch, tmp_path):
    """Step 8's clusters/ table, or taxfold's version-1 shadows (run_sample.sh calls `clearinghouse local` on them):
    export_version 1, every no-hit fragment exported; its reads get the GTDB-only profile alone (no novel database or
    reference table needed) and its summary none of version 2's blocks, as before landing 2."""
    info = CH.export(str(fake_run))
    assert info["export_version"] == 1 and info["rule"]["route_column"] is False
    assert info["contigs"]["n"] == 2 and info["read_pairs"]["n"] == 1
    assert CH.profiles_of(1) == {"gtdb_r232": ("gtdb_r232",)} and CH.profiles_of(2) == CH.PROFILES
    gt = tmp_path / "gt.syl2db"
    gt.write_text("x")
    monkeypatch.setattr(CH, "REF_TABLE", str(tmp_path / "missing_ref.tsv.gz"))
    monkeypatch.setattr(CH, "TWIN_TABLE", str(tmp_path / "missing_twin.tsv.gz"))
    assert CH.reads_inputs_missing(1, str(gt), str(tmp_path / "no_novel.syldb")) == []
    assert CH.reads_inputs_missing(2, str(gt), str(tmp_path / "no_novel.syldb")) == [
        str(tmp_path / "no_novel.syldb"), CH.REF_TABLE, CH.TWIN_TABLE]
    made = []
    monkeypatch.setattr(C, "run", lambda cmd, **kw: os.makedirs(cmd[cmd.index("-d") + 1], exist_ok=True) or open(
        os.path.join(cmd[cmd.index("-d") + 1], "s.sylsp"), "w").close())
    monkeypatch.setattr(CH, "_profile", lambda rdir, name, dbs, *a: made.append((name, dict(dbs))))
    got = CH.reads(str(fake_run), str(gt), threads=1, novel_db=str(tmp_path / "no_novel.syldb"))
    assert made == [("gtdb_r232", {"gtdb_r232": str(gt)})] and list(got) == ["gtdb_r232"]
    _hits(fake_run / "clearinghouse" / "contigs" / "hits_gtdb_r232.tsv.gz", [("S__unbinned|a", 96, 60, GTDB_SK.format(n=1))])
    s = CH.summarize(str(fake_run))
    assert "version" not in s["reads"] and "joint" not in s["reads"] and "taxonomy" not in s["contigs"]
    head = open(fake_run / "clearinghouse" / "contig_calls.tsv").readline().rstrip("\n").split("\t")
    assert head == ["contig", "length", "gtdb_r232"]
    assert not (fake_run / "clearinghouse" / "reads" / "read_taxonomy.tsv").exists()


def test_export_refuses_length_mismatch(fake_run):
    C.write_fasta(str(fake_run / "clusters" / "work" / "queries_contigs.fa"), [("c0", "ACG"), ("c1", "GGGCCC"),
                                                                               ("c2", "AT")])
    with pytest.raises(ValueError):
        CH.export(str(fake_run))


ROUTE = "nohit_route"


@pytest.fixture
def v2_run(tmp_path):
    """Four contigs (a, b, c, d) and three read pairs (7, 11, 13) in step 8's pool; the greedy format v2 table:
    a no_hit a1_credited, b clustered, c no_hit residual_from_greedy, d no_hit residual; pair 7 clustered, 11 no_hit
    a1_credited, 13 no_hit residual_mag_below_bar."""
    rd = tmp_path / "run"
    work = rd / "clusters" / "work"
    os.makedirs(work)
    os.makedirs(rd / "greedy")
    np.savez(work / "pool.npz", contig_names=np.array([f"S__unbinned|{x}" for x in "abcd"]),
             contig_len=np.array([4, 6, 2, 3]), read_ordinal=np.array([7, 11, 13]), read_len=np.array([8, 8, 8]))
    C.write_fasta(str(work / "queries_contigs.fa"), [("c0", "ACGT"), ("c1", "GGGCCC"), ("c2", "AT"), ("c3", "CCA")])
    with gzip.open(work / "queries_reads.fa.gz", "wt") as fh:
        fh.write(">r0/1\nAAAA\n>r0/2\nCCCC\n>r1/1\nGGGG\n>r1/2\nTTTT\n>r2/1\nACAC\n>r2/2\nGTGT\n")
    t = pa.table({"fragment": [f"S__unbinned|{x}" for x in "abcd"] + ["S__reads|7", "S__reads|11", "S__reads|13"],
                  "kind": ["contig"] * 4 + ["read_pair"] * 3, "length": [4, 6, 2, 3, 8, 8, 8],
                  "status": ["no_hit", "clustered", "no_hit", "no_hit", "clustered", "no_hit", "no_hit"],
                  ROUTE: pa.array(["a1_credited", None, "residual_from_greedy", "residual_mag_failed_qc", None,
                                   "a1_credited", "residual_mag_below_bar"], pa.string())})
    pq.write_table(t, str(rd / "greedy" / "fragment_clusters.parquet"))
    from mag_pipeline import greedy as G                 # the greedy stage's current versions (format 3, build 2)
    C.write_json(str(rd / "greedy" / "summary.json"), {"stage": "greedy:format", "version": G.VERSIONS["format"]})
    C.write_json(str(rd / "greedy" / "build" / "build.json"), {"stage": "greedy:build", "version": G.VERSIONS["build"]})
    C.write_json(str(rd / "run.json"), {"sample": "S"})
    return rd


ALL_NOHIT = [("S__unbinned|a", "ACGT"), ("S__unbinned|c", "AT"), ("S__unbinned|d", "CCA")]


def test_route_column_skips_the_a1_credited_contigs_and_pairs(v2_run):
    """Only a1_credited is skipped: d (residual_mag_failed_qc, A1's QC gate) and pair 13 (below the bar) stay queries."""
    from mag_pipeline import greedy as G
    info = CH.export(str(v2_run), "greedy")
    od = v2_run / "clearinghouse" / "contigs"
    assert [n for n, _, _ in C.read_fasta(str(od / "queries.fa"))] == ["S__unbinned|c", "S__unbinned|d"]
    assert gzip.open(v2_run / "clearinghouse" / "reads" / "nohit_1.fa.gz", "rt").read() == ">S__reads|13/1\nACAC\n"
    assert info["contigs"]["a1_credited_skipped"] == {"n": 1, "bp": 4}
    assert info["read_pairs"]["a1_credited_skipped"] == {"n": 1, "bp": 8}
    assert info["contigs"]["n"] == 2 and info["contigs"]["all_nohit"] == {"n": 3, "bp": 9}
    assert info["read_pairs"]["n"] == 1
    assert info["rule"] == {"route_column": True, "skip_routes": ["a1_credited"],
                            "clusters_format_version": G.VERSIONS["format"]}
    assert info["export_version"] == CH.EXPORT_VERSION == 2
    # the version-1 rule's sha over every no-hit contig, and the file form of that FASTA (sha256sum of write_fasta's)
    assert info["contigs_sha256_all_nohit"] == hashlib.sha256(
        "".join(f">{n}\n{s}\n" for n, s in ALL_NOHIT).encode()).hexdigest()
    assert info["contigs_sha256"] == CH.contigs_sha256([("S__unbinned|d", "CCA"), ("S__unbinned|c", "AT")])
    C.write_fasta(str(v2_run / "all.fa"), ALL_NOHIT)
    assert info["contigs_fasta_sha256_all_nohit"] == C.sha256_file(str(v2_run / "all.fa"))
    long = [("x", "A" * 200), ("y", "")]
    C.write_fasta(str(v2_run / "long.fa"), long)
    assert CH.fasta_sha256(long) == C.sha256_file(str(v2_run / "long.fa"))       # 80-column lines
    assert C.read_json(str(v2_run / "clearinghouse" / "export.json")) == info


@pytest.mark.parametrize("case,sub", [("format1", "format"), ("no_summary", "format"), ("no_column", "format"),
                                      ("format1_build1", "build")])
def test_a_greedy_table_at_format_1_or_without_the_column_is_refused(v2_run, case, sub):
    """The refusal names the greedy sub-stage to redo: format, or build when build.json is older too (29 of the 39
    salterns runs are at build version 1, where greedy refuses --redo format)."""
    if case.startswith("format1"):
        C.write_json(str(v2_run / "greedy" / "summary.json"), {"version": 1})
    elif case == "no_summary":
        os.remove(v2_run / "greedy" / "summary.json")
    else:
        t = pq.read_table(str(v2_run / "greedy" / "fragment_clusters.parquet")).drop([ROUTE])
        pq.write_table(t, str(v2_run / "greedy" / "fragment_clusters.parquet"))
    if case.endswith("build1"):
        C.write_json(str(v2_run / "greedy" / "build" / "build.json"), {"version": 1})
    with pytest.raises(ValueError, match=f"--redo {sub}` first .*'greedy=--redo {sub}'"):
        CH.export(str(v2_run), "greedy")
    assert not os.path.lexists(v2_run / "clearinghouse")


def test_a_clusters_table_keeps_version_1_unless_it_has_the_column(v2_run):
    """clusters/ (step 8's table, or a shadow): without the column every no-hit fragment is a query; a shadow written
    with the no-hit rules has the column, and its credited rows are skipped the same way."""
    t = pq.read_table(str(v2_run / "greedy" / "fragment_clusters.parquet"))
    pq.write_table(t.drop([ROUTE]), str(v2_run / "clusters" / "fragment_clusters.parquet"))
    info = CH.export(str(v2_run))
    assert info["contigs"]["n"] == 3 and info["read_pairs"]["n"] == 2
    assert info["contigs_sha256"] == info["contigs_sha256_all_nohit"]
    assert info["contigs"]["a1_credited_skipped"] == {"n": 0, "bp": 0}
    assert info["rule"] == {"route_column": False, "skip_routes": [], "clusters_format_version": None}
    pq.write_table(t, str(v2_run / "clusters" / "fragment_clusters.parquet"))
    info = CH.export(str(v2_run))
    assert info["contigs"]["n"] == 2 and info["read_pairs"]["n"] == 1 and info["rule"]["route_column"] is True


def _plant_tables(od, queries=("S__unbinned|c",)):
    _hits(od / "hits_gtdb_r232.tsv.gz", [(q, 96, 60, GTDB_SK.format(n=1)) for q in queries])
    _hits(od / "hits_novel_reps.tsv.gz", [(q, 88, 70, NOVEL_SK.format(g="spire_mag_1")) for q in queries])
    (od / "skani_gtdb_r232.log").write_text("log")
    (od / "poplar_run.log").write_text("done gtdb_r232 rc=0\ndone novel_reps rc=0\n")


def test_reexport_keeps_hits_only_for_the_same_queries(route_run):
    """Hit tables and the reads profiles belong to the queries they were made from: an export with the same
    queries keeps them (legacy: no hits_searched.json, the earlier export.json's sha), and keeps contig_calls.tsv
    with them; one with other queries (the clusters changed) deletes them, contig_calls.tsv too; so does another
    export version (a table that lost its route column)."""
    fake_run = route_run
    CH.export(str(fake_run))
    od = fake_run / "clearinghouse" / "contigs"
    rd = fake_run / "clearinghouse" / "reads"
    (od / "hits_gtdb_r232.tsv.gz").write_bytes(b"x")
    for f in ("profile_gtdb_r232.tsv", "profile_gtdb_r232.json", "profile_joint.tsv", "profile_joint.json",
              "read_taxonomy.tsv", "query_joint.tsv", "query_joint.json", "ties.tsv"):
        (rd / f).write_text("x")
    (fake_run / "clearinghouse" / "contig_calls.tsv").write_text("x")
    info = CH.export(str(fake_run))
    assert (od / "hits_gtdb_r232.tsv.gz").exists() and (rd / "profile_gtdb_r232.tsv").exists()
    assert info["hits"]["kept"] and C.read_json(str(od / "hits_searched.json"))["queries_sha256"] == info["contigs_sha256"]
    assert (fake_run / "clearinghouse" / "contig_calls.tsv").read_text() == "x"   # same queries, tables, version
    t0 = pq.read_table(str(fake_run / "clusters" / "fragment_clusters.parquet"))
    pq.write_table(t0.drop(["nohit_route"]), str(fake_run / "clusters" / "fragment_clusters.parquet"))
    info = CH.export(str(fake_run))                                             # version 1 now: same queries
    assert info["export_version"] == 1 and info["hits"]["kept"]
    assert not (fake_run / "clearinghouse" / "contig_calls.tsv").exists()       # its columns are version 2's
    pq.write_table(t0, str(fake_run / "clusters" / "fragment_clusters.parquet"))
    (fake_run / "clearinghouse" / "contig_calls.tsv").write_text("x")
    t = pq.read_table(str(fake_run / "clusters" / "fragment_clusters.parquet")).to_pydict()
    t["status"] = ["no_hit", "no_hit", "no_hit", "clustered", "no_hit"]       # contig b now has no hit
    t["nohit_route"] = ["residual", "residual", "residual", None, "residual"]
    pq.write_table(pa.table(t), str(fake_run / "clusters" / "fragment_clusters.parquet"))
    info = CH.export(str(fake_run))
    assert not (fake_run / "clearinghouse" / "contig_calls.tsv").exists()
    assert not (od / "hits_gtdb_r232.tsv.gz").exists() and not (od / "hits_searched.json").exists()
    assert not info["hits"]["kept"]
    assert (rd / "profile_gtdb_r232.tsv").exists()                              # the no-hit pairs did not change
    t["status"] = ["no_hit", "no_hit", "no_hit", "no_hit", "no_hit"]            # read pair 7 too
    t["nohit_route"] = ["residual"] * 5
    pq.write_table(pa.table(t), str(fake_run / "clusters" / "fragment_clusters.parquet"))
    CH.export(str(fake_run))
    assert not [f for f in os.listdir(rd) if f.startswith(("profile_", "query_")) or f in ("read_taxonomy.tsv",
                                                                                            "ties.tsv")]


def test_a_subset_reexport_keeps_the_tables_whole(v2_run):
    """Tables searched with every no-hit contig (the version-1 queries) stay whole when A1 drops queries, and again
    when the bar moves (the every-no-hit set is the same); hits_searched.json records the set they were searched
    with. A changed no-hit set deletes them."""
    t = pq.read_table(str(v2_run / "greedy" / "fragment_clusters.parquet"))
    pq.write_table(t.drop([ROUTE]), str(v2_run / "clusters" / "fragment_clusters.parquet"))
    v1 = CH.export(str(v2_run))                                                 # the version-1 queries: a, c, d
    od = v2_run / "clearinghouse" / "contigs"
    _plant_tables(od, ("S__unbinned|a", "S__unbinned|c", "S__unbinned|d"))
    v2 = CH.export(str(v2_run), "greedy")                                       # a is credited: c, d
    assert v2["contigs_sha256"] != v1["contigs_sha256"] == v2["contigs_sha256_all_nohit"]
    hs = C.read_json(str(od / "hits_searched.json"))
    assert hs["queries_sha256"] == v1["contigs_sha256"] and hs["n"] == 3 and set(hs["files"]) == {
        "hits_gtdb_r232.tsv.gz", "hits_novel_reps.tsv.gz"}
    assert v2["hits"] == dict(v2["hits"], kept=True, searched_sha256=v1["contigs_sha256"])
    assert all((od / f).exists() for f in ("hits_gtdb_r232.tsv.gz", "hits_novel_reps.tsv.gz", "skani_gtdb_r232.log",
                                           "poplar_run.log"))
    s = CH.summarize(str(v2_run))                                              # only queries.fa's names are scored
    assert s["contigs"]["sets"]["gtdb_r232"]["calls"] == {"species": 2}
    assert {r["contig"] for r in C.read_tsv(str(v2_run / "clearinghouse" / "contig_calls.tsv"))} == {
        "S__unbinned|c", "S__unbinned|d"}
    tt = t.to_pydict()                                                         # the bar moves: c credited too
    tt[ROUTE][2] = "a1_credited"
    pq.write_table(pa.table(tt, schema=t.schema), str(v2_run / "greedy" / "fragment_clusters.parquet"))
    v3 = CH.export(str(v2_run), "greedy")
    assert v3["contigs"]["n"] == 1 and v3["hits"]["kept"] and (od / "hits_novel_reps.tsv.gz").exists()
    tt["status"][1] = "no_hit"                                                 # another no-hit set: deleted
    pq.write_table(pa.table(tt, schema=t.schema), str(v2_run / "greedy" / "fragment_clusters.parquet"))
    v4 = CH.export(str(v2_run), "greedy")
    assert not v4["hits"]["kept"]
    assert not [f for f in os.listdir(od) if f.startswith(("hits_", "skani_")) or f == "poplar_run.log"]


# ------------------------------------------------------------------------------------- import-hits
def _src_shadow(tmp, recs, sample="S", log="done gtdb_r232 rc=0\ndone novel_reps rc=0\nall done\n"):
    """A shadow's clearinghouse/: export.json (version 1: the sha of recs) one level above contigs/ with queries.fa,
    both tables (one hit per query) and poplar_run.log."""
    ch = tmp / "shadow" / "clearinghouse"
    od = ch / "contigs"
    os.makedirs(od)
    C.write_fasta(str(od / "queries.fa"), recs)
    C.write_json(str(ch / "export.json"), {"sample": sample, "contigs_sha256": CH.contigs_sha256(recs),
                                           "contigs": {"n": len(recs)}})
    _plant_tables(od, [n for n, _ in recs])
    (od / "poplar_run.log").write_text(log)
    (od / "skani_novel_reps.log").write_text("log")
    return od


def _src_saved(tmp, recs, sample="S"):
    """hits_saved/<S>: export.json, queries.fa.sha256 (sha256sum of the query FASTA), tables, poplar_run.log, DONE."""
    od = tmp / "hits_saved" / sample
    os.makedirs(od)
    C.write_json(str(od / "export.json"), {"sample": sample, "contigs_sha256": CH.contigs_sha256(recs),
                                           "contigs": {"n": len(recs)}, "clusters_subdir": "greedy"})
    C.write_fasta(str(tmp / "q.fa"), recs)
    (od / "queries.fa.sha256").write_text(f"{C.sha256_file(str(tmp / 'q.fa'))}  /x/clearinghouse/contigs/queries.fa\n")
    _plant_tables(od, [n for n, _ in recs])
    (od / "DONE").write_text("2026-12-16 13:18:33 CST\n")
    return od


def test_import_hits_accepts_the_shadow_and_saved_layouts(v2_run, tmp_path):
    CH.export(str(v2_run), "greedy")
    od = v2_run / "clearinghouse" / "contigs"
    src = _src_shadow(tmp_path, ALL_NOHIT)
    before = C.read_json(str(v2_run / "clearinghouse" / "export.json"))
    assert before["hits"]["kept"] is False and before["hits"]["searched_sha256"] is None
    hs = CH.import_hits(str(v2_run), str(src))
    assert hs["queries_sha256"] == C.read_json(str(v2_run / "clearinghouse" / "export.json"))["contigs_sha256_all_nohit"]
    assert hs["n"] == 3 and hs["source"] == str(src) and hs["imported"]
    # export.json's hits block follows the import; nothing else in it changes
    after = C.read_json(str(v2_run / "clearinghouse" / "export.json"))
    assert after["hits"] == dict(before["hits"], kept=True, searched_sha256=hs["queries_sha256"],
                                 source=f"import-hits {src}", imported=hs["imported"])
    assert {k: v for k, v in after.items() if k != "hits"} == {k: v for k, v in before.items() if k != "hits"}
    for f in ("hits_gtdb_r232.tsv.gz", "hits_novel_reps.tsv.gz", "skani_gtdb_r232.log", "skani_novel_reps.log",
              "poplar_run.log"):
        assert (od / f).read_bytes() == (src / f).read_bytes()
    assert hs["files"]["hits_gtdb_r232.tsv.gz"] == C.sha256_file(str(src / "hits_gtdb_r232.tsv.gz"))
    assert not (od / "queries.fa").read_text().count("S__unbinned|a")        # the queries are not replaced
    assert CH.hits_in_place(str(v2_run))
    assert CH.summarize(str(v2_run))["contigs"]["sets"]["gtdb_r232"]["calls"] == {"species": 2}
    # a re-export keeps the imported tables and their provenance
    again = CH.export(str(v2_run), "greedy")
    assert again["hits"]["kept"] and again["hits"]["source"] == f"import-hits {src}" \
        and again["hits"]["imported"] == hs["imported"] and again["hits"]["searched_sha256"] == hs["queries_sha256"]
    # the saved layout, of this export's own queries (a v2 export searched again)
    for f in os.listdir(od):
        if f.startswith(("hits_", "skani_")) or f == "poplar_run.log":
            os.remove(od / f)
    saved = _src_saved(tmp_path, [("S__unbinned|c", "AT"), ("S__unbinned|d", "CCA")])
    hs = CH.import_hits(str(v2_run), str(saved))
    assert hs["queries_sha256"] == C.read_json(str(v2_run / "clearinghouse" / "export.json"))["contigs_sha256"]
    assert hs["n"] == 2 and not (od / "DONE").exists() and not (od / "queries.fa.sha256").exists()
    # the saved layout of every no-hit contig: queries.fa.sha256 against the FASTA export.json's file-form sha
    saved2 = _src_saved(tmp_path / "b", ALL_NOHIT)
    assert CH.import_hits(str(v2_run), str(saved2))["n"] == 3


def _refusal(v2_run, tmp_path, case):
    recs = list(ALL_NOHIT)
    if case == "sha_mismatch":
        src = _src_shadow(tmp_path, recs[:1] + [("S__unbinned|x", "TT")])
    elif case == "tampered_queries":
        src = _src_shadow(tmp_path, recs)
        C.write_fasta(str(src / "queries.fa"), recs[:2] + [("S__unbinned|d", "CCT")])
    elif case == "wrong_queries_sha":
        src = _src_saved(tmp_path, recs)
        (src / "queries.fa.sha256").write_text("0" * 64 + "  queries.fa\n")
    elif case == "missing_table":
        src = _src_saved(tmp_path, recs)
        os.remove(src / "hits_novel_reps.tsv.gz")
    elif case == "foreign_query":
        src = _src_saved(tmp_path, recs)
        _hits(src / "hits_novel_reps.tsv.gz", [("S__unbinned|zz", 99, 90, NOVEL_SK.format(g="spire_mag_1"))])
    elif case == "log_without_rc0":
        src = _src_shadow(tmp_path, recs, log="done gtdb_r232 rc=0\ndone novel_reps rc=137\n")
    elif case == "truncated_table_without_rc0":       # a table cut short passes the name test; the log tells
        src = _src_saved(tmp_path, recs)
        _hits(src / "hits_gtdb_r232.tsv.gz", [("S__unbinned|a", 96, 60, GTDB_SK.format(n=1))])
        (src / "poplar_run.log").write_text("start gtdb_r232\n")
    elif case == "no_log":
        src = _src_saved(tmp_path, recs)
        os.remove(src / "poplar_run.log")
    elif case == "pilot_path":
        src = _src_shadow(tmp_path / "R2A_B_H2O.v2", recs)
    elif case == "pilot_link":
        real = _src_shadow(tmp_path / "R2A_B_H2O.v2", recs)
        os.symlink(real, tmp_path / "innocent")
        src = tmp_path / "innocent"
    elif case == "other_sample":
        src = _src_saved(tmp_path, recs, sample="T")
    elif case == "no_queries_evidence":
        src = _src_saved(tmp_path, recs)
        os.remove(src / "queries.fa.sha256")
    elif case == "count_mismatch":
        src = _src_saved(tmp_path, recs)
        ex = C.read_json(str(src / "export.json"))
        ex["contigs"]["n"] = 4
        C.write_json(str(src / "export.json"), ex)
    elif case == "no_export":
        src = _src_saved(tmp_path, recs)
        os.remove(src / "export.json")
    return src


REFUSALS = ["sha_mismatch", "tampered_queries", "wrong_queries_sha", "missing_table", "foreign_query",
            "log_without_rc0", "truncated_table_without_rc0", "no_log", "pilot_path", "pilot_link", "other_sample",
            "no_queries_evidence", "count_mismatch", "no_export"]


@pytest.mark.parametrize("case", REFUSALS)
def test_import_hits_refuses(v2_run, tmp_path, case):
    CH.export(str(v2_run), "greedy")
    src = _refusal(v2_run, tmp_path, case)
    with pytest.raises(CH.HitsImportRefused):
        CH.import_hits(str(v2_run), str(src))
    od = v2_run / "clearinghouse" / "contigs"
    assert not [f for f in os.listdir(od) if f.startswith(("hits_", "skani_")) or f == "poplar_run.log"]


def _toy_dbs(tmp_path):
    """Two small files standing in for the sylph databases (local's preflight checks they exist)."""
    d = tmp_path / "toy_dbs"
    d.mkdir(exist_ok=True)
    (d / "gt.syl2db").write_text("g")
    (d / "nov.syldb").write_text("n")
    return dict(sylph_db=str(d / "gt.syl2db"), novel_db=str(d / "nov.syldb"))


def test_local_hits_from(v2_run, tmp_path, monkeypatch):
    """local --hits-from: imports after the export and before the reads; a no-op when the run's own tables qualify
    (even from a source that would be refused); a refusal stops before the reads."""
    got = []
    monkeypatch.setattr(CH, "reads", lambda *a, **kw: got.append("reads"))
    dbs = _toy_dbs(tmp_path)
    src = _src_shadow(tmp_path, ALL_NOHIT)
    CH.local(str(v2_run), clusters_subdir="greedy", hits_from=str(src), **dbs)
    assert got == ["reads"] and CH.hits_in_place(str(v2_run))
    bad = _src_saved(tmp_path / "bad", ALL_NOHIT, sample="T")
    CH.local(str(v2_run), clusters_subdir="greedy", hits_from=str(bad), **dbs)   # in place: nothing imported
    assert got == ["reads", "reads"]
    assert C.read_json(str(v2_run / "clearinghouse" / "contigs" / "hits_searched.json"))["source"] == str(src)
    ex = C.read_json(str(v2_run / "clearinghouse" / "export.json"))
    assert ex["hits"]["kept"] and ex["hits"]["searched_sha256"] == ex["contigs_sha256_all_nohit"]
    for f in os.listdir(v2_run / "clearinghouse" / "contigs"):
        if f.startswith("hits_"):
            os.remove(v2_run / "clearinghouse" / "contigs" / f)
    with pytest.raises(CH.HitsImportRefused):
        CH.local(str(v2_run), clusters_subdir="greedy", hits_from=str(bad), **dbs)
    assert got == ["reads", "reads"]


@pytest.mark.parametrize("missing", ["novel_db", "sylph_db", "twin_table"])
def test_local_checks_the_reads_inputs_before_the_export_writes(v2_run, tmp_path, monkeypatch, missing):
    """A database or reference table the reads need is missing: local refuses once the fragment table is read, before
    the export writes anything (export.json, contig_calls.tsv and the hit tables stay as they were)."""
    monkeypatch.setattr(CH, "reads", lambda *a, **kw: None)
    dbs = _toy_dbs(tmp_path)
    CH.local(str(v2_run), clusters_subdir="greedy", **dbs)
    ch = v2_run / "clearinghouse"
    (ch / "contig_calls.tsv").write_text("calls")
    snap = {str(p): (p.stat().st_mtime_ns, p.read_bytes()) for p in ch.rglob("*") if p.is_file()}
    if missing == "twin_table":
        monkeypatch.setattr(CH, "TWIN_TABLE", str(tmp_path / "missing.tsv.gz"))
    else:
        dbs[missing] = str(tmp_path / "missing.db")
    with pytest.raises(FileNotFoundError, match="nothing exported or changed"):
        CH.local(str(v2_run), clusters_subdir="greedy", **dbs)
    assert {str(p): (p.stat().st_mtime_ns, p.read_bytes()) for p in ch.rglob("*") if p.is_file()} == snap
    # a version-1 export (clusters/ without the route column) needs the GTDB database only
    t = pq.read_table(str(v2_run / "greedy" / "fragment_clusters.parquet")).drop([ROUTE])
    pq.write_table(t, str(v2_run / "clusters" / "fragment_clusters.parquet"))
    if missing != "sylph_db":
        CH.local(str(v2_run), **dbs)
        assert C.read_json(str(ch / "export.json"))["export_version"] == 1
    else:
        with pytest.raises(FileNotFoundError, match="export version 1"):
            CH.local(str(v2_run), **dbs)


def test_cli_import_hits_and_local_hits_from(monkeypatch):
    got = []
    monkeypatch.setattr(CH, "import_hits", lambda run_dir, src: got.append(("import", run_dir, src)))
    monkeypatch.setattr(CH, "local", lambda *a: got.append(("local",) + a))
    ap = argparse.ArgumentParser()
    CH.add_cli(ap.add_subparsers(dest="cmd"))
    for argv in (["clearinghouse", "import-hits", "--run-dir", "R", "--from", "D"],
                 ["clearinghouse", "local", "--run-dir", "R", "--clusters-subdir", "greedy", "--hits-from", "D"],
                 ["clearinghouse", "local", "--run-dir", "R", "--novel-db", "N"]):
        a = ap.parse_args(argv)
        a.fn(a)
    assert got[0] == ("import", "R", "D")
    assert got[1] == ("local", "R", CH.SYLPH_DB, 8, "greedy", CH.SYLPH_NOVEL_DB, "D")
    assert got[2] == ("local", "R", CH.SYLPH_DB, 8, "clusters", "N", None)


# ----------------------------------------------------------------------------- reference tables
def test_ref_table_joins_the_twins_and_refuses_a_partial_twin_table(toy_refs, tmp_path):
    ref = CH.ref_table()
    assert ref[("novel_reps", "spire_mag_2")]["r232_twin_species"] == "s__G2 beta"
    assert ref[("novel_reps", "spire_mag_2")]["source"] == "SPIRE"
    assert "r232_twin_status" not in ref[("gtdb_r232", "GCA_000000001.1")]
    part = _gz(tmp_path / "t2.tsv.gz", ("genome_id", "r232_twin_status"), [("spire_mag_1", "beyond_r232")])
    with pytest.raises(ValueError, match="novel rows"):
        CH.ref_table(twins=part)
    lin = CH.gtdb_lineages()
    assert lin["GCA_000000002.1"].endswith("s__G2 beta")
    assert CH.cut_lineage(lin["GCA_000000002.1"], "genus") == "d__Bacteria;p__P1;c__C1;o__O1;f__F2;g__G2"
    assert CH.cut_lineage(lin["GCA_000000002.1"], "family") == "d__Bacteria;p__P1;c__C1;o__O1;f__F2"


def _load_script(name):
    p = os.path.join(os.path.dirname(CH.__file__), "analysis", "greedy_stage", f"{name}.py")
    spec = importlib.util.spec_from_file_location(name, p)
    m = importlib.util.module_from_spec(spec)
    import sys
    sys.path.insert(0, os.path.dirname(p))
    try:
        spec.loader.exec_module(m)
    finally:
        sys.path.remove(os.path.dirname(p))
    return m


def test_build_r232_twins_accessions(tmp_path, monkeypatch):
    """The twin table: an exact r232 genome, its GCA/GCF pair (same version), another version only (unresolved), a
    census genome outside r232 (unresolved), no census row (beyond_r232); the species rep from the reps taxonomy."""
    T = _load_script("build_r232_twins")
    monkeypatch.setattr(T, "N_NOVEL", 5)
    monkeypatch.setattr(T, "N_GTDB", 2)
    monkeypatch.setattr(T, "N_CENSUS", 4)
    (tmp_path / "names.txt").write_text("n1\nn2\nn3\nn4\nn5\n")
    (tmp_path / "census.tsv").write_text("novel_rep\tbest_ani\tgtdb_genome\nn1\t99.1\tGCA_000000010.1\n"
                                         "n2\t98.0\tGCA_000000020.1\nn3\t97.0\tGCA_000000030.1\nn4\t96.0\tGCA_000000040.1\n")
    full = (f"RS_GCF_000000001.1\t{LIN.format(f=1, g=1, s='alpha')}\nGB_GCA_000000010.1\t{LIN.format(f=1, g=1, s='alpha')}\n"
            f"RS_GCF_000000020.1\t{LIN.format(f=2, g=2, s='beta')}\nGB_GCA_000000002.1\t{LIN.format(f=2, g=2, s='beta')}\n"
            f"GB_GCA_000000030.2\t{LIN.format(f=1, g=1, s='alpha')}\n")
    (tmp_path / "full.tsv").write_text(full)
    (tmp_path / "reps.tsv").write_text(f"RS_GCF_000000001.1\t{LIN.format(f=1, g=1, s='alpha')}\n"
                                       f"GB_GCA_000000002.1\t{LIN.format(f=2, g=2, s='beta')}\n")
    T.main(["--census", str(tmp_path / "census.tsv"), "--r232-taxonomy", str(tmp_path / "full.tsv"),
            "--gtdb-reps-taxonomy", str(tmp_path / "reps.tsv"), "--novel-names", str(tmp_path / "names.txt"),
            "--out", str(tmp_path / "out")])
    rows = {r["genome_id"]: r for r in C.read_tsv(str(tmp_path / "out" / T.TABLE))}
    assert {g: r["r232_twin_status"] for g, r in rows.items()} == {
        "n1": "r232_twin", "n2": "r232_twin", "n3": "unresolved", "n4": "unresolved", "n5": "beyond_r232"}
    assert (rows["n1"]["r232_twin_genome"], rows["n1"]["r232_twin_species_rep"], rows["n1"]["accession_match"]) == (
        "GCA_000000010.1", "GCF_000000001.1", "exact")
    assert (rows["n2"]["r232_twin_genome"], rows["n2"]["r232_twin_species"], rows["n2"]["accession_match"]) == (
        "GCF_000000020.1", "s__G2 beta", "gca_gcf_pair")
    assert rows["n3"]["unresolved_reason"] == "r232 holds another version: GCA_000000030.2"
    assert rows["n4"]["unresolved_reason"] == "census genome not in GTDB r232"
    assert {r["criterion"] for r in rows.values()} == {T.CRITERION}
    stamp = C.read_json(str(tmp_path / "out" / T.TABLE.replace(".tsv.gz", ".json")))
    assert stamp["counts"] == {"r232_twin": 2, "unresolved": 2, "beyond_r232": 1}
    assert stamp["sha256"] == C.sha256_file(str(tmp_path / "out" / T.TABLE))
    assert all(len(x["sha256"]) == 64 for v in stamp["inputs"].values() for x in v)
    first = C.sha256_file(str(tmp_path / "out" / T.TABLE))
    T.main(["--census", str(tmp_path / "census.tsv"), "--r232-taxonomy", str(tmp_path / "full.tsv"),
            "--gtdb-reps-taxonomy", str(tmp_path / "reps.tsv"), "--novel-names", str(tmp_path / "names.txt"),
            "--out", str(tmp_path / "out")])
    assert C.sha256_file(str(tmp_path / "out" / T.TABLE)) == first             # reproducible bytes


# ----------------------------------------------------------------------------- contig taxonomy
def test_contig_taxonomy(v2_run):
    """The best covering reference per database sets the taxonomy: the higher ANI across databases (an exact tie goes
    to GTDB), the lineage cut at the call's tier; a novel rep with an r232 twin gives the twin species' lineage, one
    without none; low_identity, low_coverage and no_hit give none, with their status."""
    CH.export(str(v2_run), "greedy")
    names = ["q_sp", "q_ge", "q_fa", "q_li", "q_lc", "q_nh", "q_tie", "q_nov", "q_twin", "q_twin_g", "q_unres"]
    C.write_fasta(str(v2_run / "clearinghouse" / "contigs" / "queries.fa"), [(n, "ACGT") for n in names])
    od = v2_run / "clearinghouse" / "contigs"
    _hits(od / "hits_gtdb_r232.tsv.gz", [
        ("q_sp", 97, 60, GTDB_SK.format(n=1)), ("q_sp", 99, 20, GTDB_SK.format(n=2)),     # 2 does not cover
        ("q_ge", 90, 60, GTDB_SK.format(n=2)), ("q_fa", 81, 60, GTDB_SK.format(n=3)),
        ("q_li", 79, 60, GTDB_SK.format(n=1)), ("q_lc", 99, 10, GTDB_SK.format(n=1)),
        ("q_tie", 96, 60, GTDB_SK.format(n=3)), ("q_nov", 90, 60, GTDB_SK.format(n=1))])
    _hits(od / "hits_novel_reps.tsv.gz", [
        ("q_tie", 96, 70, NOVEL_SK.format(g="spire_mag_1")), ("q_nov", 92, 70, NOVEL_SK.format(g="spire_mag_1")),
        ("q_twin", 98, 70, NOVEL_SK.format(g="spire_mag_2")), ("q_twin_g", 88, 70, NOVEL_SK.format(g="12.3")),
        ("q_unres", 99, 70, NOVEL_SK.format(g="MGYG1"))])
    s = CH.summarize(str(v2_run))
    rows = {r["contig"]: r for r in C.read_tsv(str(v2_run / "clearinghouse" / "contig_calls.tsv"))}
    want = {
        "q_sp": ("species", "gtdb_r232", "gtdb_r232", LIN.format(f=1, g=1, s="alpha")),
        "q_ge": ("genus", "gtdb_r232", "gtdb_r232", "d__Bacteria;p__P1;c__C1;o__O1;f__F2;g__G2"),
        "q_fa": ("family", "gtdb_r232", "gtdb_r232", "d__Bacteria;p__P1;c__C1;o__O1;f__F3"),
        "q_li": ("low_identity", "gtdb_r232", "low_identity", ""),
        "q_lc": ("low_coverage", "", "low_coverage", ""),
        "q_nh": ("no_hit", "", "no_hit", ""),
        "q_tie": ("species", "gtdb_r232", "gtdb_r232", LIN.format(f=3, g=3, s="gamma")),
        "q_nov": ("genus", "novel_reps", "novel_rep:lineage_unavailable", ""),
        "q_twin": ("species", "novel_reps", "novel_rep:r232_twin", LIN.format(f=2, g=2, s="beta")),
        "q_twin_g": ("genus", "novel_reps", "novel_rep:r232_twin", "d__Bacteria;p__P1;c__C1;o__O1;f__F3;g__G3"),
        "q_unres": ("species", "novel_reps", "novel_rep:lineage_unavailable", "")}
    assert {q: (r["clearinghouse"], r["best_db"], r["taxonomy_status"], r["gtdb_taxonomy"]) for q, r in rows.items()} == want
    assert rows["q_sp"]["gtdb_r232_ref"] == "GCA_000000001.1" and rows["q_sp"]["best_ani"] == "97.0"
    assert rows["q_tie"]["novel_reps_ref"] == "spire_mag_1" and rows["q_lc"]["gtdb_r232_ref"] == ""
    assert s["contigs"]["taxonomy"]["status"]["novel_rep:r232_twin"] == 2
    assert sum(s["contigs"]["taxonomy"]["status"].values()) == len(names)
    assert s["contigs"]["sets"]["clearinghouse"]["calls"]["species"] == 4          # the sets are unchanged


def test_summary_of_a_version_1_export_adds_nothing(fake_run):
    """A version-1 export (taxfold's shadows, re-summarized by fetch_ch_hits.sh) gets the summary of before landing
    2: no reads.version or joint, no taxonomy tally, contig_calls.tsv's old columns, no read_taxonomy.tsv."""
    CH.export(str(fake_run))
    ex_p = fake_run / "clearinghouse" / "export.json"
    ex = C.read_json(str(ex_p))
    C.write_json(str(ex_p), {k: v for k, v in ex.items() if k != "export_version"})
    _hits(fake_run / "clearinghouse" / "contigs" / "hits_gtdb_r232.tsv.gz", [("S__unbinned|a", 96, 60, GTDB_SK.format(n=1))])
    s = CH.summarize(str(fake_run))
    assert set(s["reads"]) == {"n_pairs", "pending", "note"} and "taxonomy" not in s["contigs"]
    head = open(fake_run / "clearinghouse" / "contig_calls.tsv").readline().rstrip("\n").split("\t")
    assert head == ["contig", "length", "gtdb_r232"]
    assert not (fake_run / "clearinghouse" / "reads" / "read_taxonomy.tsv").exists()


def test_taxonomy_pending_when_the_reference_tables_are_missing(route_run, monkeypatch, tmp_path):
    fake_run = route_run
    CH.export(str(fake_run))
    _hits(fake_run / "clearinghouse" / "contigs" / "hits_gtdb_r232.tsv.gz", [("S__unbinned|a", 96, 60, GTDB_SK.format(n=1))])
    monkeypatch.setattr(CH, "GTDB_R232_TAXONOMY", str(tmp_path / "missing.tsv"))
    s = CH.summarize(str(fake_run))
    assert s["contigs"]["sets"]["gtdb_r232"]["calls"] == {"species": 1, "no_hit": 1}
    assert "unavailable" in s["contigs"]["taxonomy"]["pending"]
    assert "unavailable" in s["reads"]["joint"]["pending"]


# ------------------------------------------------------------------------------- read summaries
def _profiles(rd, joint_rows, gtdb_rows=None, sketch="k" * 64, reads=None):
    """Plant profile_gtdb_r232.{tsv,json} and profile_joint.{tsv,json} as reads() writes them."""
    ex = C.read_json(str(rd.parent / "export.json"))
    gtdb_rows = gtdb_rows if gtdb_rows is not None else [_prow(_gt(1), 1.5, 98.0, "CP1.1 Some bacterium chromosome")]
    (rd / "profile_gtdb_r232.tsv").write_text(PROFILE_HEAD + "".join(gtdb_rows))
    (rd / "profile_joint.tsv").write_text(PROFILE_HEAD + "".join(joint_rows))
    for name, dbs in (("gtdb_r232", ["gtdb_r232"]), ("joint", ["gtdb_r232", "novel_reps"])):
        C.write_json(str(rd / f"profile_{name}.json"),
                     {"databases": dbs, "sketch": {"sha256": sketch}, "reads_sha256": reads or ex["reads_sha256"],
                      "dbs": {k: {"path": f"/x/{k}"} for k in dbs}, "loaded": {}})


JOINT = [_prow(_gt(1), 2.0, 98.5), _prow(_gt(2), 1.0, 97.0), _prow(f"{POP}/spire_novel_1/spire_mag_1.fa.gz", 0.5, 99.0),
         _prow(f"{POP}/spire_novel_1/spire_mag_2.fa.gz", 0.5, 96.0),
         _prow(f"{POP}/novel_all_atbbvbrc_src_1/SAMN9.fa.gz", 0.25, 96.0, "c1 len=500 cov=3 sw=shovill"),
         _prow(f"{POP}/novel_all_atbbvbrc_src_1/12.3.fa.gz", 0.125, 95.5, "x [Org | 12.3]"),
         _prow(f"{POP}/mgnify_novel_src_1/MGYG1.fa.gz", 0.125, 98.0)]


def test_summary_keeps_the_gtdb_reads_block_and_adds_the_joint_one(route_run):
    """summary.reads keeps every GTDB key and value as before landing 2 (summarize_reads, then note), then version 2
    and joint: tags by database and source, self_derived true / false / unchecked per database, the r232 split
    (twin, beyond, unresolved apart, from the twin table), null lineage and lineage_unavailable for every novel rep
    (decision C: the twin lineage is for contig calls), no header text, the same block from rows in another order,
    shares by fsum; the split's buckets sum to share_pct before rounding (r232_split_sum_pct)."""
    fake_run = route_run
    CH.export(str(fake_run))
    rd = fake_run / "clearinghouse" / "reads"
    _profiles(rd, JOINT)
    old = dict(CH.summarize_reads(str(rd / "profile_gtdb_r232.tsv"), 1),
               note="step 8's random subsample of the pool; no-hit status exists only for it")
    s = CH.summarize(str(fake_run))["reads"]
    assert list(s)[:len(old)] == list(old) and {k: s[k] for k in old} == old and list(s)[len(old):] == ["version", "joint"]
    j = s["joint"]
    assert j["genomes"] == 7 and j["share_pct"] == 4.5 and j["unassigned_pct"] == 95.5 and j["median_ani"] == 97.0
    assert j["by_db"]["gtdb_r232"] == {"genomes": 2, "share_pct": 3.0, "median_ani": 97.75}
    assert j["by_db"]["novel_reps"]["by_source"] == {
        "SPIRE": {"genomes": 2, "share_pct": 1.0}, "MGnify": {"genomes": 1, "share_pct": 0.125},
        "ATB": {"genomes": 1, "share_pct": 0.25}, "BV-BRC": {"genomes": 1, "share_pct": 0.125}}
    assert j["r232_split"] == {"gtdb_r232": {"genomes": 2, "share_pct": 3.0},
                               "novel_reps_with_r232_twin": {"genomes": 2, "share_pct": 0.625},
                               "novel_reps_beyond_r232": {"genomes": 2, "share_pct": 0.75},
                               "novel_reps_twin_unresolved": {"genomes": 1, "share_pct": 0.125}}
    assert j["r232_split_sum_pct"] == j["share_pct"] == 4.5
    assert "novel_reps_twin_unresolved" in j["r232_split_note"] and "three buckets" in j["r232_split_note"]
    assert j["self_derived"]["gtdb_r232"] == {"true": {"genomes": 1, "share_pct": 1.0},
                                              "false": {"genomes": 0, "share_pct": 0.0},
                                              "unchecked": {"genomes": 1, "share_pct": 2.0}}
    assert j["self_derived"]["novel_reps"] == {"true": {"genomes": 1, "share_pct": 0.5},
                                               "false": {"genomes": 2, "share_pct": 0.75},
                                               "unchecked": {"genomes": 2, "share_pct": 0.25}}
    top = {t["genome"]: t for t in j["top"]}
    assert [t["genome"] for t in j["top"]] == ["GCA_000000001.1", "GCA_000000002.1", "spire_mag_1", "spire_mag_2",
                                               "SAMN9", "12.3", "MGYG1"]
    assert top["spire_mag_1"] == dict(db="novel_reps", source="SPIRE", genome="spire_mag_1", self_derived=True,
                                      gtdb_taxonomy=None, taxonomy_status="novel_rep:lineage_unavailable",
                                      seq_abundance=0.5, ani=99.0)
    for g in ("spire_mag_2", "12.3"):                                             # r232 twins: no read lineage
        assert (top[g]["taxonomy_status"], top[g]["gtdb_taxonomy"]) == ("novel_rep:lineage_unavailable", None)
    assert top["GCA_000000001.1"]["gtdb_taxonomy"] == LIN.format(f=1, g=1, s="alpha")
    assert top["12.3"]["self_derived"] is None
    assert "header" not in str(j) and "shovill" not in str(j)
    assert j["tables"]["ref_table"]["sha256"] == C.sha256_file(CH.REF_TABLE)
    _profiles(rd, [JOINT[0]] + list(reversed(JOINT[1:])))
    assert CH.summarize(str(fake_run))["reads"]["joint"] == dict(j, tables=j["tables"])
    # read_taxonomy.tsv: per profile, every detected genome plus one unassigned row
    rt = C.read_tsv(str(rd / "read_taxonomy.tsv"))
    assert [(r["profile"], r["genome"]) for r in rt if r["profile"] == "gtdb_r232"] == [
        ("gtdb_r232", "GCA_000000001.1"), ("gtdb_r232", "unassigned")]
    un = [r for r in rt if r["genome"] == "unassigned"]
    assert [(r["taxonomy_status"], r["seq_abundance"]) for r in un] == [("no_hit", "98.5"), ("no_hit", "95.5")]
    tw = next(r for r in rt if r["genome"] == "spire_mag_2")
    assert (tw["profile"], tw["db"], tw["source"], tw["self_derived"], tw["taxonomy_status"], tw["gtdb_taxonomy"]) == (
        "joint", "novel_reps", "SPIRE", "0", "novel_rep:lineage_unavailable", "")
    assert next(r for r in rt if r["genome"] == "GCA_000000002.1")["gtdb_taxonomy"] == LIN.format(f=2, g=2, s="beta")
    assert next(r for r in rt if r["genome"] == "MGYG1")["self_derived"] == "unchecked"


@pytest.mark.parametrize("case", ["missing", "other_reads", "other_sketch", "id_not_in_table", "unknown_path"])
def test_joint_block_pending_never_blocks_the_contig_summary(route_run, case):
    fake_run = route_run
    CH.export(str(fake_run))
    rd = fake_run / "clearinghouse" / "reads"
    _hits(fake_run / "clearinghouse" / "contigs" / "hits_gtdb_r232.tsv.gz", [("S__unbinned|a", 96, 60, GTDB_SK.format(n=1))])
    rows = list(JOINT)
    if case == "id_not_in_table":
        rows.append(_prow(f"{POP}/spire_novel_1/spire_mag_9.fa.gz", 0.5, 97.0))
    if case == "unknown_path":
        rows.append(_prow("/elsewhere/genome.fa.gz", 0.5, 97.0))
    _profiles(rd, rows, reads="r" * 64 if case == "other_reads" else None)
    if case == "missing":
        os.remove(rd / "profile_joint.tsv")
    if case == "other_sketch":
        C.write_json(str(rd / "profile_gtdb_r232.json"), {"sketch": {"sha256": "z" * 64}})
    s = CH.summarize(str(fake_run))
    j = s["reads"]["joint"]
    assert set(j) == {"n_pairs", "pending"}
    assert j["pending"].startswith("no joint" if case == "missing" else "mismatch")
    assert s["contigs"]["sets"]["gtdb_r232"]["calls"] == {"species": 1, "no_hit": 1}
    assert s["reads"]["species_detected"] == 1                                     # the GTDB keys are there
    assert (rd / "read_taxonomy.tsv").exists() == (case in ("other_reads", "other_sketch"))


# --------------------------------------------------------------------------------- read-tie rule
QUERY_HEAD = ("Sample_file\tGenome_file\tAdjusted_ANI\tEff_cov\tANI_5-95_percentile\tEff_lambda\tLambda_5-95_percentile\t"
              "Median_cov\tMean_cov_geq1\tContainment_ind\tNaive_ANI\tContig_name\n")
NOV = {"spire_mag_1": f"{POP}/spire_novel_1/spire_mag_1.fa.gz", "spire_mag_2": f"{POP}/spire_novel_1/spire_mag_2.fa.gz",
       "SAMN9": f"{POP}/novel_all_atbbvbrc_src_1/SAMN9.fa.gz", "12.3": f"{POP}/novel_all_atbbvbrc_src_1/12.3.fa.gz",
       "MGYG1": f"{POP}/mgnify_novel_src_1/MGYG1.fa.gz"}


def _qrow(path, ani, cov, cont):
    return f"s.sylsp\t{path}\t{ani}\t{cov}\tNA-NA\tHIGH\tNA-NA\t1\t{cov}\t{cont}\t{ani}\tk141_9 header\n"


# exact-tie groups: {GCA 1, GCA 2}, {GCA 3, 12.3}, {spire_mag_1, spire_mag_2}; SAMN9 alone; MGYG1 has no query row.
# GCA 2 and spire_mag_2 differ from a partner in one column only (Containment_ind / Eff_cov) in NEAR.
TIES = [_qrow(_gt(1), 98.5, "2.000", "90/100"), _qrow(_gt(2), 98.5, "2.000", "90/100"),
        _qrow(_gt(3), 95.5, "0.300", "40/100"), _qrow(NOV["12.3"], 95.5, "0.300", "40/100"),
        _qrow(NOV["spire_mag_1"], 99.0, "1.000", "80/100"), _qrow(NOV["spire_mag_2"], 99.0, "1.000", "80/100"),
        _qrow(NOV["SAMN9"], 96.0, "0.500", "50/100")]
NEAR = [_qrow(_gt(1), 98.5, "2.000", "90/100"), _qrow(_gt(2), 98.5, "2.000", "91/100"),
        _qrow(_gt(3), 95.5, "0.300", "40/100"), _qrow(NOV["12.3"], 95.5, "0.300", "40/100"),
        _qrow(NOV["spire_mag_1"], 99.0, "1.000", "80/100"), _qrow(NOV["spire_mag_2"], 99.0, "1.001", "80/100"),
        _qrow(NOV["SAMN9"], 96.0, "0.500", "50/100")]


def _query(rd, rows, sketch="k" * 64):
    (rd / "query_joint.tsv").write_text(QUERY_HEAD + "".join(rows))
    C.write_json(str(rd / "query_joint.json"), {"query": "query_joint", "databases": ["gtdb_r232", "novel_reps"],
                                                "sketch": {"sha256": sketch}})


def _rt(rd):
    return C.read_tsv(str(rd / "read_taxonomy.tsv"))


def test_tie_rule_moves_ties_to_the_canonical_genome(route_run):
    """The read-tie rule (PLAN.md): a novel pick tied exactly with a GTDB r232 genome is credited to it (12.3 ->
    GCA 3, with GCA 3's db, source, self_derived and lineage; seq_abundance and ani stay); a tie inside one database
    goes to the smallest id (GTDB profile: GCA 2 -> GCA 1), limited to the profile's databases (GCA 3 stays in the
    GTDB profile: its twin 12.3 is not a GTDB genome); a canonical genome already in the profile keeps both rows; no
    tie, no query row: unchanged. profile_*.tsv are not touched; the (seq_abundance, ani) multiset is unchanged."""
    fake_run = route_run
    CH.export(str(fake_run))
    rd = fake_run / "clearinghouse" / "reads"
    _profiles(rd, JOINT, gtdb_rows=[_prow(_gt(2), 1.5, 98.5), _prow(_gt(3), 0.5, 95.5)])
    before = {f: (rd / f).read_bytes() for f in ("profile_joint.tsv", "profile_gtdb_r232.tsv")}
    CH.summarize(str(fake_run))
    pre = _rt(rd)
    assert {r["sylph_pick"] for r in pre} == {""} and not (rd / "ties.tsv").exists()
    _query(rd, TIES)
    s = CH.summarize(str(fake_run))
    assert {f: (rd / f).read_bytes() for f in before} == before
    rt = _rt(rd)
    assert list(rt[0]) == list(CH.READ_TAXONOMY_COLUMNS) and list(CH.READ_TAXONOMY_COLUMNS)[-1] == "sylph_pick"
    got = [(r["profile"], r["db"], r["genome"], r["seq_abundance"], r["ani"], r["sylph_pick"]) for r in rt]
    assert got == [("gtdb_r232", "gtdb_r232", "GCA_000000001.1", "1.5", "98.5", "GCA_000000002.1"),
                   ("gtdb_r232", "gtdb_r232", "GCA_000000003.1", "0.5", "95.5", ""),
                   ("gtdb_r232", "", "unassigned", "98.0", "", ""),
                   ("joint", "gtdb_r232", "GCA_000000001.1", "2.0", "98.5", ""),
                   ("joint", "gtdb_r232", "GCA_000000002.1", "1.0", "97.0", ""),
                   ("joint", "novel_reps", "spire_mag_1", "0.5", "99.0", ""),
                   ("joint", "novel_reps", "spire_mag_2", "0.5", "96.0", ""),
                   ("joint", "novel_reps", "SAMN9", "0.25", "96.0", ""),
                   ("joint", "gtdb_r232", "GCA_000000003.1", "0.125", "95.5", "12.3"),
                   ("joint", "novel_reps", "MGYG1", "0.125", "98.0", ""),
                   ("joint", "", "unassigned", "95.5", "", "")]
    for a, b in zip(pre, rt):                                       # the multiset of (profile, seq_abundance, ani)
        assert (a["profile"], a["seq_abundance"], a["ani"]) == (b["profile"], b["seq_abundance"], b["ani"])
    moved = next(r for r in rt if r["sylph_pick"] == "12.3")
    assert (moved["source"], moved["self_derived"], moved["gtdb_taxonomy"], moved["taxonomy_status"]) == (
        "GTDB", "0", LIN.format(f=3, g=3, s="gamma"), CH.ST_GTDB)
    g1 = next(r for r in rt if r["sylph_pick"] == "GCA_000000002.1")
    assert (g1["self_derived"], g1["gtdb_taxonomy"]) == ("unchecked", LIN.format(f=1, g=1, s="alpha"))
    ties = C.read_tsv(str(rd / "ties.tsv"))
    assert list(ties[0]) == list(CH.TIES_COLUMNS)
    assert [(t["profile"], t["kind"], t["genome"], t["to_genome"]) for t in ties] == [
        ("gtdb_r232", "moved", "GCA_000000002.1", "GCA_000000001.1"), ("gtdb_r232", "no_tie", "GCA_000000003.1", ""),
        ("joint", "kept_canonical", "GCA_000000001.1", "GCA_000000001.1"),
        ("joint", "canonical_present", "GCA_000000002.1", "GCA_000000001.1"),
        ("joint", "kept_canonical", "spire_mag_1", "spire_mag_1"),
        ("joint", "canonical_present", "spire_mag_2", "spire_mag_1"), ("joint", "no_tie", "SAMN9", ""),
        ("joint", "moved", "12.3", "GCA_000000003.1"), ("joint", "no_query_row", "MGYG1", "")]
    assert next(t for t in ties if t["genome"] == "12.3")["group"] == "gtdb_r232:GCA_000000003.1,novel_reps:12.3"
    j = s["reads"]["joint"]
    assert j["tie_rule"] == dict(rule=CH.TIE_RULE, applied=True, rows=7, rows_moved=1, share_moved_pct=0.125,
                                 kept_canonical=2, canonical_present=2, no_query_row=1, no_tie=1,
                                 moved=[dict(sylph_pick="novel_reps:12.3", credited="gtdb_r232:GCA_000000003.1",
                                             seq_abundance=0.125)])
    assert j["genomes"] == 7 and j["share_pct"] == 4.5 and j["median_ani"] == 97.0
    assert j["by_db"]["gtdb_r232"] == {"genomes": 3, "share_pct": 3.125, "median_ani": 97.0}
    assert j["by_db"]["novel_reps"]["by_source"]["BV-BRC"] == {"genomes": 0, "share_pct": 0.0}
    assert j["r232_split"] == {"gtdb_r232": {"genomes": 3, "share_pct": 3.125},
                               "novel_reps_with_r232_twin": {"genomes": 1, "share_pct": 0.5},
                               "novel_reps_beyond_r232": {"genomes": 2, "share_pct": 0.75},
                               "novel_reps_twin_unresolved": {"genomes": 1, "share_pct": 0.125}}
    assert j["r232_split_sum_pct"] == j["share_pct"]
    assert j["self_derived"]["gtdb_r232"]["false"] == {"genomes": 1, "share_pct": 0.125}
    top = {t["genome"]: t for t in j["top"]}
    assert "12.3" not in top and top["GCA_000000003.1"]["gtdb_taxonomy"] == LIN.format(f=3, g=3, s="gamma")
    assert s["reads"]["species_detected"] == 2                      # the GTDB keys stay sylph's (summarize_reads)
    # sylph picks the other twin (as on another run): the same rows, apart from sylph_pick
    other = [_prow(_gt(3), 0.125, 95.5) if "12.3" in r else r for r in JOINT]
    _profiles(rd, other, gtdb_rows=[_prow(_gt(1), 1.5, 98.5), _prow(_gt(3), 0.5, 95.5)])
    s2 = CH.summarize(str(fake_run))
    drop = lambda rows: [{k: v for k, v in r.items() if k != "sylph_pick"} for r in rows]   # noqa: E731
    assert drop(_rt(rd)) == drop(rt) and {r["sylph_pick"] for r in _rt(rd)} == {""}
    j2 = s2["reads"]["joint"]
    assert {k: v for k, v in j2.items() if k != "tie_rule"} == {k: v for k, v in j.items() if k != "tie_rule"}
    assert (j2["tie_rule"]["rows_moved"], j2["tie_rule"]["kept_canonical"]) == (0, 3)


def test_tie_rule_needs_an_exact_tie_and_the_profiles_sketch(route_run):
    """One column apart is no tie (nothing moves inside {GCA 1, GCA 2} or {spire 1, spire 2}); a query of another
    sketch, or none, is not applied: rows as sylph wrote them, tie_rule says why, no ties.tsv."""
    fake_run = route_run
    CH.export(str(fake_run))
    rd = fake_run / "clearinghouse" / "reads"
    _profiles(rd, JOINT, gtdb_rows=[_prow(_gt(2), 1.5, 98.5)])
    _query(rd, NEAR)
    s = CH.summarize(str(fake_run))
    rt = _rt(rd)
    assert [r["genome"] for r in rt if r["sylph_pick"]] == ["GCA_000000003.1"]     # only 12.3 -> GCA 3 is exact
    tr = s["reads"]["joint"]["tie_rule"]
    assert (tr["rows_moved"], tr["kept_canonical"], tr["canonical_present"], tr["no_tie"]) == (1, 0, 0, 5)
    assert next(t for t in C.read_tsv(str(rd / "ties.tsv")) if t["profile"] == "gtdb_r232")["kind"] == "no_tie"
    _query(rd, TIES, sketch="z" * 64)
    s = CH.summarize(str(fake_run))
    tr = s["reads"]["joint"]["tie_rule"]
    assert tr["applied"] is False and "sketch" in tr["reason"] and set(tr) == {"rule", "applied", "reason"}
    assert {r["sylph_pick"] for r in _rt(rd)} == {""} and not (rd / "ties.tsv").exists()
    assert [r["genome"] for r in _rt(rd) if r["profile"] == "gtdb_r232"] == ["GCA_000000002.1", "unassigned"]
    for f in ("query_joint.tsv", "query_joint.json"):
        os.remove(rd / f)
    assert CH.summarize(str(fake_run))["reads"]["joint"]["tie_rule"] == dict(
        rule=CH.TIE_RULE, applied=False, reason="not applied (no query)")


def test_canonical_rows_rules():
    """canonical_rows on its own: gtdb_r232 wins a mixed group, then the smallest id; the order of the query rows and
    of the profile rows does not matter; two picks of one group credited once (the second stays)."""
    ref = CH.ref_table()
    lin = CH.gtdb_lineages()
    row = lambda db, g, ab: dict(db=db, genome=g, source="x", self_derived=None, gtdb_taxonomy=None,   # noqa: E731
                                 taxonomy_status="s", r232_twin_status=None, seq_abundance=ab, ani=96.0)
    qt = {("novel_reps", "SAMN9"): ("a",), ("novel_reps", "12.3"): ("a",), ("gtdb_r232", "GCA_000000003.1"): ("a",),
          ("novel_reps", "MGYG1"): ("b",), ("novel_reps", "spire_mag_2"): ("b",)}
    rows = [row("novel_reps", "SAMN9", 1.0), row("novel_reps", "12.3", 0.5), row("novel_reps", "spire_mag_2", 0.25)]
    out, ev = CH.canonical_rows(rows, qt, ("gtdb_r232", "novel_reps"), ref, lin)
    assert [(x["db"], x["genome"], x["sylph_pick"]) for x in out] == [
        ("gtdb_r232", "GCA_000000003.1", "SAMN9"), ("novel_reps", "12.3", ""), ("novel_reps", "MGYG1", "spire_mag_2")]
    assert [e["kind"] for e in ev] == ["moved", "canonical_present", "moved"]
    out2, _ = CH.canonical_rows(list(reversed(rows)), dict(reversed(list(qt.items()))), ("gtdb_r232", "novel_reps"),
                                ref, lin)
    assert sorted(map(str, out2)) == sorted(map(str, out))
    only_novel, _ = CH.canonical_rows(rows, qt, ("novel_reps",), ref, lin)        # GCA 3 is not this profile's
    assert [(x["genome"], x["sylph_pick"]) for x in only_novel] == [("SAMN9", ""), ("12.3", ""), ("MGYG1", "spire_mag_2")]
    same, ev = CH.canonical_rows(rows, None, ("gtdb_r232", "novel_reps"), ref, lin)
    assert [x["genome"] for x in same] == ["SAMN9", "12.3", "spire_mag_2"] and ev == []


# ----------------------------------------------------------------- reads: real sylph on toy databases
@pytest.fixture
def toy_sylph(tmp_path, monkeypatch):
    """GTDB-like two-stage DB {A = GCA_000000001.1} and a novel-like plain DB {spire_mag_1, MGYG1}; reads 10x from A,
    the two novel genomes and an unknown U; a fake run whose export holds them as no-hit pairs. EXPECTED_LOADED and
    SKETCH_THREADS are set for the toy."""
    if not os.access(CH.SYLPH, os.X_OK):
        pytest.skip(f"no sylph at {CH.SYLPH}")
    monkeypatch.setattr(CH, "EXPECTED_LOADED", {"gtdb_r232": (1, 1, 0), "novel_reps": (0, 0, 2)})
    monkeypatch.setattr(CH, "SKETCH_THREADS", 2)
    rng = np.random.default_rng(11)
    L = 300_000
    G = {k: "".join("ACGT"[i] for i in rng.integers(0, 4, L)) for k in ("A", "N1", "N2", "U")}
    db = tmp_path / "db"
    rel = {"A": _gt(1), "N1": "fasta/spire_novel_000001/spire_mag_1.fa.gz",
           "N2": "fasta/mgnify_novel_src_1/MGYG1.fa.gz"}
    for k, p in rel.items():
        os.makedirs((db / p).parent, exist_ok=True)
        with gzip.open(db / p, "wt") as fh:
            fh.write(f">{k}_1 toy {k}\n{G[k]}\n")

    def sy(*a):
        subprocess.run([CH.SYLPH, *map(str, a)], cwd=db, check=True, capture_output=True)
    sy("sketch", rel["A"], "-o", "gt", "-c", 200, "-t", 1)
    sy("convert-db-two-screen", "gt.syldb", "-o", "gt", "-t", 1)
    sy("sketch", db / rel["N1"], db / rel["N2"], "-o", "nov", "-c", 200, "-t", 1)
    sy("sketch", rel["A"], "-o", "dupA", "-c", 200, "-t", 1)                    # A again, as a plain sketch
    rd = tmp_path / "run"
    rdir = rd / "clearinghouse" / "reads"
    os.makedirs(rdir)
    os.makedirs(rd / "clearinghouse" / "contigs")
    (rd / "clearinghouse" / "contigs" / "queries.fa").write_text("")
    comp = str.maketrans("ACGT", "TGCA")
    n = 0
    with gzip.open(rdir / "nohit_1.fa.gz", "wt") as f1, gzip.open(rdir / "nohit_2.fa.gz", "wt") as f2:
        for k in ("A", "N1", "N2", "U"):
            for p in rng.integers(0, L - 400, L * 10 // 300):
                f1.write(f">S__reads|{n}/1\n{G[k][p:p + 150]}\n")
                f2.write(f">S__reads|{n}/2\n{G[k][p + 250:p + 400].translate(comp)[::-1]}\n")
                n += 1
    C.write_json(str(rd / "clearinghouse" / "export.json"),
                 {"export_version": 2, "sample": "S", "reads_sha256": "r" * 64,
                  "read_pairs": {"n": n, "note": "subsample"}})
    C.write_json(str(rd / "run.json"), {"sample": "S"})
    return rd, db / "gt.syl2db", db / "nov.syldb", db / "dupA.syldb"


def test_reads_makes_both_profiles_from_one_sketch(toy_sylph, monkeypatch):
    rd, gt, nov, _ = toy_sylph
    calls = []
    real_run = C.run
    monkeypatch.setattr(C, "run", lambda cmd, **kw: (calls.append([str(c) for c in cmd]), real_run(cmd, **kw))[1])
    r = rd / "clearinghouse" / "reads"
    (r / "sylph_profile_joint.log").write_text("Loaded 9 two-stage database(s) (9 genomes total) and 9 plain genome "
                                               "sketch(es). WARN appear more than once\n")     # an earlier run's log
    (r / "profile_novel_reps.tsv").write_text("stale")                                       # any old profile goes
    CH.reads(str(rd), str(gt), threads=1, novel_db=str(nov))
    assert [c for c in calls if c[1] == "sketch"][0][-2:] == ["-t", "2"]               # SKETCH_THREADS
    sp = next((r / "sketch").glob("*.sylsp"))
    assert sorted(f for f in os.listdir(r) if f.startswith("profile_")) == [
        "profile_gtdb_r232.json", "profile_gtdb_r232.tsv", "profile_joint.json", "profile_joint.tsv"]
    # the GTDB profile is exactly the single-database call of before landing 2, on the same sketch
    want = subprocess.run([CH.SYLPH, "profile", str(gt), str(sp), "-u", "-t", "1"], capture_output=True).stdout
    assert (r / "profile_gtdb_r232.tsv").read_bytes() == want
    g = C.read_json(str(r / "profile_gtdb_r232.json"))
    assert list(g)[:3] == ["db", "sylph", "created"] and g["db"]["sha256"] == C.sha256_file(str(gt))   # as before
    j = C.read_json(str(r / "profile_joint.json"))
    assert j["databases"] == ["gtdb_r232", "novel_reps"] and j["loaded"] == {"two_stage_dbs": 1,
                                                                             "two_stage_genomes": 1, "plain": 2}
    assert j["dbs"]["novel_reps"]["kind"] == "plain" and j["dbs"]["gtdb_r232"]["kind"] == "two-stage"
    assert j["sketch"]["sha256"] == g["sketch"]["sha256"] == C.sha256_file(str(sp))
    assert j["reads_sha256"] == "r" * 64 and j["sketch_threads"] == 2 and j["argv"][:4] == ["profile", str(sp), "-d", str(gt)]
    assert "appear more than once" not in (r / "sylph_profile_joint.log").read_text()     # opened 'w'
    rows = {CH.sylph_genome(x["Genome_file"]) for x in C.read_tsv(str(r / "profile_joint.tsv"))}
    assert rows == {("gtdb_r232", "GCA_000000001.1"), ("novel_reps", "spire_mag_1"), ("novel_reps", "MGYG1")}
    s = CH.summarize(str(rd))["reads"]
    assert s["species_detected"] == 1 and 20 < s["share_pct"] < 30                  # A: a quarter of the pairs
    jb = s["joint"]
    assert jb["genomes"] == 3 and 70 < jb["share_pct"] < 80 and 20 < jb["unassigned_pct"] < 30
    assert jb["by_db"]["novel_reps"]["genomes"] == 2 and jb["self_derived"]["novel_reps"]["true"]["genomes"] == 1
    assert jb["r232_split"]["novel_reps_beyond_r232"]["genomes"] == 1
    assert jb["r232_split"]["novel_reps_twin_unresolved"]["genomes"] == 1
    # the read-tie rule's query (2026-12-29): the same sketch against both databases, every genome scored on its own
    q = C.read_json(str(r / "query_joint.json"))
    assert q["databases"] == ["gtdb_r232", "novel_reps"] and q["sketch"]["sha256"] == j["sketch"]["sha256"]
    assert q["argv"][:2] == ["query", str(sp)] and q["argv"][-4:] == ["-m", "95", "-t", "1"] and q["purpose"] == CH.TIE_RULE
    assert q["loaded"] == {"two_stage_dbs": 1, "two_stage_genomes": 1, "plain": 2}
    assert {CH.sylph_genome(x["Genome_file"]) for x in C.read_tsv(str(r / "query_joint.tsv"))} == rows
    assert jb["tie_rule"] == dict(rule=CH.TIE_RULE, applied=True, rows=3, rows_moved=0, share_moved_pct=0.0,
                                  kept_canonical=0, canonical_present=0, no_query_row=0, no_tie=3, moved=[])
    assert {t["kind"] for t in C.read_tsv(str(r / "ties.tsv"))} == {"no_tie"}


def test_reads_query_adds_the_query_to_a_finished_run(toy_sylph, tmp_path):
    """reads-query on a run whose profiles exist: the same query as reads makes; refused (nothing written) when the
    profiles recorded another sketch, for a version-1 export or a missing database; nothing to do without pairs."""
    rd, gt, nov, _ = toy_sylph
    r = rd / "clearinghouse" / "reads"
    CH.reads(str(rd), str(gt), threads=1, novel_db=str(nov))
    want = sorted(open(r / "query_joint.tsv").read().splitlines())
    profiles = {f: (r / f).read_bytes() for f in os.listdir(r) if f.startswith("profile_")}
    for f in ("query_joint.tsv", "query_joint.json"):
        os.remove(r / f)
    assert CH.summarize(str(rd))["reads"]["joint"]["tie_rule"]["applied"] is False
    assert CH.reads_query(str(rd), str(gt), threads=1, novel_db=str(nov)) == str(r / "query_joint.tsv")
    assert sorted(open(r / "query_joint.tsv").read().splitlines()) == want
    assert {f: (r / f).read_bytes() for f in profiles} == profiles                  # the profiles are not touched
    assert CH.summarize(str(rd))["reads"]["joint"]["tie_rule"]["applied"] is True
    for f in ("query_joint.tsv", "query_joint.json"):
        os.remove(r / f)
    pj = C.read_json(str(r / "profile_joint.json"))
    C.write_json(str(r / "profile_joint.json"), dict(pj, sketch={"sha256": "z" * 64}))
    with pytest.raises(ValueError, match="sketch"):
        CH.reads_query(str(rd), str(gt), threads=1, novel_db=str(nov))
    C.write_json(str(r / "profile_joint.json"), pj)
    with pytest.raises(FileNotFoundError):
        CH.reads_query(str(rd), str(gt), threads=1, novel_db=str(tmp_path / "missing.syldb"))
    ex = C.read_json(str(rd / "clearinghouse" / "export.json"))
    C.write_json(str(rd / "clearinghouse" / "export.json"), dict(ex, export_version=1))
    with pytest.raises(ValueError, match="version-1"):
        CH.reads_query(str(rd), str(gt), threads=1, novel_db=str(nov))
    C.write_json(str(rd / "clearinghouse" / "export.json"), dict(ex, read_pairs={"n": 0}))
    assert CH.reads_query(str(rd), str(gt), threads=1, novel_db=str(nov)) is None
    assert not [f for f in os.listdir(r) if f.startswith("query_")]


def test_reads_refusals(toy_sylph, monkeypatch, tmp_path):
    """sylph must load exactly EXPECTED_LOADED and name no genome twice; a missing database or table fails before
    anything is written (every profile always runs)."""
    rd, gt, nov, dup = toy_sylph
    r = rd / "clearinghouse" / "reads"
    monkeypatch.setattr(CH, "EXPECTED_LOADED", {"gtdb_r232": (1, 1, 0), "novel_reps": (0, 0, 3)})
    with pytest.raises(RuntimeError, match="loaded"):
        CH.reads(str(rd), str(gt), threads=1, novel_db=str(nov))
    assert not (r / "profile_joint.tsv").exists() and (r / "profile_gtdb_r232.tsv").exists()
    monkeypatch.setattr(CH, "EXPECTED_LOADED", {"gtdb_r232": (1, 1, 0), "novel_reps": (0, 0, 1)})
    with pytest.raises(RuntimeError, match="more than once"):                     # A in both databases
        CH.reads(str(rd), str(gt), threads=1, novel_db=str(dup))
    assert not (r / "profile_joint.tsv").exists()
    for f in os.listdir(r):
        if f.startswith("profile_") or f == "sketch":
            shutil.rmtree(r / f) if (r / f).is_dir() else os.remove(r / f)
    with pytest.raises(FileNotFoundError):
        CH.reads(str(rd), str(gt), threads=1, novel_db=str(tmp_path / "missing.syldb"))
    monkeypatch.setattr(CH, "TWIN_TABLE", str(tmp_path / "missing.tsv.gz"))
    with pytest.raises(FileNotFoundError):
        CH.reads(str(rd), str(gt), threads=1, novel_db=str(nov))
    assert not (r / "sketch").exists() and not [f for f in os.listdir(r) if f.startswith("profile_")]
