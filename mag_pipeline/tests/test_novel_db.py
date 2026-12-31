"""novel_db: the class rule of analysis/novel_mags/RULE.md, and a self-annotated genome built from
a tiny Prodigal output."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
from mag_pipeline import novel_db as N  # noqa: E402
from mag_pipeline import common as C  # noqa: E402

import pytest  # noqa: E402

ND = N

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
    assert info == {"genome_id": "nmag_" + sha[:16], "n_features": 3, "n_with_function": 2, "n_function_kmer_v1": 0}
    f1, f2, f3 = g["features"]
    assert f1["location"] == [["S__b|c1", 1, "+", 90]] and f1["functions"] == ["Function one"]
    assert f2["location"] == [["S__b|c1", 180, "-", 81]] and f2["functions"] == [] and f2["ontology_terms"] == {}
    assert f3["protein_translation"] == "MGGG" and f3["probability"] == 1.0
    assert g["domain"] == "Archaea" and g["scientific_name"] == "Halobacteriota"
    assert g["dna_size"] == 420 and g["num_contigs"] == 2 and len(g["cdss"]) == 3
    assert g["source"] == N.SOURCE and g["source_id"] == "S__b"
    assert not any("fig|" in str(a) for f in g["features"] for a in f["aliases"])
    assert all(f["warnings"] == [] for f in g["features"] + g["cdss"]) and len(g["warnings"]) == 1
    # Andrew 2026-12-24: the local RASTtk names are used, those of the weaker kmer_v1 step marked
    stages = {N.md5("MAAA"): "kmer_v2", N.md5("MGGG"): "kmer_v1", N.md5("MKKK"): "kmer_v1"}   # MKKK: no name
    g, info = N.build_genome({"sha256": sha, "mag": "S__b"}, out, rast, "", stages)
    assert info["n_with_function"] == 2 and info["n_function_kmer_v1"] == 1
    f1, f2, f3 = g["features"]
    assert f3["functions"] == ["Function two / Function three"]          # used, not dropped
    assert f3["warnings"] == [N.WEAK_FUNCTION_WARNING] and g["cdss"][2]["warnings"] == [N.WEAK_FUNCTION_WARNING]
    assert f1["warnings"] == [] and f2["warnings"] == []                 # a blank feature is not marked
    assert g["features"][2]["warnings"] is not g["cdss"][2]["warnings"]  # separate lists
    assert "1 of the 2 named features" in g["warnings"][1]
    # GTDB-Tk's 'Unclassified Bacteria' (too few aligned amino acids): domain only, never a domain named 'Unclassified ...'
    g, _ = N.build_genome({"sha256": sha, "mag": "S__b"}, out, rast, "Unclassified Bacteria")
    assert (g["domain"], g["taxonomy"], g["scientific_name"]) == ("Bacteria", "Bacteria", "Bacteria")
    g, _ = N.build_genome({"sha256": sha, "mag": "S__b"}, out, rast, "Unclassified")
    assert (g["domain"], g["taxonomy"], g["scientific_name"]) == ("Unknown", "", "unclassified MAG")


def test_read_rast_stages(tmp_path):
    p = tmp_path / N.RAST_STAGE_TSV
    p.write_text("protein_md5\tstage\tsource\naa\tkmer_v1\tlocal\nbb\t\tSEED server\n")
    assert N.read_rast_stages(str(p)) == {"aa": "kmer_v1", "bb": ""}
    assert N.read_rast_stages(str(tmp_path / "missing.tsv")) == {}


def test_annotate_refuses_the_public_server_and_keeps_the_record(tmp_path, monkeypatch):
    """Proteins missing from rast_functions.tsv are not sent to SEED's public server unless asked, and a run with
    nothing to send leaves rast_service.json (the local RASTtk record) as it is."""
    out, sha = str(tmp_path), "cd" * 32
    os.makedirs(os.path.join(out, "final"))
    with open(os.path.join(out, "final", "classes.tsv"), "w") as fh:
        fh.write("sha256\tclass\tmag\n" + f"{sha}\tC\tS__c\n")
    monkeypatch.setattr(N, "_prodigal", lambda fa, d: None)
    os.makedirs(os.path.join(out, "annot", sha))
    with open(os.path.join(out, "annot", sha, "genes.faa"), "w") as fh:
        fh.write(">S__c|c1_1 # 1 # 90\nMAAA*\n")
    record = os.path.join(out, "rast_service.json")
    with open(record, "w") as fh:
        fh.write('{"method": "local RASTtk"}')
    sent = []

    class Spy:
        def __init__(self):
            sent.append("client made")
    import modelseedpy.core.rast_client as RC
    monkeypatch.setattr(RC, "RastClient", Spy)
    import pytest
    with pytest.raises(RuntimeError, match="public server"):
        N.annotate("final", out, threads=1)
    assert sent == [] and open(record).read() == '{"method": "local RASTtk"}'
    with open(os.path.join(out, "rast_functions.tsv"), "w") as fh:
        fh.write(f"protein_md5\tfunction\n{N.md5('MAAA')}\tFunction one\n")
    assert N.annotate("final", out, threads=1) == 0                     # all named: nothing sent, record kept
    assert sent == [] and open(record).read() == '{"method": "local RASTtk"}'


def test_b_self_and_both_readings():
    selfs = frozenset({"GCA_000000003.1"})
    hits = [("gtdb_r232", "GCA_000000003.1", 99.9, 90.0, 90.0)]
    assert N.classify_hits(hits, AMAP)[0] == "B"                   # declared reading
    assert N.classify_hits(hits, AMAP, selfs)[0] == "B-self"        # Amendment 2
    # an independent qualifying hit further down keeps it B (or A), self-derived hits set aside
    h2 = hits + [("gtdb_r232", "GCA_000000002.1", 88.0, 30.0, 30.0)]
    assert N.classify_hits(h2, AMAP, selfs)[0] == "B"
    h3 = hits + [("gtdb_r232", "GCA_000000001.1", 88.0, 30.0, 30.0)]
    assert N.classify_hits(h3, AMAP, selfs)[:3:2] == ("A", "123.4")
    assert N.classify_hits([], AMAP, selfs)[0] == "C"


def test_provenance_archive_and_cited_ids(monkeypatch):
    ours = {"SRR5209944": "R1_A_D2", "SAMN06266236": "R1_A_D2"}
    r = N.provenance_of("Salt_Pond_x.contigs__", ours, archive="kbasemag.Salterns.group_003")
    assert r["self_derived"] == "1" and r["how"].startswith("archive")
    text = ("<DESCRIPTION>assembled from the metagenomic runs SRR5209944,SRR5468419</DESCRIPTION>"
            "<TAG>sample derived from</TAG><VALUE>SAMN06266236,SAMN06266228</VALUE>")
    monkeypatch.setattr(N, "assembly_biosample", lambda acc: ("SAMEA117305415", "uncultured Clostridia"))
    monkeypatch.setattr(N, "biosample_record", lambda bs: (text, "ena"))
    r = N.provenance_of("GCA_964393495.1", ours)
    assert r["self_derived"] == "1" and r["matched"] == "R1_A_D2" and r["biosample"] == "SAMEA117305415"
    monkeypatch.setattr(N, "biosample_record", lambda bs: ("<DESCRIPTION>isolate</DESCRIPTION>", "ena"))
    assert N.provenance_of("GCA_964393495.1", ours)["self_derived"] == "0"
    # SPIRE: the MAG's derived_from_sample; MGnify: the genome's ENA sample; unknown when neither resolves
    monkeypatch.setattr(N, "_SPIRE", {"spire_mag_01758601": "SAMN06266236", "spire_mag_2": "SAMEA1"})
    r = N.provenance_of("spire_mag_01758601", ours)
    assert r["self_derived"] == "1" and r["matched"] == "R1_A_D2" and r["how"].startswith("spire metadata")
    assert N.provenance_of("spire_mag_2", ours)["self_derived"] == "0"
    assert N.provenance_of("spire_mag_3", ours)["self_derived"] == "unknown"
    monkeypatch.setattr(N, "mgnify_sample", lambda gid: ("SAMEA114823858", ""))
    r = N.provenance_of("MGYG000492406", ours)
    assert r["self_derived"] == "0" and r["biosample"] == "SAMEA114823858"
    assert N.provenance_of("UNKNOWN_ID", ours)["self_derived"] == "unknown"
    # a catalogue member whose name gives its source run (RULE amendment 2 (c))
    r = N.provenance_of("wetland_mags_A0037/bin.002.fasta__SRR5209944", ours)
    assert r["self_derived"] == "1" and r["matched"] == "R1_A_D2"
    assert N.provenance_of("wetland_mags_A0031/bin.002.fasta__SRR11828899", ours)["self_derived"] == "0"
    assert N.provenance_of("growmag_00008/muddycreek_bin_83_mag_assembly", ours)["self_derived"] == "unknown"


def test_full_ref_ids_and_ingest(tmp_path):
    assert N.full_ref_id("gtdb.r232_new.v1.group_01242/GCF_049542295.1.fna") == "GCF_049542295.1"
    assert N.full_ref_id("atb.assembly.r0.2.batch.368_002/SAMD00555923.fa") == "SAMD00555923"
    assert N.full_ref_id("bvbrc_02925/360837.12.fna") == "360837.12"
    assert N.full_ref_id("spire_001892/spire_mag_01758601.fa") == "spire_mag_01758601"
    assert N.full_ref_id("wetland_mags_A1/bin.1.fa") == "wetland_mags_A1/bin.1"
    assert N.full_ref_id("Ga0673275_contigs.fna.gz/Ga0673275_contigs.fna.gz") == \
        "Ga0673275_contigs.fna.gz/Ga0673275_contigs"
    # a GCA hit found in the full search resolves through step 1's map like a gtdb_r232 hit
    assert N.classify_hits([("clearinghouse_all", "GCA_000000001.1", 90.0, 20.0, 20.0)], AMAP)[0] == "A"
    full = tmp_path / "full"
    (full / "hits").mkdir(parents=True)
    hdr = "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
    (full / "hits" / "x.tsv").write_text(hdr +
        "/fm/bins/m1.fa\twetland_mags_A1/bin.1.fa\t97.0\t40.0\t30.0\tm1c\tw1c\n"
        "/fm/bins/m1.fa\twetland_mags_A2/bin.1.fa\t99.0\t60.0\t50.0\tm1c\tw2c\n")
    man = tmp_path / "man.tsv"
    man.write_text("ref_file\tsha256\n/fm/bins/m1.fa\t" + "a" * 64 + "\n/fm/bins/m2.fa\t" + "b" * 64 + "\n")
    out = tmp_path / "out"
    rec = N.ingest_full(str(full), str(man), str(out))
    assert rec["pairs"] == 2 and rec["genomes"] == 2 and rec["mags_with_rows"] == 1
    hits = N._hits(str(out), "a" * 64, ["clearinghouse_all"])
    # the MAG's aligned fraction is the full search's Align_fraction_ref
    assert sorted(hits) == [("clearinghouse_all", "wetland_mags_A1/bin.1", 97.0, 40.0, 30.0),
                            ("clearinghouse_all", "wetland_mags_A2/bin.1", 99.0, 60.0, 50.0)]
    assert N._hits(str(out), "b" * 64, ["clearinghouse_all"]) == []
    assert N._archive_of(str(out), "wetland_mags_A2/bin.1") == "wetland_mags_A2"


def test_screen_bare_fasta_and_exclusion(tmp_path, monkeypatch):
    import gzip
    import json as _j
    full, out = tmp_path / "full", tmp_path / "out"
    for d in ("done", "hits", "keep/o1", "keep/o2"):
        (full / d).mkdir(parents=True)
    (out).mkdir()
    # o1: a 20 Mbp bare FASTA (kept as gzip of gzip), o2: a 3 Mbp one
    for oid, n in (("o1", 20_000_000), ("o2", 3_000_000)):
        name = f"Ga{oid}_contigs.fna.gz"
        raw = gzip.compress(b">c1\n" + b"A" * (n // 2) + b"\n>c2\n" + b"C" * (n - n // 2) + b"\n")
        (full / "keep" / oid / (name + ".gz")).write_bytes(gzip.compress(raw))
        (full / "done" / f"{oid}.json").write_text(_j.dumps(dict(object_id=oid, name=name, kind="bare_fasta",
                                                                  hit_rows=1)))
        (full / "hits" / f"{oid}.tsv").write_text("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\t"
                                                    f"Align_fraction_query\n/m.fa\t{name}/{name}\t99\t50\t1\n")
    r = N.screen_bare_fasta(str(full), str(out))
    assert r == dict(bare_fasta_with_rows=2, excluded=1, max_bp=20_000_000)
    assert N.excluded_refs(str(out)) == frozenset({"Gao1_contigs.fna.gz/Gao1_contigs"})


def test_gtdbtk_taxonomy_is_keyed_by_genome_id_of_a_member_run(tmp_path):
    # no GTDB-Tk run of the members -> no taxonomy (never a name join to another binning run)
    assert N._gtdbtk_taxonomy(str(tmp_path)) == {}
    d = tmp_path / N.GTDBTK_SUBDIR
    d.mkdir()
    (d / "gtdbtk.bac120.summary.tsv").write_text("user_genome\tclassification\n"
                                                 "nmag_0123456789abcdef\td__Bacteria;p__X\n")
    (d / "gtdbtk.ar53.summary.tsv").write_text("user_genome\tclassification\n"
                                               "nmag_fedcba9876543210\td__Archaea;p__Y\n")
    tax = N._gtdbtk_taxonomy(str(tmp_path))
    assert tax == {"nmag_0123456789abcdef": "d__Bacteria;p__X", "nmag_fedcba9876543210": "d__Archaea;p__Y"}
    assert N.genome_id("0123456789abcdef" + "0" * 48) in tax


def test_keep_rows_ids_match_ingest_full(tmp_path):
    raw = tmp_path / "skani.tsv"
    sha = "a" * 64
    raw.write_text(
        "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
        f"/k/out/keep/oid1/GCA_000000001.1.fna.gz\t/q/{sha}.fa\t97.0\t60.0\t40.0\tr\tq\n"
        f"/k/out/keep/oid1/GCA_000000001.1.fna.gz\t/q/{sha}.fa\t96.0\t61.0\t41.0\tr\tq\n"
        f"/k/out/keep/oid2/bin.1.fa.gz\t/q/{sha}.fa\t90.0\t20.0\t16.0\tr\tq\n")
    by = N.keep_rows(str(raw), {"oid1": "gtdb.r232.group_1", "oid2": "kbasemag.Salterns.group_003"})
    rows = by[sha]
    assert [r["Ref_file"] for r in rows] == ["GCA_000000001.1", "kbasemag.Salterns.group_003/bin.1"]
    # same ids as ingest_full gives the full search's Query_file; best ANI kept; MAG = query: no AF swap
    assert rows[0]["Ref_file"] == N.full_ref_id("gtdb.r232.group_1/GCA_000000001.1.fna")
    assert rows[0]["ANI"] == "97.0" and rows[0]["Align_fraction_query"] == "40.0"
    assert rows[1]["source_file"] == "kbasemag.Salterns.group_003/bin.1.fa"
    assert "clearinghouse_keep" in N.CH_CACHES


def _adopted_run(root, rel, abstained, other, k=2):
    rd = os.path.join(root, rel)
    for i in range(k + 1):
        os.makedirs(os.path.join(rd, f"iter{i}"), exist_ok=True)
    bins = os.path.join(rd, "final", "bins")
    os.makedirs(bins)
    man, rs = {"_meta": {}}, []
    for j, m in enumerate(abstained + other):
        C.write_fasta(os.path.join(bins, f"{m}.fa"), [(f"{m}|c{i}", "ACGT" * (50 + j + i)) for i in range(2)])
        man[m] = {"status": "abstained" if m in abstained else "built"}
        rs.append(dict(mag=m, keep_final="1" if j % 2 == 0 else "0", hq_final="0",
                       checkm2_completeness_final=str(60.0 + j), checkm2_contamination_final=str(1.0 + j)))
    C.write_json(os.path.join(rd, "final", "manifest.json"), man)
    C.write_tsv(os.path.join(rd, "final", "refine_summary.tsv"), rs,
                ["mag", "keep_final", "hq_final", "checkm2_completeness_final", "checkm2_contamination_final"])
    return rd


def test_collect_adopted_reads_the_adopted_runs_and_writes_only_its_out(tmp_path):
    root = str(tmp_path / "pkg")
    a = _adopted_run(root, "runs/salterns_rf/S2.rf_merged", ["S2__m.1", "S2__m.3"], ["S2__m.2"], k=3)
    b = _adopted_run(root, "runs/salterns_all/S1.combined_031", ["S1__x.9"], [], k=1)
    rows = [{"sample": "S2", "run": "runs/salterns_rf/S2.rf_merged"},
            {"sample": "S1", "run": "runs/salterns_all/S1.combined_031"}]

    def tree(d):
        return {os.path.relpath(os.path.join(p, f), d): C.sha256_file(os.path.join(p, f))
                for p, _, fs in os.walk(d) for f in fs}
    before = tree(root)
    out = str(tmp_path / "novel_mag_db_adopted")
    got = ND.collect_adopted(out, root=root, rows=rows, check=False)
    assert tree(root) == before                                     # nothing written into the runs
    assert [(r["sample"], r["mag"], r["iteration"]) for r in got] == \
        [("S1", "S1__x.9", 1), ("S2", "S2__m.1", 3), ("S2", "S2__m.3", 3)]
    q = C.read_tsv(os.path.join(out, "final", "queries.tsv"))
    assert [r["mag"] for r in q] == ["S1__x.9", "S2__m.1", "S2__m.3"] and tuple(q[0]) == ND.Q_COLS
    r = {x["mag"]: x for x in q}["S2__m.3"]
    fa = os.path.join(a, "final", "bins", "S2__m.3.fa")
    assert (r["run_dir"], r["fasta"], r["sha256"]) == (a, fa, C.sha256_file(fa))
    assert (r["keep"], r["checkm2_completeness"], r["checkm2_contamination"]) == ("0", "61.0", "2.0")
    assert int(r["bp"]) == sum(C.fasta_lengths(fa).values()) and r["n_contigs"] == "2"
    rec = C.read_json(os.path.join(out, "final", "adopted.json"))
    assert rec["runs"] == {"S1": b, "S2": a} and rec["n_queries"] == 3 and rec["verify"] is None
    with pytest.raises(ValueError, match="never"):
        ND.collect_adopted(ND.OUT, root=root, rows=rows, check=False)
    os.remove(os.path.join(a, "final", "refine_summary.tsv"))
    C.write_tsv(os.path.join(a, "final", "refine_summary.tsv"), [], ["mag"])
    with pytest.raises(ValueError, match="no final/refine_summary.tsv row"):
        ND.collect_adopted(out, root=root, rows=rows, check=False)


def test_extra_db_is_read_only_for_the_listed_queries(tmp_path):
    out = str(tmp_path)
    a, b = "aa" * 32, "bb" * 32
    cols = ("Ref_file", "Query_file", "ANI", "Align_fraction_ref", "Align_fraction_query")
    for db, sha, rows in (("gtdb_r232", a, []), ("gtdb_r232", b, []),
                          ("clearinghouse_all", a, [{"Ref_file": "SAMN1", "Query_file": a, "ANI": "97.0",
                                                     "Align_fraction_ref": "60", "Align_fraction_query": "70"}])):
        os.makedirs(os.path.join(out, "search_cache", db), exist_ok=True)
        C.write_tsv(os.path.join(out, "search_cache", db, f"{sha}.tsv"), rows, cols)
    lst = tmp_path / "listed.txt"
    lst.write_text(a + "\n")
    extra = N.read_extra(f"clearinghouse_all={lst}")
    assert extra == ("clearinghouse_all", frozenset({a}))
    # listed: the extra cache is read (and its full_ref_id ids are kept as they are)
    assert N._hits(out, a, ["gtdb_r232"], extra) == [("clearinghouse_all", "SAMN1", 97.0, 70.0, 60.0)]
    # not listed: never read, even though no file exists for it
    assert N._hits(out, b, ["gtdb_r232"], extra) == []
    assert N._hits(out, a, ["gtdb_r232"]) == []
    # a listed query without a file in the extra cache is an error, not a silent no-hit
    lst.write_text(a + "\n" + b + "\n")
    with pytest.raises(RuntimeError, match="not searched against clearinghouse_all"):
        N._hits(out, b, ["gtdb_r232"], N.read_extra(f"clearinghouse_all={lst}"))
    # a TSV with a sha256 column is read too; anything else is refused
    tsv = tmp_path / "listed.tsv"
    tsv.write_text("sample\tsha256\nS\t" + a + "\n")
    assert N.read_extra(f"x={tsv}") == ("x", frozenset({a}))
    bad = tmp_path / "bad.txt"
    bad.write_text("not-a-sha\n")
    with pytest.raises(ValueError):
        N.read_extra(f"x={bad}")
    with pytest.raises(ValueError):
        N.read_extra("x")
    assert N.read_extra(None) is None
