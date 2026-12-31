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
        C.write_json(os.path.join(out, Q.CHECKM2_RECIPE_FILE), {"recipe": Q.CHECKM2_RECIPE})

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


# ================================================================ landing 2: the greedy layout and decision B's labels
from mag_pipeline import greedy_fold as GF  # noqa: E402

GREEDY_KEY = "gkey-pool-test"
# the fake run's three built clusters as greedy genomes: fold candidates with targets in, partly in and outside the pool
FAKE_FOLDS = {"S__cluster.0000": ("fold", "genus", "S__bin.1"),            # POOLED_MQ: kept:qc_passed
              "S__cluster.0001": ("fold", "genus", "S__bin.1;S__bin.9"),   # FAILED_QC: folds (some in the pool)
              "S__cluster.0002": ("fold", "species", "S__bin.9")}          # NOT_ASSESSABLE: folds:no_pooled_target
GMAP_COLUMNS = ("cluster", "genome_key", "greedy_genome", "refs", "n_contigs", "n_read_pairs", "contigs_tie_decided",
                "fold_outcome", "fold_rank", "fold_targets", "nohit_removed_contigs", "nohit_removed_read_pairs")


def make_greedy_layout(rd, *, version=None, route=True, key=GREEDY_KEY, folds=None, build_version=None):
    """The fake run's cluster format moved to greedy/ as the greedy stage leaves it: the fragment table with the
    no-hit route column (route=False: without), summary.json (the format record: version, key), build/build.json (the
    build record: version) and greedy_map.tsv, consistent with cluster_qc.tsv (the join guard's fields: refs,
    n_contigs, n_read_pairs)."""
    import shutil
    from mag_pipeline import cpg_pool as P
    from mag_pipeline import greedy as GR
    rd = str(rd)
    g = os.path.join(rd, "greedy")
    os.makedirs(g, exist_ok=True)
    for n in ("clusters.tsv", "fragment_clusters.parquet", "synth"):
        if os.path.lexists(os.path.join(rd, "clusters", n)):
            shutil.move(os.path.join(rd, "clusters", n), os.path.join(g, n))
    p = os.path.join(g, "fragment_clusters.parquet")
    t = pq.read_table(p)
    if P.ROUTE_COLUMN in t.column_names:
        t = t.drop([P.ROUTE_COLUMN])
    if route:
        t = t.append_column(P.ROUTE_COLUMN, pa.array([None] * t.num_rows, pa.string()))
    pq.write_table(t, p)
    C.write_json(os.path.join(g, "summary.json"), {"stage": "greedy:format", "key": key,
                                                   "version": GR.VERSIONS["format"] if version is None else version})
    C.write_json(os.path.join(g, "build", "build.json"), {
        "stage": "greedy:build", "version": GR.VERSIONS["build"] if build_version is None else build_version})
    fr = t.to_pydict()
    rows = []
    for r in C.read_tsv(os.path.join(g, "clusters.tsv")):
        if r["status"] != "built":
            continue
        cl = int(r["cluster"])
        mem = [k for k, c in zip(fr["kind"], fr["cluster"]) if c == c and c is not None and int(c) == cl]
        fo, rank, tg = (folds or FAKE_FOLDS).get(r["genome_key"], ("no_match", "", ""))
        refs = C.read_json(os.path.join(g, "synth", "manifest.json"))[r["genome_key"]]["built_refs"]
        rows.append(dict(cluster=cl, genome_key=r["genome_key"], greedy_genome=f"seed.{cl}", refs=";".join(refs),
                         n_contigs=sum(k == "contig" for k in mem), n_read_pairs=sum(k != "contig" for k in mem),
                         contigs_tie_decided=0, fold_outcome=fo, fold_rank=rank, fold_targets=tg,
                         nohit_removed_contigs=0, nohit_removed_read_pairs=0))
    C.write_tsv(os.path.join(g, "greedy_map.tsv"), rows, GMAP_COLUMNS)
    return g


def _fake_qc(monkeypatch, calls=None):
    """CheckM2 and GUNC replaced by test_run_end_to_end's fakes (cluster 0 MQ, cluster 1 fails)."""
    calls = calls if calls is not None else []

    def fake_checkm2(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        calls.append(names)
        res = {"S__cluster.0000": ("55.0", "40.0", "Gradient Boost (General Model)", "3.0"),
               "S__cluster.0001": ("20.0", "18.0", "Gradient Boost (General Model)", "0.5")}
        _tsv(os.path.join(out, "out", "quality_report.tsv"),
             [dict(Name=n, Completeness_General=res[n][0], Completeness_Specific=res[n][1],
                   Completeness_Model_Used=res[n][2], Contamination=res[n][3]) for n in names],
             ["Name", "Completeness_General", "Completeness_Specific", "Completeness_Model_Used", "Contamination"])
        C.write_json(os.path.join(out, Q.CHECKM2_RECIPE_FILE), {"recipe": Q.CHECKM2_RECIPE})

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
    return calls


def _tree(root):
    """{relative path: sha256, or 'link:<target>'} of every file under root."""
    out = {}
    for dp, dns, fns in os.walk(root):
        for n in dns + fns:
            p = os.path.join(dp, n)
            if os.path.islink(p):
                out[os.path.relpath(p, root)] = f"link:{os.readlink(p)}"
            elif os.path.isfile(p):
                out[os.path.relpath(p, root)] = C.sha256_file(p)
    return out


def test_pool_qc_made_before_the_checkm2_recipe(fake_run, monkeypatch):
    """Pool CheckM2 of the same cluster bins without checkm2_recipe.json (every pool made before
    1c4c896): refused, nothing touched, while pool/manifest.json or cluster_qc.tsv used it; rerun
    alone (GUNC kept, DONE.json notes it) when the pool has not used it; force reruns both."""
    calls = _fake_qc(monkeypatch)
    gunc = []
    fake_gunc = Q.run_gunc
    monkeypatch.setattr(Q, "run_gunc", lambda inp, out, threads=16: (gunc.append(out), fake_gunc(inp, out, threads))[1])
    CP.run(str(fake_run), threads=1)
    pool = fake_run / "pool"
    rec = pool / "qc" / "checkm2" / Q.CHECKM2_RECIPE_FILE
    os.remove(rec)
    saved = {n: (pool / n).read_bytes() for n in ("manifest.json", "cluster_qc.tsv")}
    for used, other in (("manifest.json", "cluster_qc.tsv"), ("cluster_qc.tsv", "manifest.json")):
        (pool / used).write_bytes(saved[used])
        os.remove(pool / other)                                      # each record alone suffices
        before = _tree(str(fake_run))
        with pytest.raises(Q.CheckM2RecipeError, match="the pool used it"):
            CP.run(str(fake_run), threads=1)
        assert _tree(str(fake_run)) == before and (len(calls), len(gunc)) == (1, 1)
    os.remove(pool / "cluster_qc.tsv")                               # a pool cut short after its QC
    gunc_before = _tree(str(pool / "qc" / "gunc"))
    CP.run(str(fake_run), threads=1)
    assert (len(calls), len(gunc)) == (2, 1) and _tree(str(pool / "qc" / "gunc")) == gunc_before
    assert Q.checkm2_recipe_state(str(pool / "qc" / "checkm2"))[0]
    done = C.read_json(str(pool / "qc" / "DONE.json"))
    assert "made before the CheckM2 recipe" in done["checkm2_rerun"]["why"] and done["members_sha256"]
    assert (pool / "manifest.json").exists() and (pool / "cluster_qc.tsv").exists()
    CP.run(str(fake_run), threads=1)                                 # now of the recipe: reused
    assert (len(calls), len(gunc)) == (2, 1)
    os.remove(rec)
    CP.run(str(fake_run), threads=1, force=True)                     # force: both again, on purpose
    assert (len(calls), len(gunc)) == (3, 2)


def _gm(key, fo="fold", targets="M1", refs="g1", n_c="1", n_r="2"):
    return dict(cluster="0", genome_key=key, greedy_genome=f"seed.{key}", refs=refs, n_contigs=n_c, n_read_pairs=n_r,
                fold_outcome=fo, fold_rank="genus" if fo == "fold" else "", fold_targets=targets if fo == "fold" else "")


def _qc(key, outcome, refs="g1", n_c="1", n_r="2"):
    return dict(genome_key=key, built_refs=refs, n_contigs=n_c, n_read_pairs=n_r, outcome=outcome)


def test_greedy_fold_constants_follow_cluster_pool_and_taxfold():
    from mag_pipeline import taxfold as TF
    assert GF.QC_OUTCOMES == CP.OUTCOMES
    assert set(GF.FOLD_FAIL_OUTCOMES) <= set(TF.FOLD_OUTCOMES)            # taxfold.py's precedent
    assert set(GF.QC_OUTCOMES) - set(GF.FOLD_FAIL_OUTCOMES) == set(TF.POOLED)


def test_greedy_fold_labels_every_status():
    gm = [_gm("a", fo="no_match"), _gm("b"), _gm("c", targets="M1;M9"), _gm("d", targets="M9"),
          _gm("e", targets="M1"), _gm("f", fo="kept_separate:family_only")]
    qc = [_qc("a", "FAILED_QC"), _qc("b", "POOLED_HQ"), _qc("c", "FAILED_QC"), _qc("d", "FAILED_QC"),
          _qc("e", "NOT_ASSESSABLE"), _qc("f", "POOLED_MQ")]
    rows = {r["genome_key"]: r for r in GF.labels(gm, qc, {"M1", "M2"})}
    assert [r["genome_key"] for r in GF.labels(gm, qc, {"M1"})] == list("abcdef")     # greedy_map's order
    want = {"a": ("not_candidate", False, False, ""), "b": ("kept:qc_passed", True, False, "all"),
            "c": ("folds", True, True, "some"), "d": ("folds:no_pooled_target", True, True, "none"),
            "e": ("folds", True, True, "all"), "f": ("not_candidate", False, False, "")}
    for k, (status, cand, eff, tip) in want.items():
        r = rows[k]
        assert (r["fold_status"], r["fold_candidate"], r["effective_fold"], r["targets_in_pool"]) == \
            (status, cand, eff, tip), k
        assert r["folded"] == r["effective_fold"]                       # the flag the genome carries
        assert set(r) == set(GF.COLUMNS)
    c = GF.counts(list(rows.values()))
    assert c["fold_status"] == {"not_candidate": 2, "kept:qc_passed": 1, "folds": 2, "folds:no_pooled_target": 1}
    assert c["candidates"] == 4 and c["folded"] == 3 and c["folded_read_pairs"] == 6 and c["folded_contigs"] == 3
    assert c["candidates_by_qc_outcome"] == {"POOLED_HQ": 1, "FAILED_QC": 2, "NOT_ASSESSABLE": 1}
    assert GF.labels([], [], set()) == [] and GF.counts([])["fold_status"]["folds"] == 0


def test_not_assessable_follows_the_constant(monkeypatch):
    gm, qc = [_gm("e")], [_qc("e", "NOT_ASSESSABLE")]
    assert GF.labels(gm, qc, {"M1"})[0]["fold_status"] == "folds"
    monkeypatch.setattr(GF, "FOLD_FAIL_OUTCOMES", ("FAILED_QC",))
    r = GF.labels(gm, qc, {"M1"})[0]
    assert (r["fold_status"], r["effective_fold"], r["folded"]) == ("kept:qc_passed", False, False)
    monkeypatch.setattr(GF, "FOLD_FAIL_OUTCOMES", ("FAILED_QC", "too_small"))      # not a cluster-pool outcome
    with pytest.raises(ValueError, match="not cluster-pool outcomes"):
        GF.labels(gm, qc, {"M1"})


def test_targets_in_pool_and_pooled_mags():
    assert GF.targets_in_pool([], {"M1"}) == ""
    assert GF.targets_in_pool(["M1"], {"M1"}) == "all"
    assert GF.targets_in_pool(["M1", "M2"], {"M1"}) == "some"
    assert GF.targets_in_pool(["M2"], {"M1"}) == "none"
    man = {"_meta": {"source": "mag"}, "M1": {"source": "mag"}, "S__greedy.0001": {"source": "cluster_genome"},
           "M3": {"keep": True}}
    assert GF.pooled_mags(man) == {"M1"}


@pytest.mark.parametrize("what,gm,qc,match", [
    ("keys", [_gm("a")], [_qc("a", "FAILED_QC"), _qc("b", "FAILED_QC")], "other genomes"),
    ("keys", [_gm("a"), _gm("c")], [_qc("a", "FAILED_QC")], "only in greedy_map"),
    ("refs", [_gm("a", refs="g1;g2")], [_qc("a", "FAILED_QC", refs="g2;g1")], "refs for 1"),
    ("n_read_pairs", [_gm("a", n_r="5")], [_qc("a", "FAILED_QC")], "n_read_pairs for 1"),
    ("n_contigs", [_gm("a", n_c="0")], [_qc("a", "FAILED_QC")], "n_contigs for 1"),
    ("dup", [_gm("a"), _gm("a")], [_qc("a", "FAILED_QC")], "appears twice")])
def test_join_guard_refusals(what, gm, qc, match):
    with pytest.raises(GF.JoinRefused, match=match):
        GF.labels(gm, qc, {"M1"})


def test_unknown_qc_outcome_is_refused():
    with pytest.raises(ValueError, match="not one of"):
        GF.labels([_gm("a")], [_qc("a", "POOLED")], {"M1"})


def test_greedy_layout_writes_the_labels(fake_run, tmp_path, monkeypatch):
    """--clusters-subdir greedy: the pool as before (cluster_qc.tsv byte-equal to the clusters layout's on the same
    bins, the same manifest members), _meta.greedy_key, and pool/greedy_fold.tsv + .json after it."""
    import shutil
    calls = _fake_qc(monkeypatch)
    twin = tmp_path / "twin"
    shutil.copytree(fake_run, twin)
    CP.run(str(twin), threads=1)                                         # the clusters layout: no labels
    assert not os.path.exists(twin / "pool" / GF.LABELS_TSV) and not os.path.exists(twin / "pool" / GF.LABELS_JSON)
    assert "greedy_key" not in C.read_json(str(twin / "pool" / "manifest.json"))["_meta"]
    make_greedy_layout(fake_run)
    s = CP.run(str(fake_run), threads=1, clusters_subdir="greedy")
    assert calls[-1] == ["S__cluster.0000", "S__cluster.0001"]
    pool = fake_run / "pool"
    assert (pool / "cluster_qc.tsv").read_bytes() == (twin / "pool" / "cluster_qc.tsv").read_bytes()
    man, man2 = (C.read_json(str(d / "pool" / "manifest.json")) for d in (fake_run, twin))
    assert sorted(man) == sorted(man2) and man["_meta"]["greedy_key"] == GREEDY_KEY
    assert man["_meta"]["clusters_subdir"] == "greedy"
    rows = {r["genome_key"]: r for r in C.read_tsv(str(pool / GF.LABELS_TSV))}
    assert {k: r["fold_status"] for k, r in rows.items()} == {
        "S__cluster.0000": "kept:qc_passed", "S__cluster.0001": "folds", "S__cluster.0002": "folds:no_pooled_target"}
    assert {k: (r["targets_in_pool"], r["folded"]) for k, r in rows.items()} == {
        "S__cluster.0000": ("all", "0"), "S__cluster.0001": ("some", "1"), "S__cluster.0002": ("none", "1")}
    js = C.read_json(str(pool / GF.LABELS_JSON))
    assert js["greedy_key"] == GREEDY_KEY and js["fold_fail_outcomes"] == ["FAILED_QC", "NOT_ASSESSABLE"]
    assert js["inputs"]["cluster_qc.tsv"]["sha256"] == C.sha256_file(str(pool / "cluster_qc.tsv"))
    assert js["inputs"]["greedy_map.tsv"]["sha256"] == C.sha256_file(str(fake_run / "greedy" / "greedy_map.tsv"))
    assert js["counts"]["fold_status"] == {"not_candidate": 0, "kept:qc_passed": 1, "folds": 1,
                                           "folds:no_pooled_target": 1}
    assert s["fold_labels"] == js["counts"]
    assert set(C.read_tsv(str(pool / "cluster_qc.tsv"))[0]) == set(CP.TSV_COLUMNS)   # no new column
    # a clusters-layout pool after a greedy one removes the labels (they would describe another pool)
    shutil.copytree(fake_run / "greedy", fake_run / "clusters", dirs_exist_ok=True)
    CP.run(str(fake_run), threads=1)
    assert not os.path.exists(pool / GF.LABELS_TSV) and not os.path.exists(pool / GF.LABELS_JSON)


@pytest.mark.parametrize("kw,match,sub", [({"version": 1}, "greedy format version 1", "format"),
                                          ({"route": False}, "without the nohit_route column", "format"),
                                          ({"key": None}, "key None", "format"),
                                          ({"version": 1, "build_version": 1}, "greedy format version 1", "build")])
def test_greedy_layout_refuses_an_older_table(fake_run, monkeypatch, kw, match, sub):
    """The refusal names the greedy sub-stage to redo: build when build.json is older too (greedy refuses --redo
    format behind a stale build), else format."""
    calls = _fake_qc(monkeypatch)
    make_greedy_layout(fake_run, **kw)
    for dry in (True, False):
        with pytest.raises(ValueError, match=match) as e:
            CP.run(str(fake_run), threads=1, clusters_subdir="greedy", dry_run=dry)
        assert f"--redo {sub}` (or the driver's --redo greedy --args 'greedy=--redo {sub}')" in str(e.value)
    assert calls == [] and not os.path.lexists(fake_run / "pool")
    with pytest.raises(ValueError, match=match):
        CP.relabel(str(fake_run))


def test_labels_only_touches_neither_qc_nor_the_manifest(fake_run, monkeypatch):
    calls = _fake_qc(monkeypatch)
    make_greedy_layout(fake_run)
    CP.run(str(fake_run), threads=1, clusters_subdir="greedy")
    pool = fake_run / "pool"
    keep = {p: (os.stat(p).st_mtime_ns, open(p, "rb").read()) for p in
            [str(pool / "manifest.json"), str(pool / "cluster_qc.tsv"), str(pool / "REPORT.md")] +
            [os.path.join(d, f) for d, _, fs in os.walk(pool / "qc") for f in fs]}
    n_calls = len(calls)
    monkeypatch.setattr(GF, "FOLD_FAIL_OUTCOMES", ("FAILED_QC",))      # Andrew moves the rule: a relabel, no re-pool
    c = CP.relabel(str(fake_run))
    assert len(calls) == n_calls
    assert {p: (os.stat(p).st_mtime_ns, open(p, "rb").read()) for p in keep} == keep
    rows = {r["genome_key"]: r["fold_status"] for r in C.read_tsv(str(pool / GF.LABELS_TSV))}
    assert rows["S__cluster.0002"] == "kept:qc_passed" and c["fold_status"]["folds:no_pooled_target"] == 0
    assert C.read_json(str(pool / GF.LABELS_JSON))["fold_fail_outcomes"] == ["FAILED_QC"]
    # dry run: computed, nothing written
    before = (pool / GF.LABELS_TSV).read_bytes()
    monkeypatch.setattr(GF, "FOLD_FAIL_OUTCOMES", ("FAILED_QC", "NOT_ASSESSABLE"))
    assert CP.relabel(str(fake_run), dry_run=True)["fold_status"]["folds:no_pooled_target"] == 1
    assert (pool / GF.LABELS_TSV).read_bytes() == before
    # a pool of another greedy table, or the clusters layout: refused
    make_greedy_layout(fake_run, key="a newer greedy table")
    with pytest.raises(ValueError, match="run cluster-pool"):
        CP.relabel(str(fake_run))
    with pytest.raises(ValueError, match="greedy layout"):
        CP.relabel(str(fake_run), clusters_subdir="clusters")
    assert (pool / GF.LABELS_TSV).read_bytes() == before


def test_a_join_failure_leaves_no_labels(fake_run, monkeypatch):
    _fake_qc(monkeypatch)
    make_greedy_layout(fake_run)
    CP.run(str(fake_run), threads=1, clusters_subdir="greedy")
    gm_p = str(fake_run / "greedy" / "greedy_map.tsv")
    rows = C.read_tsv(gm_p)
    rows[0]["n_contigs"] = "9"
    C.write_tsv(gm_p, rows, GMAP_COLUMNS)
    with pytest.raises(GF.JoinRefused, match="n_contigs"):
        CP.run(str(fake_run), threads=1, clusters_subdir="greedy")
    assert not os.path.exists(fake_run / "pool" / GF.LABELS_TSV)
    assert not os.path.exists(fake_run / "pool" / GF.LABELS_JSON)
    with pytest.raises(GF.JoinRefused):
        CP.relabel(str(fake_run))


def test_cli_labels_only(monkeypatch):
    import argparse
    got = []
    monkeypatch.setattr(CP, "relabel", lambda run_dir, **kw: got.append(("relabel", run_dir, kw)))
    monkeypatch.setattr(CP, "run", lambda run_dir, **kw: got.append(("run", run_dir, kw["clusters_subdir"])))
    ap = argparse.ArgumentParser()
    CP.add_cli(ap.add_subparsers(dest="cmd"))
    for argv in (["cluster-pool", "--run-dir", "R", "--clusters-subdir", "greedy", "--labels-only"],
                 ["cluster-pool", "--run-dir", "R", "--clusters-subdir", "greedy"]):
        a = ap.parse_args(argv)
        a.fn(a)
    assert got == [("relabel", "R", {"clusters_subdir": "greedy", "dry_run": False}), ("run", "R", "greedy")]


# ------------------------------------------------------------------ analysis/greedy_stage/fold_labels_chain.py
def _load_script(name):
    import importlib.util
    p = os.path.join(os.path.dirname(CP.__file__), "analysis", "greedy_stage", f"{name}.py")
    spec = importlib.util.spec_from_file_location(f"_l2_{name}", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _plant_shadow(root, s, gm, qc, mags=("M1",)):
    sh = os.path.join(str(root), s, "shadow")
    C.write_tsv(os.path.join(sh, "clusters", "greedy_map.tsv"), gm, tuple(gm[0]))
    C.write_tsv(os.path.join(sh, "pool", "cluster_qc.tsv"), qc, tuple(qc[0]))
    C.write_json(os.path.join(sh, "pool", "manifest.json"),
                 {"_meta": {"clusters_subdir": "clusters"}, **{m: {"source": "mag"} for m in mags}})


def test_fold_labels_chain_labels_shadows_read_only(tmp_path):
    FL = _load_script("fold_labels_chain")
    root, out = tmp_path / "_cpg_pool", tmp_path / "out"
    _plant_shadow(root, "S1", [_gm("a"), _gm("b", targets="M9"), _gm("c", fo="no_match")],
                  [_qc("a", "FAILED_QC"), _qc("b", "NOT_ASSESSABLE"), _qc("c", "POOLED_MQ")])
    _plant_shadow(root, "S2", [_gm("a", n_r="3")], [_qc("a", "FAILED_QC")])          # join guard fails
    _plant_shadow(root, "R2A_B_H2O.v2", [_gm("a")], [_qc("a", "FAILED_QC")])         # the pilot: excluded
    os.makedirs(root / "S3" / "shadow" / "clusters")                                 # no pool yet: skipped
    before = {os.path.join(d, f): open(os.path.join(d, f), "rb").read() for d, _, fs in os.walk(root) for f in fs}
    assert FL.main(["--root", str(root), "--out", str(out)]) == 3
    assert {os.path.join(d, f): open(os.path.join(d, f), "rb").read() for d, _, fs in os.walk(root) for f in fs} == before
    assert sorted(os.listdir(out)) == ["S1.greedy_fold.tsv", "summary.json"]
    rows = {r["genome_key"]: r["fold_status"] for r in C.read_tsv(str(out / "S1.greedy_fold.tsv"))}
    assert rows == {"a": "folds", "b": "folds:no_pooled_target", "c": "not_candidate"}
    js = C.read_json(str(out / "summary.json"))
    assert list(js["samples"]) == ["S1"] and "n_read_pairs" in js["refused"]["S2"] and "S3" in js["skipped"]
    assert js["totals"]["candidates"] == 2 and js["totals"]["fold_status:folds:no_pooled_target"] == 1
    assert "R2A_B_H2O.v2" not in js["samples"] and js["excluded"] == ["R2A_B_H2O.v2"]
    assert FL.main(["--root", str(root), "--out", str(out), "--samples", "S1"]) == 0
    with pytest.raises(SystemExit, match="inside the shadows' root"):
        FL.main(["--root", str(root), "--out", str(root / "S1" / "labels")])


def test_fold_labels_chain_refuses_an_out_that_links_into_the_root(tmp_path):
    """The guard resolves symlinks: an --out that is a link into the root, or sits under one (existing or not yet),
    and a root reached through a link, are refused before anything is written."""
    FL = _load_script("fold_labels_chain")
    root = tmp_path / "_cpg_pool"
    _plant_shadow(root, "S1", [_gm("a")], [_qc("a", "FAILED_QC")])
    os.symlink(root / "S1", tmp_path / "into_shadow")                   # a link to a directory inside the root
    os.symlink(root, tmp_path / "root_link")                            # a link to the root itself
    before = {os.path.join(d, f): open(os.path.join(d, f), "rb").read() for d, _, fs in os.walk(root) for f in fs}
    for out in (tmp_path / "into_shadow", tmp_path / "into_shadow" / "labels" / "new",
                tmp_path / "root_link" / "S1" / "labels"):
        with pytest.raises(SystemExit, match="inside the shadows' root"):
            FL.main(["--root", str(root), "--out", str(out)])
    with pytest.raises(SystemExit, match="inside the shadows' root"):     # the root named through its link
        FL.main(["--root", str(tmp_path / "root_link"), "--out", str(root / "S1" / "labels")])
    after = {os.path.join(d, f): open(os.path.join(d, f), "rb").read() for d, _, fs in os.walk(root) for f in fs}
    assert after == before and not os.path.exists(root / "S1" / "labels")
    assert FL.main(["--root", str(tmp_path / "root_link"), "--out", str(tmp_path / "out")]) == 0
    assert sorted(os.listdir(tmp_path / "out")) == ["S1.greedy_fold.tsv", "summary.json"]
