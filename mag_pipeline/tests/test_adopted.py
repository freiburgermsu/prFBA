"""The cut-over table and its resolver (adopted.py; analysis/cutover_2026-12-30/PLAN.md)."""
import json
import os

import pytest

from mag_pipeline import adopted as A


def _run(root, rel, mags=(("m1", True), ("m2", False)), clusters=(("g1", False),), summary=True):
    """A synthetic run folder with the three pinned files; returns its table row."""
    d = root / rel
    (d / "final").mkdir(parents=True)
    (d / "pool").mkdir()
    (d / "final" / "manifest.json").write_text(json.dumps({"m1": {"status": "built"}}))
    (d / "final" / "refine_summary.tsv").write_text("mag\tkeep_final\nm1\t1\n")
    pool = {k: {"source": "mag", "keep": True, "hq": hq} for k, hq in mags}
    pool.update({k: {"source": "cluster_genome", "keep": True, "hq": hq} for k, hq in clusters})
    if summary:
        pool["_meta"] = {"summary": {"pool_mags": len(mags), "pool_mags_hq": sum(h for _, h in mags),
                                     "pool_clusters": len(clusters), "pool_clusters_hq": sum(h for _, h in clusters)}}
    (d / "pool" / "manifest.json").write_text(json.dumps(pool))
    return {"sample": rel.split("/")[-1].split(".")[0], "run": rel, "kind": "rf_merged",
            "pool_mags": len(mags), "pool_mags_hq": sum(h for _, h in mags), "pooled": len(clusters),
            "pooled_hq": sum(h for _, h in clusters),
            "sha256": {p: A.sha256_file(d / p) for p in A.PINNED}, "reference": "x"}


def _two(tmp_path):
    rows = (_run(tmp_path, "runs/salterns_rf/S1.rf_merged"),
            dict(_run(tmp_path, "runs/salterns_all/S2.combined_031", mags=(("a", True),), clusters=()),
                 kind="production"))
    totals = {"pool_mags": 3, "pool_mags_hq": 2, "pooled": 1, "pooled_hq": 0}
    return rows, totals


def test_table_shape():
    rows = A.ADOPTED
    assert len(rows) == 39
    assert len({r["sample"] for r in rows}) == 39
    assert [r["sample"] for r in rows if r["kind"] == "production"] == ["SF2_C_D1"]
    assert all(r["run"] == f"runs/salterns_rf/{r['sample']}.rf_merged" for r in rows if r["kind"] == "rf_merged")
    assert {k: sum(r[k] for r in rows) for k in A.COUNT_KEYS} == A.TOTALS == {
        "pool_mags": 1316, "pool_mags_hq": 514, "pooled": 7, "pooled_hq": 0}
    assert all(set(r["sha256"]) == set(A.PINNED) and all(len(v) == 64 for v in r["sha256"].values()) for r in rows)
    assert all(r["reference"].startswith("analysis/read_tie_2026-12-29/") for r in rows)


def test_resolver_paths_and_unknown_sample(tmp_path):
    rows, _ = _two(tmp_path)
    assert A.samples(rows) == ["S1", "S2"]
    assert A.run_dir("S2", root=str(tmp_path), rows=rows) == str(tmp_path / "runs/salterns_all/S2.combined_031")
    assert A.runs(root=str(tmp_path), rows=rows)["S1"] == str(tmp_path / "runs/salterns_rf/S1.rf_merged")
    with pytest.raises(A.AdoptedError, match="no current run"):
        A.run_dir("S3", root=str(tmp_path), rows=rows)
    with pytest.raises(A.AdoptedError, match="empty"):
        A.samples(())


def test_verify_match(tmp_path):
    rows, totals = _two(tmp_path)
    assert A.verify(root=str(tmp_path), rows=rows, totals=totals) == {"rows": 2, "totals": totals}


def test_verify_reports_a_changed_pinned_file(tmp_path):
    rows, totals = _two(tmp_path)
    p = tmp_path / "runs/salterns_rf/S1.rf_merged/final/refine_summary.tsv"
    p.write_text(p.read_text() + "m9\t1\n")
    with pytest.raises(A.AdoptedError, match=r"S1: final/refine_summary.tsv changed"):
        A.verify(root=str(tmp_path), rows=rows, totals=totals)


def test_verify_reports_a_missing_folder_and_a_count(tmp_path):
    rows, totals = _two(tmp_path)
    rows = (rows[0], dict(rows[1], run="runs/salterns_all/gone.combined_031"))
    with pytest.raises(A.AdoptedError) as e:
        A.verify(root=str(tmp_path), rows=rows, totals=totals)
    assert "S2: no folder" in str(e.value) and "total pool_mags 2 (expected 3)" in str(e.value)
    rows2, _ = _two(tmp_path / "b")
    with pytest.raises(A.AdoptedError, match=r"S1: pool_mags_hq 1 \(table 5\)"):
        A.verify(root=str(tmp_path / "b"), rows=(dict(rows2[0], pool_mags_hq=5), rows2[1]), totals=totals)


def test_pool_counts_by_source_and_against_summary(tmp_path):
    r = _run(tmp_path, "runs/x/S.rf_merged", mags=(("a", True), ("b", True), ("c", False)), clusters=(("g", True),))
    assert A.pool_counts(str(tmp_path / r["run"])) == {"pool_mags": 3, "pool_mags_hq": 2, "pooled": 1, "pooled_hq": 1}
    man = tmp_path / r["run"] / "pool" / "manifest.json"
    m = json.loads(man.read_text())
    m["_meta"]["summary"]["pool_mags"] = 4
    man.write_text(json.dumps(m))
    with pytest.raises(A.AdoptedError, match="summary pool_mags = 4"):
        A.pool_counts(str(tmp_path / r["run"]))
    m["_meta"]["summary"]["pool_mags"] = 3
    m["x"] = {"source": "other"}
    man.write_text(json.dumps(m))
    with pytest.raises(A.AdoptedError, match="source 'other'"):
        A.pool_counts(str(tmp_path / r["run"]))


@pytest.mark.skipif(not all(os.path.isdir(os.path.join(A.PKG, r["run"])) for r in A.ADOPTED),
                    reason="the 39 current runs are not on this machine")
def test_live_tree_verifies():
    assert A.verify()["totals"] == A.TOTALS
