"""cluster_merge (V3): reproduces analysis/depth_rank's V3 on the validated cluster_sim FULL run
(read-only; skipped without it), refuses other rules, and keeps its output on an unchanged input."""
import json
import os
import shutil
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
from mag_pipeline import cluster as CL  # noqa: E402
from mag_pipeline import cluster_merge as M  # noqa: E402

FULL = os.path.join(HERE, "..", "validation", "cluster_sim", "work", "full")
need_full = pytest.mark.skipif(not os.path.isfile(os.path.join(FULL, "run", "clusters", "work", "clustering.npz")),
                               reason="cluster_sim FULL run not present")


def test_key_is_distinct_from_the_cluster_stage():
    assert M.merged_key("S", 7) == "S__clusterv3.0007" != CL.genome_key("S", 7)


@need_full
def test_reproduces_depth_rank_v3(tmp_path):
    lin = os.path.join(FULL, "lineages.json")
    s = M.run(os.path.join(FULL, "run"), lineage_fn=json.load(open(lin)).get, build=False,
              out_dir=str(tmp_path / "v3"), threads=2)
    # analysis/depth_rank/results/depth_f1_r0.json V3: 1,032 clusters, 964 eligible
    assert s["merge_record"]["n_clusters_kmeans"] == 2203
    assert s["merge_record"]["n_clusters_merged"] == 1032
    assert s["consensus"]["status_counts"] == {"not_built": 964, "too_small": 68}
    assert s["calibration"] == CL.UNCALIBRATED
    # depth_rank's own construction of V3 gives the same partition
    summ, th, pool, rows, labels, sil, edges, _ = M.load_inputs(os.path.join(FULL, "run"))
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]])
    comp, _ = CL.neighbourhoods(th, "nbhd-pre-85", ani_edges=edges)
    gi = {str(g): i for i, g in enumerate(th["vocab"])}
    lead = np.array([comp[gi[c["refs"][0]["genome_id"]]] if c["refs"] else -(i + 1)
                     for i, c in enumerate(CL.consensus_clusters(th, rows, labels, lengths))])
    dr = np.unique(lead, return_inverse=True)[1][labels]
    mine, _ = M.merge(th, rows, labels, edges)
    pairs = set(zip(dr.tolist(), mine.tolist()))
    assert len(pairs) == len(set(dr.tolist())) == len(set(mine.tolist()))   # a bijection of labels
    # unchanged input + same code: kept
    t = os.path.getmtime(tmp_path / "v3" / "summary.json")
    M.run(os.path.join(FULL, "run"), lineage_fn=None, build=False, out_dir=str(tmp_path / "v3"))
    assert os.path.getmtime(tmp_path / "v3" / "summary.json") == t


def test_refuses_other_rules(tmp_path):
    run = tmp_path / "run"
    os.makedirs(run / "clusters" / "work")
    with open(run / "clusters" / "summary.json", "w") as fh:
        json.dump({"clustering": {"rule": "genome"}}, fh)
    with pytest.raises(RuntimeError, match="defined on nbhd-pre-85"):
        M.run(str(run), build=False)
    shutil.rmtree(run / "clusters")
    with pytest.raises(RuntimeError, match="has not finished"):
        M.run(str(run), build=False)
