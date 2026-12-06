"""Step 8b, 'V3': merge the step-8 clusters whose lead references lie in one reference
neighbourhood, then rebuild the step-9 cluster genomes from the merged clusters.

  python -m mag_pipeline cluster-merge --run-dir RUN [--threads 4] [--no-build] [--out-dir D]

Andrew, 2026-12-06 ~12:27 PM CST: "yes, make V3 production for now and explore other
non-reference methods of merging clusters on their coverage and internal likeness".

Why: at the depth of a real sample, nbhd-pre-85 splits one organism into many clusters (cluster_sim
FULL, 884,407 informative fragments: 15.94 genome-eligible clusters per organism present).
Raising the seeding threshold with depth (V1) cuts that to 2.62 but loses rare organisms (78 of
120 lead a cluster instead of 95). V3 keeps nbhd-pre-85's clusters and merges afterwards: 8.03
eligible clusters per organism, 94 organisms leading, purity 0.871 (0.873), ARI 0.730 (0.723)
(analysis/depth_rank/results/SUMMARY.md, depth_f1_r0; at 1/2 depth 6.13, 92, 0.865, 0.722).

The merge is cluster.merge_by_lead, the merge of the 'nbhd-post-85' rule, applied to the clusters
of the cluster stage: a cluster's lead genome is its first consensus reference
(consensus_clusters' order: support, mean identity, gid), and clusters whose lead genomes lie in
one ANI-85 neighbourhood (cluster.neighbourhoods over the cluster stage's own skani table) are
merged (union-find), then renumbered by size. Clusters without a reference merge with none.
cluster.py is imported read-only and not edited; this stage reads <run>/clusters/ and writes only
<run>/clusters_v3/ (or --out-dir):
  clusters.tsv, fragment_clusters.parquet (cluster.py's columns; cluster = merged id),
  synth/ (one genome per built merged cluster; keys '<sample>__clusterv3.<NNNN>'),
  summary.json (the merge record, the inputs it was made from, the calibration label).

Calibration: 'uncalibrated'. cluster_sim's pass (validation/cluster_sim CALIBRATION.json) is
bound to nbhd-pre-85 without this merge. V3's evidence is the exploratory depth-rank study on the
same FULL design, not the pre-registered validation, so a merged genome never carries the
cluster stage's label. silhouette in clusters.tsv is the mean of the members' pre-merge
silhouettes (the merge does not recompute it).

Resume: the stage is skipped when <out>/summary.json was made from the same cluster-stage output
(sha256 of clusters/work/clustering.npz and tophits.npz, the cluster stage's fingerprint) by the
same code; --redo runs it again (built genomes are kept by build_cluster_genomes' own reuse).
"""
import os
import time

import numpy as np

from . import cluster as CL
from . import common as C

STAGE = "cluster-merge"
OUT_SUBDIR = "clusters_v3"
BASE_RULE = "nbhd-pre-85"
MERGE = "v3_lead_neighbourhood"
LABEL = "nbhd-pre-85 + V3 lead-neighbourhood merge"
EVIDENCE = ("exploratory: analysis/depth_rank (cluster_sim FULL, depth_f1_r0): 8.03 eligible clusters per "
            "organism (V0 15.94), 94 organisms leading (V0 95), purity 0.871, ARI 0.730; not the "
            "pre-registered validation")


def merged_key(sample, cluster):
    return f"{sample}{C.MAG_SEP}clusterv3.{cluster:04d}"


def _code_sha():
    return C.sha256_file(os.path.abspath(__file__).replace(".pyc", ".py"))


def load_inputs(run_dir):
    """The cluster stage's stored output: (summary, th, pool, rows, labels, sil, ani edges, inputs)."""
    src = os.path.join(run_dir, "clusters")
    work = os.path.join(src, "work")
    summ_path = os.path.join(src, "summary.json")
    if not os.path.isfile(summ_path):
        raise RuntimeError(f"{summ_path} missing: the cluster stage has not finished")
    summ = C.read_json(summ_path)
    rule = (summ.get("clustering") or {}).get("rule")
    if rule != BASE_RULE:
        raise RuntimeError(f"V3 is defined on {BASE_RULE}; {src} was clustered under {rule!r}")
    cl_rec = C.read_json(os.path.join(work, "cluster.json"))
    ani_rec = C.read_json(os.path.join(work, "ani.json"))
    out = ani_rec.get("output") or {}
    if not out.get("path") or not os.path.isfile(out["path"]) \
            or C.sha256_file(out["path"]) != out.get("sha256"):
        raise RuntimeError(f"the cluster stage's skani table {out.get('path')} is missing or changed")
    th = CL._load_npz(os.path.join(work, "tophits.npz"))
    th["vocab"] = np.asarray([str(x) for x in th["vocab"]], dtype=object)
    arr = CL._load_npz(os.path.join(work, "clustering.npz"))
    pool = CL.load_pool(work)
    inputs = dict(cluster_fingerprint=cl_rec.get("fingerprint"), ani_fingerprint=ani_rec.get("fingerprint"),
                  clustering_npz_sha256=C.sha256_file(os.path.join(work, "clustering.npz")),
                  tophits_npz_sha256=C.sha256_file(os.path.join(work, "tophits.npz")),
                  ani_table=out["path"], ani_table_sha256=out["sha256"],
                  cluster_summary=summ_path, cluster_calibration=summ.get("calibration"))
    return (summ, th, pool, arr["rows"], arr["labels"].astype(np.int64), arr["sil"],
            CL.parse_skani_triangle(out["path"]), inputs)


def merge(th, rows, labels, ani_edges):
    """V3's labels and merge record (cluster.neighbourhoods + cluster.merge_by_lead)."""
    comp, nb_rec = CL.neighbourhoods(th, BASE_RULE, ani_edges=ani_edges)
    merged, rec = CL.merge_by_lead(th, rows, labels, comp)
    rec = dict(rec, n_neighbourhoods=nb_rec["n_neighbourhoods"])
    return merged, rec


def run(run_dir, *, lineage_fn=None, threads=4, build=True, out_dir=None, redo=False):
    t0 = time.time()
    run_dir = os.path.abspath(run_dir)
    out = os.path.abspath(out_dir or os.path.join(run_dir, OUT_SUBDIR))
    summ, th, pool, rows, labels, sil, edges, inputs = load_inputs(run_dir)   # refuses first
    C.check_writable(os.path.join(out, "x"))
    os.makedirs(out, exist_ok=True)
    sample = summ.get("sample") or "sample"
    code = _code_sha()
    prev_path = os.path.join(out, "summary.json")
    if not redo and os.path.isfile(prev_path):
        prev = C.read_json(prev_path)
        if prev.get("inputs") == inputs and prev.get("code_sha256") == code and prev.get("build") == build:
            C.log(f"{prev_path}: made from the same cluster output by the same code: kept", STAGE)
            return prev
    with CL.threadpool(threads):
        merged, mrec = merge(th, rows, labels, edges)
    n_before, n_after = mrec["n_clusters_kmeans"], mrec["n_clusters_merged"]
    C.log(f"{n_before} clusters -> {n_after} after merging lead genomes of one neighbourhood "
          f"({mrec['n_merge_groups']} merge groups)", STAGE)
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]])
    clusters = CL.consensus_clusters(th, rows, merged, lengths)
    calib = CL.UNCALIBRATED
    selection, statuses, keys, partial = {}, {}, {}, {}
    for cl in clusters:
        c = cl["cluster"]
        statuses[c] = CL.unbuilt_status(cl)
        if statuses[c] == "not_built":
            key = merged_key(sample, c)
            selection[key] = CL.selection_record(key, cl, lineage_fn, calibration=calib, rule=LABEL)
            keys[c] = key
    C.write_json(os.path.join(out, "selection.json"), selection)
    if build and selection:
        entries = CL.build_cluster_genomes(
            selection, os.path.join(out, "synth"), calibration=calib,
            meta_extra={"run_dir": run_dir, "rule": LABEL, "merge": MERGE,
                        "k": (summ.get("clustering") or {}).get("k"),
                        "k0": (summ.get("clustering") or {}).get("k0")})
        for c, key in list(keys.items()):
            e = entries.get(key) or {}
            st = e.get("status")
            statuses[c] = "built" if st == CL.BUILT else "build_failed"
            if st == CL.PARTIAL:
                partial[key] = dict(cluster=c, built_refs=e.get("built_refs") or [],
                                    missing_refs=e.get("missing_refs") or [])
            if st != CL.BUILT:
                keys.pop(c)
    else:
        keys = {}
    sil_by = CL.cluster_silhouettes(merged, sil)
    k0 = (summ.get("clustering") or {}).get("k0")
    crow = CL.cluster_rows(clusters, k0, sil_by, statuses, keys)
    C.write_tsv(os.path.join(out, "clusters.tsv"), crow, CL.CLUSTER_COLUMNS)
    nfrag = CL.write_fragment_table(os.path.join(out, "fragment_clusters.parquet"), pool, th, rows,
                                    merged, sample)
    st_counts, tier_counts = {}, {}
    for r in crow:
        st_counts[r["status"]] = st_counts.get(r["status"], 0) + 1
        if r["status"] in ("built", "build_failed", "not_built", "abstained"):
            tier_counts[r["tier"]] = tier_counts.get(r["tier"], 0) + 1
    pre = summ.get("consensus") or {}
    warnings = []
    if partial:
        warnings.append(f"{len(partial)} merged cluster genome(s) were built from only part of their "
                        f"consensus references: rerun cluster-merge to build them again")
    n_failed = st_counts.get("build_failed", 0) - len(partial)
    if n_failed > 0:
        warnings.append(f"{n_failed} merged cluster genome(s) failed to build: rerun with --redo")
    summary = {
        "stage": "mag_pipeline step 8b (cluster-merge, V3)", "created": C.now_ct(), "run_dir": run_dir,
        "sample": sample, "rule": LABEL, "merge": MERGE, "base_rule": BASE_RULE,
        "calibration": calib, "evidence": EVIDENCE,
        "decision": "Andrew 2026-12-06 ~12:27 PM CST: 'yes, make V3 production for now'",
        "inputs": inputs, "code_sha256": code, "build": build,
        "merge_record": {k: mrec[k] for k in ("n_clusters_kmeans", "n_clusters_merged", "n_merge_groups",
                                              "n_neighbourhoods")},
        "before": {"n_clusters": pre.get("n_clusters"), "status_counts": pre.get("status_counts"),
                   "n_genomes_built": pre.get("n_genomes_built")},
        "consensus": {"n_clusters": len(crow), "status_counts": st_counts, "tier_counts": tier_counts,
                      "n_genomes_built": st_counts.get("built", 0), "built_keys": sorted(keys.values()),
                      "partial": sorted(partial)},
        "silhouette_note": "clusters.tsv silhouette = mean of the members' pre-merge silhouettes",
        "warnings": warnings,
        "outputs": {"clusters": os.path.join(out, "clusters.tsv"),
                    "fragment_clusters": os.path.join(out, "fragment_clusters.parquet"),
                    "n_fragments": nfrag, "synth": os.path.join(out, "synth") if build else None,
                    "merge_groups": os.path.join(out, "merge_groups.json")},
        "seconds": round(time.time() - t0, 1),
        "code": C.code_provenance(),
    }
    C.write_json(os.path.join(out, "merge_groups.json"), mrec["merge_groups"])
    C.write_json(prev_path, summary)
    C.log(f"done: {len(crow)} merged clusters {st_counts}; calibration {calib}", STAGE)
    return summary


def _cli(a):
    lineage_fn = None
    if a.lineages:
        lineage_fn = C.read_json(a.lineages).get
    else:
        try:
            from . import refdb
            lineage_fn = refdb.lineage                # read-only (the cluster stage ensured them)
        except ImportError as exc:
            if not a.no_build:
                raise SystemExit(f"refdb is not available ({exc}); pass --lineages") from exc
    res = run(a.run_dir, lineage_fn=lineage_fn, threads=a.threads, build=not a.no_build,
              out_dir=a.out_dir, redo=a.redo)
    print(f"{res['merge_record']['n_clusters_kmeans']} -> {res['merge_record']['n_clusters_merged']} clusters; "
          f"{res['consensus']['status_counts']}")


def add_cli(sub):
    p = sub.add_parser(STAGE, help="step 8b (V3): merge clusters whose lead references share an ANI-85 "
                                   "neighbourhood; rebuild their genomes in clusters_v3/")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--no-build", action="store_true", help="statuses only; build no genome")
    p.add_argument("--out-dir", help=f"default <run>/{OUT_SUBDIR}")
    p.add_argument("--lineages", help="JSON {gid: lineage} instead of refdb (labels only)")
    p.add_argument("--redo", action="store_true", help="run again although the inputs are unchanged")
    p.set_defaults(fn=_cli)
