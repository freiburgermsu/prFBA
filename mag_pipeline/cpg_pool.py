"""Pool QC and clearinghouse for the greedy genomes, through the k-means genomes' own stages (Andrew, 2026-12-11
~11:10 AM CST: "apply the same clearinghouse and QC to the greedy-derived probabilistic genomes that were applied to
the k-means derived genomes").

Production step 8 stops at top hits (main 6281608), so it writes no clusters/clusters.tsv, fragment_clusters.parquet
or synth/, and neither `cluster-pool` (cluster_pool.py, decision 8) nor `clearinghouse` (clearinghouse.py) can run on
it. This module writes a greedy build (`cpg_algos run --half all`, G1m) in step 8's cluster format into a SHADOW run
directory, so that both stages run unchanged on it (main's code, `python -m mag_pipeline cluster-pool` /
`clearinghouse`), with the same bins, tools and thresholds as for the k-means clusters:

  <shadow>/run.json, final, recruit, fragments  symlinks to the real run (read only)
  <shadow>/clusters/work                        symlink to the real run's clusters/work (pool.npz, query FASTAs)
  <shadow>/clusters/clusters.tsv                cluster.CLUSTER_COLUMNS, one row per live greedy genome, status built
  <shadow>/clusters/fragment_clusters.parquet   cluster.FRAGMENT_COLUMNS, written as cluster.write_fragment_table does
  <shadow>/clusters/synth/manifest.json         the genomes' references; objects deferred (below)
  <shadow>/clusters/greedy_map.tsv              cluster id <-> greedy genome, fold_genus outcome, member counts
  <shadow>/clusters/summary.json                inputs and counts

Mapping (fixed before any QC ran):
* Genomes: genomes.tsv rows of class `seed` that are alive, in the build's order; cluster id = that rank, genome key
  `<sample>__greedy.NNNN`. MAG targets are not genomes here (they are QC'd as MAGs in final/).
* Members: each fragment's largest-weight target in assignment.parquet, ties to the first row as the build orders
  them (cpg_algos' own idiom: sort by fid, then weight descending; keep the first). A fragment whose target is a MAG,
  and a fragment the build left unassigned, belongs to no genome. One bin per contig, as with k-means.
* The fold: the bins are taken BEFORE the genus fold (fold_genus.tsv), and the fold outcome is carried as a column
  of greedy_map.tsv. QC does not change the fold. In the k-means order a pooled cluster was never folded; a genome
  that both passes QC and folds is reported for Andrew, not resolved here.
* Status, n_tophits, best_gid, best_identity: step 8's top hits (tophits.npz), with step 8's words: `clustered`
  (informative, in a genome), `unclustered` (informative, in none), `no_hit`, `uninformative`. A fragment step 8 calls
  no_hit or uninformative but the build placed (on a greedy genome or a MAG target) keeps both roles: QC member and
  clearinghouse query (counted in summary.json; pilot: 60 on greedy genomes, 5,291 on MAG targets).
* Genome objects: cluster-pool QCs a genome on its member-contig bin only and needs no object. The objects are
  deferred (synth manifest `object_status: deferred`, genome_path null); `cpg_pool objects` builds them later.

The clearinghouse searches step 8's `no_hit` fragments, which no clustering changes: the same set as under k-means
(checked by `compare` when the k-means fragment table exists).

  python -m mag_pipeline.cpg_pool shadow  --run-dir R --build B --tophits T --shadow S
  python -m mag_pipeline.cpg_pool compare --shadow S --kmeans-run R   # after cluster-pool and clearinghouse export ran
                                                                      # on S; copies the k-means reads profile when the
                                                                      # no-hit pairs are identical (rerun summarize after)

Read only on the run dir and the build; writes only under --shadow.
"""
import argparse
import collections
import json
import os

import numpy as np

from . import common as C
# step 8's formats, from cluster (the greedy stage's code move, 2026-12-15; the values are those this module copied)
from .cluster import FRAGMENT_STATUS, KIND_NAMES, STATUS_UNCLUSTERED, TH_NO_HIT, TH_OK, TH_UNINFORMATIVE  # noqa: F401

STAGE = "cpg_pool"
LINKS = ("run.json", "final", "recruit", "fragments")
CLUSTER_FORMAT = ("fragment_clusters.parquet", "clusters.tsv", "synth/manifest.json", "greedy_map.tsv")


def log(msg):
    C.log(msg, STAGE)


def hard_labels(fid, target, w):
    """{fid: target} by the build's own rule (sort by fid, weight descending, stable; first row wins), and the fids
    whose largest weight is shared by two or more targets (decided by that order)."""
    import pandas as pd
    df = pd.DataFrame(dict(fid=np.asarray(fid, np.int64), target=np.asarray(target, object),
                           w=np.asarray(w, np.float64)))
    top = df.sort_values(["fid", "w"], ascending=[True, False], kind="stable").drop_duplicates("fid")
    mx = df.groupby("fid").w.transform("max")
    n_at_max = df[df.w == mx].groupby("fid").size()
    tied = set(n_at_max[n_at_max >= 2].index.tolist())
    return dict(zip(top.fid.tolist(), top.target.tolist())), tied


def live_genomes(genomes_rows):
    """Live greedy genomes in build order: [(name, refs)]."""
    out = []
    for r in genomes_rows:
        if r["cls"] == "seed" and str(r["alive"]).lower() == "true":
            out.append((r["genome"], [x for x in str(r["refs"]).split(";") if x]))
    return out


def _link(src, dst):
    if os.path.lexists(dst):
        if os.path.islink(dst) and os.readlink(dst) == src:
            return
        raise FileExistsError(f"{dst} exists and is not a link to {src}")
    os.symlink(src, dst)


def _check_inputs(run_dir, build, tophits):
    need = [os.path.join(build, f) for f in ("genomes.tsv", "assignment.parquet", "fold_genus.tsv")]
    need += [tophits, os.path.join(run_dir, "clusters", "work", "pool.npz"), os.path.join(run_dir, "run.json")]
    missing = [p for p in need if not os.path.isfile(p)]
    if missing:                                       # before anything is written
        raise FileNotFoundError(f"missing inputs: {missing}")


def shadow(run_dir, build, tophits, out, *, sample=None):
    run_dir, build, out = (os.path.abspath(p) for p in (run_dir, build, out))
    _check_inputs(run_dir, build, tophits)
    sample = sample or C.read_json(os.path.join(run_dir, "run.json"))["sample"]
    cl_dir = os.path.join(out, "clusters")
    os.makedirs(os.path.join(cl_dir, "synth"), exist_ok=True)
    for x in LINKS:
        _link(os.path.join(run_dir, x), os.path.join(out, x))
    _link(os.path.join(run_dir, "clusters", "work"), os.path.join(cl_dir, "work"))
    counts = write_cluster_format(run_dir, build, tophits, cl_dir, sample)
    C.write_json(os.path.join(cl_dir, "summary.json"), dict(
        stage="cpg_pool shadow", created=C.now_ct(), sample=sample, run_dir=run_dir, build=build,
        tophits=os.path.abspath(tophits), counts=counts, code=C.code_provenance(),
        inputs={p: C.file_stamp(os.path.join(build, p)) for p in ("genomes.tsv", "assignment.parquet", "fold_genus.tsv")}))
    log(f"shadow {out}: {json.dumps(counts)}")
    return counts


def write_cluster_format(run_dir, build, tophits, cl_dir, sample, *, calibration=None):
    """A greedy build in step 8's cluster format, written into cl_dir (CLUSTER_FORMAT: fragment_clusters.parquet,
    clusters.tsv, synth/manifest.json, greedy_map.tsv; the mapping in the module docstring); returns the counts.
    shadow() writes them into <shadow>/clusters and adds its summary.json; the greedy stage (greedy.py, format)
    writes them into a temporary it publishes as greedy/, with calibration (each manifest entry's 'calibration',
    as cluster.build_cluster_genomes writes it; shadow() writes none)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    run_dir, build, cl_dir = (os.path.abspath(p) for p in (run_dir, build, cl_dir))
    _check_inputs(run_dir, build, tophits)
    if not sample:
        raise ValueError("write_cluster_format: no sample (the genome keys are <sample>__greedy.NNNN)")
    os.makedirs(os.path.join(cl_dir, "synth"), exist_ok=True)
    pool = np.load(os.path.join(run_dir, "clusters", "work", "pool.npz"), allow_pickle=False)
    nc, nr = len(pool["contig_names"]), len(pool["read_ordinal"])
    n = nc + nr
    th = np.load(tophits, allow_pickle=True)
    status = np.asarray(th["status"])
    if len(status) != n:
        raise ValueError(f"{tophits}: {len(status):,} fragments, pool.npz has {n:,}")

    g_rows = C.read_tsv(os.path.join(build, "genomes.tsv"))
    live = live_genomes(g_rows)
    cid = {name: i for i, (name, _) in enumerate(live)}
    width = max(4, len(str(max(len(live) - 1, 0))))
    key = {name: f"{sample}__greedy.{i:0{width}d}" for name, i in cid.items()}
    fold = {r["genome"]: r for r in C.read_tsv(os.path.join(build, "fold_genus.tsv"))}

    asg = pq.read_table(os.path.join(build, "assignment.parquet")).to_pandas()
    if len(asg) and (asg.fid.min() < 0 or asg.fid.max() >= n):
        raise ValueError("assignment fids outside the pool")
    lab, tied = hard_labels(asg.fid.to_numpy(), asg.target.to_numpy(), asg.w.to_numpy())
    cluster = np.full(n, -1, np.int64)
    to_mag = 0
    for f, t in lab.items():
        c = cid.get(t)
        if c is None:
            to_mag += 1
            continue
        cluster[f] = c
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]]).astype(np.int64)
    is_contig = np.arange(n) < nc

    # fragment table, as cluster.write_fragment_table writes it
    vocab = np.asarray([str(x) for x in th["vocab"]], dtype=object)
    bg, bid = np.asarray(th["best_g"]), np.asarray(th["best_id"], np.float64)
    names = [str(x) for x in pool["contig_names"]] + [f"{sample}__reads{C.SEP}{int(o)}" for o in pool["read_ordinal"]]
    stn = [STATUS_UNCLUSTERED if (s == TH_OK and c < 0) else FRAGMENT_STATUS[int(s)] for s, c in zip(status, cluster)]
    # a fragment step 8 calls no_hit can still be placed by the build, on a greedy genome or on a MAG target: the
    # build's hits.npz holds rows that step 8's top-hit status does not score (MAG targets: the MAG-target map; greedy
    # genomes, pilot: step-8-map rows on run targets, cause not established). It keeps the build's membership (QC) and
    # step 8's status (the clearinghouse), and both kinds are counted.
    off_status = (status != TH_OK) & (cluster >= 0)
    on_mag = np.zeros(n, bool)
    for f, t in lab.items():
        if t not in cid:
            on_mag[f] = True
    off_mag = (status != TH_OK) & on_mag
    tbl = pa.table({
        "fragment": pa.array(names, pa.string()),
        "kind": pa.array([KIND_NAMES[0] if c else KIND_NAMES[1] for c in is_contig], pa.string()),
        "length": pa.array(lengths, pa.int64()),
        "cluster": pa.array(cluster.astype(np.int32), pa.int32(), mask=cluster < 0),
        "n_tophits": pa.array(np.asarray(th["n_top"]).astype(np.int32), pa.int32()),
        "best_gid": pa.array([str(vocab[x]) if x >= 0 else None for x in bg], pa.string()),
        "best_identity": pa.array(np.round(bid, 6), pa.float64(), mask=np.isnan(bid)),
        "status": pa.array(stn, pa.string())})
    tmp = os.path.join(cl_dir, f"fragment_clusters.parquet.tmp.{os.getpid()}")
    pq.write_table(tbl, tmp, compression="zstd")
    os.replace(tmp, os.path.join(cl_dir, "fragment_clusters.parquet"))

    # clusters.tsv, synth manifest, greedy_map
    m_n = np.bincount(cluster[cluster >= 0], minlength=len(live))
    m_bp = np.bincount(cluster[cluster >= 0], weights=lengths[cluster >= 0], minlength=len(live))
    m_c = np.bincount(cluster[(cluster >= 0) & is_contig], minlength=len(live))
    tied_arr = np.zeros(n, bool)
    tied_arr[list(tied)] = True
    m_tie_c = np.bincount(cluster[(cluster >= 0) & is_contig & tied_arr], minlength=len(live))
    cols = ("cluster", "n_members", "bp", "k0", "silhouette", "top_gids", "supports", "tier", "n_consensus",
            "genome_key", "status")
    rows, man, gmap = [], {}, []
    for name, refs in live:
        i = cid[name]
        fr = fold.get(name) or {}
        rows.append(dict(cluster=i, n_members=int(m_n[i]), bp=int(m_bp[i]), k0="", silhouette="",
                         top_gids=";".join(refs), supports="", tier=fr.get("tier", ""), n_consensus=len(refs),
                         genome_key=key[name], status="built"))
        man[key[name]] = dict(status="built", object_status="deferred", tier=fr.get("tier"), built_refs=refs,
                              genomes=refs, genome_path=None, genome_object_path=None, greedy_genome=name,
                              note="greedy genome (cpg_algos G1m); object deferred: cluster-pool reads member contigs only")
        if calibration is not None:
            man[key[name]]["calibration"] = calibration
        gmap.append(dict(cluster=i, genome_key=key[name], greedy_genome=name, refs=";".join(refs),
                         n_contigs=int(m_c[i]), n_read_pairs=int(m_n[i] - m_c[i]), contigs_tie_decided=int(m_tie_c[i]),
                         fold_outcome=fr.get("outcome", ""), fold_rank=fr.get("fold_rank", ""),
                         fold_targets=fr.get("fold_targets", "")))
    C.write_tsv(os.path.join(cl_dir, "clusters.tsv"), rows, cols)
    C.write_json(os.path.join(cl_dir, "synth", "manifest.json"), man)
    C.write_tsv(os.path.join(cl_dir, "greedy_map.tsv"), gmap, tuple(gmap[0]) if gmap else ("cluster",))
    counts = dict(fragments=int(n), contigs=int(nc), read_pairs=int(nr),
                  status=dict(collections.Counter(stn)),
                  genomes=len(live), genomes_with_contigs=int((m_c > 0).sum()),
                  contigs_in_genomes=int(m_c.sum()), contig_bp_in_genomes=int(lengths[(cluster >= 0) & is_contig].sum()),
                  read_pairs_in_genomes=int(m_n.sum() - m_c.sum()),
                  assigned_to_mag_targets=int(to_mag),
                  contigs_to_mag_targets=int(sum(1 for f, t in lab.items() if f < nc and t not in cid)),
                  tie_decided=int(len(tied)), contigs_tie_decided=int(sum(1 for f in tied if f < nc)),
                  genomes_folding=sum(1 for g in gmap if g["fold_rank"]),
                  on_mag_targets_but_not_informative=dict(collections.Counter(
                      f"{FRAGMENT_STATUS[int(status[i])]}:{'contig' if i < nc else 'read_pair'}"
                      for i in np.flatnonzero(off_mag))),
                  in_genomes_but_not_informative=dict(collections.Counter(
                      f"{FRAGMENT_STATUS[int(status[i])]}:{'contig' if i < nc else 'read_pair'}"
                      for i in np.flatnonzero(off_status))))
    return counts


def compare(shadow_dir, kmeans_run):
    """The greedy pool against the k-means pool of the same run, and the no-hit sets of both fragment tables."""
    import pyarrow.parquet as pq
    out = {}
    for lab, d in (("kmeans", kmeans_run), ("greedy", shadow_dir)):
        m = C.read_json(os.path.join(d, "pool", "manifest.json"))
        out[lab] = dict(summary=m["_meta"]["summary"])
        t = pq.read_table(os.path.join(d, "clusters", "fragment_clusters.parquet"),
                          columns=["fragment", "status"]).to_pydict()
        out[lab]["no_hit"] = {f for f, s in zip(t["fragment"], t["status"]) if s == "no_hit"}
    a, b = out["kmeans"].pop("no_hit"), out["greedy"].pop("no_hit")
    out["no_hit"] = dict(kmeans=len(a), greedy=len(b), both=len(a & b), only_kmeans=len(a - b), only_greedy=len(b - a),
                         identical=a == b)
    for lab, d in (("kmeans", kmeans_run), ("greedy", shadow_dir)):
        p = os.path.join(d, "clearinghouse", "export.json")
        if os.path.isfile(p):
            e = C.read_json(p)
            out[lab]["clearinghouse_export"] = dict(contigs_sha256=e["contigs_sha256"], reads_sha256=e["reads_sha256"],
                                                    contigs=e["contigs"]["n"], read_pairs=e["read_pairs"]["n"])
    ge, ke = out["greedy"].get("clearinghouse_export"), out["kmeans"].get("clearinghouse_export")
    if ge and ke:
        out["clearinghouse_queries_identical"] = dict(contigs=ge["contigs_sha256"] == ke["contigs_sha256"],
                                                      reads=ge["reads_sha256"] == ke["reads_sha256"])
    # identical no-hit pairs: the k-means run's sylph profile is the greedy one too (sylph sees only those pairs)
    if out.get("clearinghouse_queries_identical", {}).get("reads"):
        import shutil
        src = os.path.join(kmeans_run, "clearinghouse", "reads")
        dst = os.path.join(shadow_dir, "clearinghouse", "reads")
        got = []
        for f in ("profile_gtdb_r232.tsv", "profile_gtdb_r232.json"):
            if os.path.isfile(os.path.join(src, f)) and not os.path.exists(os.path.join(dst, f)):
                shutil.copy2(os.path.join(src, f), os.path.join(dst, f))
                got.append(f)
        out["reads_profile_reused_from_kmeans"] = got
    C.write_json(os.path.join(shadow_dir, "compare_kmeans.json"), out)
    log(json.dumps(out)[:2000])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("shadow")
    s.add_argument("--run-dir", required=True)
    s.add_argument("--build", required=True, help="a cpg_algos --half all build dir (genomes.tsv, assignment.parquet, "
                                                  "fold_genus.tsv)")
    s.add_argument("--tophits", required=True, help="step 8's tophits.npz the build used")
    s.add_argument("--shadow", required=True)
    c = sub.add_parser("compare")
    c.add_argument("--shadow", required=True)
    c.add_argument("--kmeans-run", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "shadow":
        shadow(a.run_dir, a.build, a.tophits, a.shadow)
    else:
        compare(a.shadow, a.kmeans_run)


if __name__ == "__main__":
    main()
