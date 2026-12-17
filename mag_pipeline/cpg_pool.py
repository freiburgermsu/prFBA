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
  and a fragment the build left unassigned, belongs to no genome. One bin per contig, as with k-means. Under the
  no-hit rules (format version 2, below) a fragment step 8 calls no_hit is a member of no genome either (B1).
* The fold: the bins are taken BEFORE the genus fold (fold_genus.tsv), and the fold outcome is carried as a column
  of greedy_map.tsv. This module applies no fold. Decision B (Andrew 2026-12-16: "build greedy genomes and only fold
  them if they fail QC"; folds are labels): cluster-pool labels each genome after its QC in pool/greedy_fold.tsv
  (greedy_fold.py): a fold candidate folds only when its QC fails (FAILED_QC or NOT_ASSESSABLE), a candidate that
  passes QC is kept, and a folded genome is only flagged (kept, nothing removed or re-credited).
* Status, n_tophits, best_gid, best_identity: step 8's top hits (tophits.npz), with step 8's words: `clustered`
  (informative, in a genome), `unclustered` (informative, in none), `no_hit`, `uninformative`. Format version 1
  (shadow()'s default, taxfold's chain): a fragment step 8 calls no_hit or uninformative but the build placed (on a
  greedy genome or a MAG target) keeps both roles, QC member and clearinghouse query (counted in summary.json; pilot:
  60 on greedy genomes, 5,291 on MAG targets).
* Genome objects: cluster-pool QCs a genome on its member-contig bin only and needs no object. The objects are
  deferred (synth manifest `object_status: deferred`, genome_path null); `cpg_pool objects` builds them later.

The no-hit rules (nohit_rules=True; the greedy stage's format version 2, Andrew 2026-12-16 12:26 PM CST "yes, A1" and
"yes, B1"; shadow() only with --nohit-rules). Why they are needed: step 8 calls a fragment no_hit when its best
step-8 score is <= 0 (cluster.decide_tophits), while the build's hits (cpg_assign.build_hits) keep every alignment
row with matched bases > 0, so the build can place a fragment step 8 found nothing for. `status` keeps step 8's word
(no_hit); a new column nohit_route (null unless status is no_hit) says what became of it (ROUTES):
  residual                  placed on nothing (or on a genome that is not a live greedy genome or a MAG target): a
                            clearinghouse query, as in version 1
  residual_from_greedy      B1: placed on a greedy genome; its membership there is removed (genome rows and keys stay,
                            a genome left with no members stays 'built' and cluster-pool scores it NOT_ASSESSABLE).
                            Still a clearinghouse query. Every per-genome count is after the removal
  a1_credited               A1: placed on a MAG target (genomes.tsv class 'mag') and its alignment to that MAG's own
                            sequences clears the bar: credited to the MAG as a separate, flagged count (credit kind
                            A1_CREDIT_KIND in mag_credit.tsv, never step 6's RECRUITED or CLUSTER_CREDIT) and left out
                            of the clearinghouse queries (CLEARINGHOUSE_SKIP_ROUTES)
  residual_mag_below_bar    placed on a MAG target, below the bar (a fragment with no own-MAG alignment row is below)
  residual_mag_no_bar       placed on a MAG target with no bar to judge it by (read pairs when A1_PAIR_BAR is None;
                            any fragment when no hits are given)
  residual_mag_gate_reverted  a contig that clears the bar but that recruit-qc's gate reverted from that same MAG
                            (step 6 status GATE_REVERTED, same MAG), when A1_EXCLUDE_GATE_REVERTED is on
A1's evidence is the build's own: hits.npz rows of source 1 (the MAG-target alignment) whose genome is the placed MAG
itself (not its grouped step-1 references, not step 8's rows), matched bases m and alignment columns c summed per
(fragment, MAG), which is the build's Hc entry. A contig clears the bar when c >= A1_CONTIG_MIN_COLS (and m >=
A1_CONTIG_MIN_IDENTITY x c when that floor is set); a read pair when A1_PAIR_BAR = (cov, id) is set and c >= cov x L
and m >= id x c, L the pair's length in pool.npz (both mates). A tie-decided hard label is credited to the build-order
winner and flagged. Two more outputs: a1_fragments.parquet (every MAG-placed no-hit fragment with its evidence and
route) and mag_credit.tsv (one row per MAG target, zeros included). The bar values are A1_* constants read at call
time (a1_params); they live in a1_bar.py, outside the code digests, so a flip of one constant there is one change
of the greedy format key (`greedy --redo format`), with no VERSIONS bump.

The clearinghouse searches step 8's `no_hit` fragments, which no clustering changes: the same set as under k-means
(checked by `compare` when the k-means fragment table exists); under the no-hit rules minus the A1-credited ones.

  python -m mag_pipeline.cpg_pool shadow  --run-dir R --build B --tophits T --shadow S [--nohit-rules --hits H]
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
# ---- the no-hit rules (format version 2; module docstring). Each bar value is ONE constant of a1_bar.py (outside
# the code digests), re-exported here and read at call time (a1_params) by the greedy stage's key (greedy.spec_format)
# and by the writer: a flip edits a1_bar.py only and costs `greedy --redo format`.
from .a1_bar import A1_CONTIG_MIN_COLS, A1_CONTIG_MIN_IDENTITY, A1_EXCLUDE_GATE_REVERTED, A1_PAIR_BAR  # noqa: E402,F401
A1_CREDIT_KIND = "a1_placed_nohit"   # mag_credit.tsv's credit_kind: never step 6's RECRUITED / CLUSTER_CREDIT
ROUTE_COLUMN = "nohit_route"
ROUTE_RESIDUAL, ROUTE_FROM_GREEDY, ROUTE_CREDITED = "residual", "residual_from_greedy", "a1_credited"
ROUTE_BELOW_BAR, ROUTE_NO_BAR, ROUTE_GATE_REVERTED = ("residual_mag_below_bar", "residual_mag_no_bar",
                                                      "residual_mag_gate_reverted")
ROUTES = (ROUTE_RESIDUAL, ROUTE_FROM_GREEDY, ROUTE_CREDITED, ROUTE_BELOW_BAR, ROUTE_NO_BAR, ROUTE_GATE_REVERTED)
CLEARINGHOUSE_SKIP_ROUTES = (ROUTE_CREDITED,)      # no clearinghouse query: credited to its MAG
NOHIT_FORMAT = ("a1_fragments.parquet", "mag_credit.tsv")    # written only under the no-hit rules
# step 6's per-contig statuses, gated (recruit.py: recruit-qc rewrites RECRUITED rows of a MAG its gate reverts to
# GATE_REVERTED, mag kept); the value is recruit.GATE_REVERTED's (a test checks; recruit is not imported here)
GATE_STATUS_TABLE = os.path.join("recruit", "contig_assignments.tsv")
GATE_REVERTED = "GATE_REVERTED"
A1_FRAGMENT_COLUMNS = ("fragment", "kind", "length", "mag", "w", "tie_decided", "m", "c", "identity", "coverage",
                       "gate_reverted_same_mag", ROUTE_COLUMN)
MAG_CREDIT_COLUMNS = ("mag", "credit_kind", "contigs_credited", "contig_bp_credited", "aligned_cols_credited",
                      "read_pairs_credited", "read_pair_bp_credited", "contigs_below_bar", "read_pairs_below_bar",
                      "contigs_no_bar", "read_pairs_no_bar", "contigs_gate_reverted", "contigs_no_own_alignment",
                      "read_pairs_no_own_alignment", "credited_tie_decided", "contig_min_cols",
                      "contig_min_identity", "exclude_gate_reverted", "pair_min_coverage", "pair_min_identity")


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


def a1_params():
    """The A1 bar from the module constants, read now (so a monkeypatched or edited constant is what both the greedy
    format key and the writer see), JSON-able: {contig_min_cols, contig_min_identity, exclude_gate_reverted,
    pair_bar: [cov, id] or None}."""
    return check_a1(dict(contig_min_cols=A1_CONTIG_MIN_COLS, contig_min_identity=A1_CONTIG_MIN_IDENTITY,
                         exclude_gate_reverted=bool(A1_EXCLUDE_GATE_REVERTED),
                         pair_bar=None if A1_PAIR_BAR is None else [float(x) for x in A1_PAIR_BAR]))


def check_a1(a1):
    """a1 (a1_params' shape) validated; ValueError on an unknown key or a value out of range."""
    want = {"contig_min_cols", "contig_min_identity", "exclude_gate_reverted", "pair_bar"}
    if set(a1) != want:
        raise ValueError(f"A1 parameters {sorted(a1)}, expected {sorted(want)}")
    if not (isinstance(a1["contig_min_cols"], (int, float)) and a1["contig_min_cols"] > 0):
        raise ValueError(f"A1 contig_min_cols {a1['contig_min_cols']!r}: a positive number")
    if a1["contig_min_identity"] is not None and not 0 < a1["contig_min_identity"] <= 1:
        raise ValueError(f"A1 contig_min_identity {a1['contig_min_identity']!r}: None or in (0, 1]")
    pb = a1["pair_bar"]
    if pb is not None and not (len(pb) == 2 and all(0 < x <= 1 for x in pb)):
        raise ValueError(f"A1 pair_bar {pb!r}: None or (min coverage, min identity), each in (0, 1]")
    return a1


def gate_reverted_pairs(run_dir):
    """{(contig, mag)} of step 6's GATE_REVERTED rows (recruit/contig_assignments.tsv: recruit-qc's gate reverted the
    MAG, so the contig it had recruited went back to the pool), or None when the table is missing."""
    p = os.path.join(run_dir, GATE_STATUS_TABLE)
    if not os.path.isfile(p):
        return None
    return {(r["contig"], r["mag"]) for r in C.read_tsv(p) if r["status"] == GATE_REVERTED}


def a1_evidence(hits_path, fids, mags):
    """A1's evidence, the build's own: for each fid (pool index: contigs, then read pairs) and the MAG it was placed
    on, the sums of m (matched bases) and c (alignment columns) over hits.npz rows of source 1 (the MAG-target
    alignment, cpg_prod.cmd_hits) whose genome is that MAG itself (cpg_assign.build_hits stores one row per fragment and
    genome, read-pair mates merged; the build's Hc sums duplicates the same way). A fid with no such row gets (0, 0):
    a placement made through a grouped step-1 reference or a step-8 row has no own-MAG evidence. Returns float64
    arrays aligned with fids. Masks the arrays to source 1 and the given fids before anything else (hits.npz holds
    tens of millions of rows)."""
    fids = np.asarray(fids, np.int64)
    m_out, c_out = np.zeros(len(fids)), np.zeros(len(fids))
    if not len(fids):
        return m_out, c_out
    with np.load(hits_path, allow_pickle=False) as z:
        gid = {str(x): i for i, x in enumerate(z["vocab"])}
        sel = np.flatnonzero(z["s"] == 1)
        f1 = z["f"][sel]
        nmax = int(max(fids.max(), f1.max() if len(f1) else -1)) + 1
        pos = np.full(nmax, -1, np.int64)
        pos[fids] = np.arange(len(fids))
        want = np.asarray([gid.get(t, -1) for t in mags], np.int64)
        p1 = pos[f1]
        keep = p1 >= 0
        sel, p1 = sel[keep], p1[keep]
        del f1, pos, keep
        g1 = z["g"][sel]
        own = g1 == want[p1]
        sel, p1 = sel[own], p1[own]
        np.add.at(m_out, p1, z["m"][sel].astype(np.float64))
        np.add.at(c_out, p1, z["c"][sel].astype(np.float64))
    return m_out, c_out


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


def shadow(run_dir, build, tophits, out, *, sample=None, nohit_rules=False, hits=None):
    """The cluster format of a build in a shadow run directory (module docstring). nohit_rules (default off, so
    taxfold's chain call, run_sample.sh, writes format version 1 unchanged) applies B1, the routes and A1 with the
    build's hits.npz (hits)."""
    run_dir, build, out = (os.path.abspath(p) for p in (run_dir, build, out))
    _check_inputs(run_dir, build, tophits)
    if nohit_rules and hits and not os.path.isfile(hits):
        raise FileNotFoundError(f"missing inputs: {[hits]}")
    sample = sample or C.read_json(os.path.join(run_dir, "run.json"))["sample"]
    cl_dir = os.path.join(out, "clusters")
    os.makedirs(os.path.join(cl_dir, "synth"), exist_ok=True)
    for x in LINKS:
        _link(os.path.join(run_dir, x), os.path.join(out, x))
    _link(os.path.join(run_dir, "clusters", "work"), os.path.join(cl_dir, "work"))
    extra = {}
    if nohit_rules:
        counts = write_cluster_format(run_dir, build, tophits, cl_dir, sample, hits=hits, nohit_rules=True)
        extra = dict(nohit_rules=dict(a1=a1_params(), routes=list(ROUTES), hits=C.file_stamp(hits) if hits else None))
    else:
        counts = write_cluster_format(run_dir, build, tophits, cl_dir, sample)
    C.write_json(os.path.join(cl_dir, "summary.json"), dict(
        stage="cpg_pool shadow", created=C.now_ct(), sample=sample, run_dir=run_dir, build=build,
        tophits=os.path.abspath(tophits), counts=counts, code=C.code_provenance(),
        inputs={p: C.file_stamp(os.path.join(build, p)) for p in ("genomes.tsv", "assignment.parquet", "fold_genus.tsv")},
        **extra))
    log(f"shadow {out}: {json.dumps(counts)}")
    return counts


def write_cluster_format(run_dir, build, tophits, cl_dir, sample, *, calibration=None, hits=None, nohit_rules=False,
                         a1=None):
    """A greedy build in step 8's cluster format, written into cl_dir (CLUSTER_FORMAT: fragment_clusters.parquet,
    clusters.tsv, synth/manifest.json, greedy_map.tsv; the mapping in the module docstring); returns the counts.
    shadow() writes them into <shadow>/clusters and adds its summary.json; the greedy stage (greedy.py, format)
    writes them into a temporary it publishes as greedy/, with calibration (each manifest entry's 'calibration',
    as cluster.build_cluster_genomes writes it; shadow() writes none).

    nohit_rules=True (format version 2; module docstring): B1, the nohit_route column and A1, with the build's
    hits.npz as A1's evidence (hits; None: every MAG-placed no-hit fragment is residual_mag_no_bar), the A1 bar a1
    (a1_params' shape; None: a1_params() now) and step 6's GATE_STATUS_TABLE under run_dir (read when it exists;
    required when a1 excludes gate-reverted contigs); also writes NOHIT_FORMAT. nohit_rules=False writes version 1,
    byte for byte as before."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    run_dir, build, cl_dir = (os.path.abspath(p) for p in (run_dir, build, cl_dir))
    _check_inputs(run_dir, build, tophits)
    if not sample:
        raise ValueError("write_cluster_format: no sample (the genome keys are <sample>__greedy.NNNN)")
    if nohit_rules:
        a1 = check_a1(dict(a1)) if a1 is not None else a1_params()
        if hits is not None and not os.path.isfile(hits):
            raise FileNotFoundError(f"missing inputs: {[hits]}")
        gate = gate_reverted_pairs(run_dir)
        if a1["exclude_gate_reverted"] and gate is None:
            raise FileNotFoundError(f"{os.path.join(run_dir, GATE_STATUS_TABLE)} is missing: step 6's statuses, "
                                    "which A1's gate-reverted exclusion reads")
    elif hits is not None or a1 is not None:
        raise ValueError("write_cluster_format: hits and a1 are read only under nohit_rules")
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
    names = [str(x) for x in pool["contig_names"]] + [f"{sample}__reads{C.SEP}{int(o)}" for o in pool["read_ordinal"]]
    if nohit_rules:
        # B1 (Andrew 2026-12-16 12:26 PM CST, "yes, B1"): a fragment step 8 calls no_hit that the build placed on a
        # greedy genome gets no membership there; it keeps step 8's no_hit (a clearinghouse query) and its route says
        # where the build had put it. The build is unchanged; genome rows and keys stay, also one left with no members
        placed_greedy = cluster.copy()
        b1 = (status == TH_NO_HIT) & (cluster >= 0)
        cluster[b1] = -1
        mag_targets = [r["genome"] for r in g_rows if r["cls"] == "mag"]      # genomes.tsv's class, not 'not in cid'
        route, a1_cols, credit_rows, a1_counts = _nohit_routes(
            status, b1, lab, tied, asg, mag_targets, nc, lengths, names, hits, a1, gate)
        if ((status == TH_NO_HIT) & (cluster >= 0)).any():
            raise RuntimeError("B1: a no_hit fragment kept a genome membership")

    # fragment table, as cluster.write_fragment_table writes it
    vocab = np.asarray([str(x) for x in th["vocab"]], dtype=object)
    bg, bid = np.asarray(th["best_g"]), np.asarray(th["best_id"], np.float64)
    stn = [STATUS_UNCLUSTERED if (s == TH_OK and c < 0) else FRAGMENT_STATUS[int(s)] for s, c in zip(status, cluster)]
    # a fragment step 8 calls no_hit can still be placed by the build, on a greedy genome or on a MAG target: the
    # build's hits.npz keeps alignment rows with matched bases > 0 (cpg_assign.build_hits) whose step-8 scores are <= 0
    # (step 8's no_hit, cluster.decide_tophits). Format version 1 keeps the build's membership (QC) and step 8's status
    # (the clearinghouse), and counts both kinds; the no-hit rules remove the membership on a greedy genome (B1) and
    # route those on a MAG target (A1). Uninformative fragments are ignored by the build (the counts show any).
    off_status = (status != TH_OK) & (cluster >= 0)
    on_mag = np.zeros(n, bool)
    for f, t in lab.items():
        if t not in cid:
            on_mag[f] = True
    off_mag = (status != TH_OK) & on_mag
    cols = {
        "fragment": pa.array(names, pa.string()),
        "kind": pa.array([KIND_NAMES[0] if c else KIND_NAMES[1] for c in is_contig], pa.string()),
        "length": pa.array(lengths, pa.int64()),
        "cluster": pa.array(cluster.astype(np.int32), pa.int32(), mask=cluster < 0),
        "n_tophits": pa.array(np.asarray(th["n_top"]).astype(np.int32), pa.int32()),
        "best_gid": pa.array([str(vocab[x]) if x >= 0 else None for x in bg], pa.string()),
        "best_identity": pa.array(np.round(bid, 6), pa.float64(), mask=np.isnan(bid)),
        "status": pa.array(stn, pa.string())}
    if nohit_rules:
        cols[ROUTE_COLUMN] = pa.array(route.tolist(), pa.string())
    tbl = pa.table(cols)
    tmp = os.path.join(cl_dir, f"fragment_clusters.parquet.tmp.{os.getpid()}")
    pq.write_table(tbl, tmp, compression="zstd")
    os.replace(tmp, os.path.join(cl_dir, "fragment_clusters.parquet"))
    del tbl, cols

    # clusters.tsv, synth manifest, greedy_map (every count after B1's removal under the no-hit rules)
    m_n = np.bincount(cluster[cluster >= 0], minlength=len(live))
    m_bp = np.bincount(cluster[cluster >= 0], weights=lengths[cluster >= 0], minlength=len(live))
    m_c = np.bincount(cluster[(cluster >= 0) & is_contig], minlength=len(live))
    tied_arr = np.zeros(n, bool)
    tied_arr[list(tied)] = True
    m_tie_c = np.bincount(cluster[(cluster >= 0) & is_contig & tied_arr], minlength=len(live))
    if nohit_rules:
        r_c = np.bincount(placed_greedy[b1 & is_contig], minlength=len(live))        # B1: removed per genome
        r_n = np.bincount(placed_greedy[b1], minlength=len(live))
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
        if nohit_rules:
            gmap[-1].update(nohit_removed_contigs=int(r_c[i]), nohit_removed_read_pairs=int(r_n[i] - r_c[i]))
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
                  # the build's placements on MAG targets (and its ties), whatever the no-hit rules make of them
                  on_mag_targets_but_not_informative=dict(collections.Counter(
                      f"{FRAGMENT_STATUS[int(status[i])]}:{'contig' if i < nc else 'read_pair'}"
                      for i in np.flatnonzero(off_mag))),
                  # memberships as written: under the no-hit rules no no_hit fragment is left here
                  in_genomes_but_not_informative=dict(collections.Counter(
                      f"{FRAGMENT_STATUS[int(status[i])]}:{'contig' if i < nc else 'read_pair'}"
                      for i in np.flatnonzero(off_status))))
    if nohit_rules:
        counts.update(
            nohit_removed_from_genomes=dict(
                contigs=int((b1 & is_contig).sum()), read_pairs=int((b1 & ~is_contig).sum()),
                contig_bp=int(lengths[b1 & is_contig].sum()), genomes=int((r_n > 0).sum()),
                genomes_losing_all_contigs=int(((m_c == 0) & (r_c > 0)).sum()),
                genomes_left_empty=int(((m_n == 0) & (r_n > 0)).sum())),
            nohit_route=dict(collections.Counter(
                f"{route[i]}:{'contig' if i < nc else 'read_pair'}" for i in np.flatnonzero(status == TH_NO_HIT))),
            a1=dict(a1_counts, read_pair_scale=_read_pair_scale(run_dir)))
        _write_a1_outputs(cl_dir, a1_cols, credit_rows)
    return counts


def _nohit_routes(status, b1, lab, tied, asg, mag_targets, nc, lengths, names, hits, a1, gate):
    """The no-hit rules' routes (module docstring) for every fragment (None unless step 8 calls it no_hit), and A1:
    the a1_fragments.parquet columns (every no-hit fragment the build placed on a MAG target), mag_credit.tsv's rows
    (one per MAG target, zeros included) and counts['a1']."""
    n = len(status)
    route = np.full(n, None, dtype=object)
    route[status == TH_NO_HIT] = ROUTE_RESIDUAL
    route[b1] = ROUTE_FROM_GREEDY
    mag_set = set(mag_targets)
    pl = sorted(f for f, t in lab.items() if t in mag_set and status[f] == TH_NO_HIT)
    pf = np.asarray(pl, np.int64)
    pm = [lab[f] for f in pl]
    is_c = pf < nc
    L = lengths[pf].astype(np.float64)
    w = asg[asg.fid.isin(pf)].groupby("fid").w.max().reindex(pf).to_numpy(np.float64) if len(pf) else np.zeros(0)
    tie = np.asarray([f in tied for f in pl], bool)
    gate_flag = np.asarray([None if (f >= nc or gate is None) else (names[f], t) in gate for f, t in zip(pl, pm)],
                           dtype=object)
    gate_true = np.asarray([x is True for x in gate_flag], bool)
    mag_ix = {t: j for j, t in enumerate(mag_targets)}
    mi = np.asarray([mag_ix[t] for t in pm], np.int64)
    r = np.full(len(pf), ROUTE_NO_BAR, dtype=object)
    have = hits is not None
    passing_gate = np.zeros(len(pf), bool)
    below_floor = np.zeros(len(pf), bool)
    if have:
        m, c = a1_evidence(hits, pf, pm)
        cols_ok = c >= a1["contig_min_cols"]
        cbar = cols_ok.copy()
        if a1["contig_min_identity"] is not None:
            cbar &= m >= a1["contig_min_identity"] * c
            below_floor = is_c & cols_ok & ~cbar
        passing_gate = is_c & cbar & gate_true
        excluded = passing_gate if a1["exclude_gate_reverted"] else np.zeros(len(pf), bool)
        r[is_c] = ROUTE_BELOW_BAR
        r[is_c & cbar] = ROUTE_CREDITED
        r[excluded] = ROUTE_GATE_REVERTED
        if a1["pair_bar"] is not None:
            cov, ident = a1["pair_bar"]
            pbar = (c >= cov * L) & (m >= ident * c)
            r[~is_c] = ROUTE_BELOW_BAR
            r[~is_c & pbar] = ROUTE_CREDITED
    else:
        m = c = None
    route[pf] = r
    cred = r == ROUTE_CREDITED
    a1_cols = dict(
        fragment=[names[f] for f in pl], kind=[KIND_NAMES[0] if f < nc else KIND_NAMES[1] for f in pl],
        length=lengths[pf], mag=pm, w=w, tie_decided=tie, m=m, c=c,
        identity=None if m is None else np.divide(m, c, out=np.full(len(pf), np.nan), where=c > 0),
        coverage=None if c is None else np.divide(c, L, out=np.full(len(pf), np.nan), where=L > 0),
        gate_reverted_same_mag=gate_flag, nohit_route=r)
    pair_bar = a1["pair_bar"] or [None, None]
    rows = []
    for j, t in enumerate(mag_targets):
        k = mi == j
        kc, kr = k & is_c, k & ~is_c
        rows.append(dict(
            mag=t, credit_kind=A1_CREDIT_KIND,
            contigs_credited=int((kc & cred).sum()), contig_bp_credited=int(lengths[pf[kc & cred]].sum()),
            aligned_cols_credited=int(c[kc & cred].sum()) if have else 0,
            read_pairs_credited=int((kr & cred).sum()), read_pair_bp_credited=int(lengths[pf[kr & cred]].sum()),
            contigs_below_bar=int((kc & (r == ROUTE_BELOW_BAR)).sum()),
            read_pairs_below_bar=int((kr & (r == ROUTE_BELOW_BAR)).sum()),
            contigs_no_bar=int((kc & (r == ROUTE_NO_BAR)).sum()),
            read_pairs_no_bar=int((kr & (r == ROUTE_NO_BAR)).sum()),
            contigs_gate_reverted=int((kc & (r == ROUTE_GATE_REVERTED)).sum()),
            contigs_no_own_alignment=int((kc & (c == 0)).sum()) if have else None,
            read_pairs_no_own_alignment=int((kr & (c == 0)).sum()) if have else None,
            credited_tie_decided=int((k & cred & tie).sum()),
            contig_min_cols=a1["contig_min_cols"], contig_min_identity=a1["contig_min_identity"],
            exclude_gate_reverted=a1["exclude_gate_reverted"], pair_min_coverage=pair_bar[0],
            pair_min_identity=pair_bar[1]))
    counts = dict(
        **a1, credit_kind=A1_CREDIT_KIND,
        evidence=("stage hits.npz rows of source 1 on the placed MAG itself, m and c summed per (fragment, MAG)"
                  if have else None),
        gate_status_table="present" if gate is not None else "missing",
        mag_placed_nohit_contigs=int(is_c.sum()), mag_placed_nohit_read_pairs=int((~is_c).sum()),
        contigs_credited=int((is_c & cred).sum()), contig_bp_credited=int(lengths[pf[is_c & cred]].sum()),
        aligned_cols_credited=int(c[is_c & cred].sum()) if have else 0,
        read_pairs_credited=int((~is_c & cred).sum()), read_pair_bp_credited=int(lengths[pf[~is_c & cred]].sum()),
        contigs_below_bar=int((is_c & (r == ROUTE_BELOW_BAR)).sum()),
        read_pairs_below_bar=int((~is_c & (r == ROUTE_BELOW_BAR)).sum()),
        contigs_no_bar=int((is_c & (r == ROUTE_NO_BAR)).sum()),
        read_pairs_no_bar=int((~is_c & (r == ROUTE_NO_BAR)).sum()),
        contigs_below_identity_floor=int(below_floor.sum()),
        contigs_passing_bar_gate_reverted=int(passing_gate.sum()),
        contigs_gate_reverted_excluded=int((r == ROUTE_GATE_REVERTED).sum()),
        no_own_alignment=dict(contigs=int((is_c & (c == 0)).sum()), read_pairs=int((~is_c & (c == 0)).sum()))
        if have else None,
        mags_with_credit=len({t for t, x in zip(pm, cred) if x}), tie_decided=int((cred & tie).sum()))
    return route, a1_cols, rows, counts


def _read_pair_scale(run_dir):
    """The scale of the read-pair counts: step 8's pool record (clusters/work/pool.json) params.max_read_pairs (None:
    every pair of the sample, the whole-pool scale) and its n_read_pairs; {'pool_json': False} without the record."""
    rec = C.read_json(os.path.join(run_dir, "clusters", "work", "pool.json")) \
        if os.path.isfile(os.path.join(run_dir, "clusters", "work", "pool.json")) else None
    if not isinstance(rec, dict):
        return {"pool_json": False}
    return {"pool_json": True, "max_read_pairs": (rec.get("params") or {}).get("max_read_pairs"),
            "n_read_pairs": rec.get("n_read_pairs")}


def _write_a1_outputs(cl_dir, a1_cols, credit_rows):
    """a1_fragments.parquet (A1_FRAGMENT_COLUMNS) and mag_credit.tsv (MAG_CREDIT_COLUMNS) into cl_dir."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    d = a1_cols
    nn = len(d["fragment"])

    def num(x, typ, rnd=None):
        if x is None:
            return pa.nulls(nn, typ)
        x = np.asarray(x, np.float64)
        if rnd is not None:
            x = np.round(x, rnd)
        return pa.array(x.astype(np.int64) if typ == pa.int64() else x, typ, mask=np.isnan(x))
    tbl = pa.table({
        "fragment": pa.array(d["fragment"], pa.string()), "kind": pa.array(d["kind"], pa.string()),
        "length": pa.array(np.asarray(d["length"], np.int64), pa.int64()), "mag": pa.array(d["mag"], pa.string()),
        "w": num(d["w"], pa.float64()), "tie_decided": pa.array(np.asarray(d["tie_decided"], bool), pa.bool_()),
        "m": num(d["m"], pa.int64()), "c": num(d["c"], pa.int64()),
        "identity": num(d["identity"], pa.float64(), 6), "coverage": num(d["coverage"], pa.float64(), 6),
        "gate_reverted_same_mag": pa.array(list(d["gate_reverted_same_mag"]), pa.bool_()),
        ROUTE_COLUMN: pa.array(list(d["nohit_route"]), pa.string())})
    assert tuple(tbl.column_names) == A1_FRAGMENT_COLUMNS
    tmp = os.path.join(cl_dir, f"a1_fragments.parquet.tmp.{os.getpid()}")
    pq.write_table(tbl, tmp, compression="zstd")
    os.replace(tmp, os.path.join(cl_dir, "a1_fragments.parquet"))
    C.write_tsv(os.path.join(cl_dir, "mag_credit.tsv"), credit_rows, MAG_CREDIT_COLUMNS)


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
    s.add_argument("--nohit-rules", action="store_true",
                   help="format version 2 (B1, nohit_route, A1; the greedy stage's format); default: version 1")
    s.add_argument("--hits", help="the build's hits.npz, A1's evidence (with --nohit-rules; without it every "
                                  "MAG-placed no-hit fragment is residual_mag_no_bar)")
    c = sub.add_parser("compare")
    c.add_argument("--shadow", required=True)
    c.add_argument("--kmeans-run", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "shadow":
        if a.hits and not a.nohit_rules:
            ap.error("--hits is read only with --nohit-rules")
        shadow(a.run_dir, a.build, a.tophits, a.shadow, nohit_rules=a.nohit_rules, hits=a.hits)
    else:
        compare(a.shadow, a.kmeans_run)


if __name__ == "__main__":
    main()
