"""Old (taxfold production chain) vs new (pipeline greedy stage + cluster-pool + clearinghouse), per sample.

Measures M1-M6 of PREDECLARE.md (this directory), as revised there (Revisions 1 and 2) before any amendment-11 stage
output was compared. Read-only: old outputs under /mnt/hot/prfba_taxfold_runs/_cpg_prod/<S> and _cpg_pool/<S>/shadow;
new outputs through the run dir's greedy/, pool/ and clearinghouse/ links.

Each sample gets a status, decided by its builds alone:
  amendment 11            new build has stop_tol 0.001 and a finished old chain exists: every measure, reading rules
  parity (tol None)       new build has no stop_tol and an old chain exists: every measure; exact equality expected
  new only (<tol>)        no finished old chain (the 12 samples the chain never ran): the new side's measures only
  pending                 no new build yet
  stale: ...              the two sides' cluster formats list different fragments, so fids cannot be compared
  error: ...              the build layer could not be computed (the message says which)
The later layers each get their own status columns (fmt_status_<side>, pool_status_<side>, pool_compare_status,
ch_status, ch_status_<side>: ok, absent, stale: ..., or error: ...). A stale or failing later layer leaves the build
verdict in place.

Parity rows are kept before an amendment-11 rebuild overwrites the tol-None stage output:
  ... --samples S --tag parity_S --out <this dir>/parity

  python -m mag_pipeline.analysis.cpg_pool.old_vs_new.compare_old_new [--samples S ...] [--tag NAME] [--out DIR]
"""
import argparse
import glob
import gzip
import hashlib
import json
import os
import re
import traceback

import numpy as np
import pandas as pd

RUNS = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/salterns_all")
PROD = "/mnt/hot/prfba_taxfold_runs/_cpg_prod"
POOL = "/mnt/hot/prfba_taxfold_runs/_cpg_pool"
HERE = os.path.dirname(os.path.abspath(__file__))
REPLAY = os.path.join(HERE, "..", "..", "cpg_assign", "amend11_stoptol.tsv")
TOL = 0.001
BAR, BAR_TIGHT, JACCARD_BAR = 0.99, 0.999, 0.95
A1_CONTIG_COLS = 500                      # Andrew's A1 bar for contigs (12-16 12:26 PM CST): alignment columns
A1_DEFAULTS = dict(contig_min_cols=A1_CONTIG_COLS, contig_min_identity=None, exclude_gate_reverted=False)
# Format v2 records the bar it used in counts.a1 of the cluster format's summary.json (landing 2); its switches
# default to these values until Andrew answers the contig identity-floor question (12-17). The bar VALUES are read
# from there; the counting below is this script's own.
BIG_PAIRS = 1000                          # objects are built for greedy genomes with more than 1,000 read pairs
GTDB_PREFIX = "gtdb_genomes_reps_r232/"   # sylph Genome_file prefix of the GTDB r232 representatives
NOVEL_MARK = "/novel_reps_sylph/"         # path component of the novel representatives' FASTA files


class Stale(Exception):
    """A layer's files do not belong to the build (or the fragments) they are compared against."""


def sides(s):
    run = os.path.join(RUNS, f"{s}.combined_031")
    old = dict(tag="old", build=f"{PROD}/{s}/build/amend1_G1m_all", clusters=f"{POOL}/{s}/shadow/clusters",
               pool=f"{POOL}/{s}/shadow/pool", ch=f"{POOL}/{s}/shadow/clearinghouse",
               time=f"{PROD}/{s}/time_build.txt", chain=f"{PROD}/{s}/chain.log", run_chain=f"{PROD}/{s}/run_chain.sh",
               hits=f"{PROD}/{s}/hits.npz")
    new = dict(tag="new", build=f"{run}/greedy/build", clusters=f"{run}/greedy", pool=f"{run}/pool",
               ch=f"{run}/clearinghouse", time=None, chain=None, run_chain=None, hits=f"{run}/greedy/stage/hits.npz",
               recruit=f"{run}/recruit/contig_assignments.tsv")
    return old, new


def has(d, layer):
    need = {"build": ["build/metrics.json", "build/assignment.parquet", "build/genomes.tsv"],
            "format": ["clusters/fragment_clusters.parquet", "clusters/greedy_map.tsv"],
            "pool": ["pool/cluster_qc.tsv"], "ch": ["ch/contigs/queries.fa"]}[layer]
    return all(os.path.exists(os.path.join(d[p.split("/", 1)[0]], p.split("/", 1)[1])) for p in need)


def old_done(d):
    return os.path.exists(d["chain"]) and "chain done" in open(d["chain"]).read() and has(d, "build")


def sha(path):
    """sha256 of the content; a .gz file is hashed decompressed (gzip headers carry a timestamp)."""
    if not os.path.exists(path):
        return None
    h = hashlib.sha256()
    with (gzip.open if path.endswith(".gz") else open)(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def sha_raw(path):
    """sha256 of the bytes as stored (what export.json stamps)."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def fasta_names(path):
    with open(path) as fh:
        return {line[1:].split()[0] for line in fh if line.startswith(">")}


def time_v(path):
    """wall s, peak GiB, user s, system s from /usr/bin/time -v (None where absent)."""
    out = dict(wall_s=None, peak_gib=None, user_s=None, sys_s=None)
    if not path or not os.path.exists(path):
        return out
    t = open(path).read()
    wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", t)
    if wall:
        p = [float(x) for x in wall.group(1).split(":")]
        out["wall_s"] = sum(v * 60 ** i for i, v in enumerate(reversed(p)))
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)
    out["peak_gib"] = int(rss.group(1)) / 1024 ** 2 if rss else None
    for k, lab in (("user_s", "User"), ("sys_s", "System")):
        m = re.search(rf"{lab} time \(seconds\): ([\d.]+)", t)
        out[k] = float(m.group(1)) if m else None
    return out


# ---------------------------------------------------------------- M1 build summary, M6 cost
def m1(d):
    b = d["build"]
    m = json.load(open(f"{b}/metrics.json"))
    g = pd.read_csv(f"{b}/genomes.tsv", sep="\t")
    f = pd.read_csv(f"{b}/fold_genus.tsv", sep="\t")
    built = g["cls"].astype(str) != "mag"                     # genomes.tsv also lists the fixed MAG targets
    out_f = f["outcome"].astype(str)
    fold = out_f == "fold"
    rank = f["fold_rank"].astype(str)
    nh = m["build_read_pair_n_with_hits"] + m["build_contig_n_with_hits"]
    msl = m.get("moved_share_last")
    if msl is None:                                          # builds without a tolerance: from the trajectory
        t = pd.read_csv(f"{b}/trajectory.tsv", sep="\t")
        if len(t) > 1 and nh:
            msl = float(t.iloc[-1][["build_read_pair_moved", "build_contig_moved"]].fillna(0).sum()) / nh
    return dict(alive=int((g["alive"].astype(bool) & built).sum()), iterations=m.get("iterations"),
                stop_reason=m.get("stop_reason") or ("fixed_point" if m.get("converged") else "limit"),
                stop_tol=m.get("stop_tol"), moved_share_last=msl,
                fold=int(fold.sum()), fold_genus=int((fold & (rank == "genus")).sum()),
                fold_species=int((fold & (rank == "species")).sum()), no_match=int((out_f == "no_match").sum()),
                fold_outcomes=json.dumps(out_f.value_counts().to_dict(), sort_keys=True),
                # in-sample under --half all (build = test = the whole scope), as the build reports them
                rp_share_insample=m.get("test_read_pair_share_omega"),
                contig_share_insample=m.get("test_contig_share_omega"), seconds=m.get("seconds"))


def cost(d):
    """M6. The setting is described, not its effect: the old chain's run_chain.sh did not switch numpy's huge-page
    hint off (the THP fix came later), so its wall times may carry compaction stalls; they are reported, not ranked."""
    if d["tag"] == "old":
        out = time_v(d["time"])
        rc = d["run_chain"]
        off = os.path.exists(rc) and "NUMPY_MADVISE_HUGEPAGE=0" in open(rc).read()
        out["numpy_hugepages"] = ("off (NUMPY_MADVISE_HUGEPAGE=0 in the run's run_chain.sh)" if off else
                                  "on (numpy default; the run's run_chain.sh copy does not set NUMPY_MADVISE_HUGEPAGE=0)")
        out["build_version"] = None
        return out
    bj = f"{d['build']}/build.json"
    if not os.path.exists(bj):
        return {}
    j = json.load(open(bj))
    return dict(wall_s=j.get("seconds"), peak_gib=j.get("ru_maxrss_gib_process"),
                numpy_hugepages=j.get("numpy_hugepages") or "unrecorded (build before the THP fix)",
                build_version=j.get("version"))


# ---------------------------------------------------------------- hard labels
def labels(d, nfrag):
    """Two hard labelings of a build's assignment.parquet, fid -> target ('' if unassigned):
    'name': highest weight, ties by target name (M2's declared rule, symmetric between sides);
    'build': highest weight, ties by row order (stable sort; cpg_pool.hard_labels, the rule the cluster format and
    the objects use)."""
    a = pd.read_parquet(f"{d['build']}/assignment.parquet", columns=["fid", "target", "w"])
    if len(a) and a["fid"].max() >= nfrag:
        raise Stale(f"{d['tag']} assignment has fid {a['fid'].max()} >= {nfrag} fragments")
    out = {}
    for rule, keys, asc, kind in (("name", ["fid", "w", "target"], [True, False, True], "quicksort"),
                                  ("build", ["fid", "w"], [True, False], "stable")):
        top = a.sort_values(keys, ascending=asc, kind=kind).drop_duplicates("fid")
        lab = np.full(nfrag, "", dtype=object)
        lab[top["fid"].to_numpy()] = top["target"].astype(str).to_numpy()
        out[rule] = lab
    return out


def frag_table(old, new):
    """kind, length and step-8 status per fid. When both formats exist their fragment rows must be identical (the only
    guarantee that a fid names the same fragment on both sides); otherwise the one present is used."""
    p = {d["tag"]: f"{d['clusters']}/fragment_clusters.parquet" for d in (old, new)}
    ex = [t for t in ("old", "new") if os.path.exists(p[t])]
    if not ex:
        raise FileNotFoundError("no fragment_clusters.parquet on either side")
    ft = pd.read_parquet(p[ex[0]], columns=["fragment", "kind", "length", "status"])
    if len(ex) == 2:
        fn = pd.read_parquet(p["new"], columns=["fragment"])["fragment"].to_numpy()
        if len(fn) != len(ft) or not (fn == ft["fragment"].to_numpy()).all():
            raise Stale("fragment_clusters rows differ between old and new")
    return ft


# ---------------------------------------------------------------- M2 build-level assignment agreement
def agreement(a, b, kind, length, mask_extra, prefix):
    out = {}
    same = a == b
    either = (a != "") | (b != "")
    for k in ("read_pair", "contig"):
        sel = (kind == k) & mask_extra
        e = sel & either
        out[f"{prefix}{k}_n"] = int(sel.sum())
        out[f"{prefix}{k}_same_n"] = int((sel & same).sum())
        out[f"{prefix}{k}_either_n"] = int(e.sum())
        out[f"{prefix}{k}_either_same_n"] = int((e & same).sum())
        out[f"{prefix}{k}_agree"] = float(same[sel].mean()) if sel.any() else None
        out[f"{prefix}{k}_agree_assigned"] = float(same[e].mean()) if e.any() else None
        if k == "contig":
            out[f"{prefix}contig_bp_agree"] = float(length[sel & same].sum() / length[sel].sum()) if sel.any() else None
            out[f"{prefix}contig_bp_agree_assigned"] = (float(length[e & same].sum() / length[e].sum())
                                                        if e.any() else None)
    return out


def m2(lo, ln, ft):
    kind, length = ft["kind"].to_numpy(), ft["length"].to_numpy(dtype=float)
    hits = (ft["status"].to_numpy() != "no_hit")           # step 8's status: independent of the build
    out = agreement(lo, ln, kind, length, np.ones(len(ft), bool), "")
    out.update(agreement(lo, ln, kind, length, hits, "hits_"))   # build agreement on fragments step 8 hit
    for tag, lab in (("old", lo), ("new", ln)):
        for k in ("read_pair", "contig"):
            out[f"{k}_assigned_{tag}"] = int(((kind == k) & (lab != "")).sum())
    return out


# ---------------------------------------------------------------- M3 genome sets
def genomes(d):
    g = pd.read_csv(f"{d['build']}/genomes.tsv", sep="\t", dtype={"refs": str, "genome": str})
    g = g[(g["cls"].astype(str) != "mag") & g["alive"].astype(bool)]
    return {r.genome: [x for x in str(r.refs).split(";") if x and x != "nan"] for r in g.itertuples()}


def big_build(lab, kind, alive):
    """Greedy genomes (MAG targets excluded) with more than BIG_PAIRS read pairs by the build's own labels."""
    v = pd.Series(lab[(kind == "read_pair") & (lab != "")]).value_counts()
    return set(v[v > BIG_PAIRS].index) & alive


def jac(x, y):
    return len(x & y) / len(x | y) if (x | y) else 1.0


def m3(ra, rb, bo, bn):
    sa, sb = set(ra), set(rb)
    both = sorted(sa & sb)
    share = lambda f: (sum(f(ra[g], rb[g]) for g in both) / len(both)) if both else None
    return dict(genomes_old=len(sa), genomes_new=len(sb), genome_jaccard=jac(sa, sb),
                same_refs_share_set=share(lambda x, y: set(x) == set(y)),
                same_refs_share_ordered=share(lambda x, y: x == y),
                same_top_ref_share=share(lambda x, y: x[:1] == y[:1]),
                big_build_old=len(bo), big_build_new=len(bn), big_build_jaccard=jac(bo, bn))


# ---------------------------------------------------------------- M2b format
def greedy_map(d):
    # ids such as 2003365.10 must stay strings (a float would read 2003365.1)
    return pd.read_csv(f"{d['clusters']}/greedy_map.tsv", sep="\t",
                       dtype={"refs": str, "greedy_genome": str, "genome_key": str})


def format_side(d, lab_build, ft, refs):
    """fragment -> greedy genome via the side's cluster format ('' for none), after checking that the format belongs
    to the side's current build: the same genome set (alive = labelled = mapped), the same reference lists, and member
    counts equal to the build's own labels, either over all fragments (format version 1) or over step-8 hit fragments
    only (B1). Returns (gid, greedy_map, count basis)."""
    fc = pd.read_parquet(f"{d['clusters']}/fragment_clusters.parquet", columns=["cluster"])
    gm = greedy_map(d)
    alive = set(refs)
    gms = set(gm["greedy_genome"])
    if gms != alive:
        raise Stale(f"{d['tag']} greedy_map genomes != build's alive genomes ({len(gms - alive)} extra, "
                    f"{len(alive - gms)} missing)")
    br = pd.Series({g: ";".join(r) for g, r in refs.items()})
    mr = gm.set_index("greedy_genome")["refs"].fillna("").astype(str)
    if (mr != br.reindex(mr.index).fillna("")).any():
        raise Stale(f"{d['tag']} greedy_map refs differ from the build's genomes.tsv")
    kind = ft["kind"].to_numpy()
    hit = ft["status"].to_numpy() != "no_hit"
    basis = None
    for name, mask in (("all fragments", np.ones(len(ft), bool)), ("step-8 hit fragments (B1)", hit)):
        ok = True
        for k, col in (("read_pair", "n_read_pairs"), ("contig", "n_contigs")):
            v = pd.Series(lab_build[(kind == k) & mask & (lab_build != "")]).value_counts()
            ok &= bool((gm[col].to_numpy() == v.reindex(gm["greedy_genome"]).fillna(0).to_numpy()).all())
        if ok:
            basis = name
            break
    if basis is None:
        raise Stale(f"{d['tag']} greedy_map member counts match neither the build's labels nor its hit-only labels")
    lut = dict(zip(gm["cluster"].astype(int), gm["greedy_genome"].astype(str)))
    cl = fc["cluster"].to_numpy()
    ok = ~pd.isna(cl)
    gid = np.full(len(fc), "", dtype=object)
    gid[ok] = [lut[int(c)] for c in cl[ok]]
    return gid, gm, basis


def big_fmt(gm):
    return set(gm.loc[gm["n_read_pairs"] > BIG_PAIRS, "greedy_genome"])


def format_measures(tag, gid, gm, basis, ft):
    kind, nohit = ft["kind"].to_numpy(), ft["status"].to_numpy() == "no_hit"
    out = {f"fmt_count_basis_{tag}": basis, f"big_fmt_{tag}": len(big_fmt(gm))}
    for k in ("read_pair", "contig"):                          # B1: step-8 no-hit fragments inside greedy genomes
        out[f"nohit_in_greedy_{k}_{tag}"] = int(((kind == k) & nohit & (gid != "")).sum())
    return out


# ---------------------------------------------------------------- M4 pool
def pool_side(d, gm):
    q = pd.read_csv(f"{d['pool']}/cluster_qc.tsv", sep="\t", dtype={"built_refs": str, "genome_key": str})
    q = q[q["genome_key"].astype(str).str.contains("__greedy.")]
    if set(q["genome_key"]) != set(gm["genome_key"]):
        raise Stale(f"{d['tag']} pool genome keys != its cluster format's")
    q = q.merge(gm[["genome_key", "greedy_genome", "refs", "n_read_pairs", "n_contigs"]], on="genome_key",
                how="left", suffixes=("", "_map"))
    if "built_refs" in q and (q["built_refs"].fillna("").astype(str) != q["refs"].fillna("").astype(str)).any():
        raise Stale(f"{d['tag']} pool's built_refs differ from its cluster format's refs")
    for c in ("n_read_pairs", "n_contigs"):
        if (q[c] != q[f"{c}_map"]).any():
            raise Stale(f"{d['tag']} pool's {c} differ from its cluster format's")
    return q


def pool_measures(tag, q):
    out = {f"{tag}_{k}": int(v) for k, v in q["outcome"].value_counts().items()}
    c = pd.to_numeric(q["checkm2_completeness"], errors="coerce").dropna()
    out[f"{tag}_completeness_median"] = float(c.median()) if len(c) else None
    out[f"{tag}_pooled"] = ";".join(sorted(q.loc[q["outcome"].astype(str).str.startswith("POOLED"), "greedy_genome"]))
    return out


def pool_compare(qa, qb, fmt, lo, ln, ft):
    """Pooled sets and outcome changes; each change read against B1 (the genome lost step-8 no-hit members in the
    format) and amendment 11 (members on step-8 hit fragments moved between the builds)."""
    pa = dict(zip(qa["greedy_genome"], qa["outcome"].astype(str)))
    pb = dict(zip(qb["greedy_genome"], qb["outcome"].astype(str)))
    poa = {g for g, o in pa.items() if o.startswith("POOLED")}
    pob = {g for g, o in pb.items() if o.startswith("POOLED")}
    out = dict(pooled_same_set=poa == pob, pooled_old_only=";".join(sorted(poa - pob)),
               pooled_new_only=";".join(sorted(pob - poa)),
               pooled_label_changed=";".join(sorted(g for g in poa & pob if pa[g] != pb[g])))
    both = set(pa) & set(pb)
    changed = sorted(g for g in both if pa[g] != pb[g])
    out["outcome_compared_n"] = len(both)
    out["outcome_changed_n"] = len(changed)
    out["outcome_changed"] = ";".join(f"{g}:{pa[g]}->{pb[g]}" for g in changed)
    if changed and fmt is not None:
        go, gn = fmt
        nohit = ft["status"].to_numpy() == "no_hit"
        nh_old = pd.Series(go[nohit & (go != "")]).value_counts()
        nh_new = pd.Series(gn[nohit & (gn != "")]).value_counts()
        mv = (lo != ln) & ~nohit
        moved = set(lo[mv]) | set(ln[mv])
        def why(g):
            b1, a11 = nh_old.get(g, 0) > nh_new.get(g, 0), g in moved
            return "both" if b1 and a11 else "B1" if b1 else "amendment_11" if a11 else "unexplained"
        w = [why(g) for g in changed]
        for k in ("B1", "amendment_11", "both", "unexplained"):
            out[f"outcome_changed_{k}"] = w.count(k)
        out["outcome_changed_unexplained_list"] = ";".join(g for g, x in zip(changed, w) if x == "unexplained")
    return out


# ---------------------------------------------------------------- M5 clearinghouse
def ch_check(d):
    """The clearinghouse export stamps the cluster format it read; compare with the side's current format."""
    ej = f"{d['ch']}/export.json"
    if not os.path.exists(ej):
        raise Stale(f"{d['tag']} clearinghouse has no export.json")
    e = json.load(open(ej))
    stamp = [v for k, v in e.get("inputs", {}).items() if k.endswith("fragment_clusters.parquet")]
    if not stamp:
        raise Stale(f"{d['tag']} export.json stamps no fragment_clusters.parquet")
    cur = f"{d['clusters']}/fragment_clusters.parquet"
    if not os.path.exists(cur) or sha_raw(cur) != stamp[0].get("sha256"):
        raise Stale(f"{d['tag']} clearinghouse was exported from another cluster format")
    return e


def profile_shares(path):
    """% of the no-hit pairs (summed Sequence_abundance, sylph -u) and genome count per database. A 'db' column wins
    when the joint profile carries one; else Genome_file decides. Nothing outside the two references counts as GTDB."""
    p = pd.read_csv(path, sep="\t")
    if "db" in p:
        db = p["db"].astype(str).to_numpy()
    else:
        gf = p["Genome_file"].astype(str)
        db = np.where(gf.str.startswith(GTDB_PREFIX), "gtdb_r232",
                      np.where(gf.str.contains(NOVEL_MARK, regex=False), "novel_reps", "unclassified"))
    g = p.groupby(db)
    return ({str(k): float(v) for k, v in g["Sequence_abundance"].sum().items()},
            {str(k): int(v) for k, v in g.size().items()})


def a1_bar(d):
    """The contig A1 bar a side's format used (counts.a1 in its summary.json), else the defaults; and the raw record."""
    p = f"{d['clusters']}/summary.json"
    rec = None
    if os.path.exists(p):
        rec = (json.load(open(p)).get("counts") or {}).get("a1")
    bar = dict(A1_DEFAULTS)
    if rec:
        bar.update({k: rec[k] for k in bar if k in rec})
    return bar, rec


def a1_credited_contigs(d, ft, lab_build, contig_min_cols=A1_CONTIG_COLS, contig_min_identity=None,
                        exclude_gate_reverted=False):
    """Independent recomputation of A1 for contigs: step-8 no-hit contigs whose build label is a MAG target and whose
    alignment to that MAG (hits.npz rows with s == 1, matches m and columns c summed) has at least contig_min_cols
    columns and, if set, identity m/c >= contig_min_identity; with exclude_gate_reverted, contigs that step 6's
    recruit-QC gate reverted from that same MAG (recruit/contig_assignments.tsv, status GATE_REVERTED, matched on
    contig and MAG) are left out. Returns (credited set, counts)."""
    gen = pd.read_csv(f"{d['build']}/genomes.tsv", sep="\t", usecols=["genome", "cls"], dtype={"genome": str})
    mags = set(gen.loc[gen["cls"].astype(str) == "mag", "genome"])
    kind, st = ft["kind"].to_numpy(), ft["status"].to_numpy()
    fid = np.flatnonzero((kind == "contig") & (st == "no_hit") & np.isin(lab_build, list(mags)))
    z = np.load(d["hits"])
    vocab = {str(n): i for i, n in enumerate(z["vocab"])}
    s1 = z["s"] == 1
    h = pd.DataFrame({"fid": z["f"][s1], "gi": z["g"][s1], "m": z["m"][s1], "c": z["c"][s1]})
    h = h[h["fid"].isin(fid)].groupby(["fid", "gi"])[["m", "c"]].sum()
    want = pd.MultiIndex.from_arrays([fid, [vocab.get(t, -1) for t in lab_build[fid]]], names=["fid", "gi"])
    mc = h.reindex(want).fillna(0)
    c, m = mc["c"].to_numpy(), mc["m"].to_numpy()
    ok = c >= contig_min_cols
    n_bar = int(ok.sum())
    if contig_min_identity is not None:
        ok &= m >= contig_min_identity * c
    n_floor = int(ok.sum())
    names = ft["fragment"].to_numpy()[fid]
    n_gr = None
    if exclude_gate_reverted:
        t = pd.read_csv(d["recruit"], sep="\t", usecols=["contig", "mag", "status"], dtype=str)
        t = t[t["status"] == "GATE_REVERTED"]
        gr = set(zip(t["contig"], t["mag"]))
        g = np.array([(x, y) in gr for x, y in zip(names, lab_build[fid])], dtype=bool)
        n_gr = int((ok & g).sum())
        ok &= ~g
    return set(names[ok]), dict(placed=len(fid), passing_cols=n_bar, passing_floor=n_floor, gate_reverted_excluded=n_gr)


def ch_measures(d, e):
    out = {}
    q = fasta_names(f"{d['ch']}/contigs/queries.fa")
    out[f"{d['tag']}_n_queries"] = len(q)
    out[f"{d['tag']}_skani"] = bool(glob.glob(f"{d['ch']}/contigs/hits_*.tsv.gz"))
    profiles = sorted(glob.glob(f"{d['ch']}/reads/profile_*.tsv"))
    out[f"{d['tag']}_sylph_profiles"] = ";".join(os.path.basename(x) for x in profiles)
    for x in profiles:
        name = os.path.basename(x)[len("profile_"):-len(".tsv")]
        pct, n = profile_shares(x)
        for db in pct:
            out[f"{d['tag']}_reads_pct_{name}_{db}"] = pct[db]
            out[f"{d['tag']}_reads_n_{name}_{db}"] = n[db]
    return q, out


def m5(old, new, ft, lab_new, statuses):
    """M5 for whichever sides have a current clearinghouse; statuses is filled with ch_status per side."""
    out, q, ex = {}, {}, {}
    for d in (old, new):
        if not has(d, "ch"):
            statuses[d["tag"]] = "absent"
            continue
        try:
            ex[d["tag"]] = ch_check(d)
            q[d["tag"]], o = ch_measures(d, ex[d["tag"]])
            out.update(o)
            statuses[d["tag"]] = "ok"
        except Stale as err:
            statuses[d["tag"]] = f"stale: {err}"
    if "new" in q and os.path.exists(new["hits"]):
        bar, rec = a1_bar(new)
        cred, cnt = a1_credited_contigs(new, ft, lab_new, **bar)
        out["a1_bar"] = json.dumps(bar, sort_keys=True)
        out["a1_counts_v2"] = json.dumps(rec, sort_keys=True) if rec else None
        out.update({f"a1_{k}": v for k, v in cnt.items()})
        out["a1_credited_n"] = len(cred)
        out["a1_credited_still_queried"] = len(cred & q["new"])
        if "old" in q:
            gone = q["old"] - q["new"]
            out["queries_gone_not_credited"] = len(gone - cred)
            out["queries_gone_eq_a1"] = gone == cred
    if len(q) == 2:
        out["same_queries"] = q["old"] == q["new"]
        out["queries_old_only"] = len(q["old"] - q["new"])
        out["queries_new_only"] = len(q["new"] - q["old"])
        for k in ("contigs_sha256", "reads_sha256"):
            a, b = ex["old"].get(k), ex["new"].get(k)
            out[f"same_{k}"] = (a == b) if (a and b) else None
        for f in ("reads/nohit_1.fa.gz", "reads/nohit_2.fa.gz"):
            so, sn = sha(f"{old['ch']}/{f}"), sha(f"{new['ch']}/{f}")
            out[f"same_{f.split('/')[-1].split('.')[0]}"] = (so == sn) if (so and sn) else None
    return out


# ---------------------------------------------------------------- per sample
def tol_label(tol):
    return "amendment 11" if tol == TOL else ("tol None" if tol is None else f"stop_tol {tol}")


def layer(row, col, fn):
    """Run one later layer; its staleness or failure is recorded in row[col] and never touches row['status']."""
    try:
        r = fn()
        row.setdefault(col, "ok")
        return r
    except Stale as e:
        row[col] = f"stale: {e}"
    except Exception as e:
        row[col] = f"error: {type(e).__name__}: {e}"
        row[col.replace("status", "traceback")] = traceback.format_exc(limit=3).replace("\n", " | ")
    return None


def compare(s, replay):
    old, new = sides(s)
    row = dict(sample=s)
    if not has(new, "build"):
        row["status"] = "pending"
        return row
    have_old = old_done(old)
    try:
        row.update({f"new_{k}": v for k, v in m1(new).items()})
        row.update({f"new_cost_{k}": v for k, v in cost(new).items()})
        lab = tol_label(row["new_stop_tol"])
        if have_old:
            row["status"] = "amendment 11" if lab == "amendment 11" else (
                "parity (tol None)" if lab == "tol None" else lab)
            row.update({f"old_{k}": v for k, v in m1(old).items()})
            row.update({f"old_cost_{k}": v for k, v in cost(old).items()})
            if s in replay.index:
                row["replay_stop_round"] = int(replay.loc[s, "stop_round"])
                row["replay_moved_after_stop_share"] = float(replay.loc[s, "moved_after_stop_share"])
        else:
            row["status"] = f"new only ({lab})"
        ft = frag_table(old if have_old else dict(old, clusters="/nonexistent"), new)
        n = len(ft)
        kind = ft["kind"].to_numpy()
        ln = labels(new, n)
        rb = genomes(new)
        bn = big_build(ln["build"], kind, set(rb))
        row["big_build_new"] = len(bn)
        for k in ("read_pair", "contig"):
            row[f"{k}_assigned_new"] = int(((kind == k) & (ln["name"] != "")).sum())
        if have_old:
            lo = labels(old, n)
            ra = genomes(old)
            row.update(m2(lo["name"], ln["name"], ft))
            row.update(m3(ra, rb, big_build(lo["build"], kind, set(ra)), bn))
            read(row)                                         # the build verdict, before any later layer
    except Stale as e:
        row["status"] = f"stale: {e}"
        return row
    except Exception as e:
        row["status"] = f"error: {type(e).__name__}: {e}"
        row["traceback"] = traceback.format_exc(limit=3).replace("\n", " | ")
        return row

    # later layers, each isolated
    fmt = {}
    for d, lb, refs in ((old, lo if have_old else None, ra if have_old else None), (new, ln, rb)):
        t = d["tag"]
        if lb is None:
            continue
        if not has(d, "format"):
            row[f"fmt_status_{t}"] = "absent"
            continue
        r = layer(row, f"fmt_status_{t}", lambda: format_side(d, lb["build"], ft, refs))
        if r is not None:
            fmt[t] = r
            row.update(format_measures(t, r[0], r[1], r[2], ft))
    if len(fmt) == 2:
        kind_, length = ft["kind"].to_numpy(), ft["length"].to_numpy(dtype=float)
        row.update(agreement(fmt["old"][0], fmt["new"][0], kind_, length, np.ones(n, bool), "fmt_"))
        bo_, bn_ = big_fmt(fmt["old"][1]), big_fmt(fmt["new"][1])
        row["big_fmt_jaccard"] = jac(bo_, bn_)
    qs = {}
    for d in (old, new):
        t = d["tag"]
        if t not in fmt:
            if t == "new" or have_old:
                row[f"pool_status_{t}"] = "no current format"
            continue
        if not has(d, "pool"):
            row[f"pool_status_{t}"] = "absent"
            continue
        q = layer(row, f"pool_status_{t}", lambda: pool_side(d, fmt[t][1]))
        if q is not None:
            qs[t] = q
            row.update(pool_measures(t, q))
    if len(qs) == 2:
        go_gn = (fmt["old"][0], fmt["new"][0])
        r = layer(row, "pool_compare_status", lambda: pool_compare(qs["old"], qs["new"], go_gn, lo["name"], ln["name"], ft))
        if r:
            row.update(r)
    st = {}
    r = layer(row, "ch_status", lambda: m5(old if have_old else dict(old, ch="/nonexistent"), new, ft, ln["build"], st))
    if r:
        row.update(r)
    for t, v in st.items():
        if t == "new" or have_old:
            row[f"ch_status_{t}"] = v
    return row


def read(row):
    """The reading rules of PREDECLARE (Revisions 1 and 2), on the build layer only."""
    rp, ct = row.get("hits_read_pair_agree_assigned"), row.get("hits_contig_agree_assigned")
    row["same_build"] = bool(rp is not None and ct is not None and rp >= BAR and ct >= BAR
                             and row["genome_jaccard"] >= JACCARD_BAR)
    if row["status"] == "parity (tol None)":
        checks = dict(read_pair_agree=row.get("read_pair_agree") == 1.0, contig_agree=row.get("contig_agree") == 1.0,
                      hits_read_pair_agree_assigned=rp == 1.0, hits_contig_agree_assigned=ct == 1.0,
                      genome_jaccard=row["genome_jaccard"] == 1.0,
                      same_refs_share_ordered=row["same_refs_share_ordered"] in (1.0, None)
                      and row["genomes_old"] == row["genomes_new"])
        for k in ("iterations", "alive", "stop_reason", "fold_outcomes", "no_match"):
            checks[k] = row[f"new_{k}"] == row[f"old_{k}"]
        fails = sorted(k for k, v in checks.items() if not v)
        row["parity_exact"] = not fails
        row["parity_failures"] = ";".join(fails)
    if row["status"] != "amendment 11":
        return
    row["attribution"] = ("" if row["same_build"] else
                          "amendment_11" if row["new_iterations"] < row["old_iterations"] else "unexplained")
    if "replay_stop_round" in row:
        row["stops_at_replay"] = row["new_iterations"] == row["replay_stop_round"]
        row["expect_0999"] = row["replay_moved_after_stop_share"] < 0.001
        row["meets_0999"] = (bool(rp >= BAR_TIGHT and ct >= BAR_TIGHT) if row["expect_0999"] else None)


def parity_layers(row):
    """Later layers at tol None: reported beside parity_exact, not part of it (landing 2's format version 2 changes
    the format, the pool and the clearinghouse by design even at tol None)."""
    v = [row.get("fmt_read_pair_agree"), row.get("fmt_contig_agree")]
    eq = [x == 1.0 for x in v if x is not None]
    for k in ("pooled_same_set", "same_queries"):
        if row.get(k) is not None and not pd.isna(row.get(k)):
            eq.append(bool(row[k]))
    return all(eq) if eq else None


def summarise(df):
    out = dict(samples=len(df), by_status=df["status"].value_counts().to_dict())
    lay = [c for c in df if c.endswith("_status") or "_status_" in c]
    out["layer_status"] = {c: df[c].dropna().map(lambda x: x.split(":")[0]).value_counts().to_dict() for c in lay}
    for status, c in df.groupby("status"):
        if status.startswith("new only"):
            sm = dict(n=len(c), samples=sorted(c["sample"]),
                      iterations_new_sum=int(pd.to_numeric(c["new_iterations"]).sum()),
                      alive_new_median=float(pd.to_numeric(c["new_alive"]).median()),
                      stop_reasons=c["new_stop_reason"].value_counts().to_dict())
            w = pd.to_numeric(c.get("new_cost_wall_s"), errors="coerce")
            p = pd.to_numeric(c.get("new_cost_peak_gib"), errors="coerce")
            sm["build_wall_s_sum"] = float(w.sum()) if w is not None and w.notna().any() else None
            sm["build_peak_gib_max"] = float(p.max()) if p is not None and p.notna().any() else None
            out[status] = sm
            continue
        if status not in ("amendment 11", "parity (tol None)"):
            continue
        sm = dict(n=len(c), same_build=int(c["same_build"].sum()))
        for p in ("", "hits_"):                               # pooled over samples: sum(same) / sum(n)
            for k in ("read_pair", "contig"):
                for suffix, num, den in (("", "same_n", "n"), ("_assigned", "either_same_n", "either_n")):
                    d = c[f"{p}{k}_{den}"].sum()
                    sm[f"{p}{k}_agree{suffix}_pooled"] = float(c[f"{p}{k}_{num}"].sum() / d) if d else None
        sm["genome_jaccard_min"] = float(c["genome_jaccard"].min())
        sm["iterations_old_sum"] = int(c["old_iterations"].sum())
        sm["iterations_new_sum"] = int(c["new_iterations"].sum())
        for side in ("old", "new"):
            for col, key, fn in (("wall_s", "build_wall_s_sum", "sum"), ("peak_gib", "build_peak_gib_max", "max"),
                                 ("user_s", "build_user_s_sum", "sum"), ("sys_s", "build_sys_s_sum", "sum")):
                name = f"{side}_cost_{col}"
                v = pd.to_numeric(c[name], errors="coerce") if name in c else None
                sm[f"{side}_{key}"] = float(getattr(v, fn)()) if v is not None and v.notna().any() else None
        for k, name in (("pooled_same_set", "pooled"), ("same_queries", "queries")):
            if k in c:
                v = c[k].dropna()
                sm[f"{name}_compared"] = int(len(v))
                sm[f"{name}_same_set" if name == "pooled" else "same_queries"] = int(v.astype(bool).sum())
        if "queries_gone_eq_a1" in c:
            v = c["queries_gone_eq_a1"].dropna()
            sm["queries_gone_eq_a1"] = f"{int(v.astype(bool).sum())}/{len(v)}"
        if status == "amendment 11":
            sm["attribution"] = c["attribution"].replace("", "same").value_counts().to_dict()
            sm["unexplained"] = sorted(c.loc[c["attribution"] == "unexplained", "sample"])
            if "stops_at_replay" in c:
                sm["stops_at_replay"] = int(c["stops_at_replay"].fillna(False).astype(bool).sum())
                sm["expect_0999"] = int(c["expect_0999"].fillna(False).astype(bool).sum())
                sm["meets_0999"] = int(c["meets_0999"].fillna(False).astype(bool).sum())
        if status == "parity (tol None)":
            sm["parity_exact"] = int(c["parity_exact"].sum())
            sm["parity_not_exact"] = {r.sample: r.parity_failures for r in c.itertuples() if not r.parity_exact}
            pl = c["parity_layers_equal"].dropna() if "parity_layers_equal" in c else pd.Series(dtype=bool)
            sm["parity_layers_equal"] = f"{int(pl.astype(bool).sum())}/{len(pl)}"
        out[status] = sm
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--tag", help="output name: old_vs_new_<tag>.tsv/.json (default 'all', or 'subset' with --samples)")
    ap.add_argument("--out", default=HERE)
    a = ap.parse_args(argv)
    samples = a.samples or sorted(os.path.basename(p).split(".combined_031")[0]
                                  for p in glob.glob(f"{RUNS}/*.combined_031"))
    tag = a.tag or ("subset" if a.samples else "all")
    replay = pd.read_csv(REPLAY, sep="\t").set_index("sample") if os.path.exists(REPLAY) else pd.DataFrame()
    rows = []
    for s in samples:
        r = compare(s, replay)
        if r.get("status") == "parity (tol None)":
            r["parity_layers_equal"] = parity_layers(r)
        print(json.dumps({k: r.get(k) for k in ("sample", "status", "same_build", "attribution", "parity_exact",
                                                 "parity_failures", "hits_read_pair_agree_assigned",
                                                 "hits_contig_agree_assigned", "genome_jaccard", "new_stop_reason",
                                                 "new_iterations", "old_iterations")}, default=str), flush=True)
        rows.append(r)
    df = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    df.to_csv(os.path.join(a.out, f"old_vs_new_{tag}.tsv"), sep="\t", index=False)
    summ = summarise(df)
    json.dump(summ, open(os.path.join(a.out, f"old_vs_new_{tag}.json"), "w"), indent=1, default=str)
    print(json.dumps(summ, indent=1, default=str))


if __name__ == "__main__":
    main()
