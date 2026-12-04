#!/usr/bin/env python3
"""Depth versus rank (PLAN.md): re-cluster subsamples of the FULL cluster_sim design with cluster.py's own
functions (imported read-only) and score clusters and best hits at each rank. Exploratory, 2026-12-04."""
import argparse, json, math, os, sys, time
import numpy as np, pandas as pd

PRFBA = "/home/freiburger/Documents/prFBA"
sys.path.insert(0, PRFBA)
from mag_pipeline import cluster as CL  # noqa: E402  (never edited; read-only use)

W = PRFBA + "/mag_pipeline/validation/cluster_sim/work/full"
OUT = os.path.dirname(os.path.abspath(__file__)) + "/results"
RANKS = ["Genus", "Family", "Order", "Class", "Phylum"]
G = {}


def now():
    return time.strftime("%-I:%M:%S %p %Z")


def log(*a):
    print(f"[depth_rank {now()}]", *a, flush=True)


def load():
    import pyarrow.parquet as pq
    th = {k: v for k, v in np.load(W + "/run/clusters/work/tophits.npz").items()}
    pool = np.load(W + "/run/clusters/work/pool.npz")
    nC = len(pool["contig_names"])
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]]).astype(np.int64)
    names = pq.read_table(W + "/run/clusters/fragment_clusters.parquet",
                          columns=["fragment"]).column("fragment").to_pylist()
    assert len(names) == len(th["status"]) == len(lengths)
    fr = pd.read_csv(W + "/truth/fragments.tsv", sep="\t", usecols=["fragment", "src"], dtype={"src": str})
    pr = pd.read_csv(W + "/truth/pairs.tsv.gz", sep="\t", usecols=["ordinal", "src"], dtype={"src": str})
    cmap = dict(zip(fr.fragment, fr.src))
    pmap = dict(zip(pr.ordinal.astype(int), pr.src))
    srcs = pd.read_csv(W + "/sources.tsv", sep="\t", dtype={"gid": str})
    sidx = {g: i for i, g in enumerate(srcs.gid)}
    src = np.full(len(names), -1, dtype=np.int64)
    kind = np.zeros(len(names), dtype=np.int8)
    ro = pool["read_ordinal"]  # load each npz member once (indexing the NpzFile re-reads the member)
    cn = pool["contig_names"]
    for i, nm in enumerate(names):
        if nm.startswith("sim__reads|"):
            o = int(nm.rsplit("|", 1)[1])
            kind[i] = 1
            src[i] = sidx[pmap[o]]
            if i >= nC:
                assert o == int(ro[i - nC])
        else:
            src[i] = sidx[cmap[nm]]
            assert nm == str(cn[i])
    assert (src >= 0).all() and kind[:nC].sum() == 0 and kind[nC:].all()
    L = json.load(open(W + "/lineages.json"))
    vocab = [str(x) for x in th["vocab"]]
    vlin = {r: np.array([(L.get(g) or {}).get(r) for g in vocab], dtype=object) for r in RANKS}
    slin = {r: np.array([(L.get(g) or {}).get(r) for g in srcs.gid], dtype=object) for r in RANKS}
    import glob
    tri = glob.glob(W + "/run/clusters/work/ani/skani_triangle.*.tsv.gz")
    assert len(tri) == 1
    edges = CL.parse_skani_triangle(tri[0])
    G.update(th=th, lengths=lengths, src=src, kind=kind, srcs=srcs, vlin=vlin, slin=slin, edges=edges,
             gi={g: i for i, g in enumerate(vocab)}, related=srcs.related.values.astype(int))


def contingency(lab, s):
    key = lab.astype(np.int64) * 1000 + s
    u, c = np.unique(key, return_counts=True)
    return u // 1000, u % 1000, c


def cover90(groups_by_src, n_src):
    out = np.full(n_src, np.nan)
    for s, cnt in groups_by_src.items():
        c = np.sort(np.asarray(cnt))[::-1]
        cs = np.cumsum(c) / c.sum()
        out[s] = int(np.searchsorted(cs, 0.9 - 1e-12) + 1)
    return out


def per_src_counts(s, g):
    key = s.astype(np.int64) * (int(g.max()) + 2) + g
    u, c = np.unique(key, return_counts=True)
    d = {}
    for k, n in zip(u, c):
        d.setdefault(int(k // (int(g.max()) + 2)), []).append(int(n))
    return d


def score(th, rows, labels, cons, comp):
    from sklearn.metrics import adjusted_rand_score
    src, kind, vlin, slin, gi = G["src"], G["kind"], G["vlin"], G["slin"], G["gi"]
    n_src = len(G["srcs"])
    rp = kind[rows] == 1
    lab, s = labels[rp], src[rows][rp]
    cl_u, s_u, n_u = contingency(lab, s)
    N = int(rp.sum())
    m = pd.DataFrame({"c": cl_u, "s": s_u, "n": n_u})
    purity = m.groupby("c").n.max().sum() / N
    complete = m.groupby("s").n.max().sum() / N
    ari = adjusted_rand_score(s, lab)
    elig = np.array([c["eligible"] for c in cons])
    lead = np.array([gi[c["refs"][0]["genome_id"]] if c["refs"] else -1 for c in cons])
    # majority source per cluster (all members)
    allm = pd.DataFrame({"c": labels, "s": src[rows]}).value_counts().reset_index(name="n")
    maj = allm.sort_values(["c", "n", "s"], ascending=[True, False, True]).drop_duplicates("c")
    maj_s = np.full(len(cons), -1)
    maj_s[maj.c.values] = maj.s.values
    present = np.unique(s)
    leaders = np.unique(maj_s[elig & (maj_s >= 0)])
    # eligible clusters holding >= 1 read pair: the reported set R
    has_rp = np.zeros(len(cons), bool)
    has_rp[np.unique(lab)] = True
    rep = elig & has_rp
    inR = rep[lab]
    present_R = np.unique(s[inR])
    out = dict(N_read_pairs_clustered=N, purity=round(float(purity), 4), completeness=round(float(complete), 4),
               ari=round(float(ari), 4), n_clusters=int(len(cons)), n_eligible=int(elig.sum()),
               n_reported=int(rep.sum()), organisms_present=int(len(present)), organisms_leading=int(len(leaders)),
               eligible_per_organism=round(float(elig.sum()) / max(len(present), 1), 3))
    # coverage of each organism's clustered read pairs: clusters, neighbourhoods, best-hit genomes
    bg = th["best_g"][rows][rp]
    covs = {"clusters": cover90(per_src_counts(s, lab), n_src),
            "best_genomes": cover90(per_src_counts(s, bg), n_src),
            "best_nbhds": cover90(per_src_counts(s, comp[bg]), n_src)}
    rel = G["related"]
    for k, v in covs.items():
        for name, msk in (("related", rel == 1), ("norelative", rel == 0)):
            x = v[msk & ~np.isnan(v)]
            out[f"cover90_{k}_{name}_median"] = float(np.median(x)) if len(x) else None
    # ranks
    ranks = {}
    for r in RANKS:
        tl = slin[r][present_R]
        truth = {t for t in tl if t is not None}
        nt = len(truth)
        # TOP: eligible reported clusters labelled by lead reference
        cids = np.flatnonzero(rep)
        labs = vlin[r][lead[cids]]
        named = {t for t in labs if t is not None}
        n_na = int(sum(t is None for t in labs))
        top_units = len(named) + n_na
        top_tp = len(named & truth)
        # BESTHIT: read pairs in R labelled by best hit, unnamed pooled
        bl = vlin[r][bg[inR]]
        bs = pd.Series(["∅" if t is None else t for t in bl]).value_counts()
        NR = int(inR.sum())
        bh = {}
        for tag, thr in (("t0", 1), ("ge10", 10), ("ge0.1pct", max(1, math.ceil(1e-3 * NR)))):
            kept = bs[bs >= thr]
            kn = {t for t in kept.index if t != "∅"}
            bh[tag] = dict(units=int(len(kept)), tp=int(len(kn & truth)), min_pairs=int(thr))
        ranks[r] = dict(n_true_named=nt, top_units=top_units, top_na=n_na, top_tp=top_tp,
                        top_ratio=round(top_units / nt, 3) if nt else None, besthit=bh)
    out["ranks"] = ranks
    out["per_organism"] = {k: [None if np.isnan(x) else int(x) for x in v] for k, v in covs.items()}
    return out


def run_variant(th, k0_min_best, threads, merge=False, base=None):
    t0 = time.time()
    if base is None:
        rec, arr = CL.cluster_tophits(th, rule="nbhd-pre-85", ani_edges=G["edges"], k0_min_best=k0_min_best,
                                      threads=threads)
        rows, labels = arr["rows"], arr["labels"]
    else:
        rec, rows, labels = base
    comp, _ = CL.neighbourhoods(th, "nbhd-pre-85", ani_edges=G["edges"])
    if merge:
        cons0 = CL.consensus_clusters(th, rows, labels, G["lengths"])
        lead_nb = np.array([comp[G["gi"][c["refs"][0]["genome_id"]]] if c["refs"] else -(i + 1)
                            for i, c in enumerate(cons0)])
        _, newid = np.unique(lead_nb, return_inverse=True)
        labels = newid[labels]
    cons = CL.consensus_clusters(th, rows, labels, G["lengths"])
    sc = score(th, rows, labels, cons, comp)
    sc.update(k0=int(rec.get("k0", -1)), k=int(rec.get("k", -1)), k0_min_best=int(k0_min_best),
              n_informative=int(rec.get("n_informative", -1)), seconds=round(time.time() - t0, 1))
    return sc, (rec, rows, labels)


def job(spec):
    name = spec["name"]
    path = f"{OUT}/{name}.json"
    if os.path.exists(path):
        return name, "skip"
    th0 = G["th"]
    rng = np.random.default_rng(spec["seed"])
    n = len(th0["status"])
    if spec["type"] == "depth":
        keep = rng.random(n) < spec["f"]
    else:
        orgs = np.sort(rng.choice(len(G["srcs"]), size=40, replace=False))
        keep = np.isin(G["src"], orgs)
        if spec["type"] == "richness_match":
            f = keep.mean()
            keep = np.random.default_rng(spec["seed"] + 50).random(n) < f
    th = dict(th0)
    st = th0["status"].copy()
    st[~keep] = CL.TH_NO_HIT
    th["status"] = st
    n_inf = int((st == CL.TH_OK).sum())
    res = dict(spec=spec, rows_kept=int(keep.sum()), read_pairs_kept=int((keep & (G["kind"] == 1)).sum()),
               informative=n_inf, variants={})
    log(name, "start", "rows", res["rows_kept"], "informative", n_inf)
    v0, base = run_variant(th, 10, spec["threads"])
    res["variants"]["V0"] = v0
    log(name, "V0 done", v0["k0"], v0["k"], v0["n_eligible"], v0["purity"], v0["ari"], v0["seconds"], "s")
    if spec["name"] == "depth_f1_r0":
        ref = np.load(W + "/run/clusters/work/clustering.npz")
        from sklearn.metrics import adjusted_rand_score
        same_rows = bool(np.array_equal(ref["rows"], base[1]))
        res["reproduce"] = dict(same_rows=same_rows,
                                ari_vs_validated=float(adjusted_rand_score(ref["labels"], base[2])) if same_rows else None,
                                identical_labels=bool(same_rows and np.array_equal(ref["labels"], base[2])))
        log(name, "reproduce", res["reproduce"])
    for tag, c in (("V1", 1e-4), ("V2", 1e-3)):
        kmb = max(10, math.ceil(c * n_inf))
        if kmb == 10:
            res["variants"][tag] = dict(same_as="V0", k0_min_best=10)
            continue
        v, _ = run_variant(th, kmb, spec["threads"])
        res["variants"][tag] = v
        log(name, tag, "done", v["k0"], v["k"], v["n_eligible"], v["purity"], v["ari"], v["seconds"], "s")
    v3, _ = run_variant(th, 10, spec["threads"], merge=True, base=base)
    res["variants"]["V3"] = v3
    log(name, "V3 done", v3["n_eligible"], v3["purity"], v3["ari"])
    tmp = path + ".part"
    with open(tmp, "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)
    return name, "done"


def jobs(threads):
    out = []
    for i, f in enumerate([1, 1 / 2, 1 / 4, 1 / 8, 1 / 16, 1 / 32]):
        reps = [0] if f == 1 else [1, 2]
        for r in reps:
            out.append(dict(type="depth", f=f, name=f"depth_f{'1' if f == 1 else '1-' + str(int(round(1 / f)))}_r{r}",
                            seed=1000 + 10 * i + r, threads=threads))
    for d in (1, 2):
        out.append(dict(type="richness40", name=f"rich40_d{d}", seed=2000 + d, threads=threads))
        out.append(dict(type="richness_match", name=f"rich120match_d{d}", seed=2000 + d, threads=threads))
    return out


def init():
    load()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--only", default=None)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    J = jobs(a.threads)
    if a.only:
        J = [j for j in J if j["name"] in a.only.split(",")]
    J.sort(key=lambda j: -(j.get("f") or 0.34))  # biggest first
    log("jobs", [j["name"] for j in J])
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    load()
    with ctx.Pool(a.procs) as pool:
        for name, st in pool.imap_unordered(job, J):
            log("finished", name, st)
    log("all done")
