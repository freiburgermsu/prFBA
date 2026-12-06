#!/usr/bin/env python3
"""Reference-free merges of step-8 clusters after V3 (PLAN.md): k-mer coverage and tetranucleotide
composition. cluster.py and analysis/depth_rank are imported read-only; the truth is read only by
the scorer (depth_rank.score and the trace readout). Exploratory, 2026-12-06.

  python merge_explore.py dev  [--threads 4]      # tune1-3 grid -> results/dev.tsv, results/choice.json
  python merge_explore.py full [--threads 4]      # chosen settings on FULL f = 1, 1/2, 1/4 -> results/full.tsv
"""
import argparse
import itertools
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
PRFBA = "/home/freiburger/Documents/prFBA"
sys.path.insert(0, PRFBA)
sys.path.insert(0, os.path.join(HERE, "..", "depth_rank"))
from mag_pipeline import cluster as CL  # noqa: E402  (read-only)
import depth_rank as DR  # noqa: E402  (read-only: load logic re-done below for any design, score reused)

SIM = PRFBA + "/mag_pipeline/validation/cluster_sim/work"
DESIGNS = {"tune1": "tune/nbhd-pre-85/1729/fragment_clusters.parquet",
           "tune2": "tune/nbhd-pre-85/1729/fragment_clusters.parquet",
           "tune3": "tune/nbhd-pre-85/1729/fragment_clusters.parquet",
           "full": "run/clusters/fragment_clusters.parquet"}
OUT = os.path.join(HERE, "results")
CACHE = os.path.join(HERE, "cache")
MIN_PAIRS = 20
GRID = {
    "COV": [dict(f=f, c_min=c) for f in (1.25, 1.5, 2.0) for c in (0.5, 1.0, 2.0)],
    "TNF": [dict(t=t) for t in (0.005, 0.0075, 0.01, 0.015, 0.02)],
    "BOTH": [dict(f=f, t=t, c_min=c) for f in (1.25, 1.5, 2.0) for t in (0.005, 0.0075, 0.01, 0.015, 0.02)
             for c in (0.5, 1.0, 2.0)],
    "BOTH0": [dict(f=f, t=t, c_min=c) for f in (1.25, 1.5, 2.0) for t in (0.005, 0.0075, 0.01, 0.015, 0.02)
              for c in (0.5, 1.0, 2.0)],
}


def log(*a):
    print(f"[cluster_merge {time.strftime('%-I:%M:%S %p %Z')}]", *a, flush=True)


def load_design(name):
    """depth_rank.load for any design (fragment names from that design's nbhd-pre-85 parquet)."""
    import glob
    import pyarrow.parquet as pq
    W = f"{SIM}/{name}"
    th = {k: v for k, v in np.load(W + "/run/clusters/work/tophits.npz").items()}
    pool = np.load(W + "/run/clusters/work/pool.npz")
    nC = len(pool["contig_names"])
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]]).astype(np.int64)
    names = pq.read_table(f"{W}/{DESIGNS[name]}", columns=["fragment"]).column("fragment").to_pylist()
    assert len(names) == len(th["status"]) == len(lengths)
    fr = pd.read_csv(W + "/truth/fragments.tsv", sep="\t", usecols=["fragment", "src"], dtype={"src": str})
    pr = pd.read_csv(W + "/truth/pairs.tsv.gz", sep="\t", usecols=["ordinal", "src"], dtype={"src": str})
    cmap = dict(zip(fr.fragment, fr.src))
    pmap = dict(zip(pr.ordinal.astype(int), pr.src))
    srcs = pd.read_csv(W + "/sources.tsv", sep="\t", dtype={"gid": str})
    sidx = {g: i for i, g in enumerate(srcs.gid)}
    src = np.full(len(names), -1, dtype=np.int64)
    kind = np.zeros(len(names), dtype=np.int8)
    ro = pool["read_ordinal"]
    cn = pool["contig_names"]
    for i, nm in enumerate(names):
        if nm.startswith("sim__reads|"):
            o = int(nm.rsplit("|", 1)[1])
            kind[i] = 1
            src[i] = sidx[pmap[o]]
            assert i >= nC and o == int(ro[i - nC])
        else:
            src[i] = sidx[cmap[nm]]
            assert nm == str(cn[i])
    assert (src >= 0).all() and kind[:nC].sum() == 0 and kind[nC:].all()
    L = json.load(open(W + "/lineages.json"))
    vocab = [str(x) for x in th["vocab"]]
    vlin = {r: np.array([(L.get(g) or {}).get(r) for g in vocab], dtype=object) for r in DR.RANKS}
    slin = {r: np.array([(L.get(g) or {}).get(r) for g in srcs.gid], dtype=object) for r in DR.RANKS}
    tri = glob.glob(W + "/run/clusters/work/ani/skani_triangle.*.tsv.gz")
    assert len(tri) == 1
    edges = CL.parse_skani_triangle(tri[0])
    DR.G.clear()
    DR.G.update(th=th, lengths=lengths, src=src, kind=kind, srcs=srcs, vlin=vlin, slin=slin, edges=edges,
                gi={g: i for i, g in enumerate(vocab)}, related=srcs.related.values.astype(int), nC=nC)


class Feats:
    """Per-fragment k-mer coverage sums for a kept-row mask, and tetranucleotide counts."""

    def __init__(self, name):
        z = np.load(f"{HERE}/feats/{name}.npz")
        self.nC, self.nR = int(z["nC"]), int(z["nR"])
        self.r_code, self.r_row = z["r_code"], z["r_row"]
        self.c_code, self.c_row = z["c_code"], z["c_row"]
        self.uniq, self.inv = np.unique(self.r_code, return_inverse=True)
        tnf = np.zeros((self.nC + self.nR, 136), dtype=np.float32)
        tnf[:self.nC] = z["c_tnf"]
        tnf[self.nC:] = z["r_tnf"]
        self.tnf = tnf

    def coverage(self, keep):
        """(sum, n) per fragment: reads sum(count - 1) over their sampled k-mers, counted over the kept
        reads only; contigs sum(count) over theirs (a contig's k-mers are not in the read table)."""
        n = self.nC + self.nR
        occ_keep = keep[self.r_row]
        cnt = np.bincount(self.inv[occ_keep], minlength=len(self.uniq))
        s = np.zeros(n)
        m = np.zeros(n)
        s += np.bincount(self.r_row[occ_keep], weights=cnt[self.inv[occ_keep]] - 1, minlength=n)
        m += np.bincount(self.r_row[occ_keep], minlength=n)
        pos = np.searchsorted(self.uniq, self.c_code)
        pos[pos >= len(self.uniq)] = 0
        hit = self.uniq[pos] == self.c_code
        cc = np.where(hit, cnt[pos], 0)
        ck = keep[self.c_row]
        s += np.bincount(self.c_row[ck], weights=cc[ck], minlength=n)
        m += np.bincount(self.c_row[ck], minlength=n)
        return s, m


def cluster_features(F, cov_s, cov_n, rows, labels, kind):
    K = int(labels.max()) + 1
    rp = kind[rows] == 1
    n_pairs = np.bincount(labels[rp], minlength=K)
    rs = np.bincount(labels[rp], weights=cov_s[rows][rp], minlength=K)
    rn = np.bincount(labels[rp], weights=cov_n[rows][rp], minlength=K)
    cs = np.bincount(labels[~rp], weights=cov_s[rows][~rp], minlength=K)
    cnn = np.bincount(labels[~rp], weights=cov_n[rows][~rp], minlength=K)
    cov = np.where(rn > 0, rs / np.maximum(rn, 1), cs / np.maximum(cnn, 1))
    M = sp.csr_matrix((np.ones(len(rows), np.float32), (labels, np.arange(len(rows)))), shape=(K, len(rows)))
    T = np.asarray(M @ F.tnf[rows]) + 1.0
    P = T / T.sum(1, keepdims=True)
    return n_pairs, cov, P


def merge(rule, p, n_pairs, cov, P):
    """Star merge, largest first: a cluster joins the admissible root (larger, already a root) with the
    smallest TNF distance (COV: smallest |ln coverage ratio|), else becomes a root."""
    K = len(n_pairs)
    order = np.argsort(-n_pairs, kind="stable")
    root = np.full(K, -1)
    roots = []
    lc = np.log(np.maximum(cov, 1e-9))
    for i in order:
        if roots and n_pairs[i] >= MIN_PAIRS:
            R = np.array(roots)
            ok = (n_pairs[R] > n_pairs[i]) & (n_pairs[R] >= MIN_PAIRS)
            d = np.sqrt(((P[R] - P[i]) ** 2).sum(1))
            dl = np.abs(lc[R] - lc[i])
            if rule == "COV":
                ok &= (cov[i] >= p["c_min"]) & (cov[R] >= p["c_min"]) & (dl <= np.log(p["f"]))
                key = dl
            elif rule == "TNF":
                ok &= d <= p["t"]
                key = d
            elif rule == "BOTH":
                ok &= (d <= p["t"]) & (cov[i] >= p["c_min"]) & (cov[R] >= p["c_min"]) & (dl <= np.log(p["f"]))
                key = d
            elif rule == "BOTH0":
                hi = (d <= p["t"]) & (cov[i] >= p["c_min"]) & (cov[R] >= p["c_min"]) & (dl <= np.log(p["f"]))
                lo = (cov[i] < p["c_min"]) & (d <= p["t"] / 2) & (dl <= np.log(p["f"]))
                ok &= hi | lo
                key = d
            else:
                raise ValueError(rule)
            if ok.any():
                j = R[np.flatnonzero(ok)[np.argmin(key[ok])]]
                root[i] = j
                continue
        roots.append(i)
        root[i] = i
    _, new = np.unique(root, return_inverse=True)
    return new


def trace_readout(rows, labels, cons):
    src, kind, srcs = DR.G["src"], DR.G["kind"], DR.G["srcs"]
    rp = kind[rows] == 1
    present = np.unique(src[rows][rp])
    npairs = srcs.n_pairs.values
    q = np.quantile(npairs[present], 0.25)
    trace = set(present[npairs[present] <= q].tolist())
    elig = np.array([c["eligible"] for c in cons])
    allm = pd.DataFrame({"c": labels, "s": src[rows]}).value_counts().reset_index(name="n")
    maj = allm.sort_values(["c", "n", "s"], ascending=[True, False, True]).drop_duplicates("c")
    maj_s = np.full(len(cons), -1)
    maj_s[maj.c.values] = maj.s.values
    leaders = set(np.unique(maj_s[elig & (maj_s >= 0)]).tolist())
    return len(trace), len(trace & leaders)


def evaluate(th, rows, labels, comp):
    cons = CL.consensus_clusters(th, rows, labels, DR.G["lengths"])
    sc = DR.score(th, rows, labels, cons, comp)
    nt, tl = trace_readout(rows, labels, cons)
    keys = ("n_clusters", "n_eligible", "organisms_present", "organisms_leading", "eligible_per_organism",
            "purity", "completeness", "ari", "cover90_clusters_related_median", "cover90_clusters_norelative_median")
    out = {k: sc[k] for k in keys}
    out.update(trace_n=nt, trace_leading=tl)
    return out


def setup(name, f, seed, threads):
    """Labels of V0 and V3 for a design at depth f (depth_rank's subsampling), cached."""
    load_design(name)
    th0 = DR.G["th"]
    n = len(th0["status"])
    keep = np.random.default_rng(seed).random(n) < f
    th = dict(th0)
    st = th0["status"].copy()
    st[~keep] = CL.TH_NO_HIT
    th["status"] = st
    os.makedirs(CACHE, exist_ok=True)
    cp = f"{CACHE}/{name}_f{f:g}_s{seed}.npz"
    if os.path.exists(cp):
        z = np.load(cp)
        rows, l0, l3 = z["rows"], z["l0"], z["l3"]
    else:
        _, (rec, rows, l0) = DR.run_variant(th, 10, threads)
        _, (_, _, l3) = DR.run_variant(th, 10, threads, merge=True, base=(rec, rows, l0))
        np.savez(cp, rows=rows, l0=l0, l3=l3)
    comp, _ = CL.neighbourhoods(th, "nbhd-pre-85", ani_edges=DR.G["edges"])
    return th, keep, rows, l0, l3, comp


def run_design(name, f, seed, threads, settings):
    th, keep, rows, l0, l3, comp = setup(name, f, seed, threads)
    F = Feats(name)
    cov_s, cov_n = F.coverage(keep)
    n_pairs, cov, P = cluster_features(F, cov_s, cov_n, rows, l3, DR.G["kind"])
    res = []
    base = dict(design=name, f=f, seed=seed)
    res.append(dict(base, rule="V0", params="", **evaluate(th, rows, l0, comp)))
    res.append(dict(base, rule="V3", params="", **evaluate(th, rows, l3, comp)))
    log(name, f, "V0/V3", res[0]["eligible_per_organism"], res[1]["eligible_per_organism"],
        res[1]["n_clusters"], res[1]["purity"], res[1]["ari"])
    for rule, p in settings:
        new3 = merge(rule, p, n_pairs, cov, P)
        lab = new3[l3]
        r = dict(base, rule=rule, params=json.dumps(p, sort_keys=True), **evaluate(th, rows, lab, comp))
        res.append(r)
    # cluster-level feature summary for the record
    return res, dict(n_pairs=n_pairs, cov=cov)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("dev", "full"))
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if a.mode == "dev":
        settings = [(r, p) for r, ps in GRID.items() for p in ps]
        allr = []
        for d in ("tune1", "tune2", "tune3"):
            res, _ = run_design(d, 1.0, 1000, a.threads, settings)
            allr += res
            pd.DataFrame(allr).to_csv(f"{OUT}/dev.tsv", sep="\t", index=False)
        df = pd.DataFrame(allr)
        choice = {}
        v3 = df[df.rule == "V3"].set_index("design")
        for rule in GRID:
            best = None
            for prm, g in df[df.rule == rule].groupby("params"):
                g = g.set_index("design")
                okk = all(g.loc[d, "organisms_leading"] >= v3.loc[d, "organisms_leading"]
                          and g.loc[d, "trace_leading"] >= v3.loc[d, "trace_leading"]
                          and g.loc[d, "purity"] >= v3.loc[d, "purity"] - 0.01
                          and g.loc[d, "ari"] >= v3.loc[d, "ari"] - 0.01 for d in v3.index)
                drop = float((v3.eligible_per_organism - g.eligible_per_organism).sum())
                if okk and (best is None or drop > best[1]):
                    best = (prm, drop)
            choice[rule] = None if best is None else dict(params=json.loads(best[0]), summed_drop=round(best[1], 3))
        json.dump(choice, open(f"{OUT}/choice.json", "w"), indent=1)
        log("choice", choice)
    else:
        choice = json.load(open(f"{OUT}/choice.json"))
        settings = [(r, c["params"]) for r, c in choice.items() if c]
        allr = []
        for f, seed in ((1.0, 1000), (0.5, 1011), (0.25, 1021)):
            res, _ = run_design("full", f, seed, a.threads, settings)
            allr += res
            pd.DataFrame(allr).to_csv(f"{OUT}/full.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
