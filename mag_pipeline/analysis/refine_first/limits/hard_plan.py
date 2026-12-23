#!/usr/bin/env python
"""A harder planted set. The benchmark's donors are random genomes of the sample, so their coverage and composition often differ plainly; what a binner really
merges looks alike. Here every recipient (production bin, CheckM2 >= 70 / < 5, GUNC pass, with or without a reference; up to 8 per sample, seeded) gets the
donor bin of the same sample (>= 50 / < 10, GUNC pass) whose median coverage profile and tetranucleotides are closest to its own, and the donor contigs
closest to the recipient's centre are planted until 10% or 30% of its bp. Reference evidence is removed (set 'planted_hard' is scored without references).
-> <OUT>/hard_plan.json   usage: hard_plan.py [--per 8] [--procs 8]"""
import argparse, zlib
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rescore import *


def centre(m):
    o = load("prod", m); L = o["contigs"].length; big = [c for c in o["tnf"] if L[c] >= 2500] or list(o["tnf"]); return m, np.median(np.array([o["tnf"][c] for c in big]), axis=0), np.median(np.log2(o["cov"].values.astype(float) + .1), axis=0)


def sample(a):
    s, rec, don = a; C = {m: (t, c) for m, t, c in map(centre, sorted(set(rec) | set(don)))}; X = list(C.values()); st = max(1e-9, np.median([np.linalg.norm(a[0] - b[0]) for i, a in enumerate(X) for b in X[:i]])); sc = max(1e-9, np.median([np.sqrt(np.mean((a[1] - b[1]) ** 2)) for i, a in enumerate(X) for b in X[:i]])); out = {}
    dist = lambda p, q: np.hypot(np.linalg.norm(p[0] - q[0]) / st, np.sqrt(np.mean((p[1] - q[1]) ** 2)) / sc)
    for r in rec:
        d = min((x for x in don if x != r), key=lambda x: dist(C[r], C[x])); o, q = load("prod", r), load("prod", d); L = q["contigs"].length; names = [c for c in q["cov"].index if L[c] >= 1000 and c not in o["contigs"].index]
        z = sorted(names, key=lambda c: dist(C[r], (q["tnf"][c], np.log2(q["cov"].loc[c].values.astype(float) + .1)))); tot = o["contigs"].length.sum(); out[f"{r}__hard_d00"] = dict(sample=s, recipient=r, donor=d, dose=0.0, contigs=[], dist=float(dist(C[r], C[d])))
        for dose in (.1, .3):
            take, bp = [], 0
            for c in z:
                if bp + L[c] <= dose * 1.1 * tot: take.append(c); bp += L[c]
                if bp >= dose * tot: break
            if bp >= .9 * dose * tot: out[f"{r}__hard_d{int(dose * 100):02d}"] = dict(sample=s, recipient=r, donor=d, dose=dose, contigs=take, dist=float(dist(C[r], C[d])))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--per", type=int, default=8); p.add_argument("--procs", type=int, default=8); a = p.parse_args(); d = summary(); d = d[d.set == "prod"]; J = []
    for s, g in d.groupby("sample"):
        rec = g[(g.comp0 >= 70) & (g.cont0 < 5) & g.gunc_pass_0].mag; rec = sorted(rec, key=lambda m: zlib.crc32(m.encode()))[:a.per]; don = list(g[(g.comp0 >= 50) & (g.cont0 < 10) & g.gunc_pass_0].mag)
        if rec and len(don) > 2: J.append((s, rec, don))
    with ProcessPoolExecutor(a.procs) as ex: P = {k: v for x in ex.map(sample, J) for k, v in x.items()}
    json.dump(P, open(f"{OUT}/hard_plan.json", "w")); x = pd.DataFrame(P.values()); print(len(P), x.dose.value_counts().to_dict(), x.dist.describe().to_dict())
