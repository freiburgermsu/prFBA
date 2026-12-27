#!/usr/bin/env python
"""Partly concentrated tie-break (Andrew, 2026-12-22: the 75th percentile of the summed squares, neither the
lowest nor the highest). Prototype on the three-fix trial models.

Among the pFBA ties (same growth, same total flux), many vectors share one sum of squares, so a percentile alone
does not name one vector. It does on a line between two unique vectors:
  even    the minimum-L2 vector: flux spread as evenly as the ties allow
  led     the concentrated end: of the ties, the one with the least flux through reactions without a gene
          (gapfilled); remaining ties by minimum L2
  p75     on the line from even to led, the point whose sum of squares is 75% of the way
Also `far`: the concentrated end found without evidence, by pushing the sum of squares up from `even` until no
linear step raises it (a local maximum, so only a lower bound of the true maximum).
  python p10k_l2_partial.py            40 models: uniqueness (reactions shuffled) and room between the ends
  python p10k_l2_partial.py --arms     flux agreement of the trial's four arms under each rule"""
import gzip
import json
import multiprocessing as mp
import os
import random
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p10k_l2 as L  # noqa: E402

TRIAL = os.path.join(HERE, "..", "atp_loops", "data", "arms", "A8_trial")
Q = 0.75


def genes(path):
    return {r["id"] for r in json.load(gzip.open(path))["reactions"] if r.get("gene_reaction_rule")}


def rules(path, shuffle=None):
    S, lb, ub, ids, bio = L.load(path, shuffle)
    gp, GRB = L._M["gp"], L._M["gp"].GRB
    backed = genes(path)
    free = np.array([not (i in backed or i.startswith(("EX_", "bio", "DM_", "SK_", "ATPM"))) for i in ids], float)
    m = gp.Model(env=L._M["env"])
    m.Params.FeasibilityTol = m.Params.OptimalityTol = 1e-9
    n = len(lb)
    v, a = m.addMVar(n, lb=lb, ub=ub), m.addMVar(n, lb=0.0)
    m.addConstr(S @ v == 0)
    m.addConstr(a >= v)
    m.addConstr(a >= -v)

    def lin(c, sense=GRB.MINIMIZE):
        m.Params.Method = -1
        m.setObjective(c, sense)
        m.optimize()
        return m.Status == GRB.OPTIMAL

    def quad():
        m.Params.Method, m.Params.BarConvTol, m.Params.BarHomogeneous = 2, 1e-12, 1
        m.setObjective(v @ v, GRB.MINIMIZE)
        m.optimize()
        return v.X.copy() if m.Status in (GRB.OPTIMAL, GRB.SUBOPTIMAL) else None
    if not lin(v[bio], GRB.MAXIMIZE) or m.ObjVal < 1e-5:
        return None
    v[bio].LB = m.ObjVal * (1 - L.GTOL)
    lin(a.sum())
    pfba, T = v.X.copy(), m.ObjVal
    m.addConstr(a.sum() <= T * (1 + L.TTOL))
    even = quad()
    # far: ascend the convex sum of squares by successive linear steps
    x = even
    for _ in range(30):
        lin((x + 1e-3 * np.sign(x)) @ v, GRB.MAXIMIZE)
        y = v.X.copy()
        if y @ y <= x @ x * (1 + 1e-7):
            break
        x = y
    far = x
    lin(free @ a)
    m.addConstr(free @ a <= m.ObjVal + 1e-6 * max(1.0, T))
    led = quad()
    if even is None or led is None:
        return None
    lo, hi = even @ even, led @ led
    d = led - even
    A, B, C = d @ d, 2 * even @ d, -(Q * (hi - lo))
    t = 0.0 if A < 1e-9 else (-B + np.sqrt(max(B * B - 4 * A * C, 0))) / (2 * A)
    p75 = even + min(max(t, 0), 1) * d
    return ids, dict(pfba=pfba, even=even, p75=p75, led=led, far=far), dict(t=float(t), lo=lo, hi=hi, far=far @ far)


def uniq(path):
    from score import ruzicka
    base, oth = rules(path), [rules(path, s) for s in (1, 2)]
    if base is None or None in oth:
        return None
    I = lambda r, k: L.internal(r[0], r[1][k])  # noqa: E731
    return {k: min(ruzicka(I(base, k), I(o, k)) for o in oth) for k in base[1]} | {
        "room_led": base[2]["hi"] / base[2]["lo"] - 1, "room_far": base[2]["far"] / base[2]["lo"] - 1,
        "even_vs_led": ruzicka(I(base, "even"), I(base, "led")), "t": base[2]["t"]}


def flux(path):
    r = rules(path)
    return os.path.basename(path)[:-8], None if r is None else {k: L.internal(r[0], x) for k, x in r[1].items()}


def main():
    from score import ruzicka
    fs = sorted(os.path.join(TRIAL, f) for f in os.listdir(TRIAL) if f.endswith(".json.gz"))
    with mp.get_context("spawn").Pool(16, initializer=L._init) as pool:
        if "--arms" not in sys.argv:
            random.Random(7).shuffle(fs)
            R = [r for r in pool.map(uniq, fs[:40], chunksize=1) if r]
            print(len(R), "models; agreement with itself after shuffling (min of two), then room between the ends")
            for k in R[0]:
                x = np.array([r[k] for r in R])
                print(f"{k:12s} mean {x.mean():.4f}  min {x.min():.4f}  median {np.median(x):.4f}  max {x.max():.4f}")
            return
        F = dict(pool.imap_unordered(flux, fs, chunksize=8))
    s = json.load(open(os.path.join(TRIAL, "..", "..", "headline_sample.json")))
    orgs = s if isinstance(s, list) else s.get("organisms") or list(s)
    V = json.load(open(os.path.join(HERE, "..", "data", "panel10k", "units_vote.json")))
    cu = {(g, a): u for u, x in V.items() for g, a in x["cells"]}
    keys = ("pfba", "even", "p75", "led", "far")
    print("arm".ljust(14), "n   ", "  ".join(k.ljust(13) for k in keys))
    for a in ("s16_fl_incl", "s16_fl_excl", "s16_v4_excl", "s16_fl_fmask"):
        P = [(F.get(cu.get((g, "truth"))), F.get(cu.get((g, a)))) for g in orgs]
        P = [p for p in P if p[0] and p[1]]
        X = {k: np.array([ruzicka(t[k], u[k]) for t, u in P]) for k in keys}
        print(a.ljust(14), len(P), "  ".join(f"{X[k].mean():.3f}±{X[k].std(ddof=1):.3f}".ljust(13) for k in keys))


if __name__ == "__main__":
    main()
