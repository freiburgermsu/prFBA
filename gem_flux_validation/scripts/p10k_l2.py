#!/usr/bin/env python
"""Minimum-L2 readout (PANEL10K_DESIGN.md, "Rebuild"): one flux vector per model that does not
depend on the order of the model's reactions.

pFBA fixes growth at its maximum and minimises total flux, sum |v|; several vectors usually tie, and
the solver returns one of them. Here, among those ties, the vector with the smallest sum of squares
is taken. That problem is strictly convex, so its answer is unique. It is a numerical convention,
not a claim about how cells route flux (reports/L2 tie-break and flux concentration.md).

For each model: g = max growth; T = min sum|v| at growth >= g (1 - GTOL); then
min sum v^2 with growth >= g (1 - GTOL) and sum|v| <= T (1 + TTOL). All reactions count in both
sums, as in cobra's pfba. Fluxes are read from the saved model (models/<unit>.json.gz), on the
glucose medium, so no model is rebuilt.
  run    --models DIR --out FILE.jsonl.gz [--workers N]     one line per model, resumable by unit
  check  --models DIR --n 40        solve each model twice, the second time with its reactions and
                                    metabolites shuffled, and compare pFBA and L2 with themselves
"""
import argparse
import gzip
import json
import multiprocessing as mp
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
GTOL, TTOL, EPS = 1e-6, 1e-6, 1e-6
_M = {}


def _init():
    import gf_core as G
    os.environ["OMP_NUM_THREADS"] = "1"
    G.PINS["modelseedpy"] = os.path.join(G.DOCS, "ModelSEEDpy-p10kfix")
    cpds, _ = G.load_named_medium(G.GLUCOSE_MEDIUM)
    import gurobipy as gp
    env = gp.Env(params={"OutputFlag": 0, "Threads": 1})
    _M.update(cpds=cpds, env=env, gp=gp)


def load(path, shuffle=None):
    """The model as arrays, on glucose: stoichiometry, bounds, reaction ids, biomass index."""
    import scipy.sparse as sp
    d = json.load(gzip.open(path))
    rx, mt = d["reactions"], [m["id"] for m in d["metabolites"]]
    if shuffle is not None:
        rng = random.Random(shuffle)
        rng.shuffle(rx)
        rng.shuffle(mt)
    mi = {m: i for i, m in enumerate(mt)}
    r, c, v = [], [], []
    lb, ub = np.empty(len(rx)), np.empty(len(rx))
    for j, x in enumerate(rx):
        for m, k in x["metabolites"].items():
            r.append(mi[m])
            c.append(j)
            v.append(k)
        lb[j], ub[j] = x["lower_bound"], x["upper_bound"]
        if x["id"].startswith("EX_"):          # phenotype_arm.set_media_bounds
            lo, hi = _M["cpds"].get(x["id"][3:-3], (0.0, 100.0))
            lb[j], ub[j] = (lo, max(hi, 0.0)) if x["id"][3:-3] in _M["cpds"] else (0.0, 100.0)
    ids = [x["id"] for x in rx]
    return sp.csr_matrix((v, (r, c)), shape=(len(mt), len(rx))), lb, ub, ids, ids.index("bio1")


def solve(S, lb, ub, bio):
    """-> (growth, pFBA vector, minimum-L2 vector) or (growth, None, None) without growth"""
    gp, GRB = _M["gp"], _M["gp"].GRB
    n = len(lb)
    m = gp.Model(env=_M["env"])
    m.Params.FeasibilityTol = m.Params.OptimalityTol = 1e-9
    v = m.addMVar(n, lb=lb, ub=ub)
    m.addConstr(S @ v == 0)
    m.setObjective(v[bio], GRB.MAXIMIZE)
    m.optimize()
    if m.Status != GRB.OPTIMAL or m.ObjVal < 1e-5:
        return (m.ObjVal if m.Status == GRB.OPTIMAL else float("nan")), None, None
    g = m.ObjVal
    v[bio].LB = g * (1 - GTOL)
    a = m.addMVar(n, lb=0.0)                   # a = |v| at the optimum
    m.addConstr(a >= v)
    m.addConstr(a >= -v)
    m.setObjective(a.sum(), GRB.MINIMIZE)
    m.optimize()
    if m.Status != GRB.OPTIMAL:
        return g, None, None
    T, p = m.ObjVal, v.X.copy()
    m.addConstr(a.sum() <= T * (1 + TTOL))
    m.setObjective(v @ v, GRB.MINIMIZE)
    m.Params.Method, m.Params.BarConvTol, m.Params.BarHomogeneous = 2, 1e-12, 1
    m.optimize()
    if m.Status not in (GRB.OPTIMAL, GRB.SUBOPTIMAL):
        return g, p, None
    return g, p, v.X.copy()


def internal(ids, x):
    return {i: round(float(k), 6) for i, k in zip(ids, x) if i.startswith("rxn") and abs(k) > EPS}


def one(path):
    t = time.time()
    try:
        S, lb, ub, ids, b = load(path)
        g, p, q = solve(S, lb, ub, b)
        rec = {"growth": round(g, 6), "l2": None if q is None else internal(ids, q),
               "pfba": None if p is None else internal(ids, p)}
    except Exception as e:  # noqa: BLE001
        rec = {"error": f"{type(e).__name__}: {e}"}
    return {"unit": os.path.basename(path)[:-8], **rec, "t": round(time.time() - t, 2)}


def twice(path):
    from score import ruzicka
    t, out = time.time(), []
    for sh in (None, 1, 2):
        S, lb, ub, ids, b = load(path, sh)
        g, p, q = solve(S, lb, ub, b)
        out.append((g, p is not None and internal(ids, p), q is not None and internal(ids, q)))
    if not all(o[2] for o in out):
        return os.path.basename(path)[:-8], None, None, None, None, None
    (_, p0, q0), rest = out[0], out[1:]
    return (os.path.basename(path)[:-8], min(ruzicka(p0, p) for _, p, _ in rest),
            min(ruzicka(q0, q) for *_, q in rest), ruzicka(p0, q0),
            sum(abs(x) for x in q0.values()) / sum(abs(x) for x in p0.values()), round((time.time() - t) / 3, 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run", "check"))
    ap.add_argument("--models", required=True)
    ap.add_argument("--out")
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--n", type=int, default=40)
    a = ap.parse_args()
    fs = sorted(os.path.join(a.models, f) for f in os.listdir(a.models) if f.endswith(".json.gz"))
    with mp.get_context("spawn").Pool(a.workers, initializer=_init) as pool:
        if a.mode == "check":
            random.Random(7).shuffle(fs)
            rows = pool.map(twice, fs[:a.n], chunksize=1)
            ok = [r for r in rows if r[1] is not None]
            q = lambda k: [round(float(x), 4) for x in np.quantile([r[k] for r in ok], (0, .1, .5, .9, 1))]  # noqa: E731
            print(f"{len(ok)} of {len(rows)} models solved; each compared with itself, reactions shuffled twice")
            print("            min     10%     median  90%     max")
            print("pFBA self  ", q(1), " mean", round(float(np.mean([r[1] for r in ok])), 4))
            print("L2 self    ", q(2), " mean", round(float(np.mean([r[2] for r in ok])), 6))
            print("pFBA vs L2 ", q(3))
            print("internal flux L2/pFBA", q(4), " seconds per model", q(5))
            for r in sorted(ok, key=lambda r: r[2])[:4]:
                print("lowest L2 self:", *r)
            return
        have = set()
        if os.path.exists(a.out):
            with gzip.open(a.out, "rt") as fh:
                have = {q["unit"] for q in map(json.loads, fh) if "error" not in q}   # an error is tried again
        todo = [f for f in fs if os.path.basename(f)[:-8] not in have]
        print(len(todo), "models to solve", flush=True)
        with gzip.open(a.out, "at") as fh:
            for k, r in enumerate(pool.imap_unordered(one, todo, chunksize=8), 1):
                fh.write(json.dumps(r) + "\n")
                if k % 1000 == 0:
                    print(time.strftime("%H:%M:%S"), k, "of", len(todo), flush=True)


if __name__ == "__main__":
    main()
