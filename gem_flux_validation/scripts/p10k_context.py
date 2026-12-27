#!/usr/bin/env python
"""Facts that must stand beside the panel's scores: the change from the first run on organisms both runs score, the source-kept means
without the cells whose model is the truth model, how many organisms follow the average, MAG against 16S, coverage among askable
organisms.   python p10k_context.py RES PLAN    -> RES/context.json"""
import collections
import csv
import json
import os
import sys

import numpy as np

RES, PLAN = sys.argv[1:3]
D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
REG = ("incl", "excl", "gmask", "fmask")
rng = np.random.default_rng(1729)


def read(p):
    v, same = collections.defaultdict(dict), set()
    for c in csv.DictReader(open(p)):
        if c["status"] == "ok" and c["flux_glc_internal"] not in ("", "None"):
            v[c["genome_id"]][c["arm"]] = float(c["flux_glc_internal"])
            if c.get("same_model_as_truth") == "True":
                same.add((c["genome_id"], c["arm"]))
    return v, same


def ci(d, n=5000):
    d = np.asarray(d)
    m = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(n)]
    return [round(float(x), 4) for x in (d.mean(), np.percentile(m, 2.5), np.percentile(m, 97.5))]


N, same = read(os.path.join(RES, "cells.csv"))
O, _ = read(os.path.join(D, "panel10k", "cells.csv"))
P = json.load(open(PLAN))["organisms"]
out = {"against_first_run": {}, "kept_without_identical_models": {}, "monotone": {}, "mag_against_16s": {}, "coverage": {}}
for a in sorted({a for v in N.values() for a in v}):
    gs = [g for g in N if a in N[g] and a in O.get(g, {})]
    out["against_first_run"][a] = {"n": len(gs), "all": ci([N[g][a] - O[g][a] for g in gs])}
    for t in ("gramneg", "grampos", "archaea"):
        d = [N[g][a] - O[g][a] for g in gs if P[g]["template"] == t]
        if len(d) > 100:
            out["against_first_run"][a][t] = [len(d)] + ci(d, 2000)
    if a.endswith("incl"):
        x = [N[g][a] for g in N if a in N[g] and (g, a) not in same]
        out["kept_without_identical_models"][a] = {"n": len(x), "mean": round(float(np.mean(x)), 4), "identical": sum(b == a for _, b in same)}
    st = collections.Counter(o["arms"][a]["status"] for o in P.values())
    ask = len(P) - sum(st[k] for k in ("no_record", "mask_undefined", "no_draft"))
    out["coverage"][a] = {"askable": ask, "answered": st["ok"], "share": round(st["ok"] / ask, 4)}
for i in ("s16_fl", "s16_v4"):
    gs = [g for g in N if all(f"{i}_{r}" in N[g] for r in REG)]
    x = np.array([[N[g][f"{i}_{r}"] for r in REG] for g in gs])
    s = np.diff(x, axis=1)
    out["monotone"][i] = {"n": len(gs), "never_rises": round(float((s <= 1e-9).all(axis=1).mean()), 3),
                          "steps": {f"{a}-{b}": {"falls": round(float((s[:, k] < -1e-9).mean()), 3), "rises": round(float((s[:, k] > 1e-9).mean()), 3)}
                                    for k, (a, b) in enumerate(zip(REG, REG[1:]))}}
    gs = [g for g in N if "mag_c100_excl" in N[g] and f"{i}_excl" in N[g]]
    out["mag_against_16s"][i] = [len(gs)] + ci([N[g]["mag_c100_excl"] - N[g][f"{i}_excl"] for g in gs])
json.dump(out, open(os.path.join(RES, "context.json"), "w"), indent=1)
print(json.dumps(out, indent=0))
