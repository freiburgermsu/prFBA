#!/usr/bin/env python
"""How much of the masked arms' vote comes from genomes that NCBI leaves without a name at the masked rank, and whether the seven matched
baseline differences hold without them and when whole families are resampled. With P10K_GTDB (p10k_gtdb_names.py) a voter counts as
placed also when GTDB names both it and the source. -> RES/unnamed.json
  python p10k_unnamed.py RES MM_DIR"""
import collections
import csv
import json
import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_makedirs, os.makedirs = os.makedirs, lambda *a, **k: None      # _common makes its own folders, at a fixed path, when it is imported
import p10k_select as PS  # noqa: E402
import plan as PL  # noqa: E402,F401
import _common  # noqa: E402
from _common import _norm, lineage_for  # noqa: E402

os.makedirs = _makedirs
ROOT = os.path.dirname(os.path.dirname(HERE))        # the NCBI taxdump lies in the repository folder
_common.TAXDUMP_NODES, _common.TAXDUMP_NAMES = (os.path.join(ROOT, f) for f in ("nodes.dmp", "names.dmp"))

RES, MM = sys.argv[1:3]
H = pickle.load(open(os.path.join(MM, "vote", "hoods.pkl"), "rb"))
P = json.load(open(os.path.join(MM, "plan.json")))["organisms"]
B = json.load(open(os.path.join(RES, "baseline_values.json")))
A = collections.defaultdict(dict)
for c in csv.DictReader(open(os.path.join(RES, "cells.csv"))):
    if c["status"] == "ok" and c["flux_glc_internal"] not in ("", "None"):
        A[c["arm"]][c["genome_id"]] = float(c["flux_glc_internal"])
memo = {}


def name(g, rk):
    if (g, rk) not in memo:
        memo[g, rk] = lineage_for(int(g.split(".")[0])).get(rk) or PS.rank_name({"genome_id": g}, rk) or ""
    return memo[g, rk]


N = PS.gtdb()


def placed(q, g, rk):
    """Whether either taxonomy can say if voter q belongs to source g's genus (family)."""
    return bool(name(q, rk)) or (q in N and g in N)


rng = np.random.default_rng(1729)
out = {"voters": {}, "weight_unnamed": {}, "all_voters_named": {}, "by_family": {}}
V = {g for v in H.values() for h in v.values() for g, _ in h["nb"]}
for rk in ("Genus", "Family"):
    out["voters"][rk] = {"n": len(V), "unnamed": round(sum(not name(g, rk) for g in V) / len(V), 4),
                         **({"named_by_neither": round(sum(not name(g, rk) and g not in N for g in V) / len(V), 4)} if N else {})}
named = {}
for a in ("s16_fl_gmask", "s16_v4_gmask", "s16_fl_fmask", "s16_v4_fmask"):
    rk = "Genus" if a.endswith("gmask") else "Family"
    w = {g: sum(x for q, x in h[a]["nb"] if not placed(q, g, rk)) / sum(x for _, x in h[a]["nb"]) for g, h in H.items() if a in h and h[a]["nb"]}
    out["weight_unnamed"][a] = {"mean": round(float(np.mean(list(w.values()))), 4), "arms_with_any": round(float(np.mean([x > 0 for x in w.values()])), 4)}
    named[a] = {g for g, x in w.items() if x == 0}


def boot(d, groups=None, n=4000):
    d = np.asarray(d)
    if groups is None:
        m = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(n)]
    else:
        by = collections.defaultdict(list)
        for x, g in zip(d, groups):
            by[g].append(x)
        s, k = np.array([sum(v) for v in by.values()]), np.array([len(v) for v in by.values()])
        i = rng.integers(0, len(s), (n, len(s)))
        m = s[i].sum(1) / k[i].sum(1)
    return [round(float(x), 4) for x in (d.mean(), np.percentile(m, 2.5), np.percentile(m, 97.5))]


for a, b in (("mag_c100_excl", "genus"), ("s16_fl_excl", "genus"), ("s16_v4_excl", "genus"), ("s16_fl_gmask", "family"),
             ("s16_v4_gmask", "family"), ("s16_fl_fmask", "phylum"), ("s16_v4_fmask", "phylum")):
    gs = sorted(g for g in A[a] if g in B[b])
    d = [A[a][g] - B[b][g] for g in gs]
    out["by_family"][f"{a} - {b}"] = {"n": len(gs), "organisms": boot(d), "families": boot(d, [P[g]["lineage"]["family"] or g for g in gs])}
    if a in named:
        k = [g for g in gs if g in named[a]]
        out["all_voters_named"][f"{a} - {b}"] = [len(k)] + boot([A[a][g] - B[b][g] for g in k])
        out["all_voters_named"][f"{a} mean, named / other"] = [round(float(np.mean([A[a][g] for g in A[a] if (g in named[a]) == q])), 4) for q in (True, False)]
json.dump(out, open(os.path.join(RES, "unnamed.json"), "w"), indent=1)
print(json.dumps(out, indent=0))
