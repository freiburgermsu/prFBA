#!/usr/bin/env python
"""The panel's masked arms with GTDB names as well against the same arms masked by NCBI names alone (PANEL10K_DESIGN.md, "Masks by
GTDB names as well": readouts 1, 4 and 5; the others are in steps.json, baselines.json and unnamed.json of each scoring).
  P10K_GTDB=data/panel10k_gtdb/gtdb_names.json python p10k_gtdb_compare.py     -> data/panel10k_fix/scores_gtdb/against_ncbi_masks.json"""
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
from _common import lineage_for  # noqa: E402

os.makedirs = _makedirs
D = os.path.join(os.path.dirname(HERE), "data")
F = os.path.join(D, "panel10k_fix")
MASKED = ("s16_fl_gmask", "s16_fl_fmask", "s16_v4_gmask", "s16_v4_fmask")
METRICS = ("flux_glc_internal", "flux_glc_exchange", "biolog_jaccard")
N = PS.gtdb()
assert N, "set P10K_GTDB"
P = json.load(open(os.path.join(D, "panel10k_gtdb", "plan.json")))["organisms"]
FAM = {g: o["lineage"]["family"] or g for g, o in P.items()}
rng = np.random.default_rng(1729)


def cells(folder):
    out = collections.defaultdict(dict)
    for c in csv.DictReader(open(os.path.join(F, folder, "cells.csv"))):
        if c["status"] == "ok":
            out[c["arm"]][c["genome_id"]] = {m: float(c[m]) for m in METRICS if c[m] not in ("", "None")} | {"unit": c["unit"]}
    return out


def ci(d, groups=None, n=4000):
    d = np.asarray(d, float)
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


memo = {}


def ncbi(g, rk):
    if (g, rk) not in memo:
        memo[g, rk] = lineage_for(int(g.split(".")[0])).get(rk) or PS.rank_name({"genome_id": g}, rk) or ""
    return memo[g, rk]


OLD, NEW = cells("scores_mm"), cells("scores_gtdb")
H = pickle.load(open(os.path.join(D, "panel10k_gtdb", "vote", "hoods.pkl"), "rb"))
out = {"masked_arms": {}, "other_arms": {}, "unplaced_weight": {}}
for a in sorted(set(OLD) | set(NEW)):
    both = sorted(OLD[a].keys() & NEW[a].keys())
    o = {"scored": [len(OLD[a]), len(NEW[a])], "both": len(both), "model_changed": sum(OLD[a][g]["unit"] != NEW[a][g]["unit"] for g in both)}
    for m in METRICS:
        gs = [g for g in both if m in OLD[a][g] and m in NEW[a][g]]
        o[m] = {"means_all": [round(float(np.mean([v[m] for v in X[a].values() if m in v])), 4) for X in (OLD, NEW)], "n": len(gs),
                "change": ci([NEW[a][g][m] - OLD[a][g][m] for g in gs]) if a in MASKED else round(float(np.mean([NEW[a][g][m] - OLD[a][g][m] for g in gs])), 6)}
        if a in MASKED and m == METRICS[0]:
            o[m]["change_by_family"] = ci([NEW[a][g][m] - OLD[a][g][m] for g in gs], [FAM[g] for g in gs])
            ch = [g for g in gs if OLD[a][g]["unit"] != NEW[a][g]["unit"]]
            o[m]["change_where_the_model_changed"] = [len(ch)] + ci([NEW[a][g][m] - OLD[a][g][m] for g in ch])
    out["masked_arms" if a in MASKED else "other_arms"][a] = o
sub = {}
for a in MASKED:
    rk = "Genus" if a.endswith("gmask") else "Family"
    w = {g: sum(x for q, x in h[a]["nb"] if not ncbi(q, rk) and not (q in N and g in N)) / sum(x for _, x in h[a]["nb"])
         for g, h in H.items() if a in h and h[a]["nb"]}
    m = METRICS[0]
    sets = {"source with a GTDB name": [g for g in NEW[a] if g in N], "source without": [g for g in NEW[a] if g not in N],
            "unplaced weight under 5%": [g for g in NEW[a] if w.get(g, 1) < .05], "no unplaced voter": [g for g in NEW[a] if w.get(g, 1) == 0]}
    out["unplaced_weight"][a] = {"mean": round(float(np.mean(list(w.values()))), 4), "mean, source with a GTDB name": round(float(np.mean([v for g, v in w.items() if g in N])), 4),
                                 "arms_with_any": round(float(np.mean([v > 0 for v in w.values()])), 4),
                                 "arms_under_5pct": round(float(np.mean([v < .05 for v in w.values()])), 4)}
    sub[a] = sets
    out["masked_arms"][a]["subsets"] = {k: {"n": len(gs), "mean": round(float(np.mean([NEW[a][g][m] for g in gs if m in NEW[a][g]])), 4)} for k, gs in sets.items() if gs}
# the steps on organisms whose masked arms have little unplaced weight in both regimes
out["steps_on_subsets"] = {}
for i in ("s16_fl", "s16_v4"):
    for k in ("source with a GTDB name", "unplaced weight under 5%"):
        gs = sorted(set(sub[f"{i}_gmask"][k]) & set(sub[f"{i}_fmask"][k]) & NEW[f"{i}_excl"].keys() & NEW[f"{i}_incl"].keys())
        v = {r: [NEW[f"{i}_{r}"][g].get(METRICS[0]) for g in gs] for r in ("incl", "excl", "gmask", "fmask")}
        ok = [j for j in range(len(gs)) if all(v[r][j] is not None for r in v)]
        out["steps_on_subsets"][f"{i}, {k}"] = {"n": len(ok), **{f"{x}-{y}": ci([v[x][j] - v[y][j] for j in ok]) for x, y in (("incl", "excl"), ("excl", "gmask"), ("gmask", "fmask"))}}
# added after the independent check of 2026-12-31: both maskings by one definition, and the lead over a random relative with one set of draws
HO = pickle.load(open(os.path.join(D, "panel10k_mm", "vote", "hoods.pkl"), "rb"))
SEL = {k: json.load(open(os.path.join(D, k, "selections_16s_deep5000.json")))["selections"] for k in ("panel10k_mm", "panel10k_gtdb")}
B = json.load(open(os.path.join(F, "scores_gtdb", "baseline_values.json")))
out["vote_weight"], out["random_relative"] = {}, {}
for a in MASKED:
    rk, m = "Genus" if a.endswith("gmask") else "Family", METRICS[0]
    i, r = a.rsplit("_", 1)
    for lab, X, k in (("NCBI names", HO, "panel10k_mm"), ("NCBI and GTDB names", H, "panel10k_gtdb")):
        t = {"placed by neither": [], "no NCBI name": [], "not in GTDB": []}
        cut = []
        for g, h in X.items():
            nb = h[a]["nb"] if a in h else None
            if not nb:
                continue
            tot = sum(w for _, w in nb)
            un = [(w, not ncbi(q, rk), q not in N) for q, w in nb]
            t["placed by neither"].append(sum(w for w, u, z in un if u and (z or g not in N)) / tot)
            t["no NCBI name"].append(sum(w for w, u, _ in un if u) / tot)
            t["not in GTDB"].append(sum(w for w, _, z in un if z) / tot)
            # the record was full before the mask, and its last voter still lies within 0.02 identity of the first: the list ends early
            rec = SEL[k][f"{g}__{'FullLength16S' if i == 's16_fl' else 'V4'}"]
            cut.append(rec["include"]["n_hits"] >= 100 and min(w for _, w in nb) > np.exp(-1))
        out["vote_weight"].setdefault(a, {})[lab] = {**{q: round(float(np.mean(v)), 4) for q, v in t.items()}, "list ends within 0.02 identity of the best": round(float(np.mean(cut)), 4)}
    out["vote_weight"][a]["sources not in GTDB"] = round(float(np.mean([g not in N for g in NEW[a]])), 4)
    b = B["family" if r == "gmask" else "phylum"]
    for lab, X, keep in (("masks by NCBI names", OLD, lambda g: True), ("masks by both", NEW, lambda g: True),
                         ("masks by both, source in GTDB", NEW, lambda g: g in N), ("masks by both, source not in GTDB", NEW, lambda g: g not in N)):
        gs = sorted(g for g in X[a] if g in b and m in X[a][g] and keep(g))
        d = [X[a][g][m] - b[g] for g in gs]
        out["random_relative"].setdefault(a, {})[lab] = {"n": len(gs), "organisms": ci(d), "families": ci(d, [FAM[g] for g in gs])}
json.dump(out, open(os.path.join(F, "scores_gtdb", "against_ncbi_masks.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
