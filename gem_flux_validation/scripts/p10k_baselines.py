#!/usr/bin/env python
"""What an arm's agreement should be read against: the truth model of another panel genome in place of the prediction.
For each organism one random other genome (seed 1729; the panel holds one genome per species) of
  genus    its NCBI genus            family   its family, another genus
  phylum   its phylum, another family            other    another phylum, same template
With P10K_GTDB (p10k_gtdb_names.py) "another genus" and "another family" hold by GTDB's names too, as in the masks: a drawn genome that
GTDB places in the source's genus (family) is drawn again, and all other draws stay as they were.
and the signed Ruzicka similarity of the internal glucose fluxes. Then each arm minus each baseline on the organisms both score.
  python p10k_baselines.py RES UNITS MODELS [PLAN]      -> RES/baselines.json"""
import collections
import csv
import json
import multiprocessing as mp
import os
import random
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
RES, UNITS, MODELS = sys.argv[1:4]
PLAN = sys.argv[4] if len(sys.argv) > 4 else os.path.join(os.path.dirname(HERE), "data", "panel10k", "plan.json")
F = {}


def flux(u):
    r = json.load(open(os.path.join(MODELS, f"{u}.json")))
    return u, (((r.get("record") or {}).get("pfba") or {}).get("glucose") or {}).get("internal")


def pair(j):
    from score import ruzicka
    return j[0], j[1], ruzicka(F[j[2]], F[j[3]])


def main():
    global F
    O = json.load(open(PLAN))["organisms"]
    U = {g: u for u, x in json.load(open(UNITS)).items() for g in x["truth_of"]}
    with mp.Pool(12) as pool:
        F = {u: f for u, f in pool.imap_unordered(flux, sorted(set(U.values())), chunksize=100) if f}
    gs = sorted(g for g in O if U.get(g) in F)
    ok = lambda x: bool(x) and not str(x).startswith("unclassified_")  # noqa: E731
    by = collections.defaultdict(list)
    for g in gs:
        L = O[g]["lineage"]
        for r in ("genus", "family", "phylum"):
            if ok(L.get(r)):
                by[r, L[r], O[g]["template"]].append(g)
        by["template", O[g]["template"]].append(g)
    rng, jobs = random.Random(1729), []
    N, again, redrawn = json.load(open(os.environ["P10K_GTDB"])) if os.environ.get("P10K_GTDB") else {}, random.Random(1730), collections.Counter()
    near = lambda g, x, k: k in ("family", "phylum") and g in N and x in N and N[g][k == "phylum"] == N[x][k == "phylum"]  # noqa: E731
    for g in gs:
        L, t = O[g]["lineage"], O[g]["template"]
        pools = {"genus": [x for x in by["genus", L.get("genus"), t] if x != g] if ok(L.get("genus")) else [],
                 "family": [x for x in by["family", L.get("family"), t] if ok(O[x]["lineage"].get("genus")) and
                            O[x]["lineage"]["genus"] != L.get("genus")] if ok(L.get("family")) and ok(L.get("genus")) else [],
                 "phylum": [x for x in by["phylum", L.get("phylum"), t] if ok(O[x]["lineage"].get("family")) and
                            O[x]["lineage"]["family"] != L.get("family")] if ok(L.get("phylum")) and ok(L.get("family")) else []}
        for k, v in pools.items():
            if v:
                x = rng.choice(v)
                if near(g, x, k):
                    v = [y for y in v if not near(g, y, k)]
                    redrawn[k, "drawn again" if v else "left out"] += 1
                    if not v:
                        continue
                    x = again.choice(v)
                jobs.append((g, k, U[g], U[x]))
        for _ in range(50):
            x = rng.choice(by["template", t])
            if O[x]["lineage"].get("phylum") != L.get("phylum"):
                jobs.append((g, "other", U[g], U[x]))
                break
    B = collections.defaultdict(dict)
    with mp.get_context("fork").Pool(12) as pool:
        for g, k, v in pool.imap_unordered(pair, jobs, chunksize=200):
            B[k][g] = v
    out = {"baselines": {k: {"n": len(v), "mean": float(np.mean(list(v.values()))), "sd": float(np.std(list(v.values()), ddof=1))}
                         for k, v in B.items()}, "arm_minus_baseline": {}, "gtdb": {f"{a}, {b}": n for (a, b), n in redrawn.items()}}
    A, nr = collections.defaultdict(dict), np.random.default_rng(1729)
    for c in csv.DictReader(open(os.path.join(RES, "cells.csv"))):
        if c["status"] == "ok" and c["flux_glc_internal"] not in ("", "None"):
            A[c["arm"]][c["genome_id"]] = float(c["flux_glc_internal"])
    for a, v in A.items():
        for k, b in B.items():
            d = np.array([v[g] - b[g] for g in v if g in b])
            m = [d[nr.integers(0, len(d), len(d))].mean() for _ in range(2000)]
            out["arm_minus_baseline"][f"{a} - {k}"] = {"n": len(d), "arm": float(np.mean([v[g] for g in v if g in b])), "baseline": float(np.mean([b[g] for g in v if g in b])),
                                                       "diff": float(d.mean()), "ci": [float(np.percentile(m, q)) for q in (2.5, 97.5)]}
    json.dump(out, open(os.path.join(RES, "baselines.json"), "w"), indent=1)
    json.dump(B, open(os.path.join(RES, "baseline_values.json"), "w"))
    for k, v in out["baselines"].items():
        print(k, v["n"], round(v["mean"], 3), "+-", round(v["sd"], 3))
    for k, v in out["arm_minus_baseline"].items():
        print(f"  {k:28s} n {v['n']:5d}  {v['arm']:.3f} vs {v['baseline']:.3f}  {v['diff']:+.3f} ({v['ci'][0]:+.3f} to {v['ci'][1]:+.3f})")


if __name__ == "__main__":
    main()
