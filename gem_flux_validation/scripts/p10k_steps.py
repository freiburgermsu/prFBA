#!/usr/bin/env python
"""Paired tests of the panel's statements (PANEL10K_DESIGN.md, "What would change a conclusion") and two sensitivity readouts.
  steps     each step of an input's gradient, on the organisms that all four of its regimes score: mean difference with a paired
            bootstrap 95% interval (10,000 resamples of organisms); a step whose interval includes 0 is not resolved
  inputs    full-length 16S minus V4 in each regime, on the organisms both score
  readouts  pfba (cells.csv), pairs (the flux of exact duplicate reactions summed before comparing), l2 (minimum-L2 vector)
  python p10k_steps.py RES UNITS MODELS [--l2 FILE]     -> RES/steps.json"""
import argparse
import collections
import csv
import gzip
import json
import multiprocessing as mp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
REG = ("incl", "excl", "gmask", "fmask")
TPL = os.path.join(os.environ.get("GF_DOCS", os.path.expanduser("~/Documents")), "ModelSEEDTemplates-panel-curated", "templates", "v7.0", "")
A = PAIR = None


def duplicates():
    """{reaction: (representative, sign)} of reactions with one equation, over the three templates"""
    out = {}
    for f in ("GramNegModelTemplateV7.json", "GramPosModelTemplateV7.json", "ArchaeaTemplateV6.json"):
        by = collections.defaultdict(list)
        for r in json.load(open(TPL + f))["reactions"]:
            e = tuple(sorted((g["templatecompcompound_ref"].split("/")[-1], float(g["coefficient"])) for g in r["templateReactionReagents"]
                             if g["coefficient"]))
            if not e or not r["id"].startswith("rxn"):
                continue
            s = 1 if e[0][1] > 0 else -1
            by[tuple((c, s * k) for c, k in e)].append((r["id"], s))
        for v in by.values():
            if len(v) > 1:
                v = sorted(v)
                for i, s in v:
                    out[i + "0"] = (v[0][0] + "0", s * v[0][1])
    return out


def summed(f):
    out = collections.defaultdict(float)
    for k, v in f.items():
        r, s = PAIR.get(k, (k, 1))
        out[r] += s * v
    return {k: v for k, v in out.items() if abs(v) > 1e-9}


def org(job):
    """pairs readout of one organism"""
    from score import ruzicka
    g, cells = job
    load = lambda u: ((json.load(open(os.path.join(A.models, f"{u}.json")))["record"].get("pfba") or {}).get("glucose") or {}).get("internal")  # noqa: E731
    t = load(cells["truth"])
    if not t:
        return g, {}
    t = summed(t)
    return g, {a: ruzicka(t, summed(p)) for a, u in cells.items() if a != "truth" for p in [load(u)] if p}


def boot(d, rng):
    d = np.asarray(d)
    m = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(10000)])
    return [round(float(d.mean()), 4), round(float(np.percentile(m, 2.5)), 4), round(float(np.percentile(m, 97.5)), 4)]


def tests(val):
    rng, out = np.random.default_rng(1729), {"steps": {}, "inputs": {}, "arms": {}}
    for a in sorted({a for v in val.values() for a in v}):
        x = [v[a] for v in val.values() if a in v]
        out["arms"][a] = {"n": len(x), "mean": round(float(np.mean(x)), 4), "sd": round(float(np.std(x, ddof=1)), 4)}
    for i in ("s16_fl", "s16_v4"):
        gs = sorted(g for g, v in val.items() if all(f"{i}_{r}" in v for r in REG))
        out["steps"][i] = {"n": len(gs), "means": {r: round(float(np.mean([val[g][f"{i}_{r}"] for g in gs])), 4) for r in REG}}
        for a, b in zip(REG, REG[1:]):
            out["steps"][i][f"{a}-{b}"] = boot([val[g][f"{i}_{a}"] - val[g][f"{i}_{b}"] for g in gs], rng)
    gs = sorted(g for g, v in val.items() if "mag_c100_incl" in v and "mag_c100_excl" in v)
    out["steps"]["mag_c100"] = {"n": len(gs), "incl-excl": boot([val[g]["mag_c100_incl"] - val[g]["mag_c100_excl"] for g in gs], rng)}
    for r in REG:
        gs = sorted(g for g, v in val.items() if f"s16_fl_{r}" in v and f"s16_v4_{r}" in v)
        out["inputs"][f"fl-v4 {r}"] = [len(gs)] + boot([val[g][f"s16_fl_{r}"] - val[g][f"s16_v4_{r}"] for g in gs], rng)
    return out


def main():
    global A, PAIR
    ap = argparse.ArgumentParser()
    ap.add_argument("res"), ap.add_argument("units"), ap.add_argument("models"), ap.add_argument("--l2")
    A = ap.parse_args()
    PAIR = duplicates()
    ok = collections.defaultdict(dict)
    pf = collections.defaultdict(dict)
    for c in csv.DictReader(open(os.path.join(A.res, "cells.csv"))):
        if c["status"] == "ok" and c["flux_glc_internal"] not in ("", "None"):
            pf[c["genome_id"]][c["arm"]] = float(c["flux_glc_internal"])
            ok[c["genome_id"]][c["arm"]] = c["unit"]
    U = json.load(open(A.units))
    for u, x in U.items():
        for g in x["truth_of"]:
            if g in ok:
                ok[g]["truth"] = u
    out = {"duplicate_groups": sorted({v[0] for v in PAIR.values()}), "pfba": tests(pf)}
    with mp.get_context("fork").Pool(12) as pool:
        out["pairs"] = tests(dict(pool.imap_unordered(org, ok.items(), chunksize=50)))
    if A.l2:
        from score import ruzicka
        F = {}
        for line in gzip.open(A.l2, "rt"):
            q = json.loads(line)
            if q.get("l2"):
                F[q["unit"]] = q["l2"]
        l2 = {g: {a: ruzicka(F[v["truth"]], F[u]) for a, u in v.items() if a != "truth" and u in F} for g, v in ok.items() if v["truth"] in F}
        out["l2"] = tests(l2)
        out["l2"]["models"] = len(F)
    json.dump(out, open(os.path.join(A.res, "steps.json"), "w"), indent=1)
    for k in ("pfba", "pairs", "l2"):
        if k in out:
            print(k, json.dumps(out[k]["steps"]), "\n  ", json.dumps(out[k]["inputs"]), "\n  ", {a: v["mean"] for a, v in out[k]["arms"].items()})
    print(len(out["duplicate_groups"]), "groups of duplicate reactions")


if __name__ == "__main__":
    main()
