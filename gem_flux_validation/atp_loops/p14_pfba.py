#!/usr/bin/env python
"""In how many corrected truth models do the saved minimal-flux solutions run one of the 23 reactions backwards? -> data/pfba_reverse.json"""
import json, os, glob, collections
from multiprocessing import Pool
from nine_census import NINE, P14, MODELS
def one(p):
    d = json.load(open(p))
    if d["status"] != "ok": return None
    o = {}
    for med, s in d["record"]["pfba"].items():
        o[med] = {i: s["internal"][i + "_c0"] for i in NINE + P14 + ["rxn00145"] if s["internal"].get(i + "_c0", 0) < -1e-7}
    return d["unit"], o, d["record"]["growth"]
if __name__ == "__main__":
    with Pool(6) as p: R = [r for r in p.imap_unordered(one, glob.glob(MODELS + "/*.json"), chunksize=50) if r]
    out = {"models": len(R)}
    for med in ("glucose", "complete"):
        G = [r for r in R if med in r[1]]
        out[med] = {"solutions": len(G), "any_of_14": sum(any(i in P14 for i in r[1][med]) for r in G), "any_of_nine": sum(any(i in NINE for i in r[1][med]) for r in G),
                    "per_reaction": collections.Counter(i for r in G for i in r[1][med]).most_common()}
    json.dump(out, open("data/pfba_reverse.json", "w"), indent=1); print(json.dumps(out, indent=0))
