#!/usr/bin/env python
"""rxn48586 test: 100 random truth models that ran it backwards on glucose; as saved (21a8084), with the nine (T23), with the nine + rxn00145 + rxn48586 (T25).  -> data/tetra_tests.json"""
import json, statistics as st, collections
from nine_pairs import pair, rec
B, D = "../data/panel10k_fix/models_split", "data/arms_split/"; us = open("data/units_split_tetra.txt").read().split(); O = {"pairs": {}}
for k, a, b in (("14_none_vs_23", B, D + "T23"), ("23_vs_25", D + "T23", D + "T25"), ("none_vs_25", B, D + "T25")): O["pairs"][k] = pair(us, a, b)
CY = {"cpd00109", "cpd00110"}; arms = {"saved": B, "T23": D + "T23", "T25": D + "T25"}; O["back"] = {}
for a, d in arms.items():
    R = [(u, rec(d, u)) for u in us]; R = [(u, r["record"]) for u, r in R if r and r["status"] == "ok"]
    for m in ("glucose", "complete"):
        O["back"][f"{a}|{m}"] = {"n": len(R), **{x: sum(r["pfba"][m]["internal"].get(x + "_c0", 0) < -1e-7 for _, r in R) for x in ("rxn48586", "rxn48583", "rxn00145", "rxn00146", "rxn00023", "rxn00359")}, **{x + "_fwd": sum(r["pfba"][m]["internal"].get(x + "_c0", 0) > 1e-7 for _, r in R) for x in ("rxn48586",)}}
C = [json.loads(l) for l in open("data/tetra_census.jsonl")]; ok = [r for r in C if "error" not in r]
O["census"] = {"models": len(C), "errors": len(C) - len(ok), "gene_backed": sum(r["genes"] > 0 for r in ok)}
for m in ("glucose", "complete"):
    g = [(r["before"][m], r["after"][m]) for r in ok]; d = [(b - a) / a for a, b in g if a > 1e-5 and b > 1e-5]
    O["census"][m] = {"grew": sum(a > 1e-5 for a, _ in g), "stop": sum(a > 1e-5 >= b for a, b in g), "slower_0.01pct": sum(v < -1e-4 for v in d), "slower_1pct": sum(v < -.01 for v in d), "median": st.median(d) if d else None, "min": min(d) if d else None}
json.dump(O, open("data/tetra_tests.json", "w"), indent=1); print(json.dumps(O, indent=1))
