#!/usr/bin/env python
"""Rebuild pairs for the nine follow-up reactions: templates with the 14 of #22 against templates with all 23. -> data/nine_tests.json"""
import json, os, statistics as st
def rec(d, u):
    p = f"{d}/{u}.json"; return json.load(open(p)) if os.path.exists(p) else None
def leak(r): return r["record"]["sanity_gate"]["empty_atp"] > 1e-6
def pair(us, a, b):
    P = [(u, rec(a, u), rec(b, u)) for u in us]; miss = [u for u, x, y in P if not (x and y)]; P = [p for p in P if p[1] and p[2]]
    bad = [u for u, x, y in P if not x["status"] == y["status"] == "ok"]; P = [p for p in P if p[0] not in bad]; o = {"n": len(P), "missing": len(miss), "failed_builds": bad}
    o["leak"] = [sum(leak(x) for _, x, _ in P), sum(leak(y) for *_, y in P)]; o["new_leaks"] = [u for u, x, y in P if leak(y) and not leak(x)]; o["cured"] = [u for u, x, y in P if leak(x) and not leak(y)]; o["still"] = [u for u, x, y in P if leak(x) and leak(y)]
    for m in ("glucose", "complete"):
        g = [(x["record"]["growth"][m], y["record"]["growth"][m]) for _, x, y in P]; d = [(q - p) / p for p, q in g if p > 1e-5 and q > 1e-5]
        o[m] = {"grow": [sum(p > 1e-5 for p, _ in g), sum(q > 1e-5 for _, q in g)], "median": st.median(d) if d else None, "range": [min(d), max(d)] if d else None, "up_1pct": sum(v > .01 for v in d), "down_1pct": sum(v < -.01 for v in d)}
    o["identical_model"] = sum(x["record"]["final"] == y["record"]["final"] and x["record"]["growth"] == y["record"]["growth"] and x["record"]["biolog"] == y["record"]["biolog"] for _, x, y in P)
    bl = [({k for v in x["record"]["biolog"].values() for k, z in v.items() if z > 0}, {k for v in y["record"]["biolog"].values() for k, z in v.items() if z > 0}) for _, x, y in P]
    o["biolog_calls_lost_gained"] = [sum(len(p - q) for p, q in bl), sum(len(q - p) for p, q in bl)]; o["models_losing_a_biolog_medium"] = sum(bool(p - q) for p, q in bl)
    o["gapfilled"] = [sum(x["record"]["gapfill"]["n_new_rxn"] for _, x, _ in P), sum(y["record"]["gapfill"]["n_new_rxn"] for *_, y in P)]
    return o
if __name__ == "__main__":
    rd = lambda f: open(f"data/{f}").read().split(); S = set(json.load(open("data/sample.json"))["gated"]); A = "data/arms/"; lk = rd("units_pr14_leaky.txt")
    J = {"leaky_original_gapfiller": ([u for u in lk if u in S], A + "A9", A + "A11"), "healthy_original_gapfiller": ([u for u in lk if u not in S], A + "A9", A + "A11"),
         "bacteria_corrected": (rd("units_pr14_pair.txt"), A + "A10", A + "A12"), "archaea_corrected": (rd("units_pr14_arch.txt"), A + "A10_arch", A + "A12_arch")}
    B, D = "../data/panel10k_fix/models_split", "data/arms_split/"
    for s in ("dependent", "slower", "random"):
        if os.path.exists(f"data/units_split_{s}.txt"):
            u = rd(f"units_split_{s}.txt"); J[f"split_{s}_none_vs_14"] = (u, B, D + "T14"); J[f"split_{s}_14_vs_23"] = (u, D + "T14", D + "T23"); J[f"split_{s}_none_vs_23"] = (u, B, D + "T23")
    out = {k: pair(*v) for k, v in J.items()}; json.dump(out, open("data/nine_tests.json", "w"), indent=1)
    for k, v in out.items(): print(k, json.dumps(v)[:1100], "\n")
