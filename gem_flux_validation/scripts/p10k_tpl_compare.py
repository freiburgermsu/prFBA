#!/usr/bin/env python
"""The 260 trial truth models (tpl_trial_units.txt) with the present templates (models_split) and with each candidate set.
Per set: gates, growth, gapfilling, use of directions that the set `all` forbids, Biolog growth, flux agreement with the present model."""
import collections
import json
import os
import statistics as st
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score import model_gates, ruzicka  # noqa: E402

F = os.path.join(os.path.dirname(HERE), "data", "panel10k_fix")
DIRS = {"present": "models_split", **{t: f"trial_split_tpl-{t}" for t in (sys.argv[1:] or ["t22", "all"])}}
T = json.load(open(os.path.join(F, "..", "tpl_review", "edits_table.json")))
AL = {"=": {1, -1}, ">": {1}, "<": {-1}}
FORB = {q["id"][:-2]: AL[q["present"]["direction"]] - (AL[q["edited"]["direction"]] if q["edited"] else set()) for q in T if q["present"]}
FORB = {k: s for k, s in FORB.items() if s}
FORB.update({k: {-1} for k in ("rxn00145", "rxn48583", "rxn48586", "rxn00606", "rxn09487", "rxn06798")})   # the set `final`
WATCH = {"rxn00925": -1, "rxn02444": -1, "rxn02798": -1, "rxn48585": -1, "rxn48579": -1, "rxn00378": -1, "rxn01780": -1,
         "rxn09188": 1, "rxn22016": 1, "rxn12212": -1, "rxn13150": -1, "rxn54366": 1, "rxn00605": -1, "rxn04020": -1, "rxn09948": -1,
         "rxn09989": -1, "rxn06094": -1, "rxn10533": -1, "rxn00183": -1}   # detours the reviewers named, in the doubtful direction
UNITS = os.environ.get("UNITS", "tpl_trial_units.txt")
units = open(os.path.join(F, UNITS)).read().split()


def rec(d, u):
    try:
        r = json.load(open(os.path.join(F, d, f"{u}.json")))
        return r["record"] if r["status"] == "ok" else {"error": r.get("error")}
    except OSError:
        return None


R = {n: {u: rec(d, u) for u in units} for n, d in DIRS.items()}
ok = [u for u in units if all(R[n][u] and "error" not in R[n][u] for n in R)]
print(len(units), "units;", len(ok), "built with every set")
for n in R:
    print(n, "missing or failed:", [(u, (R[n][u] or {}).get("error", "no record")) for u in units if not R[n][u] or "error" in R[n][u]][:6])
forb = lambda r, m: [k for k, s in FORB.items() if abs(((r["pfba"].get(m) or {}).get("internal") or {}).get(k + "_c0", 0)) > 1e-6  # noqa: E731
                     and (1 if r["pfba"][m]["internal"][k + "_c0"] > 0 else -1) in s]
bio = lambda r: {(c, m) for c, v in r["biolog"].items() if isinstance(v, dict) for m, x in v.items() if x and x > 1e-3}  # noqa: E731
for dom, us in (("all", ok), ("bacteria", [u for u in ok if not u.startswith("archaea")]), ("archaea", [u for u in ok if u.startswith("archaea")])):
    print(f"\n{dom}, n = {len(us)}")
    for n in R:
        r = [R[n][u] for u in us]
        g = [x["growth"]["glucose"] for x in r]
        b0 = [R["present"][u]["growth"]["glucose"] for u in us]
        ch = [abs(a - b) / b for a, b in zip(g, b0) if b > 1e-4]
        fl = [ruzicka(x["pfba"]["glucose"]["internal"], R["present"][u]["pfba"]["glucose"]["internal"]) for x, u in zip(r, us)
              if "glucose" in x["pfba"] and "glucose" in R["present"][u]["pfba"]]
        print(f"  {n:8s} gates {sum(bool(model_gates(x)[0]) for x in r)} | glucose growth median {st.median(g):.3f}, none {sum(x < 1e-4 for x in g)}, "
              f"changed >1%: {sum(x > .01 for x in ch)}, >20%: {sum(x > .2 for x in ch)} | gene rxns {st.median(x['draft']['n_gene_rxn'] for x in r)} "
              f"| gapfilled {st.median(len(x['gapfill']['new_rxn']) for x in r)} | forbidden way used: glucose {sum(bool(forb(x, 'glucose')) for x in r)}, "
              f"complete {sum(bool(forb(x, 'complete')) for x in r)} | media with growth, mean {st.mean(len(bio(x)) for x in r):.1f} | flux agreement with present: mean {st.mean(fl):.3f}")
for n in R:
    c = collections.Counter(k for u in ok for k in forb(R[n][u], "glucose"))
    print(n, "forbidden directions used on glucose:", c.most_common(8))
for n in R:
    c = collections.Counter(k for u in ok for k, d in WATCH.items() if R[n][u]["pfba"].get("glucose", {}).get("internal", {}).get(k + "_c0", 0) * d > 1e-6)
    print(n, "possible detours in use on glucose:", c.most_common())
big = sorted((R[list(R)[-1]][u]["growth"]["glucose"] / R["present"][u]["growth"]["glucose"], u) for u in ok if R["present"][u]["growth"]["glucose"] > 1e-4)
print("growth ratio last/present: quantiles", [round(big[int(q * (len(big) - 1))][0], 3) for q in (0, .05, .25, .5, .75, .95, 1)], "lowest", big[:4])
