#!/usr/bin/env python
"""The built-in check of main200_rebuild.py: each organism's truth model against the panel's truth model (models_split_tpl-curated)."""
import collections
import json
import os

D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
P = json.load(open(os.path.join(D, "main", "plan.json")))["organisms"]
U = {g: u for u, x in json.load(open(os.path.join(D, "panel10k_fix", "units_strings_tpl-curated_mm.json"))).items() for g in x["truth_of"]}
c, bad = collections.Counter(), []
for g, o in P.items():
    f = os.path.join(D, "main_curated", "rows", f"{g}.json")
    if not os.path.exists(f):
        c["not built"] += 1
        continue
    r = json.load(open(f))
    if r["status"] != "ok":
        c["error"] += 1
        bad.append((g, r.get("error")))
        continue
    a = r["models"][o["arms"]["truth"]["fn_digest"]]
    b = json.load(open(os.path.join(D, "panel10k_fix", "models_split_tpl-curated", U[g] + ".json")))["record"]
    d = [k for k in ("final", "growth", "biolog", "gs_atp", "core_atp", "sanity_gate") if a[k] != b[k]]
    d += [f"gapfill.{k}" for k in ("new_rxn", "reversed_applied", "sinks") if a["gapfill"][k] != b["gapfill"][k]]
    c["same model" if not d else "different model"] += 1
    x, y = ((m["pfba"].get("glucose") or {}).get("internal") for m in (a, b))
    c["same glucose fluxes" if x == y else "other glucose fluxes"] += 1
    if d:
        bad.append((g, d))
print(dict(c), bad[:6])
