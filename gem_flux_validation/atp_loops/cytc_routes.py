#!/usr/bin/env python
"""Which reactions run backwards to oxidise ferrocytochrome c (a fake electron sink) in the saved minimal-flux solutions? Counts are models.
Compares the baseline, T14, T23 and T24 on the 97 dependent models, and the baseline of all 9,995. -> data/cytc_routes.json"""
import json, os, glob, collections
from nine_census import NINE, P14
T = {}
for f in ("ArchaeaTemplateV6", "GramNegModelTemplateV7", "GramPosModelTemplateV7"):
    for r in json.load(open(os.path.expanduser(f"~/Documents/ModelSEEDTemplates-c12run/templates/v7.0/{f}.json")))["reactions"]: T[r["id"][:-2]] = r
CC = {}
for i, r in T.items():
    m = collections.Counter()
    for x in r["templateReactionReagents"]: m[x["templatecompcompound_ref"].split("/")[-1].rsplit("_", 1)[0]] += x["coefficient"]
    if m.get("cpd00110"): CC[i] = (m["cpd00110"], r["name"], "cpd00007" in m)
def routes(rec, med):
    o = {}
    for k, v in rec["pfba"].get(med, {}).get("internal", {}).items():
        i = k.split("_")[0]
        if i in CC and not CC[i][2] and v * CC[i][0] < -1e-7: o[i] = v          # consumes cytochrome c2+, no O2 in the reaction
    return o
dep = open("data/units_split_dependent.txt").read().split(); out = {}
D = {"none": "../data/panel10k_fix/models_split", "14": "data/arms_split/T14", "23": "data/arms_split/T23", "23+rxn00145": "data/arms_split/T24"}
for med in ("glucose", "complete"):
    for a, d in D.items():
        c, n, w = collections.Counter(), 0, 0
        for u in dep:
            rec = json.load(open(f"{d}/{u}.json"))["record"]; r = routes(rec, med); r = {i: v for i, v in r.items() if v < 0}; c.update(list(r)); n += bool(r)
            w += any(rec["pfba"].get(med, {}).get("internal", {}).get(i + "_c0", 0) < -1e-7 for i in NINE + P14)
        out[f"{med}|{a}"] = {"models_with_such_a_route": n, "routes": c.most_common(8), "any_of_23_backwards": w}; print(med, a, n, c.most_common(8), "| any of the 23 backwards:", w)
print({i: CC[i][1] for k in out.values() for i, _ in k["routes"]}); json.dump(out, open("data/cytc_routes.json", "w"), indent=1)
