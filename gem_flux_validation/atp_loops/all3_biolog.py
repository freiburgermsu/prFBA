#!/usr/bin/env python
"""Biolog media lost and gained when rxn00145, rxn48583, rxn48586 are closed on top of the full set. -> data/all3_biolog.json"""
import json, collections
from nine_pairs import rec
rd = lambda f: open(f).read().split(); us, tr = rd("data/units_split_tetra.txt"), rd("../data/panel10k_fix/tpl_trial_units.txt"); g = lambda r: {f"{t}:{k}" for t, v in r["record"]["biolog"].items() for k, z in v.items() if z > 0}
O = {"overlap": len(set(us) & set(tr))}
for n, U, d in (("users", us, "data/arms_split/TA"), ("sample", tr, "data/arms_split/TF_all")):
    L, G = collections.Counter(), collections.Counter()
    for u in U: a, b = g(rec(d, u)), g(rec("data/arms_split/TB", u)); L.update(a - b); G.update(b - a)
    O[n + "_lost"], O[n + "_gained"] = dict(L.most_common()), dict(G.most_common())
import gzip
def gene(u, rs): return any(r["id"].split("_")[0] in rs and r.get("gene_reaction_rule") for r in json.load(gzip.open(f"data/arms_split/TA/{u}.json.gz"))["reactions"])
W3 = ("rxn00145", "rxn48583", "rxn48586"); lost = lambda u, m: m in g(rec("data/arms_split/TA", u)) - g(rec("data/arms_split/TB", u))
th, te = [u for u in us if lost(u, "Sulfate:Sulfate-Thiosulfate")], [u for u in us if lost(u, "Sulfate:Sulfate-Tetrathionate")]
O["thiosulfate_lost"] = {"n": len(th), "with_gene_for_rxn05733": sum(gene(u, ("rxn05733",)) for u in th)}; O["tetrathionate_lost"] = {"n": len(te), "with_gene_for_any_tetrathionate_reaction": sum(gene(u, ("rxn48586", "rxn00023", "rxn48585", "rxn13752")) for u in te)}
D = {True: [], False: []}
for u in tr:
    a, b = rec("data/arms_split/TF_all", u)["record"], rec("data/arms_split/TB", u)["record"]; f = a["pfba"]["glucose"]["internal"]; D[any(f.get(w + "_c0", 0) < -1e-7 for w in W3)].append(b["growth"]["glucose"] / a["growth"]["glucose"] - 1)
O["sample_glucose_change"] = {("used_the_route" if k else "did_not"): {"n": len(v), "min": min(v), "max": max(v), "down_1pct": sum(z < -.01 for z in v), "down_5pct": sum(z < -.05 for z in v)} for k, v in D.items()}
json.dump(O, open("data/all3_biolog.json", "w"), indent=1); print(json.dumps(O)[:1500])
