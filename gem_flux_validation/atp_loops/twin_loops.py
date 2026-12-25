#!/usr/bin/env python
"""Which close relatives of the 14 reactions still close an ATP loop once the 14 are forward-only? Small LPs on the EDITED v7.0
GramNeg template: a handful of reactions with their template bounds, exchange of water and external protons only, maximise ATP hydrolysis."""
import json, os
import numpy as np
from scipy.optimize import linprog
T = json.load(open(os.path.expanduser("~/Documents/ModelSEEDTemplates-gapfill-loops/templates/v7.0/GramNegModelTemplateV7.json")))
R = {r["id"]: r for r in T["reactions"]}
S = lambda r: {x["templatecompcompound_ref"].split("/")[-1]: x["coefficient"] for x in r["templateReactionReagents"]}
def atp(ids, reopen=()):
    cols = [S(R[i + "_c"]) for i in ids]; bd = [(-1000 if i in reopen else R[i + "_c"]["lower_bound"], R[i + "_c"]["upper_bound"]) for i in ids]
    cols += [{"cpd00002_c": -1, "cpd00001_c": -1, "cpd00008_c": 1, "cpd00009_c": 1, "cpd00067_c": 1}, {"cpd00067_e": 1}, {"cpd00001_c": 1}, {"cpd00001_e": 1}]
    bd += [(0, 1000), (-1000, 1000), (-1000, 1000), (-1000, 1000)]
    ms = sorted({m for c in cols for m in c}); A = np.zeros((len(ms), len(cols)))
    for j, c in enumerate(cols):
        for m, v in c.items(): A[ms.index(m), j] = v
    c = np.zeros(len(cols)); c[len(ids)] = -1; s = linprog(c, A_eq=A, b_eq=np.zeros(len(ms)), bounds=bd, method="highs")
    return round(-s.fun, 3) if s.status == 0 else s.message
P = ["rxn05312", "rxn08173"]
for name, ids, x in [("G6P  rxn05563", P + ["rxn05563", "rxn12575"], "rxn05563"), ("M6P  rxn08879", P + ["rxn08879", "rxn05676"], None), ("F6P  rxn05554", P + ["rxn05554", "rxn12537"], None), ("G1P  rxn05562", P + ["rxn05562", "rxn12582"], None),
                     ("Asp-UQ8  rxn08166", ["rxn05119", "rxn08173", "rxn08166", "rxn10122"], "rxn08166"), ("Asp-MQ8  rxn08167", ["rxn05119", "rxn08173", "rxn08167", "rxn10123"], None),
                     ("Asp-MQ7  rxn13760", ["rxn05119", "rxn08173", "rxn13760", "rxn13727"], None), ("Asp-MMQ7 rxn13761", ["rxn05119", "rxn08173", "rxn13761", "rxn13729"], None),
                     ("Asp-fumarate rxn08168", ["rxn05119", "rxn08173", "rxn08168", "rxn10123", "rxn08527"], None), ("Asp-FAD rxn05227", ["rxn05119", "rxn08173", "rxn05227", "rxn10123", "rxn08527", "rxn00288"], None)]:
    print(name, "ATP:", atp(ids), "| as on main:", atp(ids, (x,)) if x else "same", [R[i + "_c"]["name"][:45] for i in ids if i not in P])
