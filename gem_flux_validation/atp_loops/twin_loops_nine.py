#!/usr/bin/env python
"""Does each of the nine follow-up reactions, and rxn00145, close an ATP loop by itself, and does the edit stop it? Small LPs on the v7.0 Archaea,
GramNeg and GramPos templates of the follow-up branch (all 26 forward-only), with one reaction re-opened at a time: a handful of reactions with their template bounds, exchange of water and external protons only, maximise ATP hydrolysis."""
import json, os
import numpy as np
from scipy.optimize import linprog
R = {}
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
P = ["rxn05312", "rxn08173"]; Q = ["rxn05119", "rxn08173"]; C = ["rxn08173", "rxn10122", "rxn13689"]
L = [("rxn05554", P + ["rxn05554", "rxn12537"]), ("rxn05562", P + ["rxn05562", "rxn12582"]), ("rxn08879", P + ["rxn08879", "rxn05676"]), ("rxn08167", Q + ["rxn08167", "rxn10123"]), ("rxn13760", Q + ["rxn13760", "rxn13727"]),
     ("rxn13761", Q + ["rxn13761", "rxn13729"]), ("rxn08168", Q + ["rxn08168", "rxn10123", "rxn08527"]), ("rxn05227", Q + ["rxn05227", "rxn10123", "rxn08527", "rxn00288"]), ("rxn00146", C + ["rxn00146", "rxn00500"]),
     ("rxn00145", C + ["rxn00145", "rxn00499"]), ("rxn12893 (not edited)", C + ["rxn12893", "rxn00500"])]
out = []
for f in ("ArchaeaTemplateV6", "GramNegModelTemplateV7", "GramPosModelTemplateV7"):
    T = json.load(open(os.path.expanduser(f"~/Documents/ModelSEEDTemplates-gapfill-relatives/templates/v7.0/{f}.json"))); R.clear(); R.update({r["id"]: r for r in T["reactions"]})
    for name, ids in L:
        miss = [i for i in ids if i + "_c" not in R]
        row = {"template": f, "reaction": name, "loop": ids, "missing": miss}
        if not miss: row.update(atp_closed=atp(ids), atp_reopened=atp(ids, (name[:8],)))
        out.append(row); print(f[:8], name, "closed:", row.get("atp_closed"), "| reopened:", row.get("atp_reopened"), miss or "")
json.dump(out, open("data/twin_loops_nine.json", "w"), indent=1)
