#!/usr/bin/env python
"""Small LPs for the three cytochrome c reactions of the follow-up, on the v7.0 templates of ModelSEEDTemplates#22 (edited in memory only).
  lactate    rxn00145 in the ATP loop of rxn00146 (with rxn00499): ATP with rxn00145 reversible and forward-only
  electrons  can the thiosulfate/tetrathionate/sulfate reactions reduce cytochrome c with no electron donor? Water and protons free, nothing else exchanged;
             with today's cytochrome c counts and with those of ModelSEEDTemplates#14, before and after the edit.  -> data/cyt3_cycles.json"""
import copy, json, os
import numpy as np
from scipy.optimize import linprog
T3 = ["rxn00145", "rxn48583", "rxn48586"]; CNT = {"rxn48583": 8, "rxn48586": 14, "rxn48585": 2, "rxn48579": 6}
S = lambda r: {x["templatecompcompound_ref"].split("/")[-1]: x["coefficient"] for x in r["templateReactionReagents"]}
FREE = [{"cpd00067_e": 1}, {"cpd00001_c": 1}, {"cpd00001_e": 1}]          # free cytoplasmic protons would be a free proton gradient, so only the electron LPs get them
def lp(R, ids, drain, shut=(), counts=False, hc=False):
    cols, bd = [], []
    for i in ids:
        r = R[i + "_c"]; s = S(r)
        if counts and i in CNT: s = {k: (np.sign(v) * CNT[i] if k in ("cpd00109_c", "cpd00110_c") else v) for k, v in s.items()}
        cols.append(s); bd.append((0 if i in shut else r["lower_bound"], r["upper_bound"]))
    F = FREE + [{"cpd00067_c": 1}] * hc; cols += [drain] + F; bd += [(0, 1000)] + [(-1000, 1000)] * len(F)
    ms = sorted({m for c in cols for m in c}); A = np.zeros((len(ms), len(cols)))
    for j, c in enumerate(cols):
        for m, v in c.items(): A[ms.index(m), j] = v
    c = np.zeros(len(cols)); c[len(ids)] = -1; s = linprog(c, A_eq=A, b_eq=np.zeros(len(ms)), bounds=bd, method="highs"); assert s.status == 0, s.message
    v = round(-s.fun, 3) + 0.0; return v, {i: round(x, 2) for i, x in zip(ids, s.x) if v and abs(x) > 1e-6}
ATP = {"cpd00002_c": -1, "cpd00001_c": -1, "cpd00008_c": 1, "cpd00009_c": 1, "cpd00067_c": 1}; EL = {"cpd00110_c": -1, "cpd00109_c": 1}     # EL: reduced -> oxidised cytochrome c, the electron vanishes
LAC = ["rxn08173", "rxn10122", "rxn13689", "rxn00145", "rxn00499"]; SUL = ["rxn48586", "rxn48583", "rxn00023"]; DUP = ["rxn48585", "rxn00023"]
if __name__ == "__main__":
    o = []
    for f in ("ArchaeaTemplateV6", "GramNegModelTemplateV7", "GramPosModelTemplateV7"):
        T = json.load(open(os.path.expanduser(f"~/Documents/ModelSEEDTemplates-gapfill-relatives/templates/v7.0/{f}.json"))); R = {r["id"]: copy.deepcopy(r) for r in T["reactions"]}
        for i in T3: R[i + "_c"].update(lower_bound=-1000)                       # as in #22, whether or not the branch already holds the edit
        o.append({"template": f, "lactate_atp": {k: lp(R, LAC, ATP, s)[0] for k, s in (("reversible", ()), ("forward", T3))},
                  "electrons": {f"{n}|{c}|{k}": lp(R, ids, EL, s, c == "counts14", True) for n, ids in (("sulfate_cycle", SUL), ("rxn48585_pair", DUP), ("all_four", sorted(set(SUL + DUP)))) for c in ("today", "counts14") for k, s in (("reversible", ()), ("rxn48586_only", ["rxn48586"]), ("forward", T3))}})
    json.dump(o, open("data/cyt3_cycles.json", "w"), indent=1); print(json.dumps(o, indent=1))
