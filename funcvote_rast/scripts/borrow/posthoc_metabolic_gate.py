#!/usr/bin/env python
"""POST HOC (after Parts 1-3 were read): a looser gate only where the relative's gene has a metabolic function (known without the
target's annotation). Gate chosen on the calibration half (95% CI lower bound of PGFam agreement >= 99% among those genes), read on
the validation half together with the frozen 80/70 gate for all other genes. -> out/posthoc_metabolic_gate.json"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import evaluate as E
RI, norm = E.role_index(); c = {}
def met(f):
    if f not in c: c[f] = bool(RI.get(norm(f))) if f else False
    return c[f]
R = lambda f: RI.get(norm(f), set()) if isinstance(f, str) and f else set()
def combo(H, cl, I, C):
    a = E.borrow(H, cl, 80, 70); m = H[H.func.map(met).astype(bool)]; b = E.borrow(m, cl, I, C); got = set(zip(a.target, a.gene)); return pd.concat([a, b[[k not in got for k in zip(b.target, b.gene)]]])
def score(J, h):
    X = E.join(J, h); per = pd.DataFrame({t: E.rates(g) for t, g in X.groupby("target")}).T; return X, per, E.boot(per, "n_same", "n_den"), int(per.n_borrowed.sum())
out = {}
_, _, _, Tc, Jc, Hc = E.load("calibrate"); _, _, _, Tv, Jv, Hv = E.load("validate")
for arm in ("all", "species", "genus"):
    cl = E.ARMS[arm]; M = Hc[Hc.func.map(met).astype(bool)]; g = []
    for I in E.IDS:
        for C in E.COV: s = E.summary(Jc, M, cl, I, C)[0]; g.append(s)
    G = pd.DataFrame(g); ok = G[G.lo >= .99]
    if not len(ok): out[arm] = "no gate qualifies"; print(arm, "none; best lo", G.lo.max()); continue
    p = ok.sort_values("borrowed", ascending=False).iloc[0]; I, C = int(p.I), int(p.C); r = {"metabolic_gate": [I, C]}
    r["validation_metabolic_only"] = {k: float(v) for k, v in E.summary(Jv, Hv[Hv.func.map(met).astype(bool)], cl, I, C)[0].items() if k in ("agree", "lo", "hi", "borrowed")}
    for name, h in (("frozen", E.borrow(Hv, cl, 80, 70)), ("combined", combo(Hv, cl, I, C))):
        X, per, a, n = score(Jv, h); L = []
        for t, T in Tv.groupby("target"):
            own = set().union(*[R(f) for f in T.t_fn]); b = set().union(*[R(f) for f in X[(X.target == t) & X.b_fn.notna()].b_fn] or [set()]); L.append((len(own - b), len(b - own), len(own & b) / len(own | b)))
        L = np.array(L); r[name] = dict(agree=a[0], lo=a[1], hi=a[2], borrowed=n, rxn_lost_median=float(np.median(L[:, 0])), rxn_gained_median=float(np.median(L[:, 1])), rxn_lost_share=float(L[:, 0].sum() / sum(len(set().union(*[R(f) for f in T.t_fn])) for _, T in Tv.groupby("target"))), jac_median=float(np.median(L[:, 2])), jac_ge_99=int((L[:, 2] >= .99).sum()), jac_min=float(L[:, 2].min()))
    out[arm] = r; print(arm, json.dumps(r, indent=0))
json.dump(out, open(f"{E.O}/posthoc_metabolic_gate.json", "w"), indent=1)
