#!/usr/bin/env python
"""Part 3 of BORROW_PREDECLARE.md: how often genes miss the bar and how much it matters (validation half, frozen gate). -> out/part3.json"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import evaluate as E
O = E.O; RI, norm = E.role_index(); rx = {}
def R(f):
    if f not in rx: rx[f] = frozenset(RI.get(norm(f), ())) if f else frozenset()
    return rx[f]
Z = pd.read_parquet(f"{O}/outcomes.parquet"); Z["named"] = Z.fclass != "hypothetical"; out = {}
B = ["wrong", "donor blank", "extra", "right", "right (both blank)"]; MISS = ["failed identity", "failed coverage", "not reciprocal", "no match", "not called"]
pd.set_option("display.width", 220, "display.max_columns", 30, "display.max_rows", 200)
def tab(g, by):
    x = g.groupby(by, observed=True).outcome.value_counts(normalize=True).unstack(fill_value=0); n = g.groupby(by, observed=True).size()
    d = g[g.outcome.isin(["right", "wrong", "donor blank"])].groupby(by, observed=True).outcome.value_counts().unstack(fill_value=0)
    return pd.DataFrame({"genes": n, "borrowed": x.reindex(columns=B, fill_value=0).sum(axis=1), "agreement": d.get("right", 0) / d.sum(axis=1), "wrong_per_10k_borrowed": 1e4 * d.get("wrong", 0) / d.sum(axis=1), "missed": x.reindex(columns=MISS, fill_value=0).sum(axis=1)}).round(4)
a = Z[Z.arm == "all"].copy(); a["len_band"] = pd.cut(a.t_len, [0, 100, 200, 400, 800, 1e5], labels=["<100", "100-200", "200-400", "400-800", ">800"]); a["aai_band"] = pd.cut(a.aai, [0, .7, .8, .9, .95, .98, 1.01])
for by in ("fclass", "mag", "len_band", "aai_band"): t = tab(a, by); print("== all arm by", by); print(t.to_string()); out["by_" + by] = {str(k): v for k, v in t.to_dict("index").items()}
g = Z[Z.arm == "genus"].copy(); g["aai_band"] = pd.cut(g.aai, [0, .6, .7, .8, .9, 1.01]); t = tab(g, "aai_band"); print("== genus arm by aai"); print(t.to_string()); out["genus_by_aai"] = {str(k): v for k, v in t.to_dict("index").items()}; print("== genus arm by class"); print(tab(g, "fclass").to_string())
# what wrong genes do
for arm in ("all", "species", "genus"):
    w = Z[(Z.arm == arm) & (Z.outcome == "wrong")]; same = (w.b_fn == w.t_fn); r = pd.Series([R(x) != R(y) for x, y in zip(w.t_fn, w.b_fn)], index=w.index)
    bl = Z[(Z.arm == arm) & (Z.outcome == "donor blank")]; allb = Z[(Z.arm == arm) & Z.b_fn.notna()]; dr = np.array([R(x) != R(y) for x, y in zip(allb.t_fn, allb.b_fn)])
    out["wrong_" + arm] = dict(n=len(w), same_function=int(same.sum()), changes_reactions=int(r.sum()), ident_median=float(w.ident.median()), len_median=float(w.t_len.median()), margin_median=float(((w.score - w.other) / w.score).median()), donor_blank=len(bl), donor_blank_same_function=int((bl.b_fn == bl.t_fn).sum()),
        borrowed=len(allb), any_borrowed_gene_with_other_reactions=int(dr.sum()), metabolic_borrowed=int(sum(bool(R(x)) for x in allb.t_fn))); print(arm, json.dumps(out["wrong_" + arm]))
ok = Z[(Z.arm == "all") & (Z.outcome == "right")]; print("margin median right", float(((ok.score - ok.other) / ok.score).median()))
# reactions per genome
S = json.load(open(f"{O}/sets.json")); rows = []
for t, d in S.items():
    if d["split"] != "validate": continue
    f = lambda k: set().union(*[R(x) for x in d[k]] or [set()]); own = f("own_fn")
    for v in ("borrowed", "missed_only", "wrong_only", "species", "genus"): b = f(v + "_fn"); rows.append(dict(target=t, mag=d["mag"], variant=v, n_own=len(own), lost=len(own - b), gained=len(b - own), jac=len(own & b) / len(own | b)))
Q = pd.DataFrame(rows); q = Q.groupby("variant")[["n_own", "lost", "gained", "jac"]].agg(["median", "min", "max"]); print(q.to_string()); out["reactions_from_strings"] = {v: {c: float(x[c].median()) for c in ("n_own", "lost", "gained", "jac")} | {"jac_min": float(x.jac.min())} for v, x in Q.groupby("variant")}
print(Q[Q.variant == "borrowed"].sort_values("jac").head(8).to_string())
# yield at other bars: gate chosen on the calibration half per arm, read on the validation half
SC, _, _, Tc, Jc, Hc = E.load("calibrate"); V = pd.read_csv(f"{O}/grid_validate.tsv", sep="\t"); res = []; nval = int((Z.arm == "all").sum())
for arm, cl in E.ARMS.items():
    G = pd.DataFrame([E.summary(Jc, Hc, cl, i, c)[0] for i in E.IDS for c in E.COV])
    for bar in (.95, .98, .99, .995, .999):
        k = G[G.lo >= bar]
        if not len(k): res.append(dict(arm=arm, bar=bar, gate="none qualifies")); continue
        p = k.sort_values("borrowed", ascending=False).iloc[0]; v = V[(V.arm == arm) & (V.I == p.I) & (V.C == p.C)].iloc[0]; res.append(dict(arm=arm, bar=bar, gate=f"{int(p.I)}/{int(p.C)}", val_agree=round(v.agree, 4), val_lo=round(v.lo, 4), val_borrowed_share=round(v.borrowed / nval, 4)))
print(pd.DataFrame(res).to_string(index=False)); out["bars"] = res
pt = pd.read_csv(f"{O}/per_target_all.tsv", sep="\t", index_col=0); m = {t: d["mag"] for t, d in S.items()}; pt["mag"] = pt.index.map(m); print(pt.assign(below=pt.agree < .99).groupby("mag")[["agree", "below"]].agg({"agree": ["median", "min"], "below": "sum"})); print(pt.sort_values("agree")[["n_borrowed", "n_same", "n_wrong", "n_donor_blank", "agree", "mag"]].head(10).to_string())
json.dump(out, open(f"{O}/part3.json", "w"), indent=1, default=str)
