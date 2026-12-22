"""Score the re-binning pilot cells (CheckM2 quality, contig categories, new bins, the pre-declared bar).
Read-only except PILOT/eval/. usage: eval.py S
Writes eval/cells.tsv (one row per cell), eval/bins.tsv (one row per DAS bin per cell), eval/raw.tsv (raw binner
sets), eval/bar.tsv (pre-declared comparisons), eval/summary.json.
"""
import json, math, os, sys
import numpy as np
import pandas as pd

S = sys.argv[1]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}"
os.makedirs(f"{P}/eval", exist_ok=True)
L = pd.read_parquet(f"{P}/labels.parquet")[["contig", "length", "category"]]
short = []
if os.path.exists(f"{P}/map/short.bed"):
    sb = pd.read_csv(f"{P}/map/short.bed", sep="\t", header=None, names=["contig", "s", "e", "part"])
    short = pd.DataFrame({"contig": sb.contig, "length": sb.e, "category": "SHORT_500_999"})
    L = pd.concat([L, short], ignore_index=True)
ln = L.set_index("contig")["length"]
cat = L.set_index("contig")["category"]
pool = {"F": L[L.category != "SHORT_500_999"], "U": L[~L.category.isin(["MAG", "SHORT_500_999"])],
        "R": L[L.category == "RESIDUAL"]}
pool_bp = {a: int(x.length.sum()) for a, x in pool.items()}
short_bp = int(L.loc[L.category == "SHORT_500_999", "length"].sum())

cells = pd.read_csv(f"{P}/cells.tsv", sep="\t")
idx = pd.read_csv(f"{P}/bins/index.tsv", sep="\t")
q = pd.read_csv(f"{P}/checkm2/all.tsv", sep="\t").drop_duplicates("Name").set_index("Name")
gunc = None
if os.path.exists(f"{P}/gunc/all.tsv"):
    gunc = pd.read_csv(f"{P}/gunc/all.tsv", sep="\t").drop_duplicates("genome").set_index("genome")


def qual(h):
    if h not in q.index:
        return np.nan, np.nan
    return float(q.at[h, "Completeness"]), float(q.at[h, "Contamination"])


def tier(c, x):
    if np.isnan(c):
        return "unscored"
    if c >= 90 and x < 5:
        return "HQ"
    if c >= 50 and x < 10:
        return "MQ"
    return "LQ"


# production DAS bins (F_orig) for "new" calls
c0 = pd.read_csv(f"{P}/das/F_orig/{S}_DASTool_contig2bin.tsv", sep="\t", header=None, names=["c", "b"])
b0 = c0.set_index("c")["b"].to_dict()

cats = ["MAG", "S6_RECRUITED", "S7_OWN", "S8_GREEDY", "S8_UNCLUSTERED", "RESIDUAL_A1", "OTHER", "RESIDUAL",
        "SHORT_500_999"]
cell_rows, bin_rows = [], []
for _, cl in cells.iterrows():
    f = f"{P}/das/{cl.cell}/{S}_DASTool_contig2bin.tsv"
    so = f"{P}/das/{cl.cell}/dastool.stdout"
    if os.path.exists(f) and os.path.getsize(f):
        c2b = pd.read_csv(f, sep="\t", header=None, names=["c", "b"])
    elif os.path.exists(so) and "No bins with bin-score" in open(so).read():
        c2b = pd.DataFrame({"c": pd.Series(dtype=str), "b": pd.Series(dtype=str)})   # DAS Tool kept no bin
    else:
        continue
    c2b["bp"] = c2b.c.map(ln)
    c2b["cat"] = c2b.c.map(cat)
    assert c2b.bp.notna().all()
    hx = idx[(idx.kind == "das") & (idx.source == cl.cell)].set_index("bin")["hash"]
    per = []
    for b, g in c2b.groupby("b"):
        h = hx.get(b)
        comp, cont = qual(h) if h is not None else (np.nan, np.nan)
        t = tier(comp, cont)
        bycat = g.groupby("cat").bp.sum()
        ncat = g.groupby("cat").size()
        ov = g.assign(b0=g.c.map(b0)).dropna(subset=["b0"]).groupby("b0").bp.sum()
        best0 = ov.idxmax() if len(ov) else ""
        frac0 = float(ov.max() / g.bp.sum()) if len(ov) else 0.0
        gp = None
        if gunc is not None and h in gunc.index:
            gp = bool(gunc.at[h, "pass.GUNC"]) if not pd.isna(gunc.at[h, "pass.GUNC"]) else None
        r = dict(cell=cl.cell, arm=cl.arm, floor=cl.floor, variant=cl.variant, bin=b, hash=h, n_contigs=len(g),
                 bp=int(g.bp.sum()), completeness=comp, contamination=cont, tier=t, gunc_pass=gp,
                 best_prod_bin=best0, best_prod_frac=round(frac0, 3), new=frac0 < 0.5)
        for c in cats:
            r[f"bp_{c}"] = int(bycat.get(c, 0))
            r[f"n_{c}"] = int(ncat.get(c, 0))
        per.append(r)
    per = pd.DataFrame(per)
    bin_rows.append(per)
    mqp = per[per.tier.isin(["MQ", "HQ"])] if len(per) else per
    row = dict(cell=cl.cell, arm=cl.arm, floor=cl.floor, variant=cl.variant, sets=cl.sets,
               bins=len(per), unscored=int((per.tier == "unscored").sum()) if len(per) else 0,
               MQ=int((per.tier == "MQ").sum()) if len(per) else 0,
               HQ=int((per.tier == "HQ").sum()) if len(per) else 0)
    row["MQplus"] = row["MQ"] + row["HQ"]
    row["KEEP"] = int(mqp.gunc_pass.fillna(False).astype(bool).sum()) if len(mqp) and gunc is not None else None
    row["gunc_scored_mqplus"] = int(mqp.gunc_pass.notna().sum()) if len(mqp) else 0
    for nm, x in (("all", per), ("mqp", mqp)):
        for col in ("completeness", "contamination"):
            v = x[col].dropna() if len(x) else pd.Series(dtype=float)
            row[f"{nm}_{col}_q25"] = round(float(v.quantile(.25)), 2) if len(v) else None
            row[f"{nm}_{col}_med"] = round(float(v.median()), 2) if len(v) else None
            row[f"{nm}_{col}_q75"] = round(float(v.quantile(.75)), 2) if len(v) else None
    row["bp_binned"] = int(per.bp.sum()) if len(per) else 0
    row["bp_mqp"] = int(mqp.bp.sum()) if len(mqp) else 0
    row["pool_bp_ge1k"] = pool_bp[cl.arm]
    row["pool_bp_ge500"] = pool_bp[cl.arm] + (short_bp if cl.inputs == "ge500" else 0)
    row["pct_pool_ge1k_in_mqp"] = round(100 * row["bp_mqp"] / pool_bp[cl.arm], 3)
    row["pct_pool_own_in_mqp"] = round(100 * row["bp_mqp"] / row["pool_bp_ge500"], 3)
    for c in cats:
        row[f"mqp_bp_{c}"] = int(mqp[f"bp_{c}"].sum()) if len(mqp) else 0
        row[f"mqp_n_{c}"] = int(mqp[f"n_{c}"].sum()) if len(mqp) else 0
    row["mqp_bp_credited"] = sum(row[f"mqp_bp_{c}"] for c in ["S6_RECRUITED", "S7_OWN", "S8_GREEDY",
                                                              "S8_UNCLUSTERED", "RESIDUAL_A1"])
    row["new_bins"] = int(per.new.sum()) if len(per) else 0
    row["new_mqp"] = int(mqp.new.sum()) if len(mqp) else 0
    cell_rows.append(row)

cells_df = pd.DataFrame(cell_rows)
cells_df.to_csv(f"{P}/eval/cells.tsv", sep="\t", index=False)
bins_df = pd.concat(bin_rows, ignore_index=True)
bins_df.to_csv(f"{P}/eval/bins.tsv", sep="\t", index=False)

# raw binner sets (bins >= 250 kb scored)
raw = idx[idx.kind == "raw"].copy()
raw[["completeness", "contamination"]] = [qual(h) for h in raw.hash]
raw["tier"] = [tier(c, x) for c, x in zip(raw.completeness, raw.contamination)]
rr = raw.groupby("source").agg(raw_bins_ge250kb=("bin", "size"),
                               MQ=("tier", lambda t: int((t == "MQ").sum())),
                               HQ=("tier", lambda t: int((t == "HQ").sum())),
                               unscored=("tier", lambda t: int((t == "unscored").sum())),
                               bp_mqp=("bp", lambda b: 0)).reset_index()
for i, r in rr.iterrows():
    x = raw[(raw.source == r.source) & raw.tier.isin(["MQ", "HQ"])]
    rr.at[i, "bp_mqp"] = int(x.bp.sum())
rr.to_csv(f"{P}/eval/raw.tsv", sep="\t", index=False)

# pre-declared bar
bar = []
pairs = [(a, "orig", "1.0") for a in "RUF"] + [(a, "1.0", "0.5") for a in "RUF"]
main = cells_df[cells_df.variant == "main"].set_index(["arm", "floor"])
for a, hi, lo in pairs:
    if (a, hi) not in main.index or (a, lo) not in main.index:
        continue
    H, Lo = main.loc[(a, hi)], main.loc[(a, lo)]
    need = max(1, math.ceil(0.10 * H.MQplus))
    ca = Lo.MQplus - H.MQplus >= need
    pp1k = 100 * (Lo.bp_mqp - H.bp_mqp) / pool_bp[a]
    pp_own = 100 * Lo.bp_mqp / Lo.pool_bp_ge500 - 100 * H.bp_mqp / H.pool_bp_ge500
    cb = pp1k >= 5
    if H.MQplus == 0:
        cc, cflag = True, "no MQ+ at higher floor: (c) read as met"
    elif Lo.MQplus == 0:
        cc, cflag = False, "no MQ+ at lower floor"
    else:
        cc, cflag = bool(Lo.mqp_contamination_med <= H.mqp_contamination_med + 1.0), ""
    bar.append(dict(arm=a, higher=hi, lower=lo, MQplus_hi=int(H.MQplus), MQplus_lo=int(Lo.MQplus),
                    need_more=need, a_met=bool(ca), bp_mqp_hi=int(H.bp_mqp), bp_mqp_lo=int(Lo.bp_mqp),
                    pp_of_ge1k_pool=round(pp1k, 2), pp_of_own_pool=round(pp_own, 2), b_met=bool(cb),
                    med_cont_hi=H.mqp_contamination_med, med_cont_lo=Lo.mqp_contamination_med, c_met=bool(cc),
                    c_note=cflag, meaningful=bool((ca or cb) and cc)))
pd.DataFrame(bar).to_csv(f"{P}/eval/bar.tsv", sep="\t", index=False)
cols = ["cell", "bins", "unscored", "MQ", "HQ", "MQplus", "KEEP", "mqp_completeness_med", "mqp_contamination_med",
        "bp_mqp", "pct_pool_ge1k_in_mqp", "mqp_bp_RESIDUAL", "mqp_bp_credited", "mqp_bp_SHORT_500_999", "new_mqp"]
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(cells_df[[c for c in cols if c in cells_df]].to_string(index=False))
    print(pd.DataFrame(bar).to_string(index=False))
json.dump(dict(pool_bp=pool_bp, short_bp=short_bp), open(f"{P}/eval/summary.json", "w"), indent=1)
