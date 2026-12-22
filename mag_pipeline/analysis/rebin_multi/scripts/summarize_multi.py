"""Cross-sample summary and the proposed bar of PREDECLARE.md section 7. Reads multi/<S>/eval/{runs,bins}.tsv.
usage: summarize_multi.py OUTDIR   -> OUTDIR/arms.tsv (per arm x seed on the unseen samples), OUTDIR/per_sample.tsv,
OUTDIR/decisions.tsv, OUTDIR/summary.json"""
import json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scores import ROOT

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
UNSEEN = ["R2_restored_H2O", "R1_A_D1", "SF2_A_H2O"]
SEEN = ["R2_C_D2", "R2A_B_H2O"]


def gate2_status(S):
    """PREDECLARE amendment 2: pass | marginal | fail | missing, from eval/gate2.tsv."""
    f = f"{ROOT}/{S}/eval/gate2.tsv"
    if not os.path.exists(f):
        return "missing"
    g = pd.read_csv(f, sep="\t")
    out = (g.d_comp.abs() > 1.0) | (g.d_cont.abs() > 0.5)
    if g.prod_comp.notna().all() and g.keep_equal.all() and not out.any():
        return "pass"
    mqp_ours = (g.completeness >= 50) & (g.contamination < 10)
    mqp_prod = (g.prod_comp >= 50) & (g.prod_cont < 10)
    if g.prod_comp.notna().all() and g.keep_equal.all() and not (out & (mqp_ours | mqp_prod)).any():
        return "marginal"
    return "fail"


GATE = {S: gate2_status(S) for S in UNSEEN + SEEN}
R, Bn = [], []
for S in UNSEEN + SEEN:
    f = f"{ROOT}/{S}/eval/runs.tsv"
    if os.path.exists(f) and GATE[S] in ("pass", "marginal"):
        R.append(pd.read_csv(f, sep="\t"))
        Bn.append(pd.read_csv(f"{ROOT}/{S}/eval/bins.tsv", sep="\t", low_memory=False))
runs_all = pd.concat(R, ignore_index=True)
bins_all = pd.concat(Bn, ignore_index=True)
runs_all["set"] = np.where(runs_all["sample"].isin(UNSEEN), "unseen", "seen")
runs_all["gate2_status"] = runs_all["sample"].map(GATE)
runs_all.to_csv(f"{OUT}/per_sample.tsv", sep="\t", index=False)
have = sorted(set(runs_all["sample"]))
missing = [s for s in UNSEEN if s not in have]
READINGS = {"strict": ("pass",), "amended": ("pass", "marginal")}


def analyse(reading):
    admitted = [S for S in UNSEEN if GATE[S] in READINGS[reading]]
    runs = runs_all[runs_all["sample"].isin(admitted) | (runs_all.set == "seen")]
    bins = bins_all[bins_all["sample"].isin(admitted)]
    return admitted, runs, bins


ARMS, BAR, DEC = [], [], []
for reading in READINGS:
    admitted, runs, bins = analyse(reading)
    flagged = [S for S in admitted if GATE[S] == "marginal"]
    rows = []
    for (pool, sel, seed), g in runs[runs["sample"].isin(admitted)].groupby(["pool", "sel", "seed"]):
        if pool == "B" and sel == "D5":
            continue
        gb = bins[bins["sample"].isin(admitted) & (bins.pool == pool) & (bins.sel == sel) & (bins.seed == seed)
                  & bins.cls.isin(["new", "rescue"])]
        rows.append(dict(pool=pool, sel=sel, seed=seed, samples=g["sample"].nunique(),
                         mean_gains=g.gains.mean(), mean_new=g.new.mean(), mean_rescue=g.rescue.mean(),
                         gains=int(g.gains.sum()), reproduced=g.gains_reproduced.sum() if g.gains_reproduced.notna().any() else np.nan,
                         med_cont_gain=gb.contamination.median() if len(gb) else np.nan,
                         lost=g.prod_lost.sum() if g.prod_lost.notna().any() else 0,
                         merged=g.prod_merged.sum() if g.prod_merged.notna().any() else 0,
                         altered=g.prod_altered.sum() if g.prod_altered.notna().any() else 0,
                         mean_keep=g.keep.mean(), mean_mqp_gunc_fail=g.mqp_gunc_fail.mean(),
                         gain_bp=int(g.gain_bp.sum()), gain_bp_uncredited=int(g.gain_bp_uncredited.sum()),
                         gain_bp_credited_elsewhere=int(g.gain_bp_credited_elsewhere.sum())))
    arms = pd.DataFrame(rows)

    # bar per arm (pool x selection) over both seeds where the arm has seeds
    bar = []
    for (pool, sel), g in arms.groupby(["pool", "sel"]):
        seeds = g.set_index("seed")
        if (seeds.samples < len(UNSEEN)).any() or len(seeds) == 0:
            bar.append(dict(pool=pool, sel=sel, passes=None, note=f"incomplete: {seeds.samples.to_dict()} unseen samples"))
            continue
        a = bool((seeds.mean_gains >= 1.0).all())
        tot = seeds.gains.sum()
        rep = seeds.reproduced.sum() / tot if pool != "B" and tot > 0 else np.nan
        b = bool(rep >= 0.60) if pool != "B" and tot > 0 else (None if pool == "B" else False)
        gb = bins[bins["sample"].isin(admitted) & (bins.pool == pool) & (bins.sel == sel) & bins.cls.isin(["new", "rescue"])]
        medc = gb.contamination.median() if len(gb) else np.nan
        c = bool(medc <= 5.0) if len(gb) else None
        d = bool(seeds.lost.sum() == 0 and seeds.merged.sum() == 0)
        bar.append(dict(pool=pool, sel=sel, a_mean_gains_ge1_each_seed=a, b_repro=rep, b_met=b, c_med_cont=medc, c_met=c,
                        d_no_lost_or_merged=d, passes=bool(a and (b is None or b) and (c is True) and d)))
    bar = pd.DataFrame(bar)


    def per_seed(pool, sel, col):
        x = arms[(arms.pool == pool) & (arms.sel == sel)].set_index("seed")[col]
        return x


    dec = []
    for sel in ["D5", "D3", "GD", "CG"]:
        # D-b1: A over N
        try:
            dA, dN = per_seed("A", sel, "mean_gains"), per_seed("N", sel, "mean_gains")
            ok = bool(((dA - dN) >= 1.0).all()) and bool(bar.set_index(["pool", "sel"]).loc[("A", sel), "d_no_lost_or_merged"])
            dec.append(dict(decision="D-b1 A over N", sel=sel, diff_s1=dA.get(1) - dN.get(1), diff_s2=dA.get(2) - dN.get(2), preferred=ok))
        except KeyError:
            pass
        # D-b2: Q over N (rescues)
        try:
            rQ, rN = per_seed("Q", sel, "mean_rescue"), per_seed("N", sel, "mean_rescue")
            cQ = bar.set_index(["pool", "sel"]).loc[("Q", sel), "c_met"]
            dec.append(dict(decision="D-b2 Q over N", sel=sel, diff_s1=rQ.get(1) - rN.get(1), diff_s2=rQ.get(2) - rN.get(2),
                            preferred=bool(((rQ - rN) >= 0.5).all()) and bool(cQ)))
        except KeyError:
            pass
    for pool in ["N", "Q", "A", "B"]:
        for sel in ["CG", "D3", "GD"]:
            try:
                if pool == "B":
                    x = per_seed("B", sel, "mean_gains"); base = pd.Series({0: 0.0})
                    cx = bins[bins["sample"].isin(admitted) & (bins.pool == "B") & (bins.sel == sel) & bins.cls.isin(["new", "rescue"])].contamination.median()
                    dec.append(dict(decision=f"{sel} vs D5 on production sets", sel=sel, diff_s1=x.get(0), diff_s2=np.nan,
                                    preferred=None, note=f"gains over B at 0.5 per sample; median contamination {cx}"))
                    continue
                x, y = per_seed(pool, sel, "mean_gains"), per_seed(pool, "D5", "mean_gains")
                gx = bins[bins["sample"].isin(admitted) & (bins.pool == pool) & (bins.sel == sel) & bins.cls.isin(["new", "rescue"])].contamination.median()
                gy = bins[bins["sample"].isin(admitted) & (bins.pool == pool) & (bins.sel == "D5") & bins.cls.isin(["new", "rescue"])].contamination.median()
                dec.append(dict(decision=f"{sel} over D5 in pool {pool}", sel=sel, diff_s1=x.get(1) - y.get(1),
                                diff_s2=x.get(2) - y.get(2), preferred=bool(((x - y) >= 0).all()) and bool(gx <= gy if not np.isnan(gx) else False),
                                note=f"median contamination {gx} vs {gy}"))
            except KeyError:
                pass
    decisions = pd.DataFrame(dec)

    for df, acc in ((arms, ARMS), (bar, BAR), (decisions, DEC)):
        df = df.copy(); df.insert(0, "reading", reading); df["unseen_read"] = ",".join(admitted); df["flagged_marginal"] = ",".join(flagged)
        acc.append(df)
arms = pd.concat(ARMS, ignore_index=True); bar = pd.concat(BAR, ignore_index=True); decisions = pd.concat(DEC, ignore_index=True)
arms.to_csv(f"{OUT}/arms.tsv", sep="\t", index=False)
bar.to_csv(f"{OUT}/bar.tsv", sep="\t", index=False)
decisions.to_csv(f"{OUT}/decisions.tsv", sep="\t", index=False)
json.dump(dict(samples=have, missing_unseen=missing, gate2=GATE), open(f"{OUT}/summary.json", "w"), indent=1)
with pd.option_context("display.width", 250, "display.max_columns", 40):
    print(arms.to_string(index=False)); print(bar.to_string(index=False)); print(decisions.to_string(index=False))
