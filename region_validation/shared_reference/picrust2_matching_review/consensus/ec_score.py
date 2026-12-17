#!/usr/bin/env python
"""Score the consensus EC benchmark (CONSENSUS_RUN_RULE.md Parts 1-3) from ec_run.py's outputs.

Reads work/ec/ec_cells.csv.gz, work/ec/calib_pairs.parquet, work/ec/run_meta.json and the
benchmark's cells.csv.gz (old arms).  Writes work/ec/ec_summary.json and prints the tables.
Intervals: cluster bootstrap over group_id, 2,000 draws, seed 1729 (the rule).
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(HERE)
sys.path.insert(0, REV)
import pilot_local_hsp as P  # noqa: E402

OUT = os.path.join(HERE, "work", "ec")
SEED = 1729
B = 2000
OLD = ["prfba_exact_tie", "prfba_legacy", "prfba_exact_tie_forced", "prfba_legacy_forced", "base_nn1", "picrust2"]
NEW = ["CV", "CV_forced", "CV_ec", "b0", "b025", "b05", "r005", "r01", "r02"]
CLIP = (0.005, 0.995)


def f1(tp, npred, nt):
    tp, npred, nt = (np.asarray(x, dtype=float) for x in (tp, npred, nt))
    out = np.where(npred + nt > 0, 2 * tp / np.maximum(npred + nt, 1), np.nan)
    return np.where(np.isnan(tp), 0.0, out)          # abstained / not computed -> 0


class Boot:
    """Cluster bootstrap over group_id with one shared resampling matrix per population."""

    def __init__(self, groups):
        self.keys, self.codes = np.unique(np.asarray(groups), return_inverse=True)
        rng = np.random.default_rng(SEED)
        self.idx = rng.integers(0, len(self.keys), size=(B, len(self.keys)))
        # multiplicity of each group in each draw
        self.mult = np.zeros((B, len(self.keys)), dtype=np.float64)
        for b in range(B):
            np.add.at(self.mult[b], self.idx[b], 1.0)

    def ratio(self, num, den):
        """CI for sum(num)/sum(den) (cell-level arrays)."""
        gn = np.bincount(self.codes, weights=np.asarray(num, float), minlength=len(self.keys))
        gd = np.bincount(self.codes, weights=np.asarray(den, float), minlength=len(self.keys))
        draws = (self.mult @ gn) / (self.mult @ gd)
        return float(np.sum(num) / np.sum(den)), [float(x) for x in np.percentile(draws, [2.5, 97.5])]

    def mean(self, x):
        return self.ratio(x, np.ones(len(x)))


def r4(x):
    return None if x is None else round(float(x), 4)


def est(boot, x):
    m, (lo, hi) = boot.mean(x)
    return {"est": r4(m), "ci95": [r4(lo), r4(hi)]}


def main():
    X = pd.read_csv(os.path.join(OUT, "ec_cells.csv.gz"), dtype={"md5": str, "src": str, "group_id": str})
    meta = json.load(open(os.path.join(OUT, "run_meta.json")))
    ctl = meta["control"]["total"]
    print("pilot control:", ctl)
    assert ctl["n"] == 2887 and ctl["nbr_equal"] == ctl["n"] and ctl["pred_equal"] == ctl["n"], "control FAILED"
    cols = ["amplicon", "arm", "space", "density", "f1", "precision", "recall", "n_pred", "abstained"]
    c = pd.read_csv(os.path.join(P.D, "cells.csv.gz"), usecols=cols, low_memory=False)
    c = c[(c.space == "ec") & (c.density == 1.0) & c.arm.isin(OLD) & c.amplicon.isin(set(X.amplicon))]
    W = c.pivot_table(index="amplicon", columns="arm", values="f1", aggfunc="first").fillna(0.0)
    X = X.set_index("amplicon").join(W.add_prefix("f1_")).reset_index()
    for arm in OLD:
        X[f"f1_{arm}"] = X[f"f1_{arm}"].fillna(0.0)
    assert len(X) == 63871
    for k in NEW:
        X[f"f1_{k}"] = f1(X.get(f"tp_{k}"), X.get(f"np_{k}"), X.n_truth_ec)
    for k in ("CV", "et", "lf"):
        X[f"ff1_{k}"] = f1(X[f"tp_fam_{k}"], X[f"np_fam_{k}"], X.n_truth_fam)
    for k in ("Rfam", "Rrxn"):
        X[f"rf1_{k}"] = f1(X[f"tp_{k}"], X[f"np_{k}"], X.n_truth_rxn)
    pilot_groups = set(pd.read_csv(os.path.join(REV, "pilot_out", "pilot_cells.csv.gz"), dtype={"group_id": str}).group_id)
    assert len(pilot_groups) == 263
    X["in_pilot"] = X.group_id.isin(pilot_groups)
    r1 = X.rank1_identity
    X["tier"] = np.where(r1 < 0.865, "<0.865", np.where(r1 < 0.945, "0.865-0.945", ">=0.945"))
    ans = X.abstained == 0
    S = {"control": ctl, "run_meta": meta["meta"], "n_cells": len(X), "abstained_share": r4(1 - ans.mean())}

    # ------------------------------------------------------------ Part 1
    pops = {"all": np.ones(len(X), bool), "outside_pilot": ~X.in_pilot.to_numpy()}
    S["part1"] = {}
    for pname, pm in pops.items():
        D = X[pm]
        bt = Boot(D.group_id)
        A = D[D.abstained == 0]
        ba = Boot(A.group_id)
        res = {"n_cells": int(len(D)), "n_groups": int(D.group_id.nunique()), "n_answered": int(len(A)),
               "pop_f1": {a: r4(D[f"f1_{a}"].mean()) for a in OLD + ["CV", "CV_forced", "CV_ec"]},
               "answered_f1": {a: r4(A[f"f1_{a}"].mean()) for a in OLD + ["CV", "CV_ec"]}}
        res["P1_CV_minus_exact_tie_pop"] = est(bt, D.f1_CV - D.f1_prfba_exact_tie)
        res["P2_CV_minus_picrust2_answered"] = est(ba, A.f1_CV - A.f1_picrust2)
        sec = {"CV_minus_picrust2_pop": (bt, D.f1_CV - D.f1_picrust2),
               "CV_forced_minus_picrust2_pop": (bt, D.f1_CV_forced - D.f1_picrust2),
               "CV_forced_minus_exact_tie_forced_pop": (bt, D.f1_CV_forced - D.f1_prfba_exact_tie_forced),
               "CV_forced_minus_legacy_forced_pop": (bt, D.f1_CV_forced - D.f1_prfba_legacy_forced),
               "CV_minus_legacy_pop": (bt, D.f1_CV - D.f1_prfba_legacy),
               "CV_ec_minus_CV_answered": (ba, A.f1_CV_ec - A.f1_CV),
               "CV_minus_exact_tie_answered": (ba, A.f1_CV - A.f1_prfba_exact_tie),
               "CV_minus_base_nn1_answered": (ba, A.f1_CV - A.f1_base_nn1)}
        res["secondary"] = {k: est(b, v) for k, (b, v) in sec.items()}
        # gene capture (PGFam F1)
        res["pgfam_f1"] = {"CV_answered": est(ba, A.ff1_CV), "exact_tie_reps_answered": est(ba, A.ff1_et),
                           "legacy_forced_reps_answered": est(ba, A.ff1_lf), "legacy_forced_reps_all": est(bt, D.ff1_lf),
                           "CV_minus_exact_tie_reps": est(ba, A.ff1_CV - A.ff1_et)}
        # strata (population F1; abstentions 0)
        st = {}
        for col in ("tier", "region", "fold"):
            for v, s in D.groupby(col):
                st[f"{col}={v}"] = {"n": int(len(s)), "abstained": r4((s.abstained == 1).mean()),
                                    **{a: r4(s[f"f1_{a}"].mean()) for a in ["CV", "CV_forced", "prfba_exact_tie",
                                                                           "prfba_legacy_forced", "picrust2"]}}
        res["strata"] = st
        # calibration: Brier and log loss, candidate pairs (and with truth-only pairs)
        Ac = A[A.n_cand.notna()]
        bc = Boot(Ac.group_id)
        cal = {}
        for v in ("q", "kn"):
            cal[f"brier_{v}"] = bc.ratio(Ac[f"bs_{v}"], Ac.n_cand)
            cal[f"brier_{v}_with_truth_only"] = bc.ratio(Ac[f"bs_{v}"] + Ac.n_truth_only, Ac.n_cand + Ac.n_truth_only)
            ll_to = -np.log(CLIP[0])
            cal[f"logloss_{v}"] = bc.ratio(Ac[f"ll_{v}"], Ac.n_cand)
            cal[f"logloss_{v}_with_truth_only"] = bc.ratio(Ac[f"ll_{v}"] + ll_to * Ac.n_truth_only,
                                                         Ac.n_cand + Ac.n_truth_only)
        cal = {k: {"est": r4(v[0]), "ci95": [r4(x) for x in v[1]]} for k, v in cal.items()}
        # paired difference q - kn (per-pair Brier), cell-summed
        d = bc.ratio(Ac.bs_q - Ac.bs_kn, Ac.n_cand)
        cal["brier_q_minus_kn"] = {"est": r4(d[0]), "ci95": [r4(x) for x in d[1]]}
        res["calibration"] = cal
        # ---------------------------------------------------------- Part 2 (reaction level)
        Ar = A[A.np_Rfam.notna()]
        br = Boot(Ar.group_id)
        res["part2"] = {"n_cells": int(len(Ar)), "rxn_f1_Rfam": est(br, Ar.rf1_Rfam), "rxn_f1_Rrxn": est(br, Ar.rf1_Rrxn),
                        "delta_Rrxn_minus_Rfam": est(br, Ar.rf1_Rrxn - Ar.rf1_Rfam),
                        "additions_per_cell": r4(Ar.n_add.mean()), "removals_per_cell": r4(Ar.n_rem.mean()),
                        "addition_truth_rate": r4(Ar.tp_add.sum() / max(Ar.n_add.sum(), 1)),
                        "removal_truth_rate": (r4(Ar.tp_rem.sum() / Ar.n_rem.sum()) if Ar.n_rem.sum() else None),
                        "Rfam_precision_pooled": r4(Ar.tp_Rfam.sum() / Ar.np_Rfam.sum())}
        p2 = res["part2"]["delta_Rrxn_minus_Rfam"]
        res["part2"]["gate_R1_models"] = bool((p2["ci95"][0] > 0 or p2["ci95"][1] < 0) and abs(p2["est"]) >= 0.005)
        S["part1"][pname] = res

    # ------------------------------------------------------------ Part 3 (b), (c): select on pilot, confirm outside
    A = X[ans]
    Ap, Ao = A[A.in_pilot], A[~A.in_pilot]
    sel = {"selection_f1_pilot": {k: r4(Ap[f"f1_{k}"].mean()) for k in ["CV", "b0", "b025", "b05", "r005", "r01", "r02"]}}
    pick_b = max(["b0", "b025", "b05"], key=lambda k: (Ap[f"f1_{k}"].mean(), -["b0", "b025", "b05"].index(k)))
    pick_r = max(["r005", "r01", "r02"], key=lambda k: (Ap[f"f1_{k}"].mean(), -["r005", "r01", "r02"].index(k)))
    sel["picked"] = {"genus": pick_b, "redundancy": pick_r}
    bo = Boot(Ao.group_id)
    conf = {}
    for k in ["b0", "b025", "b05", "r005", "r01", "r02"]:
        e = est(bo, Ao[f"f1_{k}"] - Ao.f1_CV)
        e["primary"] = k in (pick_b, pick_r)
        e["captured"] = bool(e["primary"] and e["ci95"][0] > 0)
        e["n_pred_mean"] = r4(Ao[f"np_{k}"].mean())
        conf[k] = e
    conf["CV_n_pred_mean"] = r4(Ao.np_CV.mean())
    sel["confirm_outside_pilot_delta_vs_CV"] = conf
    # descriptive: variant deltas by tier, outside pilot
    sel["by_tier_outside"] = {t: {k: r4((s[f"f1_{k}"] - s.f1_CV).mean()) for k in ["b0", "b025", "b05", "r005", "r01", "r02"]}
                              | {"n": int(len(s))} for t, s in Ao.groupby("tier")}
    S["part3_bc"] = sel

    # ------------------------------------------------------------ Part 3 (a): calibration, cross-fitted by fold
    C = pd.read_parquet(os.path.join(OUT, "calib_pairs.parquet"))
    C = C.merge(X[["amplicon", "group_id", "in_pilot"]], on="amplicon", how="left")
    C["x_id"] = 1 - C.id1.fillna(C.rank1_identity)
    qc = C.q.clip(*CLIP)
    C["lq"] = np.log(qc / (1 - qc))
    C["p_cal"] = np.nan
    coefs = {}
    for f in sorted(C.fold.unique()):
        tr, te = C.fold != f, C.fold == f
        beta = fit_logit(design(C[tr]), C.y[tr].to_numpy(), C.wt[tr].to_numpy())
        coefs[int(f)] = [r4(b) for b in beta]
        C.loc[te, "p_cal"] = 1 / (1 + np.exp(-design(C[te]) @ beta))
    out = {"coef_by_heldout_fold[a,b,c,d]": coefs, "n_pairs": int(len(C))}
    for name, sub in (("all", C), ("outside_pilot", C[~C.in_pilot])):
        bc = Boot(sub.group_id)
        r = {}
        pr = sub.q.to_numpy()
        pc = sub.p_cal.to_numpy()
        y, wt = sub.y.to_numpy(), sub.wt.to_numpy()
        for lab, p in (("raw", pr), ("cal", pc)):
            pcl = np.clip(p, *CLIP)
            m = bc.ratio(wt * (p - y) ** 2, wt)
            l = bc.ratio(-wt * (y * np.log(pcl) + (1 - y) * np.log(1 - pcl)), wt)
            r[f"brier_{lab}"] = {"est": r4(m[0]), "ci95": [r4(x) for x in m[1]]}
            r[f"logloss_{lab}"] = {"est": r4(l[0]), "ci95": [r4(x) for x in l[1]]}
        d = bc.ratio(wt * ((pc - y) ** 2 - (pr - y) ** 2), wt)
        r["brier_cal_minus_raw"] = {"est": r4(d[0]), "ci95": [r4(x) for x in d[1]]}
        r["captured"] = bool(d[1][1] < 0)
        bt = {}
        for t, s in sub.assign(tier=np.where(sub.rank1_identity < 0.865, "<0.865",
                                             np.where(sub.rank1_identity < 0.945, "0.865-0.945", ">=0.945"))).groupby("tier"):
            w_ = s.wt.to_numpy()
            yy = s.y.to_numpy()
            bt[t] = {"n_pairs": int(len(s)),
                     "brier_raw": r4(np.sum(w_ * (s.q - yy) ** 2) / w_.sum()),
                     "brier_cal": r4(np.sum(w_ * (s.p_cal - yy) ** 2) / w_.sum()),
                     "mean_q": r4(np.sum(w_ * s.q) / w_.sum()), "mean_cal": r4(np.sum(w_ * s.p_cal) / w_.sum()),
                     "mean_y": r4(np.sum(w_ * yy) / w_.sum())}
        r["by_tier"] = bt
        # reliability table (raw q), deciles of q among pairs with q > 0
        s = sub[sub.q > 0]
        bins = np.array([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0001])
        s = s.assign(b=np.digitize(s.q, bins) - 1)
        r["reliability_raw"] = {f"{bins[i]:.1f}-{min(bins[i + 1], 1):.1f}": {
            "mean_q": r4(np.average(g.q, weights=g.wt)), "obs": r4(np.average(g.y, weights=g.wt)),
            "mean_cal": r4(np.average(g.p_cal, weights=g.wt)), "n": int(len(g))} for i, g in s.groupby("b")}
        out[name] = r
    S["part3_a"] = out
    json.dump(S, open(os.path.join(OUT, "ec_summary.json"), "w"), indent=1)
    X.to_csv(os.path.join(OUT, "ec_scored_cells.csv.gz"), index=False)
    print(json.dumps(S, indent=1)[:20000])


def design(D):
    return np.column_stack([np.ones(len(D)), D.lq, D.x_id, D.lq * D.x_id])


def fit_logit(Xd, y, w, iters=50):
    beta = np.zeros(Xd.shape[1])
    for _ in range(iters):
        eta = Xd @ beta
        p = 1 / (1 + np.exp(-eta))
        g = Xd.T @ (w * (y - p))
        H = (Xd * (w * p * (1 - p))[:, None]).T @ Xd
        step = np.linalg.solve(H + 1e-9 * np.eye(len(beta)), g)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return beta


if __name__ == "__main__":
    main()
