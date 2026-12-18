"""Post hoc, descriptive read-outs on the pilot's 2,900 cells, for METHOD_PROPOSAL.md.

1. How the identity kernel w = exp(-(id1 - id)/tau) spreads weight over the neighbours.
2. Calibration of the vote's q against the old method's k/n (legacy_forced reps).
3. What the vote adds to and drops from the old forced gene set, and how often each is true.
4. Sensitivity of population F1 to tau and K (descriptive; not a tuning: the pilot's C is fixed).
Reuses pilot_local_hsp's truth and neighbour lists. CPU only (set arithmetic). Writes elaborate_check.log/json.
"""
import json, math, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pilot_local_hsp as P

OUT = os.path.join(P.HERE, "pilot_out")
EC = P.load_ec()
prep = json.load(open(os.path.join(OUT, "prepare.json")))["neighbours"]
pc = pd.read_csv(os.path.join(OUT, "pilot_cells.csv.gz"), dtype={"src_genome_id": str, "md5": str, "group_id": str})
old = pd.read_csv(os.path.join(OUT, "old_cells.csv.gz"), dtype={"md5": str})
r1 = old[old.arm == "prfba_legacy_forced"].set_index("amplicon").rank1_identity
forced = {f: json.load(open(f"{P.D}/prfba/f{f:02d}_d100_forced/predictions.json"))["pred"]["legacy_forced"]
          for f in sorted(pc.fold.unique())}
TAUS = [0.005, 0.01, 0.02, 0.05, 0.1, math.inf]
KS = [5, 10, 25, 50, 100]
f1 = {("tau", t): [] for t in TAUS} | {("K", k): [] for k in KS}
kern, cal_q, cal_p, diffs = [], [], [], []
for r in pc.itertuples(index=False):
    T = EC[r.src_genome_id]
    nb = prep[f"{int(r.fold)}|{r.md5}|{P.DOM[r.domain]}"]["nbrs"]
    rec = forced[int(r.fold)].get(r.md5)
    reps = rec["reps"] if rec and not rec.get("abstained") else []
    F = frozenset().union(*[EC.get(g, frozenset()) for g in reps]) if reps else frozenset()
    sets = [EC.get(g, frozenset()) for g, _ in nb]
    ids = np.array([i for _, i in nb])
    cand = sorted(frozenset().union(*sets, F, T)) if sets or F else sorted(T)
    ix = {e: j for j, e in enumerate(cand)}
    X = np.zeros((len(sets), len(cand)), dtype=np.float32)
    for a, s in enumerate(sets):
        X[a, [ix[e] for e in s]] = 1
    t = np.zeros(len(cand), dtype=bool); t[[ix[e] for e in T]] = True
    def call(tau, K):
        if len(sets) == 0:
            return np.zeros(len(cand), bool), None
        if len(sets) < 3:
            return X.max(0) > 0, None
        x, d = X[:K], ids[:K]
        w = np.ones(len(d)) if math.isinf(tau) else np.exp(-(d[0] - d) / tau)
        q = (w @ x) / w.sum()
        return q >= 0.5 - 1e-12, (q, w)
    def F1(pred):
        tp = (pred & t).sum(); n = pred.sum()
        return 0.0 if tp == 0 else 2 * tp / (n + t.sum())
    for tau in TAUS:
        f1[("tau", tau)].append(F1(call(tau, 100)[0]))
    for K in KS:
        f1[("K", K)].append(F1(call(0.02, K)[0]))
    pred, qw = call(0.02, 100)
    if qw is not None:
        q, w = qw
        kern.append(dict(rank1=r1.get(r.amplicon, np.nan), n=len(w), wsum=w.sum(), share1=w[0] / w.sum(),
                         neff=w.sum() ** 2 / (w ** 2).sum(), gap_half=float(ids[0] - ids[np.searchsorted(np.cumsum(w) / w.sum(), 0.5)])))
        # calibration over the candidate set (neighbour ECs, rep ECs and truth)
        kn = np.zeros(len(cand))
        if reps:
            for g in reps:
                s = EC.get(g, frozenset())
                kn[[ix[e] for e in s]] += 1
            kn /= len(reps)
        rk = r1.get(r.amplicon, np.nan)
        cal_q.append(np.c_[q, t, np.full(len(q), rk)]); cal_p.append(np.c_[kn, t, np.full(len(q), rk)])
    Fm = np.zeros(len(cand), bool)
    if F:
        Fm[[ix[e] for e in F]] = True
    add, drop = pred & ~Fm, Fm & ~pred
    diffs.append(dict(rank1=r1.get(r.amplicon, np.nan), n_reps=len(reps), n_add=add.sum(), add_true=(add & t).sum(),
                      n_drop=drop.sum(), drop_true=(drop & t).sum(), n_keep=(pred & Fm).sum(),
                      n_T=t.sum(), T_outside=(t & (X.max(0) == 0 if len(sets) else True)).sum()))
L = []
def say(s=""):
    print(s); L.append(s)
res = {}
say("== 1. identity kernel (tau 0.02), cells with >= 3 neighbours")
K_ = pd.DataFrame(kern)
for name, m in (("all", K_.rank1 > 0), ("rank1 >= 0.865", K_.rank1 >= 0.865), ("rank1 < 0.865", K_.rank1 < 0.865)):
    s = K_[m]
    d = {"cells": int(len(s)), "neighbours_median": float(s.n.median()), "weight_sum_median": round(float(s.wsum.median()), 2),
         "top1_share_median": round(float(s.share1.median()), 3), "top1_share_iqr": [round(float(s.share1.quantile(.25)), 3), round(float(s.share1.quantile(.75)), 3)],
         "n_eff_median": round(float(s.neff.median()), 1), "n_eff_iqr": [round(float(s.neff.quantile(.25)), 1), round(float(s.neff.quantile(.75)), 1)],
         "identity_gap_at_half_weight_median": round(float(s.gap_half.median()), 4)}
    res[f"kernel_{name}"] = d; say(f"  {name}: {d}")
say("  weight at identity gap d: " + ", ".join(f"{d:.2f}->{math.exp(-d / 0.02):.3f}" for d in (0, .005, .01, .02, .03, .04, .06, .1)))
say("\n== 2. calibration over candidate ECs (cells with >= 3 neighbours)")
Q = np.vstack(cal_q); Pk = np.vstack(cal_p)
bins = [0, 1e-9, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1 - 1e-9, 1.0001]
for name, A in (("vote q", Q), ("old k/n", Pk)):
    b = pd.cut(A[:, 0], bins, right=False, include_lowest=True)
    t = pd.DataFrame({"b": b, "p": A[:, 0], "y": A[:, 1]}).groupby("b", observed=True).agg(n=("y", "size"), mean_p=("p", "mean"), true_rate=("y", "mean"))
    brier = float(((A[:, 0] - A[:, 1]) ** 2).mean())
    res[f"calibration_{name}"] = {"brier": round(brier, 4), "bins": {str(k): {kk: round(float(v), 4) for kk, v in row.items()} for k, row in t.iterrows()}}
    say(f"  {name}: Brier {brier:.4f} over {len(A):,} (cell, EC) pairs"); say(t.round(3).to_string())
say("\n== 2b. calibration of q by rank-1 identity (pairs with q >= 0.5, and Brier over all candidate pairs)")
for name, lo, hi in (("rank1 >= 0.945", .945, 2), ("0.865 <= rank1 < 0.945", .865, .945), ("rank1 < 0.865", -1, .865)):
    m = (Q[:, 2] >= lo) & (Q[:, 2] < hi); mm = m & (Q[:, 0] >= 0.5)
    d = {"pairs": int(m.sum()), "brier_q": round(float(((Q[m, 0] - Q[m, 1]) ** 2).mean()), 4),
         "brier_old_kn": round(float(((Pk[m, 0] - Pk[m, 1]) ** 2).mean()), 4),
         "q>=0.5: mean_q": round(float(Q[mm, 0].mean()), 3), "q>=0.5: true_rate": round(float(Q[mm, 1].mean()), 3),
         "0.4<=q<0.6: mean_q": round(float(Q[m & (Q[:, 0] >= .4) & (Q[:, 0] < .6), 0].mean()), 3),
         "0.4<=q<0.6: true_rate": round(float(Q[m & (Q[:, 0] >= .4) & (Q[:, 0] < .6), 1].mean()), 3)}
    res[f"calibration_by_rank1_{name}"] = d; say(f"  {name}: {d}")
say("\n== 3. vote (q >= 0.5) vs old forced set, per cell (all 2,900 cells)")
Dd = pd.DataFrame(diffs)
for name, m in (("all", Dd.rank1 > -1), ("rank1 >= 0.865", Dd.rank1 >= 0.865), ("rank1 < 0.865", Dd.rank1 < 0.865), ("n_reps == 1", Dd.n_reps == 1), ("n_reps >= 2", Dd.n_reps >= 2)):
    s = Dd[m]
    d = {"cells": int(len(s)), "kept": round(float(s.n_keep.mean()), 1), "added": round(float(s.n_add.mean()), 1),
         "added_true_rate": round(float(s.add_true.sum() / max(s.n_add.sum(), 1)), 3), "dropped": round(float(s.n_drop.mean()), 1),
         "dropped_true_rate": round(float(s.drop_true.sum() / max(s.n_drop.sum(), 1)), 3),
         "truth_ecs": round(float(s.n_T.mean()), 1), "truth_outside_every_neighbour": round(float(s.T_outside.mean()), 1)}
    res[f"setdiff_{name}"] = d; say(f"  {name}: {d}")
say("\n== 4. population F1 of the vote (q >= 0.5; <3 neighbours copy their union) by tau (K 100) and K (tau 0.02)")
for (kind, v), xs in f1.items():
    res[f"f1_{kind}_{v}"] = round(float(np.mean(xs)), 4)
    say(f"  {kind} = {v}: {np.mean(xs):.4f}")
json.dump(res, open(os.path.join(OUT, "elaborate_check.json"), "w"), indent=1)
open(os.path.join(OUT, "elaborate_check.log"), "w").write("\n".join(L) + "\n")
