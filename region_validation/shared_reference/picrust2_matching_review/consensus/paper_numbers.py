"""Snapshot the consensus-vote numbers the manuscript and deck cite.

Reads work/ec/ec_summary.json, work/ec/ec_scored_cells.csv.gz, work/patristic_summary.json,
work/ec/reliability_by_tier.txt inputs and the controlled benchmark's summary_genus.json (skill anchors),
adds the one contrast not in ec_summary (EC-unit vote minus exact_tie on answered cells, the check
against the paper's earlier thresholded-E3 figure), and writes presentations/consensus_constants.json.
"""
import json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ec_score import Boot  # noqa: E402

SR = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.expanduser("~/Documents/prFBA/presentations/consensus_constants.json")

S = json.load(open(os.path.join(HERE, "work/ec/ec_summary.json")))
P = json.load(open(os.path.join(HERE, "work/patristic_summary.json")))
G = json.load(open(os.path.join(SR, "data/summary_genus.json")))
c = pd.read_csv(os.path.join(HERE, "work/ec/ec_scored_cells.csv.gz"),
                usecols=["group_id", "abstained", "f1_CV_ec", "f1_prfba_exact_tie", "id1",
                         "n_cand", "bs_q", "bs_kn"])
a = c[c.abstained == 0]
boot = Boot(a.group_id.values)
d, ci = boot.mean(a.f1_CV_ec.values - a.f1_prfba_exact_tie.values)

pop = lambda k: G["arms"][k]["ec"]["population"]["f1"]["value"]  # noqa: E731
lo, hi = pop("base_constant"), pop("base_clade_max")
p1 = S["part1"]["all"]
skill = {k: round((v - lo) / (hi - lo), 2) for k, v in p1["pop_f1"].items()}

rel = {}
for line in open(os.path.join(HERE, "work/ec/reliability_by_tier.txt")).read().splitlines()[2:]:
    parts = line.split()
    if not parts or not parts[-1][0].isdigit():
        continue
    if parts[0][0].isdigit() or parts[0].startswith(">="):
        tier = parts[0]; parts = parts[1:]
    b = parts[0] + parts[1]
    rel.setdefault(tier, []).append({"bin": b, "mean_q": float(parts[2]), "obs": float(parts[3]),
                                     "n": float(parts[4])})

out = {
    "source": "region_validation/shared_reference/picrust2_matching_review/consensus/work (untracked)",
    "n_cells": S["n_cells"], "abstained_share": S["abstained_share"],
    "n_groups": p1["n_groups"], "n_answered": p1["n_answered"],
    "skill_anchors": {"constant": lo, "clade_max": hi},
    "skill": skill,
    "all": p1, "outside_pilot": S["part1"]["outside_pilot"],
    "cv_ec_minus_exact_tie_answered": {"est": round(d, 4), "ci95": [round(x, 4) for x in ci]},
    "part3_bc": S["part3_bc"], "part3_a": {k: v for k, v in S["part3_a"].items() if k != "all"} | {
        "all": {k: v for k, v in S["part3_a"]["all"].items() if k != "reliability_raw"}},
    "reliability_by_tier": rel,
    "patristic": P,
}
# ---- full-precision contrasts (the summary JSON keeps 4 decimals; re-rounding those can move a
# bound, e.g. 0.021454 -> 0.0215 -> 0.022), and the numbers the verification pass asked for
X = pd.read_csv(os.path.join(HERE, "work/ec/ec_scored_cells.csv.gz"))
for k in [c for c in X.columns if c.startswith("f1_")]:
    X[k] = X[k].fillna(0.0)
fp = {}
def ci_mean(df, x):
    m, (l, h) = Boot(df.group_id.values).mean(np.asarray(x, float))
    return {"est": m, "ci95": [l, h], "n": int(len(df))}
for pname, P_ in (("all", X), ("outside_pilot", X[~X.in_pilot])):
    A_ = P_[P_.abstained == 0]
    f = fp[pname] = {}
    f["P1"] = ci_mean(P_, P_.f1_CV - P_.f1_prfba_exact_tie)
    f["P2"] = ci_mean(A_, A_.f1_CV - A_.f1_picrust2)
    f["CV_minus_legacy_pop"] = ci_mean(P_, P_.f1_CV - P_.f1_prfba_legacy)
    f["CV_minus_picrust2_pop"] = ci_mean(P_, P_.f1_CV - P_.f1_picrust2)
    f["CVf_minus_picrust2_pop"] = ci_mean(P_, P_.f1_CV_forced - P_.f1_picrust2)
    f["CVf_minus_legacy_forced_pop"] = ci_mean(P_, P_.f1_CV_forced - P_.f1_prfba_legacy_forced)
    f["CV_minus_nn1_answered"] = ci_mean(A_, A_.f1_CV - A_.f1_base_nn1)
    tiers = {}
    tot = (P_.f1_CV_forced - P_.f1_picrust2).sum()
    for t, T_ in P_.groupby("tier"):
        d = T_.f1_CV_forced - T_.f1_picrust2
        tiers[t] = {"forced_minus_picrust2": ci_mean(T_, d), "share_of_forced_gap": float(d.sum() / tot),
                    "n": int(len(T_))}
        TA = T_[T_.abstained == 0]
        if len(TA):
            tiers[t]["vote_minus_picrust2_answered"] = ci_mean(TA, TA.f1_CV - TA.f1_picrust2)
    f["tiers"] = tiers
    # gene families: precision / recall, vote vs exact-tie union (answered cells, pooled and per-cell median)
    fam = {}
    for lab, tp, npc in (("vote", "tp_fam_CV", "np_fam_CV"), ("exact_tie_union", "tp_fam_et", "np_fam_et")):
        fam[lab] = {"precision_pooled": float(A_[tp].sum() / A_[npc].sum()),
                    "recall_pooled": float(A_[tp].sum() / A_.n_truth_fam.sum()),
                    "median_n_pred": float(A_[npc].median())}
    fam["truth_median_n"] = float(A_.n_truth_fam.median())
    f["families"] = fam
    # confirmation cost of the tree kernel: one local tree per distinct answered query
    f["distinct_answered_queries"] = int(A_[["fold", "md5"]].drop_duplicates().shape[0])
# Brier against an out-of-fold isotonic recalibration of k/n (the calibration sample, 100 pairs per cell)
from sklearn.isotonic import IsotonicRegression
C_ = pd.read_parquet(os.path.join(HERE, "work/ec/calib_pairs.parquet"))
C_ = C_.merge(X[["amplicon", "group_id", "in_pilot"]], on="amplicon", how="left")
C_["kn_iso"] = np.nan
for fo in sorted(C_.fold.unique()):
    tr, te = C_.fold != fo, C_.fold == fo
    ir = IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1)
    ir.fit(C_.kn[tr], C_.y[tr], sample_weight=C_.wt[tr])
    C_.loc[te, "kn_iso"] = ir.predict(C_.kn[te])
bq = boot_ratio = Boot(C_.group_id.values)
def wbr(col):
    e = (C_[col] - C_.y) ** 2 * C_.wt
    return bq.ratio(e.values, C_.wt.values)
fp["brier_sample"] = {k: {"est": v[0], "ci95": v[1]} for k, v in
                      (("q", wbr("q")), ("kn", wbr("kn")), ("kn_isotonic_oof", wbr("kn_iso")))}
e = ((C_.q - C_.y) ** 2 - (C_.kn_iso - C_.y) ** 2) * C_.wt
m, ci = bq.ratio(e.values, C_.wt.values)
fp["brier_sample"]["q_minus_kn_isotonic"] = {"est": m, "ci95": ci}
w01 = C_.wt[(C_.kn == 0) | (C_.kn == 1)].sum() / C_.wt.sum()
fp["brier_sample"]["kn_weight_share_at_0_or_1"] = float(w01)
fp["brier_sample"]["kn1_presence_rate"] = float((C_.y * C_.wt)[C_.kn == 1].sum() / C_.wt[C_.kn == 1].sum())
out["fp"] = fp
# the two flux harnesses, when their summaries exist (Part 4a GEM, Part 4b Stage O)
gem_p = os.path.join(HERE, "work/flux_gem/summary.json")
so_p = os.path.join(HERE, "work/stage_o/summary.json")
gem_done = os.path.exists(os.path.join(HERE, "work/flux_gem/run.log")) and \
    "EXIT=0" in open(os.path.join(HERE, "work/flux_gem/run.log")).read()
out["gem"] = json.load(open(gem_p)) if (os.path.exists(gem_p) and gem_done) else None
out["stage_o"] = json.load(open(so_p)) if os.path.exists(so_p) else None
# Stage O at full precision: stage_o.pooled() rounds to 5 dp, and rounding that again can move a bound
# (-0.07449878 -> -0.0745 -> -0.075). Re-run its scoring with rounding off (same seed, same draws), writing
# work/stage_o/summary_fp.json instead of summary.json; cached until summary.json changes.
so_fp = os.path.join(HERE, "work/stage_o/summary_fp.json")
if os.path.exists(so_p):
    if not (os.path.exists(so_fp) and os.path.getmtime(so_fp) > os.path.getmtime(so_p)):
        import builtins
        import stage_o
        def _open(path, mode="r", *a, **k):
            if "w" in mode and str(path).endswith("summary.json"):
                path = str(path)[:-len("summary.json")] + "summary_fp.json"
            return builtins.open(path, mode, *a, **k)
        stage_o.round = lambda x, n=None: x
        stage_o.open = _open
        stage_o.log = lambda m: None
        stage_o.stage_score(None)
    sfp = json.load(open(so_fp))
    for q in ("Q1_two_tier_taf_mid", "Q2_tuned_taf_mid"):   # the fp run must reproduce the stored 5-dp values
        for pl in ("A", "B"):
            assert round(sfp[q][pl]["est"], 5) == out["stage_o"][q][pl]["est"], (q, pl)
    fp["stage_o"] = sfp
    # cross-content contrasts the paper cites (pricing interaction; vote at two-tier vs union under oracle pricing)
    cx_p = os.path.join(HERE, "work/stage_o/cross_fp.json")
    if not (os.path.exists(cx_p) and os.path.getmtime(cx_p) > os.path.getmtime(so_p)):
        import stage_o as SO
        SO.round = lambda x, n=None: x
        popj = {j["key"]: j for j in json.load(open(SO.POP))["jobs"]}
        cons_ = SO.load_rows(os.path.join(SO.OUT, "cons", "per_amplicon.jsonl"))
        uni_ = SO.load_rows(SO.STORED)
        wts_ = SO.find_weights(json.load(open(SO.OT_SUMMARY)))
        keys_ = sorted(k for k in popj if k in cons_ and k in uni_ and cons_[k]["status"] == "ok"
                       and uni_[k]["status"] == "ok")
        st_ = [popj[k]["stratum"] for k in keys_]
        gr_ = [popj[k]["group_id"] for k in keys_]
        TT, TU, OR = "two_tier/lin/G0/X100", "est/lin/G0/X1", "oracle/lin/G0/X100"
        av = SO.arm_val
        d_int = [(av(cons_[k], TU) - av(cons_[k], TT)) - (av(uni_[k], TU) - av(uni_[k], TT)) for k in keys_]
        d_or = [av(cons_[k], TT) - av(uni_[k], OR) for k in keys_]
        cx = {"pricing_interaction_cons_minus_union": {pl: SO.pooled(d_int, st_, gr_, w) for pl, w in wts_.items()},
              "cons_two_tier_minus_union_oracle": {pl: SO.pooled(d_or, st_, gr_, w) for pl, w in wts_.items()},
              "n": len(keys_)}
        json.dump(cx, open(cx_p, "w"), indent=1)
    fp["stage_o_cross"] = json.load(open(cx_p))
# the tree kernel outside the pilot (clarification 14) and the post-hoc paired comparisons
tr_p = os.path.join(HERE, "work/trees/summary.json")
if os.path.exists(tr_p):
    T_ = pd.read_csv(os.path.join(HERE, "work/trees/cells.csv.gz"))
    def ci_tr(df, a_, b_):
        r = ci_mean(df, df[a_] - df[b_]); r["a"] = float(df[a_].mean()); r["b"] = float(df[b_].mean()); return r
    trf = {"T_minus_I": ci_tr(T_, "fT_0.08", "fI_0.015"), "T_minus_C": ci_tr(T_, "fT_0.08", "fI_0.02"),
           "by_tier": {t: ci_tr(D_, "fT_0.08", "fI_0.015") for t, D_ in T_.groupby("tier")}}
    S_ = T_[T_.sec_status.notna()]
    trf["S_minus_CV"] = ci_tr(S_, "fS_0.08", "fCV")
    trf["S_minus_SI"] = ci_tr(S_, "fS_0.08", "fSI_0.015")
    trf["SI_minus_CV"] = ci_tr(S_, "fSI_0.015", "fCV")
    M_ = T_.merge(X[["amplicon", "f1_picrust2", "f1_CV_forced", "f1_CV", "f1_CV_ec", "abstained"]], on="amplicon")
    lo_, an_ = M_[M_.tier == "<0.865"], M_[M_.abstained == 0]
    trf["posthoc"] = {  # chosen after the clarification-14 results were read; descriptive
        "below_floor_T_minus_picrust2": ci_tr(lo_, "fT_0.08", "f1_picrust2"),
        "below_floor_T_minus_CV_forced": ci_tr(lo_, "fT_0.08", "f1_CV_forced"),
        "below_floor_I_minus_CV_forced": ci_tr(lo_, "fI_0.015", "f1_CV_forced"),
        "all_T_minus_picrust2": ci_tr(M_, "fT_0.08", "f1_picrust2"),
        "all_I_minus_picrust2": ci_tr(M_, "fI_0.015", "f1_picrust2"),
        "all_T_minus_CV_forced": ci_tr(M_, "fT_0.08", "f1_CV_forced"),
        "answered_I_minus_CV": ci_tr(an_, "fI_0.015", "f1_CV"),
        "answered_T_minus_CV": ci_tr(an_, "fT_0.08", "f1_CV"),
        "answered_CV_ec_minus_CV": ci_tr(an_, "f1_CV_ec", "f1_CV"),
        "answered_T_minus_picrust2": ci_tr(an_, "fT_0.08", "f1_picrust2"),
    }
    fp["trees"] = trf
    out["trees"] = json.load(open(tr_p))
    out["trees"]["trees_meta"] = json.load(open(os.path.join(HERE, "work/trees/trees_meta.json")))
    out["trees"]["n_ctl_trees"] = 40
json.dump(out, open(OUT, "w"), indent=1)
print("CV_ec - exact_tie answered", round(d, 4), [round(x, 4) for x in ci])
print("skill", skill)
print("rel tiers", {k: len(v) for k, v in rel.items()})
print("wrote", OUT)
