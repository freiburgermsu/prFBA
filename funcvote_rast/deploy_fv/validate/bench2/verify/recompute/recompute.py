#!/usr/bin/env python
"""Independent recompute of the bench2 headline numbers (does not import or call score_dfv.py).

Usage: recompute.py DEPTH   -> writes verify/recompute/results_d{DEPTH}.json
Per-cell ecf F1 is rebuilt from the stage-2 raw counts (tp/np) and the truth list's n_truth_ec;
answered flags from status.parquet (checked against cells_all.parquet); domains from the stage-1 files.
cells_joined_d{D}.parquet is used only as a cross-check.
"""
import gzip
import hashlib
import json
import os
import sys

import numpy as np
import orjson
import pandas as pd

CONS = "/home/freiburger/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/consensus"
sys.path.insert(0, CONS)
import ec_score  # noqa: E402  Boot only

B2 = "/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2"
CELLS = os.path.join(CONS, "work", "ec", "ec_scored_cells.csv.gz")
DMAP = "/home/freiburger/prfba_funcvote/deploy_fv/validate/out/domain_map.json"
OUTD = os.path.join(B2, "verify", "recompute")
DEPTH = int(sys.argv[1])
ARMS = ("pgfam", "role", "cvmap")
DOMS = ("Bacteria", "Archaea")
TOL = 1e-12


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


X = pd.read_csv(CELLS, dtype={"md5": str, "src": str, "group_id": str}, low_memory=False,
                usecols=["amplicon", "md5", "fold", "group_id", "domain", "src", "n_truth_ec", "abstained", "in_pilot"])
assert len(X) == 63871 and X.amplicon.is_unique
assert (X.n_truth_ec > 0).all()
assert set(X.domain) == set(DOMS)
X = X.set_index("amplicon", drop=False)
R = {"depth": DEPTH, "checks": {}, "inputs_sha256": {"cells_csv": sha(CELLS)}}
chk = R["checks"]

# ---------------------------------------------------------------- stage 2: answered + raw counts -> per-cell F1
F = {}
ANS = {}
for cond in ("without", "with"):
    e = os.path.join(B2, "stage2", f"d{DEPTH}_{cond}", "ec")
    R["inputs_sha256"][cond] = {n: sha(os.path.join(e, n)) for n in ("status.parquet", "cells_all.parquet")}
    St = pd.read_parquet(os.path.join(e, "status.parquet"))
    C = pd.read_parquet(os.path.join(e, "cells_all.parquet"))
    assert St.amplicon.is_unique and set(St.amplicon) == set(X.amplicon), cond
    assert C.amplicon.is_unique, cond
    St = St.set_index("amplicon").loc[X.index]
    ans = St.answered.astype(bool).to_numpy()
    chk[f"{cond}_answered_status"] = int(ans.sum())
    chk[f"{cond}_cells_all_rows"] = int(len(C))
    chk[f"{cond}_answered_set_equals_cells_all"] = bool(set(X.index[ans]) == set(C.amplicon))
    chk[f"{cond}_abstained_eq_not_answered"] = int((St.abstained.astype(bool).to_numpy() == ~ans).sum())
    # answered constant within an md5
    g = pd.Series(ans, index=X.md5.values).groupby(level=0).nunique()
    chk[f"{cond}_md5s_with_mixed_answered"] = int((g > 1).sum())
    C = C.set_index("amplicon")
    J = C.reindex(X.index)
    nt = X.n_truth_ec.to_numpy(float)
    ntc = J.nt_ecf.to_numpy(float)
    chk[f"{cond}_nt_ecf_ne_n_truth_ec_on_answered"] = int((ntc[ans] != nt[ans]).sum())
    for a in ARMS:
        tp, npred = J[f"tp_ecf_{a}"].to_numpy(float), J[f"np_ecf_{a}"].to_numpy(float)
        assert not np.isnan(tp[ans]).any() and not np.isnan(npred[ans]).any()
        with np.errstate(invalid="ignore", divide="ignore"):
            F[(cond, a)] = np.where(ans, 2.0 * tp / (npred + nt), 0.0)
    ANS[cond] = ans

if DEPTH == 100:   # reproduction: 'without' abstention equals the stored benchmark's
    chk["without_answered_eq_stored_not_abstained"] = int((ANS["without"] == (X.abstained.to_numpy() == 0)).sum())

aw, af = ANS["without"], ANS["with"]
dom = X.domain.to_numpy()
grp = X.group_id.to_numpy()


def boot_block(mask):
    b = ec_score.Boot(grp[mask])
    out = {"n_cells": int(mask.sum()), "n_groups": int(len(np.unique(grp[mask])))}
    for a in ARMS:
        w, f = F[("without", a)][mask], F[("with", a)][mask]
        r = {}
        for k, x in (("without", w), ("with", f), ("delta", f - w)):
            m, ci = b.mean(x)
            r[k] = {"mean": m, "ci95": ci}
        r["cells_up"] = int((f - w > 0).sum())
        r["cells_down"] = int((f - w < 0).sum())
        out[a] = r
    return out


pops = {"all": np.ones(len(X), bool), "Bacteria": dom == "Bacteria", "Archaea": dom == "Archaea",
        "outside_pilot": ~X.in_pilot.astype(bool).to_numpy()}
R["population_ecf"] = {k: boot_block(m) for k, m in pops.items()}
both = aw & af
newans = af & ~aw
matched = both | newans
R["matched_ecf"] = {"all": boot_block(matched), "Bacteria": boot_block(matched & pops["Bacteria"]),
                    "Archaea": boot_block(matched & pops["Archaea"]), "both_answered_only": boot_block(both)}

# ---------------------------------------------------------------- counts
newab = aw & ~af
md5 = X.md5.to_numpy()
cnt = {"newly_abstained": {"cells": int(newab.sum()), "cells_by_domain": {d: int((newab & (dom == d)).sum()) for d in DOMS},
                           "md5s": int(len(set(md5[newab]))),
                           "md5s_by_domain": {d: int(len(set(md5[newab & (dom == d)]))) for d in DOMS}},
       "newly_answered": {"cells": int(newans.sum()), "cells_by_domain": {d: int((newans & (dom == d)).sum()) for d in DOMS},
                          "md5s": int(len(set(md5[newans]))),
                          "md5s_by_domain": {d: int(len(set(md5[newans & (dom == d)]))) for d in DOMS}},
       "abstained_cells": {"without": int((~aw).sum()), "with": int((~af).sum())},
       "both_answered_cells": int(both.sum()),
       "both_answered_by_domain": {d: int((both & (dom == d)).sum()) for d in DOMS}}

# ---------------------------------------------------------------- stage 1
Q = {}
s1sha = {}
for f in range(5):
    p = os.path.join(B2, "sel", f"d{DEPTH}", f"f{f}.json.gz")
    raw = open(p, "rb").read()
    s1sha[f] = hashlib.sha256(raw).hexdigest()
    z = orjson.loads(gzip.decompress(raw))
    assert int(z["meta"]["depth"]) == DEPTH and int(z["meta"]["fold"]) == f
    for m, q in z["queries"].items():
        assert m not in Q, f"md5 {m} in two folds"
        q = {k: v for k, v in q.items() if k not in ("nb_before", "nb_after")}
        q["_fold"] = f
        Q[m] = q
R["inputs_sha256"]["stage1"] = s1sha
chk["stage1_md5s"] = len(Q)
chk["cell_md5s_missing_in_stage1"] = int(len(set(md5) - set(Q)))
chk["stage1_md5s_not_in_cells"] = int(len(set(Q) - set(md5)))
chk["cell_fold_ne_stage1_fold"] = int(sum(Q[m]["_fold"] != f for m, f in zip(md5, X.fold.to_numpy())))
s1_ans_w = np.array([not Q[m]["abst_before"] for m in md5])
s1_ans_f = np.array([not Q[m]["abst_after"] for m in md5])
chk["stage2_answered_ne_stage1_without_cells"] = int((s1_ans_w != aw).sum())
chk["stage2_answered_ne_stage1_with_cells"] = int((s1_ans_f != af).sum())
md = pd.DataFrame({"md5": md5}).drop_duplicates().md5
cnt["stage1_newly_abstained_md5s"] = int(sum(1 for m in md if not Q[m]["abst_before"] and Q[m]["abst_after"]))
cnt["stage1_newly_answered_md5s"] = int(sum(1 for m in md if Q[m]["abst_before"] and not Q[m]["abst_after"]))
R["counts"] = cnt

# independent domain check of the stage-1 rep / rank-1 domains via genome-id taxid prefix -> domain map
dm = {str(k): v[0] for k, v in json.load(open(DMAP))["taxids"].items()}


def gdom(g):
    return dm.get(str(g).split(".")[0])


nrep = nrep_bad = nrep_none = 0
nr1 = nr1_bad = 0
for m, q in Q.items():
    for side in ("before", "after"):
        for g, d in zip(q[f"reps_{side}"], q[f"rep_domains_{side}"]):
            nrep += 1
            nrep_none += d is None
            nrep_bad += gdom(g) != d
        assert len(q[f"reps_{side}"]) == len(q[f"rep_domains_{side}"])
    if q.get("rank1_gid") is not None:
        nr1 += 1
        nr1_bad += gdom(q["rank1_gid"]) != q["rank1_domain"]
chk["rep_domain_entries"] = nrep
chk["rep_domain_None_entries"] = nrep_none
chk["rep_domain_ne_taxid_prefix_map"] = nrep_bad
chk["rank1_entries"] = nr1
chk["rank1_domain_ne_taxid_prefix_map"] = nr1_bad
chk["queries_answered_with_empty_reps_before"] = int(sum(1 for m in md if not Q[m]["abst_before"] and not Q[m]["reps_before"]))
chk["queries_answered_with_empty_reps_after"] = int(sum(1 for m in md if not Q[m]["abst_after"] and not Q[m]["reps_after"]))

# ---------------------------------------------------------------- R3
def wrong(doms, truth, none_is_wrong=False):
    return any((d != truth) if (d is not None or none_is_wrong) else False for d in doms)


rb = [Q[m]["rep_domains_before"] for m in md5]
ra = [Q[m]["rep_domains_after"] for m in md5]
wr_w = np.array([bool(a) and wrong(d, t) for a, d, t in zip(aw, rb, dom)])
wr_f = np.array([bool(a) and wrong(d, t) for a, d, t in zip(af, ra, dom)])
wr_w_none = np.array([bool(a) and wrong(d, t, True) for a, d, t in zip(aw, rb, dom)])
wr_f_none = np.array([bool(a) and wrong(d, t, True) for a, d, t in zip(af, ra, dom)])
wr_w_s1 = np.array([bool(a) and wrong(d, t) for a, d, t in zip(s1_ans_w, rb, dom)])
wr_f_s1 = np.array([bool(a) and wrong(d, t) for a, d, t in zip(s1_ans_f, ra, dom)])
r1d = np.array([Q[m]["rank1_domain"] for m in md5], dtype=object)
r1x = np.array([bool(Q[m]["rank1_dropped"]) for m in md5])
corr = r1x & np.array([d is not None for d in r1d]) & (r1d != dom)
harm = r1x & (r1d == dom)
P = pd.DataFrame({"md5": md5, "dom": dom, "corr": corr, "harm": harm, "aw": aw, "af": af}).drop_duplicates(["md5", "dom"])
# the pair's flags are the same for every cell of the pair (they depend on md5 only); check
chk["pairs"] = int(len(P))
mixed = set(pd.Series(dom).groupby(md5).nunique().pipe(lambda s: s[s > 1]).index)
chk["mixed_truth_md5s"] = len(mixed)
r3 = {}
for d in DOMS:
    mk = dom == d
    Pd = P[P.dom == d]
    anyans = Pd.aw | Pd.af
    mx = ~np.isin(md5, list(mixed))
    Pdx = Pd[~Pd.md5.isin(mixed)]
    x = {"wrong_domain_answered_cells_without": int(wr_w[mk].sum()), "wrong_domain_answered_cells_with": int(wr_f[mk].sum()),
         "variant_None_counts_as_wrong": [int(wr_w_none[mk].sum()), int(wr_f_none[mk].sum())],
         "variant_answered_from_stage1": [int(wr_w_s1[mk].sum()), int(wr_f_s1[mk].sum())],
         "fixed_by_new_abstention": int((wr_w & ~af & mk).sum()), "still_wrong": int((wr_w & wr_f & mk).sum()),
         "newly_wrong": int((~wr_w & wr_f & mk).sum()),
         "corrections_pairs": int(Pd["corr"].sum()), "harms_pairs": int(Pd["harm"].sum()),
         "corrections_cells": int(corr[mk].sum()), "harms_cells": int(harm[mk].sum()),
         "pairs": int(len(Pd)),
         "answered_in_either": [int((Pd["corr"] & anyans).sum()), int((Pd["harm"] & anyans).sum())],
         "abstained_both_pairs": int((~anyans).sum()),
         "abstained_both": [int((Pd["corr"] & ~anyans).sum()), int((Pd["harm"] & ~anyans).sum())],
         "excluding_mixed": {"wrong_cells": [int((wr_w & mk & mx).sum()), int((wr_f & mk & mx).sum())],
                             "corrections": int(Pdx["corr"].sum()), "harms": int(Pdx["harm"].sum())}}
    x["fewer_wrong_domain_answers"] = x["wrong_domain_answered_cells_with"] < x["wrong_domain_answered_cells_without"]
    x["more_corrections_than_harms"] = x["corrections_pairs"] > x["harms_pairs"]
    x["holds"] = bool(x["fewer_wrong_domain_answers"] and x["more_corrections_than_harms"])
    r3[d] = x
R["R3"] = r3

# ---------------------------------------------------------------- verdict from my numbers (PREDECLARE R1-R3 + amendment 1)
pe = R["population_ecf"]
r1 = {a: {"delta": pe["all"][a]["delta"]["mean"], "ci95": pe["all"][a]["delta"]["ci95"],
          "holds": bool(pe["all"][a]["delta"]["mean"] > 0 and pe["all"][a]["delta"]["ci95"][0] > 0)} for a in ("pgfam", "role")}
r2 = {f"{a}|{d}": {"delta": pe[d][a]["delta"]["mean"], "ci95": pe[d][a]["delta"]["ci95"],
                   "holds": bool(pe[d][a]["delta"]["ci95"][0] >= -0.005)} for a in ("pgfam", "role") for d in DOMS}
R1 = all(v["holds"] for v in r1.values())
R2 = all(v["holds"] for v in r2.values())
R3 = all(v["holds"] for v in r3.values())
if R1 and R2 and R3:
    oc = "outperforms"
elif R2 and R3 and all(v["ci95"][0] <= 0 <= v["ci95"][1] for v in r1.values() if not v["holds"]):
    oc = "no measurable gain"
elif not (R2 and R3):
    oc = "harm"
else:
    oc = "R1 fails with a CI below 0 (not named by the rule)"
R["verdict_mine"] = {"R1": r1, "R2": r2, "R1_holds": R1, "R2_holds": R2, "R3_holds": R3, "outcome": oc}

# ---------------------------------------------------------------- compare with the scorer's outputs
V = json.load(open(os.path.join(B2, "out", f"verdict_d{DEPTH}.json")))
S = json.load(open(os.path.join(B2, "out", f"scores_d{DEPTH}.json")))
cmp_rows = []


def cmpnum(name, mine, theirs, tol=TOL):
    if theirs is None:
        cmp_rows.append({"what": name, "mine": mine, "theirs": None, "ok": False})
        return
    if isinstance(mine, (list, tuple)):
        diff = max(abs(float(a) - float(b)) for a, b in zip(mine, theirs))
    else:
        diff = abs(float(mine) - float(theirs))
    cmp_rows.append({"what": name, "mine": mine, "theirs": theirs, "absdiff": diff, "ok": bool(diff <= tol)})


for pop in ("all", "Bacteria", "Archaea", "outside_pilot"):
    for a in ARMS:
        for k in ("without", "with", "delta"):
            t = S["populations"][pop]["ecf"][a][k]
            cmpnum(f"pop.{pop}.{a}.{k}.mean", pe[pop][a][k]["mean"], t["mean"])
            cmpnum(f"pop.{pop}.{a}.{k}.ci95", pe[pop][a][k]["ci95"], t["ci95"])
        cmpnum(f"pop.{pop}.{a}.cells_up", pe[pop][a]["cells_up"], S["populations"][pop]["ecf"][a]["cells_up"], 0)
        cmpnum(f"pop.{pop}.{a}.cells_down", pe[pop][a]["cells_down"], S["populations"][pop]["ecf"][a]["cells_down"], 0)
    cmpnum(f"pop.{pop}.n_cells", R["population_ecf"][pop]["n_cells"], S["populations"][pop]["n_cells"], 0)
for a in ("pgfam", "role"):
    cmpnum(f"verdict.R1.{a}.delta", r1[a]["delta"], V["R1"]["arms"][a]["delta"])
    cmpnum(f"verdict.R1.{a}.ci95", r1[a]["ci95"], V["R1"]["arms"][a]["ci95"])
    cmp_rows.append({"what": f"verdict.R1.{a}.holds", "mine": r1[a]["holds"], "theirs": V["R1"]["arms"][a]["holds"],
                     "ok": r1[a]["holds"] == V["R1"]["arms"][a]["holds"]})
    for d in DOMS:
        k = f"{a}|{d}"
        cmpnum(f"verdict.R2.{k}.delta", r2[k]["delta"], V["R2"]["cases"][k]["delta"])
        cmpnum(f"verdict.R2.{k}.ci95", r2[k]["ci95"], V["R2"]["cases"][k]["ci95"])
        cmp_rows.append({"what": f"verdict.R2.{k}.holds", "mine": r2[k]["holds"], "theirs": V["R2"]["cases"][k]["holds"],
                         "ok": r2[k]["holds"] == V["R2"]["cases"][k]["holds"]})
mm = R["matched_ecf"]
for sub in ("all", "Bacteria", "Archaea", "both_answered_only"):
    cmpnum(f"matched.{sub}.n_cells", mm[sub]["n_cells"], S["matched"][sub]["n_cells"], 0)
    for a in ARMS:
        for k in ("without", "with", "delta"):
            t = S["matched"][sub]["ecf"][a][k]
            cmpnum(f"matched.{sub}.{a}.{k}.mean", mm[sub][a][k]["mean"], t["mean"])
            cmpnum(f"matched.{sub}.{a}.{k}.ci95", mm[sub][a][k]["ci95"], t["ci95"])
Sc = S["counts"]
for k in ("newly_abstained", "newly_answered"):
    cmpnum(f"counts.{k}.cells", cnt[k]["cells"], Sc[k]["cells"], 0)
    cmpnum(f"counts.{k}.md5s", cnt[k]["md5s"], Sc[k]["md5s"], 0)
    for d in DOMS:
        cmpnum(f"counts.{k}.cells.{d}", cnt[k]["cells_by_domain"][d], Sc[k]["cells_by_domain"][d], 0)
cmpnum("counts.newly_abstained.stage1_flag_md5s", cnt["stage1_newly_abstained_md5s"], Sc["newly_abstained"]["stage1_flag_md5s"], 0)
cmpnum("counts.newly_answered.stage1_flag_md5s", cnt["stage1_newly_answered_md5s"], Sc["newly_answered"]["stage1_flag_md5s"], 0)
cmpnum("counts.abstained_cells.without", cnt["abstained_cells"]["without"], Sc["abstained_cells"]["without"], 0)
cmpnum("counts.abstained_cells.with", cnt["abstained_cells"]["with"], Sc["abstained_cells"]["with"], 0)
cmpnum("matched.n_newly_abstained", int(newab.sum()), S["matched"]["n_newly_abstained"], 0)
for d in DOMS:
    v3 = V["R3"]["domains"][d]
    x = r3[d]
    for mine_k, th in (("wrong_domain_answered_cells_without", v3["wrong_domain_answered_cells_without"]),
                       ("wrong_domain_answered_cells_with", v3["wrong_domain_answered_cells_with"]),
                       ("corrections_pairs", v3["corrections"]), ("harms_pairs", v3["harms"]),
                       ("corrections_cells", v3["cell_unit"]["corrections"]), ("harms_cells", v3["cell_unit"]["harms"])):
        cmpnum(f"R3.{d}.{mine_k}", x[mine_k], th, 0)
    cmpnum(f"R3.{d}.answered_in_either.corrections", x["answered_in_either"][0], v3["information_answered_in_either"]["corrections"], 0)
    cmpnum(f"R3.{d}.answered_in_either.harms", x["answered_in_either"][1], v3["information_answered_in_either"]["harms"], 0)
    cmpnum(f"R3.{d}.abstained_both_pairs", x["abstained_both_pairs"], v3["information_answered_in_either"]["abstained_both_pairs"], 0)
    cmpnum(f"R3.{d}.excl_mixed.wrong_without", x["excluding_mixed"]["wrong_cells"][0],
           v3["information_excluding_mixed_truth_md5s"]["wrong_domain_answered_cells"]["without"], 0)
    cmpnum(f"R3.{d}.excl_mixed.wrong_with", x["excluding_mixed"]["wrong_cells"][1],
           v3["information_excluding_mixed_truth_md5s"]["wrong_domain_answered_cells"]["with"], 0)
    for k in ("fewer_wrong_domain_answers", "more_corrections_than_harms", "holds"):
        cmp_rows.append({"what": f"R3.{d}.{k}", "mine": bool(x[k]), "theirs": v3[k], "ok": bool(x[k]) == v3[k]})
    dc = S["domain_correctness"][d]["wrong_domain_answered_cells"]
    cmpnum(f"R3.{d}.fixed_by_new_abstention", x["fixed_by_new_abstention"], dc["fixed_by_new_abstention"], 0)
    cmpnum(f"R3.{d}.still_wrong", x["still_wrong"], dc["still_wrong"], 0)
    cmpnum(f"R3.{d}.newly_wrong", x["newly_wrong"], dc["newly_wrong"], 0)
cmp_rows.append({"what": "R_all", "mine": [R1, R2, R3], "theirs": [V["R_all"]["R1"], V["R_all"]["R2"], V["R_all"]["R3"]],
                 "ok": [R1, R2, R3] == [V["R_all"]["R1"], V["R_all"]["R2"], V["R_all"]["R3"]]})
cmp_rows.append({"what": "outcome", "mine": oc, "theirs": V["outcome"], "ok": oc == V["outcome"]})
cmpnum("mixed_truth_md5s", len(mixed), V["R3"]["domains"]["Bacteria"]["information_excluding_mixed_truth_md5s"]["md5s_excluded"], 0)

# cross-check against cells_joined (the scorer's per-cell output)
CJ = pd.read_parquet(os.path.join(B2, "out", f"cells_joined_d{DEPTH}.parquet")).set_index("amplicon").loc[X.index]
xj = {}
for a in ARMS:
    for cond, tag in (("without", "w"), ("with", "f")):
        xj[f"f1_ecf_{a}_{tag}_maxabsdiff"] = float(np.nanmax(np.abs(CJ[f"f1_ecf_{a}_{tag}"].to_numpy(float) - F[(cond, a)])))
for col, mine in (("answered_w", aw), ("answered_f", af), ("wrong_rep_w", wr_w), ("wrong_rep_f", wr_f),
                  ("rank1_dropped", r1x), ("correction", corr), ("harm", harm)):
    xj[f"{col}_mismatches"] = int((CJ[col].astype(bool).to_numpy() != mine).sum())
xj["domain_mismatches"] = int((CJ.domain.to_numpy() != dom).sum())
xj["group_id_mismatches"] = int((CJ.group_id.to_numpy() != grp).sum())
R["cells_joined_crosscheck"] = xj
R["compare"] = cmp_rows
R["mismatches"] = [r for r in cmp_rows if not r["ok"]]
R["n_compared"] = len(cmp_rows)
R["max_float_absdiff"] = max((r.get("absdiff", 0.0) for r in cmp_rows if isinstance(r.get("absdiff"), float)), default=0.0)
R["scorer_input_sha256_in_scores"] = S["inputs"].get("stage1_sha256"), S["inputs"].get("stage2_outputs_sha256")
R["verdict_scorer_other_depth"] = V.get("other_depth")
os.makedirs(OUTD, exist_ok=True)
with open(os.path.join(OUTD, f"results_d{DEPTH}.json"), "w") as fh:
    json.dump(R, fh, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
print(json.dumps({"depth": DEPTH, "n_compared": R["n_compared"], "n_mismatches": len(R["mismatches"]),
                  "max_float_absdiff": R["max_float_absdiff"], "outcome_mine": oc, "outcome_theirs": V["outcome"],
                  "checks": chk, "crosscheck": xj}, indent=1, default=str))
