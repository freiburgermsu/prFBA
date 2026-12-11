#!/usr/bin/env python
"""Score the greedy-vs-fold GEM test (README.md, design + amendment 1).

Cells: every g_*/f_* arm of /mnt/warm/greedy_vs_fold/plan.json for organisms whose main-run truth model is
scoreable, with gem_flux_validation's score.score_cell / score.model_gates / score.pgfam_fields unchanged against
the main run's truth record. A function set built in the main run takes the main run's model record (f_family =
null_family and f_other = null_template, and any g/f pick whose set the main run built); one built by
run_greedyfold.py takes its own.
Checks: f_family and f_other cells must equal the main run's null_family / null_template cells (cells.csv) on the
three primary readouts; the identity rebuilds must be identical.

Per organism and readout: F = the step-0 fold mix over the f arms scored ok, weights renormalized (strict: all five
ok, a sensitivity); D_species = g_species - F, D_genus = g_genus - F. Median D with a bootstrap 95% interval of the
median (2,000 resamples, seed 1729, score.boot_ci) and Wilcoxon against 0. Criterion (amendment 1): both D intervals
above +0.05 for biolog_jaccard and pgfam_f1 -> "build"; both below -0.05 -> "fold"; both within +-0.05 -> "no
practical difference"; else "mixed". Fluxes reported without a criterion.
Writes results/greedyfold_cells.csv and results/greedyfold_summary.json (beside this script).
"""
import csv
import json
import os
import statistics
import sys

GF = "/home/freiburger/Documents/prFBA/gem_flux_validation"
sys.path.insert(0, os.path.join(GF, "scripts"))
import score as S  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = "/mnt/warm/greedy_vs_fold"
MAIN = os.path.join(GF, "data/main")
W_FOLD = {"f_family": 0.149, "f_order": 0.095, "f_class": 0.121, "f_phylum": 0.161, "f_other": 0.474}
G_ARMS = ("g_species", "g_genus")
READOUTS = ("biolog_jaccard", "pgfam_f1", "flux_glc_internal", "flux_glc_exchange")
CRITERION = ("biolog_jaccard", "pgfam_f1")
SESOI = 0.05
# main's Amendment 2 (score.arm_reps): null_family abstains when the source's family is a placeholder; amendment 2
# here extends it to each f arm at its own rank
PLACEHOLDER_RANK = {"f_family": "family", "f_order": "order", "f_class": "class", "f_phylum": "phylum"}


def median_ci(xs):
    xs = [x for x in xs if x is not None]
    if len(xs) < 2:
        return {"n": len(xs), "median": xs[0] if xs else None, "ci": None}
    from scipy.stats import wilcoxon
    try:
        p = float(wilcoxon(xs, zero_method="wilcox").pvalue) if any(xs) else 1.0
    except ValueError:
        p = 1.0
    return {"n": len(xs), "median": statistics.median(xs), "mean": statistics.mean(xs),
            "ci": S.boot_ci(xs, statistics.median), "wilcoxon_p": p,
            "frac_positive": sum(x > 0 for x in xs) / len(xs), "frac_zero": sum(x == 0 for x in xs) / len(xs)}


def verdict(ci):
    if ci is None:
        return "no interval"
    lo, hi = ci
    if lo > SESOI:
        return "build"
    if hi < -SESOI:
        return "fold"
    if lo >= -SESOI and hi <= SESOI:
        return "no practical difference"
    return "unclear"


def main():
    plan = json.load(open(os.path.join(RUN, "plan.json")))
    cells, org_status = [], {}
    for gid, o in plan["organisms"].items():
        mrow = json.load(open(os.path.join(MAIN, "rows", f"{gid}.json")))
        truth = mrow["models"][o["arms"]["truth"]["fn_digest"]] if mrow.get("status") == "ok" else None
        if truth is None or not S.model_gates(truth)[0]:
            org_status[gid] = "truth_unscoreable"
            continue
        p = os.path.join(RUN, "rows", f"{gid}.json")
        nrow = json.load(open(p)) if os.path.exists(p) else {"models": {}}
        org_status[gid] = "ok" if not o["to_build"] or nrow.get("status") == "ok" else \
            ("not_run" if not os.path.exists(p) else "error")
        t_arm = mrow["arms"]["truth"]
        for arm, a in o["arms"].items():
            if arm == "truth":
                continue
            base = {"genome_id": gid, "arm": arm, "template": o["template"], "ani": a.get("ani"),
                    "fn_digest": a.get("fn_digest"), **S.pgfam_fields(a)}
            rk = PLACEHOLDER_RANK.get(arm)
            if rk and S.placeholder(o["lineage"].get(rk)):
                cells.append({**base, "status": "abstained", "abstain_reason": f"placeholder_{rk}"})
                continue
            if not a.get("reps"):
                cells.append({**base, "status": "abstained", "abstain_reason": "no_reference"})
                continue
            pred = nrow["models"].get(a["fn_digest"]) or mrow["models"].get(a["fn_digest"])
            if pred is None:
                cells.append({**base, "status": "not_built"})
                continue
            okp, why = S.model_gates(pred)
            if not okp:
                cells.append({**base, "status": f"gated:{why}"})
                continue
            sc = S.score_cell(truth, pred, t_arm, {})
            cells.append({**base, "status": "ok", **{k: sc.get(k) for k in READOUTS if k in sc},
                          **{k: v for k, v in sc.items() if k not in READOUTS and not isinstance(v, (dict, list))}})
    # checks against the main run
    main_cells = {(r["genome_id"], r["arm"]): r for r in csv.DictReader(open(os.path.join(MAIN, "cells.csv")))}
    chk = {"n": 0, "equal": 0, "diff": []}
    for c in cells:
        mk = {"f_family": "null_family", "f_other": "null_template"}.get(c["arm"])
        if not mk or c["status"] in ("not_built",):
            continue
        m = main_cells.get((c["genome_id"], mk))
        if not m:
            continue
        chk["n"] += 1
        if m["status"] != c["status"]:
            if len(chk["diff"]) < 5:
                chk["diff"].append((c["genome_id"], c["arm"], "status", m["status"], c["status"]))
            continue
        if c["status"] != "ok":
            chk["equal"] += 1
            continue
        same = all((m.get(k) in ("", None) and c.get(k) is None) or
                   (m.get(k) not in ("", None) and c.get(k) is not None and abs(float(m[k]) - c[k]) < 1e-9)
                   for k in ("biolog_jaccard", "flux_glc_internal", "flux_glc_exchange"))
        chk["equal"] += same
        if not same and len(chk["diff"]) < 5:
            chk["diff"].append((c["genome_id"], c["arm"]))
    ident = [json.load(open(os.path.join(RUN, "rows", f))).get("identity") for f in os.listdir(os.path.join(RUN, "rows"))
             if f.endswith(".json")] if os.path.isdir(os.path.join(RUN, "rows")) else []
    ident = [x for x in ident if x]
    # per organism
    by = {}
    for c in cells:
        if c["status"] == "ok":
            by.setdefault(c["genome_id"], {})[c["arm"]] = c
    D = {(g, r): [] for g in G_ARMS for r in READOUTS}
    Dstrict = {(g, r): [] for g in G_ARMS for r in READOUTS}
    per_arm_vs_g = {}
    for gid, arms in by.items():
        for r in READOUTS:
            fv = {a: arms[a].get(r) for a in W_FOLD if a in arms and arms[a].get(r) is not None}
            if not fv:
                continue
            wsum = sum(W_FOLD[a] for a in fv)
            F = sum(W_FOLD[a] * v for a, v in fv.items()) / wsum
            for g in G_ARMS:
                gv = (arms.get(g) or {}).get(r)
                if gv is None:
                    continue
                D[(g, r)].append(gv - F)
                if len(fv) == len(W_FOLD):
                    Dstrict[(g, r)].append(gv - F)
                for a, v in fv.items():
                    per_arm_vs_g.setdefault(f"{g} - {a} | {r}", []).append(gv - v)
    # PGFam needs no model: D on every arm that has a reference (built, gated or not built), a context readout that
    # is available before the builds; the criterion uses only the gated cells above
    pre = {}
    for c in cells:
        if c["status"] != "abstained" and c.get("pgfam_f1") is not None:
            pre.setdefault(c["genome_id"], {})[c["arm"]] = c["pgfam_f1"]
    D_pre = {g: [] for g in G_ARMS}
    for gid, arms in pre.items():
        fv = {a: v for a, v in arms.items() if a in W_FOLD}
        if not fv:
            continue
        F = sum(W_FOLD[a] * v for a, v in fv.items()) / sum(W_FOLD[a] for a in fv)
        for g in G_ARMS:
            if g in arms:
                D_pre[g].append(arms[g] - F)
    summ = {g: {r: median_ci(D[(g, r)]) for r in READOUTS} for g in G_ARMS}
    for g in G_ARMS:
        for r in CRITERION:
            summ[g][r]["verdict"] = verdict(summ[g][r].get("ci"))
    vs = [summ[g][r]["verdict"] for g in G_ARMS for r in CRITERION]
    overall = ("build" if all(v == "build" for v in vs) else "fold" if all(v == "fold" for v in vs)
               else "no practical difference" if all(v == "no practical difference" for v in vs) else "mixed")
    per_arm = {}
    for c in cells:
        per_arm.setdefault(c["arm"], {"status": {}})
        per_arm[c["arm"]]["status"][c["status"]] = per_arm[c["arm"]]["status"].get(c["status"], 0) + 1
    for arm in per_arm:
        for r in READOUTS:
            xs = [c.get(r) for c in cells if c["arm"] == arm and c["status"] == "ok" and c.get(r) is not None]
            per_arm[arm][r] = {"n": len(xs), "median": statistics.median(xs) if xs else None,
                               "ci": S.boot_ci(xs, statistics.median)}
    out = {"design": "README.md (declared 2026-12-11 ~3:40 PM CST, amendment 1 4:20 PM CST)",
           "organisms": {k: sum(v == k for v in org_status.values()) for k in set(org_status.values())},
           "checks": {"main_null_cells_equal": chk, "identity_rebuilds": {
               "n": len(ident), "identical": sum(bool(x.get("identical")) for x in ident),
               "pfba_max_abs_diff": max((x.get("pfba_max_abs_diff") or 0) for x in ident) if ident else None}},
           "D": summ, "D_strict_all_five_f": {g: {r: median_ci(Dstrict[(g, r)]) for r in READOUTS} for g in G_ARMS},
           "verdict": overall, "per_arm": per_arm,
           "D_pgfam_before_model_gates": {g: median_ci(D_pre[g]) for g in G_ARMS},
           "g_minus_each_f": {k: median_ci(v) for k, v in sorted(per_arm_vs_g.items())}}
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    keys = sorted({k for c in cells for k in c})
    with open(os.path.join(HERE, "results", "greedyfold_cells.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(cells)
    json.dump(out, open(os.path.join(HERE, "results", "greedyfold_summary.json"), "w"), indent=1, default=str)
    print(json.dumps({k: out[k] for k in ("organisms", "checks", "verdict", "D_pgfam_before_model_gates")},
                     indent=1, default=str))
    for g in G_ARMS:
        for r in READOUTS:
            s = summ[g][r]
            print(f"{g:10s} {r:18s} n={s['n']:3d} median D={s.get('median')} ci={s.get('ci')} "
                  f"verdict={s.get('verdict', '')}")


if __name__ == "__main__":
    main()
