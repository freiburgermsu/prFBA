#!/usr/bin/env python
"""Score the consensus arms of the GEM flux harness (CONSENSUS_RUN_RULE.md Part 4a).

The harness's own definitions are imported, not re-implemented: score.model_gates, score.score_cell,
score.paired (Wilcoxon), score.bh, score.describe (bootstrap CIs, 2,000 draws, seed 1729). Truth and
the 16S arms come from gem_flux_validation/data/main (read-only); the consensus arms from
consensus/work/flux_gem/rows. Writes work/flux_gem/cells.csv and work/flux_gem/summary.json.
"""
from __future__ import annotations

import csv
import json
import os
import pickle
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GFS = os.path.expanduser("~/Documents/prFBA/gem_flux_validation/scripts")
sys.path.insert(0, GFS)
import score as SC  # noqa: E402

OUT = os.path.join(HERE, "work", "flux_gem")
STORED = os.path.expanduser("~/Documents/prFBA/gem_flux_validation/data/main")
REG = {"fl": "s16_fl_excl", "v4": "s16_v4_excl"}
CONS = ["cons_fl", "cons_v4", "cons_fl_r2_raw", "cons_fl_r2_x2", "cons_fl_r1", "cons_fl_empty_ctl"]
SECONDARY = ["biolog_jaccard", "flux_glc_internal", "flux_glc_exchange", "atp_core_jaccard", "atp_gs_jaccard",
             "fva_required_jaccard", "rxn_jaccard_gene", "rxn_jaccard_final", "gapfill_new", "biolog_mcc",
             "growth_glc_log2", "gapfill_truth_share"]


def truth_share(rec, truth_gene_core):
    new = {r.rsplit("_", 1)[0] for r in rec["gapfill"]["new_rxn"]}
    return (len(new & truth_gene_core) / len(new)) if new else None


def main():
    plan = json.load(open(os.path.join(STORED, "plan.json")))["organisms"]
    gen_sum = json.load(open(os.path.join(OUT, "genomes_summary.json")))["per_org"]
    cells, status = [], {}
    pen, empty_ctl, old_ctl, r1_stats = [], [], [], []
    for gid, o in sorted(plan.items()):
        sp = os.path.join(STORED, "rows", f"{gid}.json")
        mp = os.path.join(OUT, "rows", f"{gid}.json")
        if not os.path.exists(mp):
            status[gid] = "not_run"
            continue
        st, my = json.load(open(sp)), json.load(open(mp))
        if my["status"] != "ok":
            status[gid] = "error"
            continue
        tdig = o["arms"]["truth"]["fn_digest"]
        truth = st["models"][tdig]
        ok, why = SC.model_gates(truth)
        if not ok:
            status[gid] = f"truth_gated:{why}"
            continue
        status[gid] = "ok"
        tgc = {r.rsplit("_", 1)[0] for r in truth["draft"]["gene_rxns"]}
        t_arm = st["arms"]["truth"]
        base = {"genome_id": gid, "template": o["template"]}

        def add(arm, pred, p_arm, extra=None):
            okp, whyp = SC.model_gates(pred)
            c = {**base, "arm": arm, **(extra or {})}
            if not okp:
                cells.append({**c, "status": f"gated:{whyp}"})
                return
            c.update({"status": "ok", **SC.score_cell(truth, pred, t_arm, p_arm)})
            c["gapfill_truth_share"] = truth_share(pred, tgc)
            cells.append(c)

        for reg, arm in REG.items():
            a = o["arms"][arm]
            same = gen_sum[gid][reg]["cons_digest"] == gen_sum[gid][reg]["shipped_digest"]
            add(arm, st["models"][a["fn_digest"]], st["arms"].get(arm) or {}, {"n": a["n"], "cons_same_as_shipped": same})
            old = my["old"].get(reg) or {}
            # pricing on the old set: graded = the vote's q (as 'shipped'), two_tier recomputed
            add(f"old_{reg}_graded", st["models"][a["fn_digest"]],
                {"prfba": {"shipped": old.get("prfba", {}).get("graded") or {},
                           "two_tier": old.get("prfba", {}).get("two_tier") or {}}},
                {"n": a["n"], "cons_same_as_shipped": same})
            if old.get("two_tier_vs_stored_ruzicka") is not None:
                old_ctl.append(old["two_tier_vs_stored_ruzicka"])
        for arm in CONS:
            if arm not in my["arms"]:
                continue
            ar = my["arms"][arm]
            reg = "v4" if arm.startswith("cons_v4") else "fl"
            same = gen_sum[gid][reg]["cons_digest"] == gen_sum[gid][reg]["shipped_digest"]
            add(arm, ar["model_rec"], {"prfba": ar["prfba"]}, {"cons_same_as_shipped": same})
            rb = ar["model_rec"].get("penalty_readback") or {}
            if arm in ("cons_fl_r2_raw", "cons_fl_r2_x2"):
                b = my["arms"]["cons_fl"]["model_rec"].get("penalty_readback") or {}
                for rid in rb.get("probe_ids", []):
                    e1, e0, s = rb["eff"].get(rid, {}), b.get("eff", {}).get(rid, {}), rb["score"].get(rid)
                    for d in ("forward", "reverse"):
                        if d in e1 and d in e0 and e0[d]:
                            pen.append({"arm": arm, "rxn": rid, "score": s, "ratio": e1[d] / e0[d],
                                        "expected": (2 - (s or 0.0)) / 2})
            if arm == "cons_fl_empty_ctl":
                b = my["arms"]["cons_fl"]["model_rec"]
                empty_ctl.append({"genome_id": gid,
                                  "gapfill_equal": ar["model_rec"]["gapfill"]["new_rxn"] == b["gapfill"]["new_rxn"],
                                  "biolog_equal": ar["model_rec"]["biolog"] == b["biolog"],
                                  "final_equal": ar["model_rec"]["final"]["rxns"] == b["final"]["rxns"]})
            if arm == "cons_fl_r1":
                r1_stats.append(ar["model_rec"].get("r1") or {})
    # ---------------------------------------------------------------- write cells
    keys = []
    for c in cells:
        for k in c:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(OUT, "cells.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for c in cells:
            w.writerow(c)
    arms = sorted({c["arm"] for c in cells})
    summ = {"org_status": {s: sum(1 for v in status.values() if v == s) for s in sorted(set(status.values()))},
            "arms": {}, "primary": {}, "secondary": {}, "factorial": {}, "refinements": {}, "controls": {}}
    for arm in arms:
        cs = [c for c in cells if c["arm"] == arm]
        ok = [c for c in cs if c["status"] == "ok"]
        summ["arms"][arm] = {"n": len(cs), "n_ok": len(ok),
                             "gated": {s: sum(1 for c in cs if c["status"] == s) for s in
                                       sorted({c["status"] for c in cs if c["status"] != "ok"})},
                             "metrics": {m: SC.describe([c.get(m) for c in ok]) for m in
                                         SECONDARY + ["prfba_shipped_vs_truth", "prfba_twotier_vs_truth"]}}
    # ---------------------------------------------------------------- primary (BH over 4)
    fam = [(m, "cons_fl", "s16_fl_excl") for m in SC.PRIMARY] + [(m, "cons_v4", "s16_v4_excl") for m in SC.PRIMARY]
    res = [SC.paired(cells, *f) for f in fam]
    qs = SC.bh([r.get("wilcoxon_p", 1.0) for r in res])
    for f, r, q in zip(fam, res, qs):
        r["q_bh"] = q
        r["family_size"] = len(fam)
        summ["primary"][f"{f[0]}|{f[1]}-{f[2]}"] = r
    # ---------------------------------------------------------------- secondary (no correction)
    for m in SECONDARY:
        for a_, b_ in (("cons_fl", "s16_fl_excl"), ("cons_v4", "s16_v4_excl")):
            summ["secondary"][f"{m}|{a_}-{b_}"] = SC.paired(cells, m, a_, b_)
    # organisms whose consensus genome is the shipped genome (exact zeros Wilcoxon drops)
    summ["cons_same_as_shipped"] = {reg: sum(1 for g in gen_sum.values() if g[reg]["cons_digest"] == g[reg]["shipped_digest"])
                                    for reg in REG}
    # ---------------------------------------------------------------- content x pricing (prFBA, glucose)
    def pv(arm, key):
        return {c["genome_id"]: c.get(key) for c in cells if c["arm"] == arm and c["status"] == "ok"
                and c.get(key) is not None}
    for reg in REG:
        cellsd = {"old_two_tier": pv(f"old_{reg}_graded", "prfba_twotier_vs_truth"),
                  "old_graded": pv(f"old_{reg}_graded", "prfba_shipped_vs_truth"),
                  "cons_two_tier": pv(f"cons_{reg}", "prfba_twotier_vs_truth"),
                  "cons_graded": pv(f"cons_{reg}", "prfba_shipped_vs_truth")}
        common = set.intersection(*[set(v) for v in cellsd.values()]) if all(cellsd.values()) else set()
        f = {"n_common": len(common), "medians": {k: SC.describe([v[g] for g in common]) for k, v in cellsd.items()}}
        for lab, a_, b_ in (("content_at_two_tier", "cons_two_tier", "old_two_tier"),
                            ("content_at_graded", "cons_graded", "old_graded"),
                            ("pricing_on_old", "old_graded", "old_two_tier"),
                            ("pricing_on_cons", "cons_graded", "cons_two_tier"),
                            ("both", "cons_graded", "old_two_tier")):
            d = [cellsd[a_][g] - cellsd[b_][g] for g in sorted(common)]
            f[lab] = wilcox(d)
        summ["factorial"][reg] = f
    # ---------------------------------------------------------------- refinements (paired vs base consensus FL)
    for arm in ("cons_fl_r2_raw", "cons_fl_r2_x2", "cons_fl_r1"):
        r = {}
        for m in ("biolog_jaccard", "flux_glc_internal", "fva_required_jaccard", "rxn_jaccard_final",
                  "gapfill_new", "gapfill_truth_share", "prfba_shipped_vs_truth", "atp_core_jaccard"):
            r[m] = SC.paired(cells, m, arm, "cons_fl")
        mine = {c["genome_id"]: c for c in cells if c["arm"] == arm and c["status"] == "ok"}
        base_ = {c["genome_id"]: c for c in cells if c["arm"] == "cons_fl" and c["status"] == "ok"}
        r["n_paired"] = len(set(mine) & set(base_))
        summ["refinements"][arm] = r
    # gapfill solutions changed by the scores
    ch = {}
    for gid in status:
        mp = os.path.join(OUT, "rows", f"{gid}.json")
        if status[gid] != "ok":
            continue
        my = json.load(open(mp))
        b = my["arms"]["cons_fl"]["model_rec"]["gapfill"]["new_rxn"]
        for arm in ("cons_fl_r2_raw", "cons_fl_r2_x2", "cons_fl_r1"):
            if arm in my["arms"]:
                ch.setdefault(arm, []).append(my["arms"][arm]["model_rec"]["gapfill"]["new_rxn"] != b)
    summ["refinements"]["n_gapfill_solution_changed"] = {a: [sum(v), len(v)] for a, v in ch.items()}
    summ["refinements"]["r1_additions"] = {k: SC.describe([s.get(k) for s in r1_stats if s.get(k) is not None])
                                           for k in ("n_candidates", "n_added", "n_gene_attached", "n_not_in_template",
                                                     "n_already_with_gene")}
    # ---------------------------------------------------------------- controls
    summ["controls"]["empty_scores_reproduce_base"] = {
        "n": len(empty_ctl), "gapfill_equal": sum(e["gapfill_equal"] for e in empty_ctl),
        "biolog_equal": sum(e["biolog_equal"] for e in empty_ctl), "final_equal": sum(e["final_equal"] for e in empty_ctl)}
    summ["controls"]["penalty_ratio"] = {
        "n": len(pen), "max_abs_dev_from_expected": max((abs(p["ratio"] - p["expected"]) for p in pen), default=None),
        "examples": pen[:6]}
    summ["controls"]["old_two_tier_vs_stored_ruzicka"] = {"n": len(old_ctl), "min": min(old_ctl) if old_ctl else None}
    # consensus PGFam F1 against the truth genome, against the shipped reps' (plan)
    try:
        summ["pgfam_f1"] = pgfam_f1(plan)
    except Exception as exc:  # noqa: BLE001
        summ["pgfam_f1"] = {"error": str(exc)}
    json.dump(summ, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    print(json.dumps({k: summ[k] for k in ("org_status", "primary", "controls", "cons_same_as_shipped")}, indent=1))


def wilcox(d):
    from scipy.stats import wilcoxon
    d = [x for x in d if x is not None]
    if len(d) < 5:
        return {"n": len(d)}
    try:
        p = float(wilcoxon(d, zero_method="wilcox").pvalue) if any(d) else 1.0
    except ValueError:
        p = 1.0
    return {"n": len(d), "median_diff": statistics.median(d), "mean_diff": statistics.mean(d),
            "mean_diff_ci": SC.boot_ci(d, statistics.mean), "wilcoxon_p": p,
            "frac_pos": sum(1 for x in d if x > 0) / len(d), "frac_zero": sum(1 for x in d if x == 0) / len(d)}


def pgfam_f1(plan):
    W = os.path.join(HERE, "work")
    hoods = pickle.load(open(os.path.join(OUT, "hoods.pkl"), "rb"))["hoods"]
    sets = pickle.load(open(os.path.join(W, "pgfam_sets.pkl"), "rb"))["sets"]
    out = {}
    for reg, (rname, arm) in {"fl": ("FullLength16S", "s16_fl_excl"), "v4": ("V4", "s16_v4_excl")}.items():
        cons, ship = [], []
        for gid, o in plan.items():
            t = set(int(x) for x in sets.get(gid, []))
            p = set(hoods[f"{gid}__{rname}"]["carriers"])
            if not t:
                continue
            tp = len(t & p)
            cons.append(2 * tp / (len(t) + len(p)) if (t or p) else None)
            ship.append((o["arms"][arm].get("pgfam") or {}).get("f1"))
        out[reg] = {"cons": SC.describe(cons), "shipped": SC.describe(ship),
                    "cons_minus_shipped": wilcox([a - b for a, b in zip(cons, ship) if a is not None and b is not None])}
    return out


if __name__ == "__main__":
    main()
