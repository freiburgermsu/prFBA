#!/usr/bin/env python
"""Score the GEM flux validation (DESIGN.md "Metrics" and "Denominators and statistics").

Inputs: <run>/plan.json (or --plan), <run>/rows/*.json (run_models.py).
Outputs: <run>/cells.csv (one row per organism x arm), <run>/summary.json.
"""
import argparse
import csv
import glob
import json
import math
import os
import random
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf_core import BIOLOG_PREFIXES, GLUCOSE_MEDIUM, KB_MEDIA  # noqa: E402  (stdlib-only header)

GROWTH = 1e-5
ATP = 1e-6
FLUX_EPS = 1e-7
METHOD_ARMS = ("s16_fl_excl", "s16_v4_excl", "mag_c100_excl", "mag_c50_excl",
               "s16_fl_incl", "s16_v4_incl")
NULL_ARMS = ("null_family", "null_template")
ALL_ARMS = METHOD_ARMS + NULL_ARMS
PRIMARY = ("biolog_jaccard", "flux_glc_internal")
PRIMARY_FAMILY = PRIMARY + ("flux_glc_exchange",)
BOOT = 2000
SEED = 1729


# ----------------------------------------------------------------------------- media
def available(cpds):
    return {c for c, (lo, hi) in cpds.items() if hi > 0}


def read_media(path=KB_MEDIA):
    """media_list_with_meta.txt -> {name: {cpd: (minFlux, maxFlux)}}, plus {name: Minimal}."""
    med, minimal = {}, {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            cp = {}
            for t in p[5:]:
                if t:
                    c, lo, hi, _ = t.split(";")
                    cp[c] = (float(lo), float(hi))
            med[p[0]], minimal[p[0]] = cp, p[3]
    return med, minimal


def nontest_biolog(path=KB_MEDIA):
    """Amendment 2: Biolog media that offer no compound beyond the gapfill medium.

    A medium whose available compounds are a subset of the gapfill medium's tests no substrate:
    every gate-passing model is gapfilled to grow on the gapfill medium, so such a medium is a
    built-in shared positive (four glucose/NH3/Pi/SO4 base media and Carbon-D-Glucose-Palsson),
    or a medium whose named substrate is missing from its definition
    (Phosphate-D-Mannose-1-Phosphate). They are dropped from every Biolog readout.
    """
    med, minimal = read_media(path)
    gav = available(med[GLUCOSE_MEDIUM])
    return frozenset(n for n in med if n.startswith(BIOLOG_PREFIXES) and minimal[n] == "1"
                     and available(med[n]) <= gav)


NONTEST = nontest_biolog()


# ----------------------------------------------------------------------------- metrics
def ruzicka(a, b):
    """Signed Ruzicka similarity of two flux dicts over the union of keys (absent = 0).
    Sums are math.fsum (exactly rounded), so the value does not depend on the iteration order
    of the key set, which changes with Python's per-process hash seed: a plain running sum gave
    last-digit differences between runs, enough to turn an exact tie (a zero paired difference,
    which Wilcoxon drops) into a nonzero one."""
    keys = sorted(set(a) | set(b))
    xy = [(a.get(k, 0.0), b.get(k, 0.0)) for k in keys]
    den = math.fsum(max(abs(x), abs(y)) for x, y in xy)
    num = math.fsum(min(abs(x), abs(y)) for x, y in xy if x * y > 0)
    return (num / den) if den > 0 else None


def jaccard(a, b):
    a, b = set(a), set(b)
    if not a and not b:
        return None
    return len(a & b) / len(a | b)


def mcc(tp, fp, fn, tn):
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return ((tp * tn - fp * fn) / d) if d > 0 else None


def spearman(x, y):
    from scipy.stats import spearmanr
    if len(x) < 3 or len(set(x)) < 2 or len(set(y)) < 2:
        return None
    r = spearmanr(x, y).statistic
    return None if r != r else float(r)


def biolog_calls(rec, pre=None, keep_nontest=False):
    """Scored Biolog calls {medium: growth}, the Amendment-2 non-test media dropped (kept with
    keep_nontest, for the as-frozen 329-media sensitivity)."""
    out = {}
    for p, vec in rec["biolog"].items():
        if pre is not None and p != pre:
            continue
        for k, v in vec.items():
            if keep_nontest or k not in NONTEST:
                out[k] = float(v)
    return out


def positives(vec, thr, drop=("empty",)):
    return {k for k, v in vec.items() if v > thr and k not in drop}


def model_gates(rec):
    """-> (ok, reason). DESIGN 'Gates'."""
    if rec["gapfill"].get("error"):
        return False, "gapfill_error"
    if not rec["sanity_gate"]["pass"]:
        return False, "sanity_gate"
    if rec["growth"]["glucose"] <= GROWTH:
        return False, "no_growth_on_gapfill_medium"
    if rec["gs_atp"].get("empty", 0.0) > ATP:
        return False, "gs_atp_empty"
    return True, None


def fva_required(fv):
    return {r for r, (lo, hi) in (fv or {}).items() if lo > FLUX_EPS or hi < -FLUX_EPS}


def score_cell(truth, pred, t_arm, p_arm):
    c = {}
    # Biolog
    tb, pb = biolog_calls(truth), biolog_calls(pred)
    tpos, ppos = positives(tb, GROWTH), positives(pb, GROWTH)
    c["truth_biolog_npos"] = len(tpos)
    c["pred_biolog_npos"] = len(ppos)
    c["biolog_informative"] = len(tpos) > 0
    c["biolog_jaccard"] = (len(tpos & ppos) / len(tpos | ppos)) if tpos else None
    # as frozen (before Amendment 2): all 329 media, informative on all 329; a sensitivity
    tb0, pb0 = biolog_calls(truth, keep_nontest=True), biolog_calls(pred, keep_nontest=True)
    t0, p0 = positives(tb0, GROWTH), positives(pb0, GROWTH)
    c["biolog_jaccard_329"] = (len(t0 & p0) / len(t0 | p0)) if t0 else None
    tp, fp, fn = len(tpos & ppos), len(ppos - tpos), len(tpos - ppos)
    tn = len(set(tb) - tpos - ppos)
    # Amendment 3: every Biolog readout covers the Jaccard's organisms (truth informative);
    # MCC is 0 when undefined (the prediction grows on no scored medium or on all of them, or
    # the truth on all); precision is undefined when the prediction grows on none, and those
    # cells are counted (biolog_pred_empty)
    inf = bool(tpos)
    c["biolog_hamming"] = (fp + fn) if inf else None
    c["biolog_sensitivity"] = (tp / len(tpos)) if inf else None
    c["biolog_precision"] = (tp / len(ppos)) if (inf and ppos) else None
    m_ = mcc(tp, fp, fn, tn) if inf else None
    c["biolog_mcc"] = (m_ if m_ is not None else 0.0) if inf else None
    c["biolog_gained"] = fp if inf else None
    c["biolog_lost"] = fn if inf else None
    c["biolog_pred_empty"] = inf and not ppos
    either = sorted(tpos | ppos)
    c["biolog_rate_spearman"] = spearman([tb[k] for k in either], [pb[k] for k in either])
    for pre in ("Carbon", "Nitrogen", "Phosphate", "Sulfate"):
        tpp = positives(biolog_calls(truth, pre), GROWTH)
        ppp = positives(biolog_calls(pred, pre), GROWTH)
        c[f"biolog_{pre.lower()}_jaccard"] = (len(tpp & ppp) / len(tpp | ppp)) if tpp else None
    # ATP-correction media
    for key, name in (("core_atp", "atp_core"), ("gs_atp", "atp_gs")):
        tv, pv = truth[key], pred[key]
        gated = key == "gs_atp" and (tv.get("empty", 0) > ATP or pv.get("empty", 0) > ATP)
        tpos_a, ppos_a = positives(tv, ATP), positives(pv, ATP)
        c[f"{name}_truth_npos"] = len(tpos_a)
        c[f"{name}_pred_npos"] = len(ppos_a)
        ok = bool(tpos_a) and not gated
        c[f"{name}_jaccard"] = (len(tpos_a & ppos_a) / len(tpos_a | ppos_a)) if ok else None
        c[f"{name}_hamming"] = len(tpos_a ^ ppos_a) if ok else None
        # Amendment 2: only the core vector's values are yields (substrate uptake 1, as in
        # atp_medias.tsv). The genome-scale vector opens substrates at 1000 and caps every other
        # exchange at 100 (phenotype_arm.load_atp_media_panel / set_media_bounds), so its values
        # are set by those caps; only its positive set is scored.
        if key == "core_atp":
            keys = sorted(k for k in tv if k != "empty" and (tv[k] > ATP or pv.get(k, 0) > ATP))
            c[f"{name}_spearman"] = (spearman([tv[k] for k in keys],
                                              [pv.get(k, 0.0) for k in keys]) if ok else None)
        c[f"{name}_gated"] = gated
    # fluxes (pFBA) per medium where both grow
    tf, pf = truth.get("pfba") or {}, pred.get("pfba") or {}
    shared = sorted(set(tf) & set(pf))
    c["n_media_both_grow"] = len(shared)
    if "glucose" in shared:
        c["flux_glc_internal"] = ruzicka(tf["glucose"]["internal"], pf["glucose"]["internal"])
        c["flux_glc_exchange"] = ruzicka(tf["glucose"]["exchange"], pf["glucose"]["exchange"])
        c["growth_glc_log2"] = math.log2(pf["glucose"]["growth"] / tf["glucose"]["growth"])
    if "complete" in shared:
        c["flux_complete_internal"] = ruzicka(tf["complete"]["internal"],
                                              pf["complete"]["internal"])
        c["growth_complete_log2"] = math.log2(pf["complete"]["growth"] / tf["complete"]["growth"])
    bio = [m for m in shared if m not in ("glucose", "complete") and m not in NONTEST]
    c["n_biolog_both_grow"] = len(bio)
    if bio:
        c["flux_biolog_internal_mean"] = statistics.mean(
            ruzicka(tf[m]["internal"], pf[m]["internal"]) or 0.0 for m in bio)
        c["flux_biolog_exchange_mean"] = statistics.mean(
            ruzicka(tf[m]["exchange"], pf[m]["exchange"]) or 0.0 for m in bio)
        lr = [math.log2(pf[m]["growth"] / tf[m]["growth"]) for m in bio]
        c["growth_biolog_abslog2_mean"] = statistics.mean(abs(x) for x in lr)
        c["growth_biolog_log2_mean"] = statistics.mean(lr)
    # face-robust: FVA-required reactions on glucose
    c["fva_required_jaccard"] = jaccard(fva_required(truth.get("fva_glucose")),
                                        fva_required(pred.get("fva_glucose")))
    # structure
    c["rxn_jaccard_draft"] = jaccard(truth["draft"]["rxns"], pred["draft"]["rxns"])
    c["rxn_jaccard_gene"] = jaccard(truth["draft"]["gene_rxns"], pred["draft"]["gene_rxns"])
    c["rxn_jaccard_final"] = jaccard(truth["final"]["rxns"], pred["final"]["rxns"])
    c["gapfill_new"] = pred["gapfill"]["n_new_rxn"]
    c["gapfill_new_truth"] = truth["gapfill"]["n_new_rxn"]
    # prFBA (glucose)
    tt = ((t_arm.get("prfba") or {}).get("two_tier") or {})
    ps = ((p_arm.get("prfba") or {}).get("shipped") or {})
    p2 = ((p_arm.get("prfba") or {}).get("two_tier") or {})
    if tt.get("status") == "optimal" and ps.get("status") == "optimal":
        c["prfba_shipped_vs_truth"] = ruzicka(tt["internal"], ps["internal"])
        c["prfba_shipped_vs_truth_ex"] = ruzicka(tt["exchange"], ps["exchange"])
        if p2.get("status") == "optimal":
            c["prfba_twotier_vs_truth"] = ruzicka(tt["internal"], p2["internal"])
            c["prfba_twotier_vs_truth_ex"] = ruzicka(tt["exchange"], p2["exchange"])
            c["prfba_weighting_effect"] = c["prfba_shipped_vs_truth"] - c["prfba_twotier_vs_truth"]
            c["prfba_weighting_effect_ex"] = (c["prfba_shipped_vs_truth_ex"]
                                              - c["prfba_twotier_vs_truth_ex"])
            c["prfba_shipped_vs_twotier_self"] = ruzicka(ps["internal"], p2["internal"])
    return c


def placeholder(label):
    """select_10k.py fills a missing NCBI rank with 'unclassified_<parent rank>:<name>'."""
    return not label or str(label).startswith("unclassified_")


def arm_reps(o, arm):
    """The arm's references as scored. Amendment 2: null_family abstains when the source's
    family is a placeholder, since its pick then shares only a higher-rank bucket (DESIGN: a
    null without a candidate abstains)."""
    if arm == "null_family" and placeholder(o["lineage"].get("family")):
        return []
    return o["arms"][arm]["reps"]


def abstain_reason(o, arm):
    if arm == "null_family" and placeholder(o["lineage"].get("family")):
        return "placeholder_family"
    return "no_reference"


def pgfam_fields(a):
    """PGFam F1/recall/precision of the arm's references; None when no selected reference
    carries a PGFam (upstream's pred_empty, kept out of conditional summaries)."""
    pg = a.get("pgfam") or {}
    if not pg.get("pred"):
        return {"pgfam_f1": None, "pgfam_recall": None, "pgfam_precision": None,
                "pgfam_pred_empty": bool(pg)}
    return {"pgfam_f1": pg.get("f1"), "pgfam_recall": pg.get("recall"),
            "pgfam_precision": pg.get("precision"), "pgfam_pred_empty": False}


# ----------------------------------------------------------------------------- stats
def boot_ci(xs, fn, n=BOOT, seed=SEED):
    xs = [x for x in xs if x is not None]
    if len(xs) < 2:
        return None
    rng = random.Random(seed)
    vals = sorted(fn([xs[rng.randrange(len(xs))] for _ in xs]) for _ in range(n))
    return [vals[int(0.025 * n)], vals[int(0.975 * n) - 1]]


def describe(xs):
    xs = [x for x in xs if x is not None]
    if not xs:
        return {"n": 0}
    return {"n": len(xs), "median": statistics.median(xs), "mean": statistics.mean(xs),
            "median_ci": boot_ci(xs, statistics.median),
            "mean_ci": boot_ci(xs, statistics.mean),
            "q1": statistics.quantiles(xs, n=4)[0] if len(xs) >= 4 else None,
            "q3": statistics.quantiles(xs, n=4)[2] if len(xs) >= 4 else None}


def paired(cells, metric, arm_a, arm_b):
    from scipy.stats import wilcoxon
    by = {}
    for c in cells:
        if c.get(metric) is not None and c["status"] == "ok":
            by.setdefault(c["genome_id"], {})[c["arm"]] = c[metric]
    pairs = [(v[arm_a], v[arm_b]) for v in by.values() if arm_a in v and arm_b in v]
    if len(pairs) < 5:
        return {"n": len(pairs)}
    d = [a - b for a, b in pairs]
    try:
        p = float(wilcoxon([a for a, _ in pairs], [b for _, b in pairs],
                           zero_method="wilcox").pvalue) if any(d) else 1.0
    except ValueError:
        p = 1.0
    return {"n": len(pairs), "median_diff": statistics.median(d), "mean_diff": statistics.mean(d),
            "mean_diff_ci": boot_ci(d, statistics.mean), "wilcoxon_p": p,
            "frac_a_better": sum(1 for x in d if x > 0) / len(d),
            "frac_tie": sum(1 for x in d if x == 0) / len(d)}


def bh(ps):
    idx = sorted(range(len(ps)), key=lambda i: ps[i])
    q = [None] * len(ps)
    m, prev = len(ps), 1.0
    for rank in range(m, 0, -1):
        i = idx[rank - 1]
        prev = min(prev, ps[i] * m / rank)
        q[i] = prev
    return q


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--plan")
    args = ap.parse_args()
    plan = json.load(open(args.plan or os.path.join(args.run, "plan.json")))
    rows = {}
    for p in glob.glob(os.path.join(args.run, "rows", "*.json")):
        r = json.load(open(p))
        rows[r["genome_id"]] = r
    cells, org_status = [], {}
    gate_counts = {}
    gate_all = {}   # per arm, over every organism with a row (truth-gated ones included)
    for gid, o in plan["organisms"].items():
        r = rows.get(gid)
        if r is None:
            org_status[gid] = "not_run"
            continue
        if r["status"] != "ok":
            org_status[gid] = "error"
            continue
        tdig = o["arms"]["truth"]["fn_digest"]
        truth = r["models"][tdig]
        for arm in ("truth",) + ALL_ARMS:
            a = o["arms"][arm]
            g = gate_all.setdefault(arm, {"built": 0, "pass": 0, "gated": {}})
            if not arm_reps(o, arm):
                continue
            okg, whyg = model_gates(r["models"][a["fn_digest"]])
            g["built"] += 1
            if okg:
                g["pass"] += 1
            else:
                g["gated"][whyg] = g["gated"].get(whyg, 0) + 1
        ok, why = model_gates(truth)
        if not ok:
            org_status[gid] = f"truth_gated:{why}"
            continue
        org_status[gid] = "ok"
        for arm in ALL_ARMS:
            a = o["arms"][arm]
            base = {"genome_id": gid, "arm": arm, "template": o["template"],
                    "stratum": o["stratum"], "n": a.get("n"), "tier": a.get("tier"),
                    **pgfam_fields(a),
                    "weights": a.get("weights"),
                    "same_model_as_truth": a.get("fn_digest") == tdig}
            if not arm_reps(o, arm):
                cells.append({**base, "status": "abstained",
                              "abstain_reason": abstain_reason(o, arm)})
                continue
            pred = r["models"].get(a["fn_digest"])
            ar = r["arms"].get(arm) or {}
            okp, whyp = model_gates(pred)
            if not okp:
                cells.append({**base, "status": f"gated:{whyp}"})
                gate_counts[(arm, whyp)] = gate_counts.get((arm, whyp), 0) + 1
                continue
            cells.append({**base, "status": "ok",
                          **score_cell(truth, pred, r["arms"]["truth"], ar)})
    # write cells
    keys = []
    for c in cells:
        for k in c:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(args.run, "cells.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for c in cells:
            w.writerow(c)
    metrics = [k for k in keys if k not in ("genome_id", "arm", "template", "stratum", "n",
                                             "tier", "weights", "status", "same_model_as_truth",
                                             "biolog_informative", "atp_core_gated",
                                             "atp_gs_gated", "abstain_reason",
                                             "biolog_pred_empty",
                                             "pgfam_pred_empty")]
    by_t = {}
    for gid, st in org_status.items():
        t = plan["organisms"][gid]["template"]
        by_t.setdefault(t, {}).setdefault(st, 0)
        by_t[t][st] += 1
    n_built = sum(len(r.get("models") or {}) for r in rows.values())
    base5 = sorted(m for m in NONTEST if m != "Phosphate-D-Mannose-1-Phosphate")
    allm = [rec for r in rows.values() for rec in (r.get("models") or {}).values()]
    nontest_growth = {
        "media": base5, "n_models": len(allm),
        "n_positive_on_all": sum(1 for rec in allm
                                 if all(biolog_calls(rec, keep_nontest=True).get(m, 0) > GROWTH
                                        for m in base5)),
        "n_positive_on_mannose1p": sum(
            1 for rec in allm if biolog_calls(rec, keep_nontest=True).get(
                "Phosphate-D-Mannose-1-Phosphate", 0) > GROWTH)}
    distinct = {(r["template"], d) for r in rows.values() for d in (r.get("models") or {})}
    tmodels = {gid: r["models"][plan["organisms"][gid]["arms"]["truth"]["fn_digest"]]
               for gid, r in rows.items() if r["status"] == "ok"}
    summ = {"meta": {"n_organisms": len(plan["organisms"]),
                     "n_models_built": n_built, "n_distinct_models": len(distinct),
                     "org_status_by_template": by_t,
                     "truth_biolog_informative": sum(
                         1 for gid, st in org_status.items() if st == "ok" and
                         positives(biolog_calls(tmodels[gid]), GROWTH)),
                     "org_status": {s: sum(1 for v in org_status.values() if v == s)
                                    for s in sorted(set(org_status.values()))},
                     "gated_arm_models": {f"{a}|{w}": n for (a, w), n in sorted(gate_counts.items())},
                     "gate_rate_all_organisms": {
                         a: {**g, "pass_rate": (g["pass"] / g["built"]) if g["built"] else None}
                         for a, g in gate_all.items()},
                     "plan_abstentions": {
                         arm: {r: sum(1 for o in plan["organisms"].values()
                                      if not arm_reps(o, arm) and abstain_reason(o, arm) == r)
                               for r in ("no_reference", "placeholder_family")}
                         for arm in ALL_ARMS},
                     "plan_same_model_as_truth": {
                         arm: sum(1 for o in plan["organisms"].values()
                                  if o["arms"][arm].get("fn_digest") ==
                                  o["arms"]["truth"]["fn_digest"])
                         for arm in ("s16_fl_incl", "s16_v4_incl")},
                     "plan_c50_same_model_as_c100": sum(
                         1 for o in plan["organisms"].values()
                         if o["arms"]["mag_c50_excl"]["reps"] and
                         o["arms"]["mag_c50_excl"]["fn_digest"] ==
                         o["arms"]["mag_c100_excl"]["fn_digest"]),
                     "biolog_nontest_media": sorted(NONTEST),
                     "nontest_growth": nontest_growth,
                     "n_biolog_scored_media": None,
                     "boot": BOOT, "seed": SEED},
            "arms": {}, "arms_bacteria": {}, "arms_archaea": {}, "paired": {},
            "paired_bacteria": {}, "by_n": {}, "f1_spearman": {}, "f1_spearman_pooled": {}}
    if tmodels:
        summ["meta"]["n_biolog_scored_media"] = len(biolog_calls(next(iter(tmodels.values()))))
    okt = [tmodels[g] for g, st in org_status.items() if st == "ok"]
    summ["truth_profile"] = {
        "biolog_npos": describe([len(positives(biolog_calls(t), GROWTH)) for t in okt]),
        "gapfill_new": describe([t["gapfill"]["n_new_rxn"] for t in okt]),
        "n_rxn_final": describe([len(t["final"]["rxns"]) for t in okt]),
        "growth_glucose": describe([t["growth"]["glucose"] for t in okt]),
        "core_atp_npos": describe([len(positives(t["core_atp"], ATP)) for t in okt]),
        "gs_atp_npos": describe([len(positives(t["gs_atp"], ATP)) for t in okt])}
    for arm in ALL_ARMS:
        cs = [c for c in cells if c["arm"] == arm]
        ok = [c for c in cs if c["status"] == "ok"]
        summ["arms"][arm] = {"n_cells": len(cs), "n_ok": len(ok),
                             "n_abstained": sum(1 for c in cs if c["status"] == "abstained"),
                             "abstain_reasons": {r: sum(1 for c in cs
                                                        if c.get("abstain_reason") == r)
                                                 for r in sorted({c["abstain_reason"] for c in cs
                                                                  if c.get("abstain_reason")})},
                             "n_pgfam_pred_empty": sum(1 for c in cs if c.get("pgfam_pred_empty")),
                             "n_biolog_pred_empty": sum(1 for c in cs if c.get("biolog_pred_empty")),
                             "n_gated": sum(1 for c in cs if c["status"].startswith("gated")),
                             "n_same_model_as_truth": sum(1 for c in ok if c["same_model_as_truth"]),
                             "metrics": {m: describe([c.get(m) for c in ok]) for m in metrics}}
        okb = [c for c in ok if c["template"] != "archaea"]
        oka = [c for c in ok if c["template"] == "archaea"]
        summ["arms_bacteria"][arm] = {m: describe([c.get(m) for c in okb]) for m in PRIMARY_FAMILY}
        summ["arms_archaea"][arm] = {m: describe([c.get(m) for c in oka]) for m in PRIMARY_FAMILY}
        for nb in ("1", "2", ">=3"):
            sel = [c for c in ok if c.get("n") is not None and
                   ((nb == "1" and c["n"] == 1) or (nb == "2" and c["n"] == 2) or
                    (nb == ">=3" and c["n"] >= 3))]
            summ["by_n"].setdefault(arm, {})[nb] = {
                m: describe([c.get(m) for c in sel]) for m in
                PRIMARY + ("prfba_weighting_effect", "prfba_weighting_effect_ex", "pgfam_f1")}
        for m in PRIMARY + ("flux_glc_exchange", "atp_core_jaccard", "atp_gs_jaccard"):
            xs = [(c["pgfam_f1"], c.get(m)) for c in ok
                  if c.get(m) is not None and c.get("pgfam_f1") is not None]
            summ["f1_spearman"].setdefault(arm, {})[m] = {
                "n": len(xs), "rho": spearman([a for a, _ in xs], [b for _, b in xs])}
    # pooled across cells (organism x arm, truth excluded): DESIGN item 7. "all" pools every
    # arm; "excl_and_nulls" pools the arms plotted in F17C: the self-excluded 16S arms, MAG
    # c100 and the two nulls, leaving out the self-included arms (the truth's own model for
    # 196 of 200 organisms full-length, 60 of 200 V4; near the ceiling either way) and MAG c50
    # (the c100 model for 181 of 196 organisms)
    okall = [c for c in cells if c["status"] == "ok"]
    pools = {"all": okall,
             "excl_and_nulls": [c for c in okall if c["arm"] in
                                ("s16_fl_excl", "s16_v4_excl", "mag_c100_excl") + NULL_ARMS]}
    summ["f1_spearman_pooled_excl_and_nulls"] = {}
    for pname, pool in pools.items():
        key = "f1_spearman_pooled" if pname == "all" else "f1_spearman_pooled_excl_and_nulls"
        for m in PRIMARY_FAMILY + ("atp_core_jaccard", "atp_gs_jaccard"):
            sel = [c for c in pool if c.get(m) is not None and c.get("pgfam_f1") is not None]
            summ[key][m] = {"n": len(sel), "n_organisms": len({c["genome_id"] for c in sel}),
                            "rho": spearman([c["pgfam_f1"] for c in sel],
                                            [c[m] for c in sel])}
    # declared paired tests: every method arm against each null, and FL vs V4 vs MAG (c100),
    # BH over the family; the bacteria-only sensitivity repeats the family with its own BH
    fam = []
    for metric in PRIMARY_FAMILY:
        for arm in METHOD_ARMS:
            for nul in NULL_ARMS:
                fam.append((metric, arm, nul))
        fam += [(metric, "s16_fl_excl", "s16_v4_excl"), (metric, "mag_c100_excl", "s16_fl_excl"),
                (metric, "mag_c100_excl", "s16_v4_excl")]
    bact = [c for c in cells if c["template"] != "archaea"]
    for key, cs in (("paired", cells), ("paired_bacteria", bact)):
        res = [paired(cs, *f) for f in fam]
        qs = bh([r.get("wilcoxon_p", 1.0) for r in res])
        for f, r, q in zip(fam, res, qs):
            r["q_bh"] = q
            r["family_size"] = len(fam)
            summ[key][f"{f[0]}|{f[1]}-{f[2]}"] = r
    # the 27-test family the scorer declared before Amendment 2 (three method arms against
    # the nulls, plus the three arm-to-arm tests), with its own BH, so a reader can check that
    # widening the family changed no conclusion
    fam27 = [f for f in fam if f[1] in ("s16_fl_excl", "s16_v4_excl", "mag_c100_excl")]
    ps27 = [summ["paired"][f"{f[0]}|{f[1]}-{f[2]}"].get("wilcoxon_p", 1.0) for f in fam27]
    summ["paired_family27"] = {f"{f[0]}|{f[1]}-{f[2]}": {"q_bh": q, "family_size": len(fam27)}
                               for f, q in zip(fam27, bh(ps27))}
    summ["family_agreement"] = {
        "n_tests_compared": len(fam27),
        "n_same_call_at_0.05": sum(
            1 for k, v in summ["paired_family27"].items()
            if (v["q_bh"] < 0.05) == (summ["paired"][k]["q_bh"] < 0.05))}
    # sensitivity, the Amendment 2 safeguard: the declared family with the as-planned Biolog
    # metric (Jaccard over all 329 media) in place of the scored one, BH over the same 45 tests,
    # so a reader sees which calls rest on the six media Amendment 2 drops
    alt = [("biolog_jaccard_329",) + f[1:] if f[0] == "biolog_jaccard" else f for f in fam]
    res = [paired(cells, *f) if f[0] == "biolog_jaccard_329"
           else summ["paired"][f"{f[0]}|{f[1]}-{f[2]}"] for f in alt]
    summ["paired_329"] = {
        f"{f[0]}|{f[1]}-{f[2]}": {**{k: r.get(k) for k in ("n", "median_diff", "mean_diff",
                                                           "wilcoxon_p")},
                                  "q_bh": q, "family_size": len(alt)}
        for f, r, q in zip(alt, res, bh([r.get("wilcoxon_p", 1.0) for r in res]))}
    # exploratory (not in the BH family): prFBA weighting at n >= 2
    summ["prfba_weighting"] = {}
    for arm in ("s16_fl_excl", "s16_v4_excl", "s16_fl_incl", "s16_v4_incl"):
        sel = [c for c in cells if c["arm"] == arm and c["status"] == "ok"
               and c.get("prfba_weighting_effect") is not None]
        summ["prfba_weighting"][arm] = {
            "internal": describe([c["prfba_weighting_effect"] for c in sel]),
            "exchange": describe([c["prfba_weighting_effect_ex"] for c in sel]),
            "frac_internal_positive": (sum(1 for c in sel if c["prfba_weighting_effect"] > 0)
                                       / len(sel)) if sel else None,
            "frac_internal_zero": (sum(1 for c in sel if c["prfba_weighting_effect"] == 0)
                                   / len(sel)) if sel else None}
    json.dump(summ, open(os.path.join(args.run, "summary.json"), "w"), indent=1)
    print(json.dumps(summ["meta"], indent=1))
    for arm in ALL_ARMS:
        a = summ["arms"][arm]
        print(arm, a["n_ok"], {m: (round(a["metrics"][m]["median"], 3)
                                   if a["metrics"].get(m, {}).get("n")
                                    else None) for m in PRIMARY + ("flux_glc_exchange",
                                                                   "atp_core_jaccard",
                                                                   "rxn_jaccard_final",
                                                                   "pgfam_f1")})


if __name__ == "__main__":
    main()
