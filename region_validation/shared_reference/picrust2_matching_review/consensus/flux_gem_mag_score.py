#!/usr/bin/env python
"""Score the pre-declared consensus-vote vs union test on the GEM harness's MAG arms
(gem_flux_validation/VOTE_MAG_ARMS_PREDECLARE.md; runner flux_gem_mag.py).

The harness's own definitions are imported, not re-implemented: score.model_gates,
score.score_cell, score.paired (paired Wilcoxon), score.bh, score.describe / score.boot_ci
(2,000 organism-bootstrap draws, seed 1729); flux_gem_score.wilcox for one-sample differences.
Truth and the union arms are the stored harness rows (gem_flux_validation/data/main, read-only);
the vote arms are flux_gem_mag's rows. Writes work/flux_gem_mag/cells.csv and summary.json.

Primary (BH over these four): Biolog Jaccard and internal glucose-flux Ruzicka (score.PRIMARY),
vote - union, in mag_c100_excl and mag_c50_excl. These are the models' pFBA readouts; pricing
(p = 1 in both arms) enters only the prFBA readouts, reported outside the BH family.
Secondary: mean PGFam F1 against the truth genome per arm (vote = the voted family set, union =
the union of the reps' PGFam sets), vote - union with an organism-bootstrap 95% CI.
Decision rule (pre-declared): H = any primary q < 0.05 with a negative mean difference;
G = the secondary F1 difference's whole 95% CI below 0 in either arm; an arm where fewer than 20
organisms have a vote family set that differs from the union's is low-powered and counts as no
evidence either way. e1/e2 are reported and never enter H or G.

Population (pre-declaration: "organisms are those scoreable per metric in RESULTS.md"):
  primary   score.paired over cells: truth and both arms' models pass score.model_gates and the
            metric is defined (RESULTS.md's paired tests).
  G and the low-power count   'results_md_scoreable': the truth model passes the gates, the stored
            union cell is ok (its model passes the gates) with its PGFam F1 defined
            (score.pgfam_fields: undefined when no union rep carries a PGFam, as RESULTS.md leaves
            those cells out), and the vote cell is not gated (required for every organism once
            the run is complete; in a smoke run only the organisms with a row are checked).
  Labelled sensitivities: all_answered (the union F1 is 0 where no rep carries a PGFam),
  truth_scoreable, union_cell_scoreable (no vote-cell condition) and arm_gate_pass_overall
  (RESULTS.md's per-arm gate passes over every row, 174 / 169, whatever the truth's gate).
Completeness: a decision is issued only when every plan organism has a row with status ok and
every ok row carries the vote arm of each answered MAG arm; otherwise not_evaluable with counts.
"""
from __future__ import annotations

import csv
import json
import os
import pickle
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GFS = os.path.expanduser("~/Documents/prFBA/gem_flux_validation/scripts")
if GFS not in sys.path:
    sys.path.insert(0, GFS)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import score as SC  # noqa: E402
import flux_gem_score as FGS  # noqa: E402  (wilcox: one-sample differences with SC.boot_ci)

OUT = os.path.join(HERE, "work", "flux_gem_mag")
STORED = os.path.expanduser("~/Documents/prFBA/gem_flux_validation/data/main")
ARMS = ("mag_c100_excl", "mag_c50_excl")
VARIANTS = ("vote", "e1", "e2")
LOW_POWER_MIN = 20
ALPHA = 0.05
SECONDARY = ["prfba_twotier_vs_truth", "flux_glc_exchange", "biolog_mcc", "atp_core_jaccard",
             "atp_gs_jaccard", "fva_required_jaccard", "rxn_jaccard_gene", "rxn_jaccard_final",
             "gapfill_new", "growth_glc_log2", "gapfill_truth_share"]


def union_p1(st_arm, n):
    """The stored union arm's prFBA at p = 1: two-tier when stored (n >= 2), else 'shipped'
    (k/n = 1 at n = 1)."""
    pr = (st_arm or {}).get("prfba") or {}
    return pr.get("two_tier") or (pr.get("shipped") if n == 1 else None) or {}


def f1_block(vals):
    """vals: [(f1_vote, f1_union)] -> per-arm means and the paired difference with its CI."""
    vals = [(v, u) for v, u in vals if v is not None and u is not None]
    d = [v - u for v, u in vals]
    out = {"vote": SC.describe([v for v, _ in vals]), "union": SC.describe([u for _, u in vals]),
           "vote_minus_union": FGS.wilcox(d)}
    ci = out["vote_minus_union"].get("mean_diff_ci")
    out["ci_wholly_below_0"] = bool(ci and ci[1] < 0)
    return out


def run_completeness(status, missing_vote):
    """-> (complete, counts). status: gid -> 'not_run' | 'error' | 'truth_gated:<why>' | 'ok'
    (truth-gated rows are ok rows); missing_vote: (gid, arm) pairs whose ok row lacks the vote
    arm of an answered MAG arm. Complete = no row missing, none in error, no vote arm missing."""
    counts = {"not_run": sum(1 for v in status.values() if v == "not_run"),
              "error": sum(1 for v in status.values() if v == "error"),
              "missing_vote_arm": len(missing_vote)}
    return (not any(counts.values())), counts


def f1_pops(hoods, arm, info, truth_ok):
    """PGFam F1 populations of one arm -> {label: [hood, ...]} in genome-id order (the bootstrap's
    order). info: (gid, arm) -> {union_model_ok, union_f1_defined, vote_model_ok (None: no row)}."""
    hs = sorted((h for h in hoods.values() if h["arm"] == arm and h["answered"] and h["truth_n"]),
                key=lambda h: h["gid"])
    inf = lambda h: info.get((h["gid"], arm)) or {}  # noqa: E731
    ucell = [h for h in hs if truth_ok.get(h["gid"]) and inf(h).get("union_model_ok")
             and inf(h).get("union_f1_defined")]
    return {"results_md_scoreable": [h for h in ucell if inf(h).get("vote_model_ok") is not False],
            "all_answered": hs,
            "truth_scoreable": [h for h in hs if truth_ok.get(h["gid"])],
            "union_cell_scoreable": ucell,
            "arm_gate_pass_overall": [h for h in hs if inf(h).get("union_model_ok") and inf(h).get("union_f1_defined")
                                      and inf(h).get("vote_model_ok") is not False]}


F1_POP_NOTE = {
    "results_md_scoreable": "DECISION population: truth passes the gates, stored union cell ok with PGFam F1 "
                            "defined (score.pgfam_fields), vote cell not gated (checked where a row exists)",
    "all_answered": "sensitivity: every answered organism with a truth PGFam set; union F1 = 0 where no rep "
                    "carries a PGFam (the harness leaves those undefined)",
    "truth_scoreable": "sensitivity: all_answered with the truth model passing the gates",
    "union_cell_scoreable": "sensitivity: results_md_scoreable without the vote-cell condition",
    "arm_gate_pass_overall": "sensitivity: union (and vote, where run) model passes the gates over every row, "
                             "whatever the truth's gate (RESULTS.md gate-pass table, 174 / 169), F1 defined"}


def main(smoke=False):
    plan = json.load(open(os.path.join(STORED, "plan.json")))["organisms"]
    hoods = pickle.load(open(os.path.join(OUT, "hoods.pkl"), "rb"))["hoods"]
    describe = (json.load(open(os.path.join(OUT, "describe.json")))
                if os.path.exists(os.path.join(OUT, "describe.json")) else None)
    cells, status, truth_ok = [], {}, {}
    union_ctl, same_ctl, reuse = [], [], {}
    info, missing_vote = {}, []      # (gid, arm) -> gate facts; ok rows lacking a vote arm
    for gid, o in sorted(plan.items()):
        st = json.load(open(os.path.join(STORED, "rows", f"{gid}.json")))
        tdig = o["arms"]["truth"]["fn_digest"]
        truth = st["models"][tdig]
        ok, why = SC.model_gates(truth)
        truth_ok[gid] = ok
        for arm in ARMS:
            a = o["arms"][arm]
            if a["reps"]:
                info[(gid, arm)] = {"union_model_ok": SC.model_gates(st["models"][a["fn_digest"]])[0],
                                    "union_f1_defined": SC.pgfam_fields(a)["pgfam_f1"] is not None,
                                    "vote_model_ok": None}
        mp = os.path.join(OUT, "rows", f"{gid}.json")
        if not os.path.exists(mp):
            status[gid] = "not_run"
            continue
        my = json.load(open(mp))
        if my["status"] != "ok":
            status[gid] = "error"
            continue
        for arm in ARMS:
            a = o["arms"][arm]
            if not a["reps"]:
                continue
            ar = my["arms"].get(f"vote_{arm}")
            if ar is None:
                missing_vote.append((gid, arm))
                continue
            vm = st["models"][a["fn_digest"]] if ar.get("model_source") == "stored" else my["models"][ar["digest"]]
            info[(gid, arm)]["vote_model_ok"] = SC.model_gates(vm)[0]
        for arm in ARMS:
            u = (my.get("union") or {}).get(arm) or {}
            if u.get("p1_vs_stored_ruzicka") is not None:
                union_ctl.append(u["p1_vs_stored_ruzicka"])
        if not ok:
            status[gid] = f"truth_gated:{why}"
            continue
        status[gid] = "ok"
        t_arm = st["arms"]["truth"]
        base = {"genome_id": gid, "template": o["template"]}

        def add(arm, pred, p_arm, extra=None):
            okp, whyp = SC.model_gates(pred)
            c = {**base, "arm": arm, **(extra or {})}
            if not okp:
                cells.append({**c, "status": f"gated:{whyp}"})
                return
            c.update({"status": "ok", **SC.score_cell(truth, pred, t_arm, p_arm)})
            tgc = {r.rsplit("_", 1)[0] for r in truth["draft"]["gene_rxns"]}
            c["gapfill_truth_share"] = FGS.truth_share(pred, tgc)
            cells.append(c)

        for arm in ARMS:
            a = o["arms"][arm]
            h = hoods[f"{gid}__{arm}"]
            if not a["reps"]:
                for lab in (arm,) + tuple(f"{v}_{arm}" for v in VARIANTS):
                    cells.append({**base, "arm": lab, "status": "abstained", "abstain_reason": "no_reference"})
                continue
            udig = a["fn_digest"]
            p1 = union_p1(st["arms"].get(arm), a["n"])
            if not p1:
                p1 = ((my.get("union") or {}).get(arm) or {}).get("prfba", {}).get("two_tier") or {}
            add(arm, st["models"][udig], {"prfba": {"shipped": p1, "two_tier": p1}}, {"n": a["n"]})
            for var in VARIANTS:
                ar = my["arms"].get(f"{var}_{arm}")
                if ar is None:
                    continue
                reuse[ar.get("reuse") or "built"] = reuse.get(ar.get("reuse") or "built", 0) + 1
                hv = h["variants"][var]
                extra = {"n": a["n"], "same_as_union": ar["same_as_union"], "family_set_differs": hv["differs"]}
                if ar.get("model_source") == "stored":
                    add(f"{var}_{arm}", st["models"][udig], {"prfba": {"shipped": p1, "two_tier": p1}}, extra)
                    continue
                pred = my["models"][ar["digest"]]
                pv = (ar.get("prfba") or {}).get("two_tier") or {}
                add(f"{var}_{arm}", pred, {"prfba": {"shipped": pv, "two_tier": pv}}, extra)
                if var == "vote" and ar["same_as_union"] and ar.get("reuse") is None:
                    ref = st["models"][udig]
                    rg, sg = (pred.get("pfba") or {}).get("glucose"), (ref.get("pfba") or {}).get("glucose")
                    same_ctl.append({"genome_id": gid, "arm": arm,
                                     "gapfill_equal": pred["gapfill"]["new_rxn"] == ref["gapfill"]["new_rxn"],
                                     "final_equal": pred["final"]["rxns"] == ref["final"]["rxns"],
                                     "biolog_equal": pred["biolog"] == ref["biolog"],
                                     "pfba_glc_internal_ruzicka": (SC.ruzicka(sg["internal"], rg["internal"])
                                                                   if (rg and sg) else None)})
    # ---------------------------------------------------------------- cells
    keys = []
    for c in cells:
        for k in c:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(OUT, "cells.csv.tmp"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for c in cells:
            w.writerow(c)
    os.replace(os.path.join(OUT, "cells.csv.tmp"), os.path.join(OUT, "cells.csv"))
    n_rows = sum(1 for s in status.values() if s != "not_run")
    complete, ccounts = run_completeness(status, missing_vote)
    smoke_flag = bool(smoke)
    smoke = bool(smoke or not complete)
    summ = {"smoke": smoke, "smoke_flag": smoke_flag, "complete": complete, "incomplete_counts": ccounts,
            "missing_vote_arm": missing_vote[:50], "n_plan": len(plan), "n_rows": n_rows,
            "org_status": {s: sum(1 for v in status.values() if v == s) for s in sorted(set(status.values()))},
            "arms": {}, "primary": {}, "secondary_pgfam_f1": {}, "secondary_other": {}, "exploratory": {},
            "low_power": {}, "controls": {}}
    for arm in sorted({c["arm"] for c in cells}):
        cs = [c for c in cells if c["arm"] == arm]
        okc = [c for c in cs if c["status"] == "ok"]
        summ["arms"][arm] = {"n": len(cs), "n_ok": len(okc),
                             "status": {s: sum(1 for c in cs if c["status"] == s) for s in sorted({c["status"] for c in cs})},
                             "metrics": {m: SC.describe([c.get(m) for c in okc]) for m in SC.PRIMARY}}
    # ---------------------------------------------------------------- primary: 4 contrasts, BH over 4
    fam = [(m, f"vote_{arm}", arm) for arm in ARMS for m in SC.PRIMARY]
    res = [SC.paired(cells, *f) for f in fam]
    evaluable = all(r.get("wilcoxon_p") is not None for r in res)
    qs = SC.bh([r["wilcoxon_p"] for r in res]) if evaluable else [None] * len(res)
    for f, r, q in zip(fam, res, qs):
        r["q_bh"] = q
        r["family_size"] = len(fam)
        summ["primary"][f"{f[0]}|{f[1]}-{f[2]}"] = r
    # ---------------------------------------------------------------- low power (decision population)
    pops = {arm: f1_pops(hoods, arm, info, truth_ok) for arm in ARMS}
    for arm in ARMS:
        nd = {lab: sum(1 for h in hs if h["variants"]["vote"]["differs"]) for lab, hs in pops[arm].items()}
        paired_diff = {m: sum(1 for c in cells if c["arm"] == f"vote_{arm}" and c["status"] == "ok"
                              and c.get(m) is not None and c.get("family_set_differs")
                              and any(c2["genome_id"] == c["genome_id"] and c2["arm"] == arm and c2["status"] == "ok"
                                      and c2.get(m) is not None for c2 in cells))
                       for m in SC.PRIMARY}
        summ["low_power"][arm] = {"population": "results_md_scoreable",
                                  "n_population": len(pops[arm]["results_md_scoreable"]),
                                  "n_family_set_differs": nd["results_md_scoreable"],
                                  "low_powered": nd["results_md_scoreable"] < LOW_POWER_MIN,
                                  "n_family_set_differs_by_population": nd,
                                  "n_population_by_population": {lab: len(hs) for lab, hs in pops[arm].items()},
                                  "n_differs_among_paired_scoreable": paired_diff}
    # ---------------------------------------------------------------- secondary: PGFam F1
    for arm in ARMS:
        blk = {}
        for var in VARIANTS:
            blk[var] = {lab: {**f1_block([(h["variants"][var]["f1_vote"], h["variants"][var]["f1_union"])
                                          for h in hs]), "population_note": F1_POP_NOTE[lab]}
                        for lab, hs in pops[arm].items()}
        summ["secondary_pgfam_f1"][arm] = blk
    # organisms whose union F1 is undefined (no union rep carries a PGFam): out of the decision
    # population, reported here (1122129.6: its only rep carries no pgfam_id)
    summ["secondary_pgfam_f1_union_undefined"] = [
        {"genome_id": h["gid"], "arm": h["arm"], "reps": h["reps"], "union_f1_undefined_in_harness": True,
         "f1_vote": h["variants"]["vote"]["f1_vote"], "f1_union_as_zero": h["variants"]["vote"]["f1_union"],
         "truth_ok": truth_ok.get(h["gid"]),
         "union_model_ok": (info.get((h["gid"], h["arm"])) or {}).get("union_model_ok")}
        for h in sorted(hoods.values(), key=lambda h: (h["gid"], h["arm"]))
        if h["answered"] and not h["union_families"]]
    # ---------------------------------------------------------------- other secondaries and exploratory (uncorrected)
    for arm in ARMS:
        summ["secondary_other"][arm] = {m: SC.paired(cells, m, f"vote_{arm}", arm) for m in SECONDARY}
        summ["exploratory"][arm] = {var: {m: SC.paired(cells, m, f"{var}_{arm}", arm)
                                          for m in SC.PRIMARY + ("prfba_twotier_vs_truth",)}
                                    for var in ("e1", "e2")}
    # ---------------------------------------------------------------- decision rule
    H_arms = {}
    for arm in ARMS:
        rs = [summ["primary"][f"{m}|vote_{arm}-{arm}"] for m in SC.PRIMARY]
        H_arms[arm] = (None if not evaluable else
                       any(r["q_bh"] < ALPHA and r["mean_diff"] < 0 for r in rs))
    G_arms = {arm: summ["secondary_pgfam_f1"][arm]["vote"]["results_md_scoreable"]["ci_wholly_below_0"]
              for arm in ARMS}
    G_sens = {lab: {arm: summ["secondary_pgfam_f1"][arm]["vote"][lab]["ci_wholly_below_0"] for arm in ARMS}
              for lab in F1_POP_NOTE if lab != "results_md_scoreable"}
    lowp = {arm: summ["low_power"][arm]["low_powered"] for arm in ARMS}
    H = None if not evaluable else any(v for arm, v in H_arms.items() if not lowp[arm])
    G = any(v for arm, v in G_arms.items() if not lowp[arm])
    if smoke or not evaluable:
        why = []
        if smoke_flag:
            why.append("smoke run")
        if ccounts["not_run"]:
            why.append(f"{ccounts['not_run']} of {len(plan)} organisms not run")
        if ccounts["error"]:
            why.append(f"{ccounts['error']} rows with status error (stage run re-runs them)")
        if ccounts["missing_vote_arm"]:
            why.append(f"{ccounts['missing_vote_arm']} ok rows lacking a vote arm (stage run rebuilds them)")
        if not evaluable:
            why.append("primary contrasts not evaluable (fewer than 5 pairs)")
        decision = "not_evaluable: " + "; ".join(why) + " (a decision needs every row ok)"
    elif H or G:
        decision = "H or G holds: recommend the MAG pipeline keep the union (report to Andrew)"
    else:
        decision = "neither H nor G: the vote applies to the MAG pipeline (Andrew's default)"
    summ["decision"] = {"H": H, "H_by_arm": H_arms, "G": G, "G_by_arm": G_arms,
                        "G_by_arm_sensitivities": G_sens,
                        "G_population": F1_POP_NOTE["results_md_scoreable"],
                        "complete": complete, "incomplete_counts": ccounts,
                        "low_powered_arms": [arm for arm in ARMS if lowp[arm]],
                        "low_power_note": "a low-powered arm counts as no evidence either way: it cannot trigger H or G",
                        "decision": decision}
    # ---------------------------------------------------------------- controls
    summ["controls"]["union_p1_resolve_vs_stored_ruzicka"] = {"n": len(union_ctl),
                                                              "min": min(union_ctl) if union_ctl else None}
    summ["controls"]["vote_rebuilt_where_digest_equals_union"] = {
        "n": len(same_ctl), "gapfill_equal": sum(e["gapfill_equal"] for e in same_ctl),
        "final_equal": sum(e["final_equal"] for e in same_ctl), "biolog_equal": sum(e["biolog_equal"] for e in same_ctl),
        "pfba_glc_internal_ruzicka_min": min((e["pfba_glc_internal_ruzicka"] for e in same_ctl
                                              if e["pfba_glc_internal_ruzicka"] is not None), default=None),
        "not_equal": [e for e in same_ctl if not (e["gapfill_equal"] and e["final_equal"] and e["biolog_equal"])][:20]}
    summ["controls"]["model_reuse"] = reuse
    hsum = os.path.join(OUT, "hoods_summary.json")
    if os.path.exists(hsum):
        summ["controls"]["hoods"] = json.load(open(hsum))
    summ["describe"] = describe
    tmp = os.path.join(OUT, "summary.json.tmp")
    json.dump(summ, open(tmp, "w"), indent=1)
    os.replace(tmp, os.path.join(OUT, "summary.json"))
    print(json.dumps({k: summ[k] for k in ("smoke", "complete", "incomplete_counts", "org_status", "primary",
                                           "decision", "low_power")}, indent=1, default=str))
    for arm in ARMS:
        b = summ["secondary_pgfam_f1"][arm]["vote"]
        for pop in F1_POP_NOTE:
            d = b[pop]["vote_minus_union"]
            print(f"PGFam F1 {arm} [{pop}{' = DECISION' if pop == 'results_md_scoreable' else ''}]: "
                  f"vote {b[pop]['vote'].get('mean')} union {b[pop]['union'].get('mean')} "
                  f"diff {d.get('mean_diff')} CI {d.get('mean_diff_ci')} n {d.get('n')}")
    for e in summ["secondary_pgfam_f1_union_undefined"]:
        print(f"union F1 undefined (left out of the decision population): {e}")


if __name__ == "__main__":
    main(smoke="--smoke" in sys.argv)
