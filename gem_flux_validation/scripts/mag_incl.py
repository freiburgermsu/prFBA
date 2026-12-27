#!/usr/bin/env python
"""Post-hoc addition (2026-12-20, DESIGN.md "Post-hoc addition: the MAG arm's self-inclusion
counterpart"): the 100%-complete, 0%-contaminated synthetic MAG with its source genome LEFT in the
reference (mag_validation's "include" regime: skani hits as returned), so the overview deck's
glucose-flux figure has a source-kept bar for the MAG row as it has for the two 16S rows.

Nothing is synthesized, searched or built. Steps:
  1. picks: select_representatives on the stored panel skani hits of <gid>_c100_x0 (the main run's
     draft), exactly as plan.recompute_mag does but WITHOUT score_mag.exclude_hits; checked against
     mag_validation/out/mag_cells_all.csv's include row (anchor, n_selected).
  2. function set: the union of the picks' BV-BRC function sets; its fn_digest is compared with the
     truth's (the model is a function of the function set, so an equal digest IS the truth model).
  3. score: score.score_cell / score.model_gates unchanged, against the main run's truth record, for
     every organism whose truth is scoreable (status ok, gates pass), the model record taken from the
     main run (no new model: every digest is already built there). prFBA objective readouts are not
     computed (p_arm {}), as in Amendment 4.
  Check: the main run's s16_fl_incl cells whose model is the truth's must equal these cells on the
  three primary readouts for the same organisms.
Output: data/mag_incl/plan.json, cells.csv, summary.json (summary["arms"]["mag_c100_incl"] has the
shape of data/main/summary.json's arms).
"""
import collections
import csv
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan as PL  # noqa: E402  (sets sys.path for mag_validation and the d100 scripts)
import gf_core as G  # noqa: E402

ARM = "mag_c100_incl"
TAG = "c100_x0"
READOUTS = ("biolog_jaccard", "flux_glc_internal", "flux_glc_exchange")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def recompute_include(sample):
    import score_mag as SM
    import select_references as SR
    from mag_skani_hits import ANI_KNOBS
    MV = PL.MV
    pgf = SM.load_pgfams()
    want = {f"{g}_{TAG}": g for g in sample}
    batch_of = {}
    for b in sorted(os.listdir(f"{MV}/batches")):
        for line in open(f"{MV}/batches/{b}"):
            batch_of[line.strip()] = b
    meta, hits = {}, collections.defaultdict(list)
    for b in sorted({batch_of[g] for g in sample}):
        for r in json.load(open(f"{MV}/manifests/{b}.json"))["rows"]:
            if r["mag"] in want:
                meta[r["mag"]] = r
        with open(f"{MV}/hits/{b}.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(row["Query_file"])[:-4]
                if q in want:
                    hits[q].append(dict(ref=os.path.basename(row["Ref_file"])[:-4],
                                        ani=float(row["ANI"]),
                                        af_query=float(row["Align_fraction_query"]),
                                        af_ref=float(row["Align_fraction_ref"])))
    stored = {}
    for r in csv.DictReader(open(f"{MV}/out/mag_cells_all.csv")):
        if r["completeness"] == "1.0" and r["contamination"] == "0" and r["regime"] == "include":
            stored[r["genome_id"]] = r
    res, chk = {}, {"n": 0, "match_stored": 0, "mismatch": [], "picks_are_source_only": 0}
    for g in sample:
        q = f"{g}_{TAG}"
        m = meta[q]
        rec, _b = SM.build_record(q, hits.get(q, []), m["src_bp"] + m["contam_bp"])
        sel = SR.select_representatives(rec, knobs=ANI_KNOBS,
                                        gene_provider=lambda x: set(pgf.get(x) or ()))
        picks = [str(x["genome_id"]) for x in (sel.get("selected") or [])]
        st = stored.get(g) or {}
        ok = (picks[0] if picks else "") == (st.get("anchor") or "") and \
            len(picks) == int(st.get("n_selected") or 0)
        chk["n"] += 1
        chk["match_stored"] += ok
        chk["picks_are_source_only"] += picks == [g]
        if not ok:
            chk["mismatch"].append({"genome_id": g, "picks": picks, "stored_anchor": st.get("anchor"),
                                    "stored_n": st.get("n_selected")})
        best = max(hits.get(q, []), key=lambda h: h["ani"], default=None)
        res[g] = {"reps": picks, "n": len(picks), "tier": sel.get("tier"), "regime": "include",
                  "tag": TAG, "completeness_actual": m.get("completeness_actual"),
                  "n_hits": len(hits.get(q, [])), "best_hit": best,
                  "outcome": "ok" if picks else "abstained", "weights": "kn"}
    return res, chk


def main():
    import pfunc_estimator as P
    import score as S
    base = os.path.dirname(HERE)
    main_dir = os.path.join(base, "data", "main")
    out = os.path.join(base, "data", "mag_incl")
    os.makedirs(out, exist_ok=True)
    main_plan = json.load(open(os.path.join(main_dir, "plan.json")))
    org = main_plan["organisms"]
    sample = sorted(org)
    picks, chk = recompute_include(sample)
    log("picks", {k: v for k, v in chk.items() if k != "mismatch"})
    assert chk["match_stored"] == len(sample), chk["mismatch"][:5]

    need = {x for v in picks.values() for x in v["reps"]} | set(sample)
    store = P.PGFamStore()
    store.ensure(need)
    fset = {g: G.function_set(G.source_genome(g)) for g in sorted(need)}
    n_same = 0
    for g in sample:
        a = picks[g]
        tdig = org[g]["arms"]["truth"]["fn_digest"]
        assert G.fn_digest(fset[g]) == tdig, g      # the truth digest reproduces from the cache
        if a["reps"]:
            T = store.get(g) or frozenset()
            U = frozenset().union(*(store.get(x) or frozenset() for x in a["reps"]))
            i = len(T & U)
            a["pgfam"] = {"truth": len(T), "pred": len(U), "inter": i,
                          "f1": (2 * i / (len(T) + len(U))) if (T or U) else None,
                          "recall": (i / len(T)) if T else None,
                          "precision": (i / len(U)) if U else None}
            fns = set().union(*(fset[x] for x in a["reps"]))
            a["fn_digest"] = G.fn_digest(fns)
            a["n_functions"] = len(fns)
            a["same_model_as_truth"] = a["fn_digest"] == tdig
            n_same += a["same_model_as_truth"]
    plan = {"meta": {"addition": "post-hoc 2026-12-20, DESIGN.md", "arm": ARM, "tag": TAG,
                     "regime": "include (skani hits as returned; no exclusion)",
                     "checks": {**{k: v for k, v in chk.items() if k != "mismatch"},
                                "same_model_as_truth": n_same},
                     "pins": G.PINS, "prfba_head": G.git_head(PL.REPO),
                     "main_plan_meta": {k: main_plan["meta"][k] for k in ("salt", "n", "pool",
                                                                          "prfba_head")}},
            "organisms": {g: {"template": org[g]["template"], "stratum": org[g]["stratum"],
                              "truth": org[g]["arms"]["truth"], ARM: picks[g]} for g in sample}}
    json.dump(plan, open(os.path.join(out, "plan.json"), "w"), indent=1)
    log(f"plan: {n_same}/{len(sample)} self-included MAG function sets equal the truth's")

    cells, org_status = [], {}
    for g in sample:
        mrow = json.load(open(os.path.join(main_dir, "rows", f"{g}.json")))
        if mrow.get("status") != "ok":
            org_status[g] = "error"
            continue
        tdig = org[g]["arms"]["truth"]["fn_digest"]
        truth = mrow["models"][tdig]
        okt, why = S.model_gates(truth)
        if not okt:
            org_status[g] = f"truth_gated:{why}"
            continue
        org_status[g] = "ok"
        a = picks[g]
        cell = {"genome_id": g, "arm": ARM, "template": org[g]["template"],
                "stratum": org[g]["stratum"], "n": a["n"], "tier": a["tier"], **S.pgfam_fields(a),
                "weights": "kn", "same_model_as_truth": a.get("fn_digest") == tdig}
        if not a["reps"]:
            cells.append({**cell, "status": "abstained", "abstain_reason": "no_reference"})
            continue
        pred = mrow["models"].get(a["fn_digest"])
        if pred is None:
            cells.append({**cell, "status": "not_built"})
            continue
        okp, whyp = S.model_gates(pred)
        if not okp:
            cells.append({**cell, "status": f"gated:{whyp}"})
            continue
        sc = S.score_cell(truth, pred, mrow["arms"]["truth"], {})
        cells.append({**cell, "status": "ok",
                      **{k: v for k, v in sc.items() if not isinstance(v, (dict, list))}})
    keys = []
    for c in cells:
        for k in c:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(out, "cells.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(cells)

    # check: the main run's s16_fl_incl cells that are the truth's own model, same organisms
    mc = {(r["genome_id"], r["arm"]): r for r in csv.DictReader(open(os.path.join(main_dir, "cells.csv")))}
    xc = {"n": 0, "equal": 0, "diff": []}
    for c in cells:
        m = mc.get((c["genome_id"], "s16_fl_incl"))
        if c["status"] != "ok" or not m or m["status"] != "ok" or m["same_model_as_truth"] != "True":
            continue
        for k in READOUTS:
            xc["n"] += 1
            x = None if m[k] in ("", None) else float(m[k])
            y = c.get(k)
            if (x is None and y is None) or (x is not None and y is not None and abs(x - y) < 1e-12):
                xc["equal"] += 1
            else:
                xc["diff"].append([c["genome_id"], k, x, y])
    log("check vs main s16_fl_incl (same model as truth)", {k: v for k, v in xc.items() if k != "diff"},
        xc["diff"][:5])
    assert xc["equal"] == xc["n"]

    metrics = [k for k in keys if k not in ("genome_id", "arm", "template", "stratum", "n", "tier",
                                             "weights", "status", "same_model_as_truth",
                                             "biolog_informative", "atp_core_gated", "atp_gs_gated",
                                             "abstain_reason", "biolog_pred_empty",
                                             "pgfam_pred_empty")]
    ok = [c for c in cells if c["status"] == "ok"]
    summ = {"meta": {"org_status": {s: sum(1 for v in org_status.values() if v == s)
                                    for s in sorted(set(org_status.values()))},
                     "checks": plan["meta"]["checks"],
                     "check_vs_main_s16_fl_incl_same_model": {k: v for k, v in xc.items() if k != "diff"},
                     "boot": S.BOOT, "seed": S.SEED},
            "arms": {ARM: {"n_cells": len(cells), "n_ok": len(ok),
                           "n_abstained": sum(1 for c in cells if c["status"] == "abstained"),
                           "n_gated": sum(1 for c in cells if c["status"].startswith("gated")),
                           "n_same_model_as_truth": sum(1 for c in ok if c["same_model_as_truth"]),
                           "metrics": {m: S.describe([c.get(m) for c in ok]) for m in metrics}}}}
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
    A = summ["arms"][ARM]
    log(f"{ARM}: {A['n_ok']} scored cells, {A['n_same_model_as_truth']} the truth's own model;",
        {k: (A["metrics"][k].get("n"), A["metrics"][k].get("median"), A["metrics"][k].get("mean"))
         for k in READOUTS})


if __name__ == "__main__":
    main()
