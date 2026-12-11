#!/usr/bin/env python
"""Score the low-completeness extension (Amendment 4, DESIGN.md).

Cells: every MAG arm of data/lowc/plan.json (mag_<regime>_<tag>) and the V4 arm, for each organism
whose main-run truth model is scoreable, scored with score.score_cell / score.model_gates unchanged
against the main run's truth record. A function set built in the main run takes the main run's model
record; one built by run_lowc.py takes its own. prFBA objective readouts are not computed (p_arm {}).
Check: the V4 and MAG 100% (fixed = main run's picks) cells must equal the main run's cells.csv on the
three primary readouts.

Comparison per regime x tag x readout: score.paired(MAG arm, s16_v4_excl) (n, median and mean
difference, bootstrap CI of the mean, Wilcoxon), BH within each regime's family (every tag below
100% x 3 readouts; v4matched also its own 100%), call as the main family (paper_text.call: q < 0.05
over >= 5 organisms, direction from the median, the mean breaking a zero median).
"Matches V4" per readout and for all three: the first tag (walk order WALK) at which the call is
not 'ahead' with >= MIN_PAIRS pairs, and the highest tag below which the call is never 'ahead'.
Writes data/lowc/cells.csv and data/lowc/summary.json.
"""
import argparse
import csv
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import score as S  # noqa: E402

READOUTS = ("biolog_jaccard", "flux_glc_internal", "flux_glc_exchange")
WALK = ["c100_x0", "c90_x0", "c70_x0", "c50_x0", "c30_x0", "c25_x0", "c20_x0", "c15_x0", "c10_x0",
        "c7_x0", "c5_x0", "c3_x0", "c2_x0", "c1_x0",
        "tc0.5_x0", "tc0.3_x0", "tc0.2_x0", "tc0.1_x0", "tc0.05_x0", "tc0.03_x0", "tc0.02_x0"]
BRIDGE = ["tc2_x0", "tc1_x0"]     # the sub-1% generator's 2% and 1%: reported, outside the walk
MIN_PAIRS = 20
ALPHA = 0.05
V4 = "s16_v4_excl"


def direction(r):
    for k in ("median_diff", "mean_diff"):
        v = r.get(k) or 0.0
        if v > 0:
            return 1
        if v < 0:
            return -1
    return 0


def call(r):
    if r.get("q_bh") is None or r.get("n", 0) < 5 or r["q_bh"] >= ALPHA:
        return "nd"
    d = direction(r)
    return "ahead" if d > 0 else "behind" if d < 0 else "nd"


def pct(tag):
    return float(tag.split("_")[0].lstrip("tc").lstrip("c"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=None)
    args = ap.parse_args()
    base = os.path.dirname(HERE)
    main_dir = os.path.join(base, "data", "main")
    run = args.run or os.path.join(base, "data", "lowc")
    plan = json.load(open(os.path.join(run, "plan.json")))
    regimes = plan["meta"]["regimes"]
    tags = [t for t in WALK if any(f"mag_{r}_{t}" in o["arms"] for r in regimes
                                   for o in plan["organisms"].values())]
    cells, missing, org_status = [], [], {}
    for gid, o in plan["organisms"].items():
        mrow = json.load(open(os.path.join(main_dir, "rows", f"{gid}.json")))
        if mrow.get("status") != "ok":
            org_status[gid] = "main_error"
            continue
        truth = mrow["models"][o["arms"]["truth"]["fn_digest"]]
        if not S.model_gates(truth)[0]:
            org_status[gid] = "truth_gated"
            continue
        p = os.path.join(run, "rows", f"{gid}.json")
        lrow = json.load(open(p)) if os.path.exists(p) else {"models": {}}
        if o["to_build"] and lrow.get("status") != "ok":
            org_status[gid] = "lowc_not_run" if not os.path.exists(p) else "lowc_error"
        else:
            org_status[gid] = "ok"
        t_arm = mrow["arms"]["truth"]
        for arm, a in o["arms"].items():
            if arm == "truth":
                continue
            base_cell = {"genome_id": gid, "arm": arm, "regime": a.get("regime", "v4"),
                         "tag": a.get("tag", ""), "template": o["template"], "n": a.get("n"),
                         "completeness_actual": a.get("completeness_actual"),
                         "src_bp": a.get("src_bp"), "fn_digest": a.get("fn_digest"), **S.pgfam_fields(a)}
            if not a["reps"]:
                cells.append({**base_cell, "status": "abstained"})
                continue
            dig = a["fn_digest"]
            pred = lrow["models"].get(dig) or mrow["models"].get(dig)
            if pred is None:
                missing.append((gid, arm, dig))
                cells.append({**base_cell, "status": "not_built"})
                continue
            okp, why = S.model_gates(pred)
            if not okp:
                cells.append({**base_cell, "status": f"gated:{why}"})
                continue
            p_arm = mrow["arms"].get(V4, {}) if arm == V4 else {}
            sc = S.score_cell(truth, pred, t_arm, p_arm)
            cells.append({**base_cell, "status": "ok", "same_model_as_own_c100":
                          dig == o["arms"].get(f"mag_{a.get('regime')}_c100_x0", {}).get("fn_digest"),
                          **{k: sc.get(k) for k in READOUTS},
                          **{k: v for k, v in sc.items() if k not in READOUTS and not isinstance(v, (dict, list))}})
    # check against the main run's cells
    main_cells = {(r["genome_id"], r["arm"]): r for r in csv.DictReader(open(os.path.join(main_dir, "cells.csv")))}
    chk = {"n": 0, "equal": 0, "diff": []}
    for c in cells:
        key = {V4: V4, "mag_fixed_c100_x0": "mag_c100_excl", "mag_gemrun_c50_x0": "mag_c50_excl"}.get(c["arm"])
        if key is None:
            continue
        m = main_cells.get((c["genome_id"], key))
        if m is None or m["status"] != c["status"]:
            chk["n"] += 1
            chk["diff"].append([c["genome_id"], c["arm"], "status", m and m["status"], c["status"]])
            continue
        if c["status"] != "ok":
            continue
        for k in READOUTS:
            chk["n"] += 1
            a = None if m[k] in ("", None) else float(m[k])
            b = c.get(k)
            if (a is None and b is None) or (a is not None and b is not None and abs(a - b) < 1e-12):
                chk["equal"] += 1
            else:
                chk["diff"].append([c["genome_id"], c["arm"], k, a, b])
    keys = []
    for c in cells:
        for k in c:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(run, "cells.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(cells)

    summ = {"meta": {"org_status": {s: sum(1 for v in org_status.values() if v == s)
                                    for s in sorted(set(org_status.values()))},
                     "not_built": missing, "check_vs_main_cells": chk, "min_pairs": MIN_PAIRS,
                     "walk": tags, "bridge": BRIDGE},
            "regimes": {}}
    n_scoreable = sum(1 for v in org_status.values() if v in ("ok", "lowc_not_run", "lowc_error"))
    for rg in regimes:
        fam_tags = [t for t in tags + BRIDGE if t != "c100_x0" or rg == "v4matched"]
        tests = {}
        for t in tags + BRIDGE:
            arm = f"mag_{rg}_{t}"
            for k in READOUTS:
                tests[(t, k)] = S.paired(cells, k, arm, V4)
        fam = [(t, k) for t in fam_tags for k in READOUTS]
        qs = S.bh([tests[x].get("wilcoxon_p", 1.0) for x in fam])
        for x, q in zip(fam, qs):
            tests[x]["q_bh"] = q
            tests[x]["family_size"] = len(fam)
        # sensitivity only (added after verification, DESIGN Amendment 4 'Post-verification'): BH over
        # the testable tests alone (n >= 5); the n < 5 placeholders (p = 1) only inflate m.  The call
        # stays on q_bh, the declared family.
        tst = [x for x in fam if tests[x].get("n", 0) >= 5]
        for x, q in zip(tst, S.bh([tests[x]["wilcoxon_p"] for x in tst])):
            tests[x]["q_bh_testable_only"] = q
            tests[x]["family_size_testable_only"] = len(tst)
        if rg != "v4matched":
            # the 100% row is the main run's MAG c100 vs V4 test (fixed and gemrun equal the main
            # picks at 100%): it carries the main family's q (BH over 45), checked equal in n and p
            msum = json.load(open(os.path.join(main_dir, "summary.json")))["paired"]
            for k in READOUTS:
                m = msum[f"{k}|mag_c100_excl-{V4}"]
                r = tests[("c100_x0", k)]
                assert r["n"] == m["n"] and abs(r["wilcoxon_p"] - m["wilcoxon_p"]) <= 1e-12 * max(1.0, m["wilcoxon_p"]), (k, r, m)
                r["q_bh"], r["family_size"], r["family"] = m["q_bh"], m["family_size"], "main"
        per_tag = {}
        for t in tags + BRIDGE:
            arm = f"mag_{rg}_{t}"
            ac = [c for c in cells if c["arm"] == arm]
            okc = [c for c in ac if c["status"] == "ok"]
            per_tag[t] = {
                "completeness_pct": pct(t),
                "answered": sum(1 for c in ac if c["status"] != "abstained"),
                "abstained": sum(1 for c in ac if c["status"] == "abstained"),
                "scored": len(okc), "gated": sum(1 for c in ac if c["status"].startswith("gated")),
                "not_built": sum(1 for c in ac if c["status"] == "not_built"),
                "same_model_as_own_c100": sum(1 for c in okc if c.get("same_model_as_own_c100")),
                # draft sizes: over all drafts of the tier, and over the drafts that answered and
                # were scored (the organisms behind the tier's paired tests; post-verification fix)
                "median_src_bp_all_drafts": (statistics.median([c["src_bp"] for c in ac if c.get("src_bp")])
                                             if any(c.get("src_bp") for c in ac) else None),
                "median_src_bp_scored": (statistics.median([c["src_bp"] for c in okc if c.get("src_bp")])
                                         if any(c.get("src_bp") for c in okc) else None),
                "readouts": {k: {**tests[(t, k)], "call": call(tests[(t, k)]),
                                 "mag_median": (statistics.median(v) if (v := [c[k] for c in okc if c.get(k) is not None]) else None)}
                             for k in READOUTS}}
            for k in READOUTS:
                r = per_tag[t]["readouts"][k]
                ci = r.get("mean_diff_ci")
                # declared in Amendment 4: parity = the mean difference's CI includes 0; crossover = V4 ahead
                r["parity"] = (ci[0] <= 0.0 <= ci[1]) if ci else None
                r["crossover"] = r["call"] == "behind"
                # added after the smoke-partial numbers (DESIGN, Amendment 4 'Scorer additions'):
                # the tier's organisms differ from tier to tier, so (a) the 100% MAG-vs-V4 difference
                # on THIS tier's paired organisms, and (b) the tier's MAG score against the same
                # organism's own 100% MAG score (the readout that isolates completeness)
                by = {}
                for c in cells:
                    if c["status"] == "ok" and c.get(k) is not None and c["arm"] in (arm, V4, f"mag_{rg}_c100_x0"):
                        by.setdefault(c["genome_id"], {})[c["arm"]] = c
                pair_g = [g for g, v in by.items() if arm in v and V4 in v]
                d100 = [by[g][f"mag_{rg}_c100_x0"][k] - by[g][V4][k] for g in pair_g if f"mag_{rg}_c100_x0" in by[g]]
                r["c100_diff_on_tier_pairs"] = ({"n": len(d100), "median_diff": statistics.median(d100),
                                                 "mean_diff": statistics.mean(d100)} if d100 else {"n": 0})
                r["same_model_as_v4"] = sum(1 for g in pair_g if by[g][arm]["fn_digest"] == by[g][V4]["fn_digest"])
                own = [(by[g][arm][k], by[g][f"mag_{rg}_c100_x0"][k]) for g in by
                       if arm in by[g] and f"mag_{rg}_c100_x0" in by[g]]
                dd = [a - b for a, b in own]
                vo = {"n": len(dd)}
                if dd:
                    vo.update(median_diff=statistics.median(dd), mean_diff=statistics.mean(dd),
                              mean_diff_ci=S.boot_ci(dd, statistics.mean),
                              frac_identical_model=sum(1 for g in by if arm in by[g] and f"mag_{rg}_c100_x0" in by[g]
                                                       and by[g][arm]["fn_digest"] == by[g][f"mag_{rg}_c100_x0"]["fn_digest"]) / len(dd),
                              frac_lower=sum(1 for x in dd if x < 0) / len(dd),
                              frac_higher=sum(1 for x in dd if x > 0) / len(dd))
                    # the median is 0 by construction while most organisms keep their 100% model;
                    # the organisms whose model changed carry the completeness effect (post-verification)
                    ch = [by[g][arm][k] - by[g][f"mag_{rg}_c100_x0"][k] for g in by
                          if arm in by[g] and f"mag_{rg}_c100_x0" in by[g]
                          and by[g][arm]["fn_digest"] != by[g][f"mag_{rg}_c100_x0"]["fn_digest"]]
                    vo["changed_models_only"] = ({"n": len(ch), "median_diff": statistics.median(ch),
                                                  "mean_diff": statistics.mean(ch)} if ch else {"n": 0})
                    if any(dd) and len(dd) >= 5:
                        from scipy.stats import wilcoxon
                        vo["wilcoxon_p"] = float(wilcoxon([a for a, _ in own], [b for _, b in own]).pvalue)
                r["vs_own_c100"] = vo
        # matches-V4 points
        def points(ks):
            first = None
            for t in tags:
                rs = [per_tag[t]["readouts"][k] for k in ks]
                if all(r.get("n", 0) >= MIN_PAIRS for r in rs) and all(r["call"] != "ahead" for r in rs) \
                        and first is None:
                    first = t
            # among tiers with >= MIN_PAIRS pairs on every readout of ks (a tier with fewer pairs is
            # 'nd' by lost power, not a match; added after the smoke-partial numbers)
            never = None
            for t in reversed(tags):
                if not all(per_tag[t]["readouts"][k].get("n", 0) >= MIN_PAIRS for k in ks):
                    continue
                if any(per_tag[t]["readouts"][k]["call"] == "ahead" for k in ks):
                    break
                never = t
            last_powered = max((t for t in tags if all(per_tag[t]["readouts"][k].get("n", 0) >= MIN_PAIRS for k in ks)),
                               key=tags.index, default=None)
            par = next((t for t in tags if all(per_tag[t]["readouts"][k].get("n", 0) >= MIN_PAIRS
                                                and per_tag[t]["readouts"][k]["parity"] for k in ks)), None)
            cross = next((t for t in tags if all(per_tag[t]["readouts"][k].get("n", 0) >= MIN_PAIRS
                                                  and per_tag[t]["readouts"][k]["crossover"] for k in ks)), None)
            # verdict wording (post-verification): 'not ahead' is a lost significance after BH, not a
            # match; parity (the mean difference's bootstrap CI includes 0) is reported beside it
            if first:
                nopar = [k for k in ks if not per_tag[first]["readouts"][k]["parity"]]
                verdict = (f"no longer significantly ahead from {first} (q >= {ALPHA} after BH); " +
                           ("the mean difference's CI includes 0 there on every readout (parity)" if not nopar else
                            "the mean difference's CI still excludes 0 there on " + ", ".join(nopar) +
                            " (lost significance, not parity)"))
            else:
                verdict = ("not reached: still significantly ahead at " + str(last_powered) +
                           ", the last tier with >= %d pairs" % MIN_PAIRS)
            return {"first_not_ahead": first, "never_ahead_from": never, "last_tag_with_min_pairs": last_powered,
                    "first_parity": par, "first_crossover": cross, "verdict": verdict}
        summ["regimes"][rg] = {"tags": per_tag, "matches_v4": {
            **{k: points([k]) for k in READOUTS}, "all_three": points(list(READOUTS))}}
    summ["meta"]["n_scoreable_organisms"] = n_scoreable
    json.dump(summ, open(os.path.join(run, "summary.json"), "w"), indent=1)
    print("org status", summ["meta"]["org_status"], "| not built", len(missing),
          "| check vs main cells", chk["equal"], "/", chk["n"], chk["diff"][:5])
    for rg in regimes:
        print(f"\n== {rg}  matches_v4:", json.dumps(summ["regimes"][rg]["matches_v4"]))
        for t in tags + BRIDGE:
            x = summ["regimes"][rg]["tags"][t]
            print(f"{t:9s} ans {x['answered']:3d} scored {x['scored']:3d} same {x['same_model_as_own_c100']:3d} | " +
                  " | ".join((f"{k.split('_', 1)[1][:6]} n{r.get('n', 0):3d} "
                              f"d{r['median_diff']:+.3f}/{r['mean_diff']:+.3f} q{r['q_bh']:.1e} {r['call']}")
                             if r.get("n", 0) >= 5 else
                             f"{k.split('_', 1)[1][:6]} n{r.get('n', 0):3d} untestable (n < 5)"
                             for k, r in x["readouts"].items()))


if __name__ == "__main__":
    main()
