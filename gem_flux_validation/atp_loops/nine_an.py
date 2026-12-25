#!/usr/bin/env python
"""Summary of data/nine_census.jsonl -> data/nine_census.json, and the targeted rebuild list data/units_nine_target.txt"""
import json, collections, random, statistics as st, sys
R = [json.loads(l) for l in open("data/nine_census.jsonl")]; E = [r for r in R if "error" in r]; R = [r for r in R if "error" not in r]
NINE = ["rxn05554", "rxn05562", "rxn08879", "rxn08167", "rxn13760", "rxn13761", "rxn08168", "rxn05227", "rxn00146"]
o = {"models": len(R), "errors": [(e["unit"], e["error"]) for e in E], "leaky": sum(r["atp"] > 1e-6 for r in R),
     "control_models": sum("base_max_abs_diff" in r for r in R), "control_max_abs_diff": max([r["base_max_abs_diff"] for r in R if "base_max_abs_diff" in r] or [None])}
o["per_reaction"] = {}
for i in NINE:
    h = [r for r in R if i in r["has"]]; g = lambda med, s: sum(1 for r in R if s * r["pfba"].get(med, {}).get(i, 0) > 0)
    o["per_reaction"][i] = {"models_with_it": len(h), "gene_backed": sum(r["has"][i][2] == "gene" for r in h), "gapfilled": sum(r["has"][i][3] == "gapfilled" for r in h), "reverse_open": sum(r["has"][i][0] < 0 for r in h), "reverse_open_gapfilled": sum(r["has"][i][0] < 0 and r["has"][i][3] == "gapfilled" for r in h),
        "pfba_glucose_fwd_rev": [g("glucose", 1), g("glucose", -1)], "pfba_complete_fwd_rev": [g("complete", 1), g("complete", -1)],
        "alone_loses_growth": sum(bool(r.get("single", {}).get(i, {}).get("lost")) for r in R), "alone_lowers_growth": sum(bool(r.get("single", {}).get(i, {}).get("lower")) for r in R)}
for s in ("nine", "pr22"):
    h = [r for r in R if r[s]["closed"]]; low = [r for r in h if r[s]["lower"]]; lost = [r for r in h if r[s]["lost"]]
    o[s] = {"models_with_an_open_reverse": len(h), "lose_growth_on_any_medium": len(lost), "lose_glucose": sum("glucose" in r[s]["lost"] for r in h), "lose_complete": sum("complete" in r[s]["lost"] for r in h),
            "media_lost": collections.Counter(m for r in h for m in r[s]["lost"]).most_common(8), "slower_on_any_medium": len(low), "slower_1pct_glucose": sum(r[s]["lower"].get("glucose", 0) < -.01 for r in h), "slower_1pct_complete": sum(r[s]["lower"].get("complete", 0) < -.01 for r in h),
            "worst_glucose": min([r[s]["lower"].get("glucose", 0) for r in h] or [0]), "no_change": sum(not r[s]["lost"] and not r[s]["lower"] for r in h), "gained_or_higher": sum(bool(r[s]["gained"]) or r[s]["higher"] > 0 for r in h)}
json.dump(o, open("data/nine_census.json", "w"), indent=1); print(json.dumps(o, indent=1))
