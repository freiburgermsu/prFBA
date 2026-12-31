#!/usr/bin/env python
"""The test behind the ModelSEEDTemplates pull request on six directions: 360 truth models (six_units.txt: the 260 random ones of the
template trial, 200 of all and 60 more archaea, then 100 random ones of those that ran one of the six backwards) built with four
template sets of p10k_templates.py: base (main), basesix (main + the six), open (main + all open pull requests), opensix.
Writes data/tpl_review/six_directions_test.json and prints the tables of the pull request."""
import collections
import json
import os
import statistics as st
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score import model_gates, ruzicka  # noqa: E402

F = os.path.join(os.path.dirname(HERE), "data", "panel10k_fix")
SIX = ("rxn00606", "rxn09487", "rxn06798", "rxn02798", "rxn02444", "rxn00925")
SETS = ("base", "basesix", "open", "opensix")
# where the flux could go once the six are closed: other doubtful directions of the same chemistry
DETOURS = {"rxn00605": -1, "rxn12303": -1, "rxn04020": -1, "rxn01561": -1, "rxn00007": -1, "rxn00183": -1, "rxn00503": -1, "rxn00504": -1,
           "rxn00359": -1, "rxn00846": -1, "rxn02301": -1, "rxn02511": -1, "rxn02512": -1, "rxn01170": -1, "rxn00384": -1, "rxn01441": -1,
           "rxn01415": -1, "rxn01055": -1, "rxn01866": -1}
one = open(os.path.join(F, "tpl_trial_units.txt")).read().split()
two = open(os.path.join(F, "six_units_users.txt")).read().split()


def rec(t, u):
    r = json.load(open(os.path.join(F, f"six_split_tpl-{t}", f"{u}.json")))
    return r["record"] if r["status"] == "ok" else None


R = {t: {u: rec(t, u) for u in one + two} for t in SETS}
flux = lambda r, m: ((r["pfba"].get(m) or {}).get("internal") or {})                                          # noqa: E731
back = lambda r, m, ids=SIX: [k for k in ids if flux(r, m).get(k + "_c0", 0) < -1e-6]                       # noqa: E731
bio = lambda r: {(c, m) for c, v in r["biolog"].items() if isinstance(v, dict) for m, x in v.items() if x and x > 1e-3}    # noqa: E731
out = {}
for name, units in (("random", one), ("users", two)):
    for a, b in (("base", "basesix"), ("open", "opensix")):
        ok = [u for u in units if R[a][u] and R[b][u]]
        o = {"n": len(units), "built_with_both": len(ok), "failed": [u for u in units if u not in ok]}
        for m in ("glucose", "complete"):
            o[f"backwards_{m}"] = [sum(bool(back(R[t][u], m)) for u in ok) for t in (a, b)]
            g = [(R[a][u]["growth"][m], R[b][u]["growth"][m]) for u in ok]
            o[f"grow_{m}"] = [sum(x[i] > 1e-5 for x in g) for i in (0, 1)]
            ch = sorted(y / x - 1 for x, y in g if x > 1e-5)
            o[f"growth_change_{m}"] = {"median": st.median(ch), "min": ch[0], "max": ch[-1], "over_1pct": sum(abs(x) > .01 for x in ch),
                                       "over_5pct": sum(abs(x) > .05 for x in ch), "over_20pct": sum(abs(x) > .2 for x in ch)}
        o["per_reaction_glucose"] = {k: [sum(k in back(R[t][u], "glucose") for u in ok) for t in (a, b)] for k in SIX}
        o["atp_from_nothing"] = [sum(not R[t][u]["sanity_gate"]["pass"] for u in ok) for t in (a, b)]
        o["gates_failed"] = [sum(not model_gates(R[t][u])[0] for u in ok) for t in (a, b)]
        o["detours_glucose"] = {k: [sum(flux(R[t][u], "glucose").get(k + "_c0", 0) * d > 1e-6 for u in ok) for t in (a, b)] for k, d in DETOURS.items()}
        o["detours_glucose"] = {k: v for k, v in o["detours_glucose"].items() if any(v)}
        lost, won = collections.Counter(), collections.Counter()
        for u in ok:
            x, y = bio(R[a][u]), bio(R[b][u])
            lost.update(x - y), won.update(y - x)
        o["biolog"] = {"media_per_model": [st.mean(len(bio(R[t][u])) for u in ok) for t in (a, b)], "calls_lost": sum(lost.values()),
                       "calls_gained": sum(won.values()), "most_lost": [[*k, n] for k, n in lost.most_common(6)],
                       "most_gained": [[*k, n] for k, n in won.most_common(6)]}
        o["gapfilled_median"] = [st.median(len(R[t][u]["gapfill"]["new_rxn"]) for u in ok) for t in (a, b)]
        fl = [ruzicka(flux(R[a][u], "glucose"), flux(R[b][u], "glucose")) for u in ok if flux(R[a][u], "glucose") and flux(R[b][u], "glucose")]
        o["flux_agreement"] = {"mean": st.mean(fl), "median": st.median(fl)}
        same = [u for u in ok if not back(R[a][u], "glucose") and not back(R[a][u], "complete")]
        o["models_not_using_the_six"] = {"n": len(same), "growth_changed_over_1pct": sum(
            abs(R[b][u]["growth"]["glucose"] / R[a][u]["growth"]["glucose"] - 1) > .01 for u in same if R[a][u]["growth"]["glucose"] > 1e-5)}
        out[f"{name}:{a}->{b}"] = o
        print(f"\n== {name}, {a} -> {b}")
        for k, v in o.items():
            print("  ", k, v)
json.dump(out, open(os.path.join(F, "..", "tpl_review", "six_directions_test.json"), "w"), indent=1)
