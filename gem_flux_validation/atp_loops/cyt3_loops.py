#!/usr/bin/env python
"""Checks behind two statements in the pull request texts (small LPs; water and external protons free, nothing else exchanged).  -> data/cyt3_loops.json
  sulfur   the ATP loop of the one leaky model that ran rxn48583 backwards (loop_census.jsonl), on the edited v7.0 templates with #11's direction of rxn00006: ATP with all closed, with
           only rxn48583 open, and with only rxn48586 open (rxn00023 added)
  rxn14414 #14's corrected cytochrome c count of rxn14414 (1 -> 2) with rxn00145 reversible and forward-only (+ rxn08793, ATP synthase rxn08173)
  electron a third cycle that reduces cytochrome c from nothing through rxn48579 (3 instead of 6), with today's counts and with #14's"""
import json, os
import cyt3_cycles as Y
REL, P14 = (os.path.expanduser(f"~/Documents/ModelSEEDTemplates-{x}") for x in ("gapfill-relatives", "pr14fix"))
rx = lambda p: {r["id"]: r for r in json.load(open(p))["reactions"]}
loop = next(json.loads(l) for l in open("data/loop_census.jsonl") if '"rxn48583_c0"' in l)["loop"]; ids = [x[0][:-3] for x in loop]; o = []
for f in ("ArchaeaTemplateV6", "GramNegModelTemplateV7", "GramPosModelTemplateV7"):
    R = rx(f"{REL}/templates/v7.0/{f}.json"); R["rxn00006_c"].update(lower_bound=0, upper_bound=1000)     # '>' as in #11, with which the leaky models were built
    Q = rx(f"{P14}/templates/v7.0/{f}.json"); miss = [i for i in ids if i + "_c" not in R]; row = {"template": f, "loop": ids, "not_in_template": miss}
    L = [i for i in ids if i not in miss]
    def run(R, ids, opened=(), drain=Y.ATP, hc=False):
        S = {k: dict(v) for k, v in R.items() if k[:-2] in ids}
        for i in opened: S[i + "_c"]["lower_bound"] = -1000
        return Y.lp(S, ids, drain, hc=hc)[0]
    S = sorted(set(L + ["rxn00023", "rxn48586", "rxn48583", "rxn60859"]) & {k[:-2] for k in R}); row["sulfur_reactions"] = S
    row["sulfur"] = {"closed": run(R, S), "rxn48583_open": run(R, S, ["rxn48583"]), "rxn48586_open": run(R, S, ["rxn48586"])}
    M = ["rxn00145", "rxn08793", "rxn14414", "rxn08173"]; row["rxn14414"] = {n: {"rxn00145_open": run(T, M, ["rxn00145"]), "rxn00145_forward": run({**T, "rxn00145_c": {**T["rxn00145_c"], "lower_bound": 0}}, M)} for n, T in (("main_counts", R), ("pr14", Q))}
    E = ["rxn48579", "rxn13746", "rxn13734", "rxn03978"]; row["electron"] = {n: run(T, E, (), Y.EL, True) if all(i + "_c" in T for i in E) else "missing" for n, T in (("today", R), ("pr14", Q))}
    o.append(row); print(json.dumps(row))
json.dump(o, open("data/cyt3_loops.json", "w"), indent=1)
