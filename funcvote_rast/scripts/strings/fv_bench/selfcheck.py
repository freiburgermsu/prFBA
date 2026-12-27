#!/usr/bin/env python
"""The votes of common.py against plain-dictionary versions written from the rule, reading the raw fv1
records, and the string and role votes against prFBA-fv's own consensus_vote.py (keep_filter, vote,
spell), on the neighbourhoods of the first N organisms of the model benchmark (no score is read).
usage: selfcheck.py [N=5]"""
import json
import os
import re
import sys
from collections import Counter, defaultdict

import common as C
import gem


def naive(recs, nb, reps):
    out = {}
    split = lambda s: [p.strip() for p in re.split(r"\s*;\s+|\s+[@/]\s+", s)]  # noqa: E731
    key = lambda p: re.sub(r"[\W_]+", "", p.lower())  # noqa: E731
    for arm in ("string", "role"):
        q, tot, spell = defaultdict(float), 0.0, defaultdict(Counter)
        for g, w in nb:
            raw = {s for s in recs[g]["fn"]} if arm == "string" else {p for s in recs[g]["fn"] for p in split(s) if key(p)}
            if not raw:
                continue
            tot += w
            for k in {(s if arm == "string" else key(s)) for s in raw}:
                q[k] += w
            for r in raw:
                spell[r if arm == "string" else key(r)][r] += 1
        out[arm] = {min(spell[k], key=lambda r: (-spell[k][r], r)): x / tot for k, x in q.items() if x / tot >= C.THR}
    kept = [(g, w) for g, w in nb if recs[g]["pgfams_all"]]
    tot, q = sum(w for _, w in kept), defaultdict(float)
    for g, w in kept:
        for p in recs[g]["pgfams_all"]:
            q[p] += w
    got = {}
    for p in (p for p, x in q.items() if x / tot >= C.THR):
        carriers = [g for g, _ in sorted(kept, key=lambda x: -x[1]) if p in recs[g]["pgfams_all"]][:C.TOPC]
        for g in carriers:
            fns = [s for s, e in recs[g]["fn"].items() if p in e["pgfams"]]
            if fns:
                for s in fns:
                    got[s] = max(got.get(s, 0), q[p] / tot)
                break
    for s in {s for r in reps for s, e in recs[r]["fn"].items() if not e["pgfams"]}:
        got[s] = max(got.get(s, 0), sum(s in recs[r]["fn"] for r in reps) / len(reps))
    out["pgfam"] = got
    return out


def shipped(CV, D, nb, key):
    sets = D.st.view(key)
    kept, _ = CV.keep_filter(nb, sets)
    q, voted = CV.vote(kept, sets)
    text = D.st.spell(voted, [g for g, _ in kept], key=key)
    return {text[v]: q[v] for v in voted}


E = C.ec_run()                                            # first: prFBA's modules, then prFBA-fv's vote file alone
CV = C._module("consensus_vote_fv", os.path.join(C.DOCS, "prFBA-fv", "consensus_vote.py"))
plan = json.load(open(gem.PLAN))["organisms"]
R = json.load(open(gem.RECORDS))
jobs = []
for gid in sorted(plan)[:int(sys.argv[1]) if len(sys.argv) > 1 else 5]:
    for rname, arm in gem.REG.values():
        rec, reps = R[f"{gid}__{rname}"], [str(r) for r in plan[gid]["arms"][arm]["reps"]]
        rec["asv_len"] = int(float(rec["asv_len"]))
        jobs.append((gid, rname, [(str(g), float(w)) for g, w in E.PE.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False, info={})], reps))
need = {g for *_, nb, reps in jobs for g in [n for n, _ in nb] + reps}
D = C.Data(need, 2)
recs = {g: D.st.record(g) for g in need}
for r in recs.values():
    r["pgfams_all"] = set(r["pgfams_all"])
bad, n_repo = 0, Counter()
for gid, rname, nb, reps in jobs:
    ref = naive(recs, nb, reps)
    for arm in C.ARMS:
        x = D.functions(arm, nb, reps)
        same = x.keys() == ref[arm].keys() and all(abs(x[k] - ref[arm][k]) < 1e-9 for k in x)
        if arm != "pgfam":
            y = shipped(CV, D, nb, arm)
            repo = x.keys() == y.keys() and all(abs(x[k] - y[k]) < 1e-9 for k in x)
            n_repo[repo] += 1
            same = same and repo
        bad += not same
        print(gid, rname, arm, len(nb), "neighbours", len(x), "functions", "equal" if same else f"DIFFERENT {len(x.keys() ^ ref[arm].keys())}")
print("all equal" if not bad else f"{bad} differ", f"(equal to prFBA-fv's consensus_vote.py: {n_repo[True]} of {sum(n_repo.values())} string and role votes)")
sys.exit(bool(bad))
