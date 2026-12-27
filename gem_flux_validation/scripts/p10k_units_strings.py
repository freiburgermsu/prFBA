#!/usr/bin/env python
"""units_strings.json for the split rebuild with the function-string vote (PANEL10K_DESIGN.md, "Rebuild").

Truth units come from units_rebuild.json unchanged (they are built). Every arm of plan.json gets the function set that
the string vote wrote (data/panel10k_fix/vote_strings/arms.json and <d[:2]>/<digest>.txt.gz: whole strings plus their
parts, voted entry by entry). The builder adds parts to every set (P10K_SPLIT=1), so sets are compared after that
expansion, and by normalize_role, the key the builder matches template roles on: a genome can spell one function in two
ways, and the vote writes each function once. An arm whose keys equal an organism's own reuses that truth model, and
arms with equal keys share one.
Organisms without a usable truth model are left out. Checks that every set file matches its digest."""
import collections
import gzip
import json
import multiprocessing as mp
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("P10K_SPLIT", "1")
import p10k_rebuild as R  # noqa: E402
from score import model_gates  # noqa: E402
from modelseedpy.core.msgenome import normalize_role  # noqa: E402

OUT, RUN, G = R.B.OUT, R.RUN, R.G
VS = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(RUN, "vote_strings")
NAME = sys.argv[2] if len(sys.argv) > 2 else "units_strings.json"
MODELS = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else os.path.join(RUN, "models_split")   # the truth models to reuse


def expanded(path):
    """(digest of the file's strings, digest of the keys after the parts are added, n strings, n after, digest of the
    strings after the parts are added)"""
    with gzip.open(path, "rt") as fh:
        f = [x for x in fh.read().split("\n") if x]
    w = R.with_parts(dict.fromkeys(f, 1.0))
    return G.fn_digest(set(f)), G.fn_digest({normalize_role(x) for x in w} - {""}), len(set(f)), len(w), G.fn_digest(set(w))


def main():
    plan = json.load(open(os.path.join(os.environ.get("P10K_OUT") or OUT, "plan.json")))["organisms"]
    arms = json.load(open(os.path.join(VS, "arms.json")))["organisms"]
    base = json.load(open(os.path.join(RUN, "units_rebuild.json")))
    out = {u: dict(x, cells=[c for c in x["cells"] if c[1] == "truth"]) for u, x in base.items() if x["truth_of"]}
    usable, dead = set(), []
    for u, x in out.items():
        r = json.load(open(os.path.join(MODELS, f"{u}.json")))
        if r["status"] == "ok" and model_gates(r["record"])[0]:
            usable |= set(x["truth_of"])
        else:
            dead.append(u)
    sets = {r["digest"] for v in arms.values() for r in v.values() if r.get("content") in ("vote", "union_fallback")}
    path = lambda d: os.path.join(VS, d[:2], f"{d}.txt.gz")  # noqa: E731
    with mp.get_context("spawn").Pool(8) as pool:
        E = dict(zip(sorted(sets), pool.map(expanded, [path(d) for d in sorted(sets)], chunksize=50)))
        tr = dict(zip(out, pool.map(expanded, [os.path.join(OUT, x["fnset"]) for x in out.values()], chunksize=50)))
    wrong = [d for d, e in E.items() if e[0] != d]
    assert not wrong, f"{len(wrong)} sets do not match their digest, e.g. {wrong[:3]}"
    own = {(out[u]["template"], e[1]): u for u, e in tr.items()}
    mine = {g: u for u, x in out.items() for g in x["truth_of"]}
    chk, key = collections.Counter(), dict(own)
    for g, o in plan.items():
        for arm, a in o["arms"].items():
            if arm == "truth" or not a.get("reps") or a.get("status") != "ok" or "fn_digest" not in a:
                continue
            r = (arms.get(g) or {}).get(arm)
            if r is None or r.get("content") not in ("vote", "union_fallback"):
                chk[f"no_vote:{(r or {}).get('content')}"] += 1
                continue
            assert r["union_digest"] == a["fn_digest"], (g, arm, "union digest differs from plan.json")
            if g not in usable:
                chk["truth_not_usable"] += 1
                continue
            d, tk = r["digest"], o["template"]
            uid = key.setdefault((tk, E[d][1]), f"{tk}_{d}")
            if tr[mine[g]][1] == E[d][1]:       # two organisms can have equal keys: take the organism's own model
                uid = mine[g]
            u = out.setdefault(uid, {"template": tk, "digest": d, "reps": a["reps"], "n_functions": r["n_functions"],
                                     "content": r["content"], "fnset": os.path.relpath(path(d), OUT),
                                     "truth_of": [], "cells": []})
            u["cells"].append([g, arm])
            chk[r["content"]] += 1
            chk["cells that reuse a truth model"] += bool(u["truth_of"])
            chk["of these, same functions in another spelling"] += bool(u["truth_of"]) and E[d][4] != tr[uid][4]
    new = [u for u, x in out.items() if not x["truth_of"]]
    p = os.path.join(RUN, NAME)
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    print(len(out), "units:", len(out) - len(new), "truth,", len(new), "arm models to build;", dict(chk))
    print("truth models not usable:", dead)
    print("sets that grow when parts are added (0 expected from the string vote):", sum(e[3] > e[2] for e in E.values()))


if __name__ == "__main__":
    main()
