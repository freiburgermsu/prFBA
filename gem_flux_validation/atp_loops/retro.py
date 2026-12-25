#!/usr/bin/env python
"""Retrospective test: apply the template patch to the SAVED gated truth models (no rebuild).
For each: ATP on water + protons and glucose growth after (a) all directions + ferredoxin fix,
(b) each class alone, and (c) blocking rxn00362 '<' alone."""
import json, os, sys, argparse
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import loop_census as L
import template_patch as TP

def apply(m, rids, fd=True):
    n = 0
    for rid in rids:
        k = rid + "_c0"
        if k in m.reactions:
            r = m.reactions.get_by_id(k); d = TP.EDITS[rid][0]
            if d == ">" and r.lower_bound < 0: r.lower_bound = 0; n += 1
            if d == "<" and r.upper_bound > 0: r.upper_bound = 0; n += 1
    if fd:
        for rid in TP.FERREDOXIN:
            k = rid + "_c0"
            if k in m.reactions:
                r = m.reactions.get_by_id(k)
                add = {x: c for x, c in r.metabolites.items() if "ferredoxin" in (x.name or "").lower() and abs(c) == 1}
                if add: r.add_metabolites(add); n += 1
    return n

def one(uid):
    import gf_core as G, phenotype_arm as pa
    try:
        rec = json.load(open(os.path.join(L.P10K, "models", f"{uid}.json")))["record"]
        glc = G.load_named_medium(G.GLUCOSE_MEDIUM)[0]
        out = {"unit": uid, "growth0": rec["growth"]["glucose"]}
        cls = {"all": (list(TP.EDITS), True), "rxn00362": (["rxn00362"], False)}
        for c in ("hydrolase", "redox", "transport"): cls[c] = ([k for k, v in TP.EDITS.items() if v[1] == c], False)
        cls["ferredoxin"] = ([], True)
        for c, (ids, fd) in cls.items():
            m = L.load(uid); n = apply(m, ids, fd)
            out[c] = {"n": n, "atp": pa.sanity_gate(m)["empty_atp"], "growth": pa.growth_vector(m, {"m": glc})["m"]}
        return out
    except Exception as e:
        import traceback; return {"unit": uid, "error": str(e), "tb": traceback.format_exc()[-1500:]}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=12); a = ap.parse_args()
    us = [json.loads(l)["unit"] for l in open(os.path.join(HERE, "data", "loop_census.jsonl"))]
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=40) as p, open(os.path.join(HERE, "data", "retro.jsonl"), "w") as fh:
        for i, r in enumerate(p.imap_unordered(one, us), 1):
            fh.write(json.dumps(r) + "\n")
            if i % 200 == 0 or "error" in r: print(i, r.get("error", ""), flush=True)
