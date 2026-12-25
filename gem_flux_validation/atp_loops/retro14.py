#!/usr/bin/env python
"""Close only the 14 directions of the template PR in the 1,840 saved leaky truth models (no rebuild):
ATP from water and protons, glucose growth, and which loops are cut. -> data/retro14.jsonl"""
import json, os, sys, argparse
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import loop_census as L
import retro as R
_e = json.load(open(os.path.join(HERE, "data", "edits.json"))); _e = _e.get("edits", _e)
IDS = [x["rxn"] for x in _e if x["pr"] == "none"]; assert len(IDS) == 14

def one(uid):
    import gf_core as G, phenotype_arm as pa
    try:
        glc = G.load_named_medium(G.GLUCOSE_MEDIUM)[0]
        m = L.load(uid); n = R.apply(m, IDS, False)
        return {"unit": uid, "n": n, "atp": pa.sanity_gate(m)["empty_atp"], "growth": pa.growth_vector(m, {"m": glc})["m"]}
    except Exception as e:
        return {"unit": uid, "error": str(e)}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=6); a = ap.parse_args()
    us = [json.loads(l)["unit"] for l in open(os.path.join(HERE, "data", "loop_census.jsonl"))]
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=40) as p, open(os.path.join(HERE, "data", "retro14.jsonl"), "w") as fh:
        for i, r in enumerate(p.imap_unordered(one, us), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if i % 200 == 0 or "error" in r: print(i, r.get("error", ""), flush=True)
