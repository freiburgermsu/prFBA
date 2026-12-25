#!/usr/bin/env python
"""rxn48586 (tetrathionate:cytochrome c, run from sulfate to tetrathionate) in the corrected truth models. No rebuild: close it in every model whose
saved glucose or complete-medium solution runs it backwards; does the model still grow? Also fixes the rebuild sample: 100 random models of those (seed 20261224).
  pick -> data/tetra_pick.json, data/units_split_tetra.txt;   run -> data/tetra_census.jsonl"""
import glob, json, os, random, sys
import nine_census as N
R = "rxn48586_c0"
def look(p):
    d = json.load(open(p)); 
    if d["status"] != "ok": return None
    f = {m: s["internal"].get(R, 0) for m, s in d["record"]["pfba"].items()}; return os.path.basename(p)[:-5], f
def one(u):
    import gf_core as G
    try:
        G.worker_init(); pa = G._W["pa"]; g = json.load(open(f"{N.MODELS}/{u}.json"))["record"]["growth"]; m = N.load(u); r = m.reactions.get_by_id(R); o = {"unit": u, "genes": len(r.genes), "before": g}
        N.close(m, [R[:-3]]); o["after"] = N.grow(G, pa, m, full=False); return o
    except Exception as e: return {"unit": u, "error": repr(e)}
if __name__ == "__main__":
    import multiprocessing as mp
    if sys.argv[1] == "pick":
        base = {json.loads(l)["unit"] for l in open("data/nine_census.jsonl")}      # the 9,995 truth models; the folder also holds arm models now
        with mp.Pool(8) as p: L = dict(x for x in p.map(look, [f"{N.MODELS}/{u}.json" for u in sorted(base)], chunksize=50) if x)
        o = {"models": len(L)}; [o.update({m: {"back": sum(v[m] < -1e-7 for v in L.values()), "fwd": sum(v[m] > 1e-7 for v in L.values())}}) for m in next(iter(L.values()))]
        o["units_back"] = sorted(u for u, v in L.items() if min(v.values()) < -1e-7); g = sorted(u for u, v in L.items() if v["glucose"] < -1e-7); json.dump(o, open("data/tetra_pick.json", "w"))
        open("data/units_split_tetra.txt", "w").write("\n".join(random.Random(20261224).sample(g, 100)) + "\n"); print({k: v for k, v in o.items() if k != "units_back"}, len(o["units_back"]))
    else:
        us = json.load(open("data/tetra_pick.json"))["units_back"]
        with mp.get_context("spawn").Pool(int(sys.argv[2]), maxtasksperchild=60) as p, open("data/tetra_census.jsonl", "w") as fh:
            for k, r in enumerate(p.imap_unordered(one, us, chunksize=4), 1):
                fh.write(json.dumps(r) + "\n"); fh.flush()
                if k % 200 == 0 or "error" in r: print(k, len(us), r.get("error", ""), flush=True)
