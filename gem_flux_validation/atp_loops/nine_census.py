#!/usr/bin/env python
"""Does any corrected panel-10k truth model need the reverse direction of the nine follow-up reactions?
No rebuild: in every saved truth model of the corrected rebuild (data/panel10k_fix/models_split, 0 of them makes ATP
from nothing) close, one set at a time,
  nine      the nine follow-up reactions
  pr22      the 14 of ModelSEEDTemplates#22
  both      all 23
and re-solve growth on glucose minimal, the complete medium and the 329 Biolog minimal media. Also: which of the nine a
model holds (gene-backed / gene-free / added by the gapfill), and the direction in which its saved minimal-flux solutions run them.
Models that hold none of the nine with an open reverse direction keep their growth by construction and are not re-solved for 'nine'.
  PYTHONPATH=~/Documents/ModelSEEDpy-c2e31a0 python nine_census.py --workers 24        -> data/nine_census.jsonl (resumable)"""
import argparse, gzip, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
MODELS = os.path.join(HERE, "..", "data", "panel10k_fix", "models_split")
NINE = ["rxn05554", "rxn05562", "rxn08879", "rxn08167", "rxn13760", "rxn13761", "rxn08168", "rxn05227", "rxn00146"]
P14 = ["rxn00007", "rxn00131", "rxn00232", "rxn00362", "rxn00697", "rxn00749", "rxn00797", "rxn00940", "rxn01375", "rxn02154", "rxn05563", "rxn08166", "rxn13647", "rxn13648"]
SETS = {"nine": NINE, "pr22": P14, "both": NINE + P14}
REL = 1e-4      # relative growth change that counts as a change at all


def load(uid):
    import cobra
    with gzip.open(os.path.join(MODELS, f"{uid}.json.gz"), "rt") as fh:
        m = cobra.io.model_from_dict(json.load(fh))
    m.solver = "gurobi"; m.solver.problem.Params.Threads = 1; m.solver.problem.Params.OutputFlag = 0
    return m


def close(m, ids):
    hit = []
    for i in ids:
        if i + "_c0" in m.reactions:
            r = m.reactions.get_by_id(i + "_c0")
            if r.lower_bound < 0: r.lower_bound = 0; hit.append(i)
    return hit


def grow(G, pa, m, full=True):
    _, comp = pa.complete_media(); o = {"glucose": round(G.growth_on(m, G._W["glucose"][0]), 6), "complete": round(G.growth_on(m, comp), 6)}
    if full:
        for v in G.biolog_vectors(m).values(): o.update(v)
    return o


def diff(a, b):
    d = {"lost": sorted(k for k in b if a[k] > 0 and b[k] <= 0), "gained": sorted(k for k in b if a[k] <= 0 and b[k] > 0),
         "lower": {}, "higher": 0, "n_grow": sum(a[k] > 0 for k in b)}
    for k in b:
        if a[k] > 0 and b[k] > 0:
            r = (b[k] - a[k]) / a[k]
            if r < -REL: d["lower"][k] = round(r, 5)
            elif r > REL: d["higher"] += 1
    return d


def one(job):
    uid, check = job
    import gf_core as G
    try:
        G.worker_init(); pa = G._W["pa"]
        rec = json.load(open(os.path.join(MODELS, f"{uid}.json")))
        if rec["status"] != "ok": return {"unit": uid, "error": "status " + rec["status"]}
        rec = rec["record"]; m0 = load(uid); new = {x.replace("_c0", "").replace("_c", "") for x in rec["gapfill"]["new_rxn"]}
        out = {"unit": uid, "atp": rec["sanity_gate"]["empty_atp"], "has": {}, "pfba": {}}
        for i in NINE:
            if i + "_c0" in m0.reactions:
                r = m0.reactions.get_by_id(i + "_c0")
                out["has"][i] = [round(r.lower_bound), round(r.upper_bound), "gene" if r.genes else "free", "gapfilled" if i in new else "draft"]
        for med, s in rec["pfba"].items():
            for i in NINE:
                v = s["internal"].get(i + "_c0", 0)
                if abs(v) > 1e-7: out["pfba"].setdefault(med, {})[i] = round(v, 6)
        stored = dict(rec["growth"]); [stored.update(v) for v in rec["biolog"].values()]
        base = stored
        if check:
            re_ = grow(G, pa, m0); out["base_max_abs_diff"] = max(abs(re_[k] - stored[k]) for k in re_)
        for s, ids in SETS.items():
            m = load(uid); hit = close(m, ids)
            if not hit: out[s] = {"closed": []}; continue
            if s == "both" and not out["nine"]["closed"]: out[s] = {"closed": hit, "same_as": "pr22"}; continue
            out[s] = {"closed": hit, **diff(base, grow(G, pa, m))}
        d = out["nine"]
        if d["closed"] and (d["lost"] or d["lower"]):       # which reaction is responsible, one at a time
            out["single"] = {}
            for i in d["closed"]:
                m = load(uid); close(m, [i]); out["single"][i] = diff(base, grow(G, pa, m))
        return out
    except Exception as e:
        import traceback; return {"unit": uid, "error": f"{type(e).__name__}: {e}", "tb": traceback.format_exc()[-1500:]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=24); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--out", default="nine_census.jsonl"); a = ap.parse_args()
    import multiprocessing as mp, random, time
    us = sorted(f[:-8] for f in os.listdir(MODELS) if f.endswith(".json.gz")); random.Random(20261223).shuffle(us)
    chk = set(us[:300]); us = us[:a.limit] if a.limit else us
    p = os.path.join(HERE, "data", a.out); done = {json.loads(l)["unit"] for l in open(p)} if os.path.exists(p) else set()
    us = [u for u in us if u not in done]; print(len(us), "to do", len(done), "done", flush=True); t = time.time(); bad = 0
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=60) as pool, open(p, "a") as fh:
        for k, r in enumerate(pool.imap_unordered(one, [(u, u in chk) for u in us], chunksize=2), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush(); bad += "error" in r
            if k % 200 == 0 or "error" in r or k == len(us): print(time.strftime("%H:%M:%S"), k, len(us), f"err={bad} eta={(time.time()-t)/k*(len(us)-k)/60:.0f}m", r.get("error", ""), flush=True)
