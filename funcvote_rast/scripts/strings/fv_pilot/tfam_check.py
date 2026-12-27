#!/usr/bin/env python
"""Same cells and arms, scored against the benchmark's own EC truth (ECs of the truth genome's PGFam descriptions): the reverse home
advantage. CV through the family->EC map as benchmarked; FV-K1 / K2b through their strings, restricted to the EC universe."""
import json, os, sys
import numpy as np, pandas as pd
import fv_pilot as F, ec_run as E, orjson, multiprocessing as mp
PE, G = E.PE, F.G; d = pd.read_csv(F.CONS + "/work/ec/ec_scored_cells.csv.gz", usecols=["amplicon", "md5", "fold", "group_id", "src", "abstained", "tp_CV", "np_CV"], dtype={"src": str, "group_id": str})
pg = set(json.load(open("pilot_groups.json"))); d = d[d.group_id.isin(pg) & (d.abstained.astype(int) == 0)]; jobs, need = [], set(d.src)
for fold in range(5):
    x = d[d.fold == fold]; base = os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100"); hits = orjson.loads(open(base + "/hits/asv_top20_alignment_hits.json", "rb").read()); pr = orjson.loads(open(base + "/predictions.json", "rb").read())["pred"]["exact_tie"]
    for md5, g in x.groupby("md5"):
        nb = [(str(a), float(b)) for a, b in PE.neighbours_from_hits(hits[md5], reps=[str(r) for r in (pr.get(md5) or {}).get("reps") or []], dedup="species", reps_first=False, info={})]; need |= {a for a, _ in nb}
        for r in g.itertuples(): jobs.append((r.src, nb, r.group_id, r.tp_CV, r.np_CV))
    del hits, pr
F.load(None, sorted(need)); E.load_shared(); U = {e: i for i, e in enumerate(E.G["ec_names"])}; import function_maps as FM
mine = {}
for s, x in zip(G["names"], G["S"]):
    for e in set(FM.EC_RE.findall(s)): mine[e] = U.get(E.P.norm_ec(e), -1)
lut = [None] * len(G["S"]); 
for i, s in enumerate(G["names"]): lut[i] = np.array(sorted({mine[e] for e in FM.EC_RE.findall(s) if mine[e] >= 0}), np.int32)
G["lut"] = lut; r_ix = {}
import re
nrm = lambda s: re.sub(r"[\W_]+", "", s.lower()); role_u = [np.zeros(0, np.int32)] * len(G["role_ec"])
def f(job):
    src, nb, gid, tp, npr = job; gen = G["gen"]; t = E.G["g_ec"].get(src, np.zeros(0, np.int32)); kv = [(g, w) for g, w in nb if len(gen[g]["s"])]; w = np.array([b for _, b in kv]); k = F.vote([gen[g]["s"] for g, _ in kv], w); p = F.uni([lut[i] for i in k]); cv = 2 * tp / (npr + len(t)) if npr + len(t) else 1.0
    return gid, cv, F.f1(p, t)
with mp.get_context("fork").Pool(24) as P: R = pd.DataFrame(P.map(f, jobs, chunksize=64), columns=["group_id", "cv", "fv"])
gk, inv = np.unique(R.group_id, return_inverse=True); I = np.random.default_rng(1729).integers(0, len(gk), (2000, len(gk))); x = (R.fv - R.cv).to_numpy(); a, b = np.bincount(inv, weights=x), np.bincount(inv); v = a[I].sum(1) / b[I].sum(1)
o = dict(cells=len(R), cv=float(R.cv.mean()), fv_k1=float(R.fv.mean()), diff=float(x.mean()), ci95=[float(z) for z in np.percentile(v, [2.5, 97.5])]); json.dump(o, open("tfam.json", "w")); print(o)
