#!/usr/bin/env python
"""Independent recount: which direction edits of the merged template set (ModelSEEDTemplates-panel-all) the corrected truth models' saved glucose solutions violate. -> data/forbidden_dirs.json"""
import json, os, glob, collections
from multiprocessing import Pool
e = json.load(open(os.path.expanduser("~/Documents/ModelSEEDTemplates-panel-all/edits.json"))); D = {}
for f, v in e["files"].items():
    if "Core" in f: continue
    k = "archaea" if f.startswith("Arch") else "gramneg" if "Neg" in f else "grampos"
    for x in v["edits"]:
        if x["section"] == "reactions" and x["field"] == "direction": D[(k, x["id"][:-2])] = (x["new"], [str(s) for s in x["from"]])
def one(p):
    d = json.load(open(p))
    if d["status"] != "ok": return None
    fl = d["record"]["pfba"]["glucose"]["internal"]; o = []
    for r, v in fl.items():
        q = D.get((d["template"], r[:-3]))
        if q and ((q[0] == ">" and v < -1e-7) or (q[0] == "<" and v > 1e-7)): o.append(r[:-3])
    return o
if __name__ == "__main__":
    with Pool(8) as p: L = p.map(one, glob.glob("../data/panel10k_fix/models_split/*.json"), chunksize=50); L = [l for l in L if l is not None]
    S = {r: v for (k, r), v in D.items()}; c = collections.Counter(x for l in L for x in l)
    out = {"models": len(L), "any": sum(bool(l) for l in L), "per_reaction": [[r, n, *S[r]] for r, n in c.most_common()]}
    json.dump(out, open("data/forbidden_dirs.json", "w"), indent=1); print(out["any"], out["models"]); [print(*x) for x in out["per_reaction"][:26]]
