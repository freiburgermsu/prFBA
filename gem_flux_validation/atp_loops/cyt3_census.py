#!/usr/bin/env python
"""The three cytochrome c reactions added to the follow-up (rxn00145, rxn48583, rxn48586) in the 9,995 corrected truth models: which models hold them,
gene-backed or not, and how many run them backwards in the saved minimal-flux solutions. No re-solve. -> data/cyt3_census.json"""
import collections, gzip, json, os
import multiprocessing as mp
MODELS = "../data/panel10k_fix/models_split"; W = ["rxn00145", "rxn48583", "rxn48586"]
def one(u):
    m = json.load(gzip.open(f"{MODELS}/{u}.json.gz", "rt")); h = {r["id"][:-3]: bool(r["gene_reaction_rule"]) for r in m["reactions"] if r["id"][:-3] in W and r["id"].endswith("_c0")}
    d = json.load(open(f"{MODELS}/{u}.json")); assert d["status"] == "ok", u
    return u, h, {k: {i: s["internal"].get(i + "_c0", 0) for i in W} for k, s in d["record"]["pfba"].items()}
if __name__ == "__main__":
    us = [json.loads(l)["unit"] for l in open("data/nine_census.jsonl")]; assert len(us) == len(set(us)) == 9995
    with mp.Pool(6) as p: X = list(p.imap_unordered(one, us, chunksize=20))
    O = {"models": len(X), "per_reaction": {i: {"models_with_it": sum(i in h for _, h, _ in X), "gene_backed": sum(h.get(i, False) for _, h, _ in X),
         **{f"{k}_fwd_rev": [sum(f[k][i] > 1e-7 for *_, f in X), sum(f[k][i] < -1e-7 for *_, f in X)] for k in X[0][2]},
         "glucose_rev_gene_backed": sum(f["glucose"][i] < -1e-7 and h.get(i, False) for _, h, f in X)} for i in W}}
    O["any_of_the_three_backwards"] = {k: sum(any(v < -1e-7 for v in f[k].values()) for *_, f in X) for k in X[0][2]}
    json.dump(O, open("data/cyt3_census.json", "w"), indent=1); print(json.dumps(O, indent=1))
