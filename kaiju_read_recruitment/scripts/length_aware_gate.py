#!/usr/bin/env python3
"""Length-aware score gate: per read-length stratum, the smallest tau holding the leave-one-MAG-out
false leaf-credit rate at <= target, the own-leaf recall it keeps on recovered reads, and how many
leftover leaf calls would pass it.  usage: length_aware_gate.py WORKDIR OUTJSON [target ...]"""
import sys, csv, json, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from analyze_pilot import load_kaiju, load_taxa, lbin
W, OUT = sys.argv[1], sys.argv[2]
targets = [float(x) for x in sys.argv[3:]] or [0.05, 0.10]
parent, rank, name, mag2tid = load_taxa(f"{W}/db/full/taxa.tsv")
split = list(csv.DictReader(open(f"{W}/out/reads_split.tsv"), delimiter="\t"))
kj = load_kaiju(f"{W}/out/kaiju_full.out")
rec = [r for r in split if r["status"] == "recovered"]; left = [r for r in split if r["status"] == "leftover"]
loo = []
for tag in "AB":
    ex = set(open(f"{W}/loo_{tag}.txt").read().strip().split(","))
    kl = load_kaiju(f"{W}/out/kaiju_loo_{tag}.out")
    loo += [(kl.get(r["read_id"], (False, 0, 0, 0, 0)), r) for r in rec if r["best_mag"] in ex]
strata = ["0-200", "200-500", "500-1000", "1000-3000", ">=3000"]
grid = list(range(65, 3001, 5))
out = {}
for st in strata:
    own = [kj[r["read_id"]][2] if (r["read_id"] in kj and kj[r["read_id"]][0] and kj[r["read_id"]][1] == mag2tid[r["best_mag"]]) else -1
           for r in rec if lbin(int(r["read_len"])) == st]
    fal = [k[2] if (k[0] and rank[k[1]] == "species") else -1 for k, r in loo if lbin(int(r["read_len"])) == st]
    lef = [kj[r["read_id"]][2] if (r["read_id"] in kj and kj[r["read_id"]][0] and rank[kj[r["read_id"]][1]] == "species") else -1
           for r in left if lbin(int(r["read_len"])) == st]
    row = {"n_recovered": len(own), "n_loo": len(fal), "n_leftover": len(lef)}
    for tg in targets:
        hit = None
        for t in grid:
            fr = sum(1 for x in fal if x >= t) / max(len(fal), 1)
            if fr <= tg:
                hit = t; break
        if hit is None or len(fal) < 50:
            row[f"target_{tg}"] = {"tau": hit, "note": "too few LOO reads" if len(fal) < 50 else "not reached"}
            continue
        row[f"target_{tg}"] = {"tau": hit,
                               "loo_false_leaf": sum(1 for x in fal if x >= hit) / len(fal),
                               "own_leaf_recall": sum(1 for x in own if x >= hit) / max(len(own), 1),
                               "leftover_leaf_passing": sum(1 for x in lef if x >= hit)}
    out[st] = row
for tg in targets:
    out[f"total_leftover_passing_{tg}"] = sum(v.get(f"target_{tg}", {}).get("leftover_leaf_passing", 0) for v in out.values() if isinstance(v, dict))
json.dump(out, open(OUT, "w"), indent=1)
print(json.dumps(out, indent=1))
