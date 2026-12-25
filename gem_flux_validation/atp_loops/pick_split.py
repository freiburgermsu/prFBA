#!/usr/bin/env python
"""Units of the targeted rebuild, from the finished data/nine_census.jsonl (rule fixed before any targeted build was seen):
  dependent  models that lose growth on any medium when the nine are closed in place: all, or a random 100 of them
  slower     a random 40 of the models that only grow slower
  random     a random 60 of all models, whatever the census says (minus those already picked)"""
import json, random
R = [r for r in map(json.loads, open("data/nine_census.jsonl")) if "error" not in r]; R.sort(key=lambda r: r["unit"]); rng = random.Random(20261223)
dep = [r["unit"] for r in R if r["nine"].get("lost")]; slow = [r["unit"] for r in R if r["nine"].get("lower") and not r["nine"]["lost"]]
print("models", len(R), "dependent", len(dep), "slower only", len(slow))
D = rng.sample(dep, min(100, len(dep))); S = rng.sample(slow, min(40, len(slow))); Q = rng.sample([r["unit"] for r in R if r["unit"] not in set(D + S)], 60)
for n, u in (("dependent", D), ("slower", S), ("random", Q)): open(f"data/units_split_{n}.txt", "w").write("\n".join(u) + "\n"); print(n, len(u))
open("data/units_split_all.txt", "w").write("\n".join(D + S + Q) + "\n")
