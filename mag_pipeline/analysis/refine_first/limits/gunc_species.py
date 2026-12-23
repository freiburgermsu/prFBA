#!/usr/bin/env python
"""GUNC-only failures (CheckM2 contamination < 10 after refinement, GUNC fail) against the same species' bins in other samples: does the species fail everywhere?
Species = single-linkage at skani ANI >= 95 with half of either genome aligned, over all 1,394 final bins; siblings = bins of other samples with CheckM2 >= 50 / < 10.
-> <OUT>/gunc_only.tsv (one row per GUNC-only bin, class of its siblings), <OUT>/gunc_species.tsv (species with >= 2 such bins that never pass GUNC)"""
import subprocess
import numpy as np
from lim_common import *
SK = f"{HOME}/Documents/prFBA/bin/skani"
d = summary(); d = d[d.set == "prod"].set_index("mag"); g = d[d.serious & ~d.keep_final & ~d.gunc_pass_final & (d.cont1 < 10)]; W = f"{OUT}/skani"; os.makedirs(W, exist_ok=True); n = lambda p: os.path.basename(p)[:-3]
open(f"{W}/all.txt", "w").write("".join(f"{r}/final/bins/{m}.fa\n" for m, r in d.run.items())); open(f"{W}/gf.txt", "w").write("".join(f"{r}/final/bins/{m}.fa\n" for m, r in g.run.items()))
subprocess.run([SK, "dist", "--ql", f"{W}/gf.txt", "--rl", f"{W}/all.txt", "-t", "2", "--min-af", "20", "-o", f"{W}/gf_all.tsv"], check=True, stderr=subprocess.DEVNULL)
k = pd.read_csv(f"{W}/gf_all.tsv", sep="\t"); k["q"], k["r"] = k.Query_file.map(n), k.Ref_file.map(n); k = k[(k.q != k.r) & (k.ANI >= 95) & (k[["Align_fraction_ref", "Align_fraction_query"]].max(axis=1) >= 50)]
P = {m: m for m in d.index}
def f(x):
    while P[x] != x: x = P[x]
    return x
for a, b in zip(k.q, k.r): P[f(a)] = f(b)
R = []
for m in g.index:
    s = d.loc[[r for r in k[k.q == m].r if r.split("__")[0] != m.split("__")[0]]]; s = s[(s.comp1 >= 50) & (s.cont1 < 10)]; a, b = int(s.gunc_pass_final.sum()), int((~s.gunc_pass_final).sum())
    R.append(dict(mag=m, comp=d.comp1[m], cont=d.cont1[m], css=d.gunc_css_final[m], tier=d.tier_final[m], ref=d.ref_final[m], n_pass=a, n_fail=b, cls="no sibling" if a + b == 0 else "siblings all pass GUNC" if not b else "siblings all fail GUNC" if not a else "mixed", species=f(m)))
x = pd.DataFrame(R); x.to_csv(f"{OUT}/gunc_only.tsv", sep="\t", index=False); print(x.cls.value_counts().to_string()); y = x[x.cls == "siblings all fail GUNC"].groupby("species").agg(bins=("mag", "size"), comp=("comp", "median"), cont=("cont", "median"), css_min=("css", "min"), css_max=("css", "max"), ref=("ref", "first"), samples=("mag", lambda v: ",".join(sorted({q.split("__")[0] for q in v})))); y.to_csv(f"{OUT}/gunc_species.tsv", sep="\t"); print(y.to_string())
