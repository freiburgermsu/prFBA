#!/usr/bin/env python
"""Exploratory merge arm (DESIGN.md, Part 2): a clean but too incomplete candidate (exclusive version, completeness 40-50, contamination
< 10) is merged with an overlapping candidate of the same organism from another binner: skani ANI >= 95 (AF >= 20 either side), or half
of the smaller bin's bp shared. usage: merge_arm.py stage   -> <mag>+<partner>.m versions, todo.txt, out/merge_pairs.tsv"""
import os, subprocess, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from versions import O, S, read_fa, write, add
from refine_near import scores, band
d = scores(); d["band"] = d.apply(band, axis=1); x = d[d.version == "exclusive"].copy(); b = pd.read_csv(f"{O}/candidates.tsv", sep="\t").set_index("mag").binner; x["binner"] = x.mag.map(b)
F = {m: read_fa(f"{S}/bins/fa/{m}.x.fa") for m in x.mag}; low = x[x.band.str[0] == "7"]; rows, L = [], []
for s, g in low.groupby("sample"):
    o = x[x["sample"] == s]; q, r = f"{O}/out/m_q.txt", f"{O}/out/m_r.txt"; os.makedirs(f"{O}/out", exist_ok=True)
    open(q, "w").write("".join(f"{S}/bins/fa/{m}.x.fa\n" for m in g.mag)); open(r, "w").write("".join(f"{S}/bins/fa/{m}.x.fa\n" for m in o.mag))
    subprocess.run(["/home/freiburger/Documents/prFBA/bin/skani", "dist", "--ql", q, "--rl", r, "-t", "4", "--min-af", "5", "-o", f"{O}/out/m.tsv"], check=True, stderr=subprocess.DEVNULL)
    k = pd.read_csv(f"{O}/out/m.tsv", sep="\t"); ani = {(os.path.basename(a)[:-5], os.path.basename(c)[:-5]): (v, max(f1, f2)) for a, c, v, f1, f2 in zip(k.Query_file, k.Ref_file, k.ANI, k.Align_fraction_ref, k.Align_fraction_query)}
    for m in g.itertuples():
        for p in o[(o.mag != m.mag) & (o.binner != m.binner)].itertuples():
            sh = sum(len(F[m.mag][c]) for c in set(F[m.mag]) & set(F[p.mag])) / min(sum(map(len, F[m.mag].values())), sum(map(len, F[p.mag].values()))); a, af = ani.get((m.mag, p.mag), (0, 0))
            if not (sh >= .5 or (a >= 95 and af >= 20)): continue
            u = {**F[m.mag], **F[p.mag]}; h = f"{m.mag}+{p.mag.split('__')[1]}.m"; write(h, u); n = sum(map(len, u.values()))
            rows.append(dict(hash=h, mag=h[:-2], version="merged", sample=s, n_contigs=len(u), bp=n, bp_in_kept=0)); L.append(dict(mag=m.mag, comp=m.comp, cont=m.cont, partner=p.mag, partner_comp=p.comp, partner_cont=p.cont, partner_band=p.band, shared=round(sh, 3), ANI=a, AF=af, bp=m.bp, merged_bp=n))
P = pd.DataFrame(L); P.to_csv(f"{O}/out/merge_pairs.tsv", sep="\t", index=False); print("low-completeness bins", len(low), "with a partner", P.mag.nunique() if len(P) else 0, "pairs", len(P)); print(P.to_string(index=False) if len(P) else ""); print("index/todo", add(rows) if rows else None)
