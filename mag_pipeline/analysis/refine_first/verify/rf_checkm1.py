#!/usr/bin/env python
"""CheckM1 (rescore.sh checkm1) on the genomes gained by F0, F1_das and F1_cg, against production's kept MAGs with the same CheckM2 completeness
(production ran the same CheckM1 on its final MAGs). -> ~/magp_refine_first/verify/checkm1.tsv"""
import glob, json, os
import pandas as pd
V = os.path.expanduser("~/magp_refine_first/verify"); P = os.path.expanduser("~/magp_refine_first/pilot/collected/genomes.tsv"); R = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/salterns_all")
q = pd.read_csv(f"{V}/checkm1/qa.tsv", sep="\t").set_index("Bin Id"); g = pd.read_csv(P, sep="\t"); g["n"] = g["sample"] + "__" + g.hash
x = g[(g.cls != "existing") & g.arm.isin(["F0", "F1_das", "F1_cg"])].copy(); x["c1"], x["k1"], x["lineage"] = x.n.map(q.Completeness), x.n.map(q.Contamination), x.n.map(q["Marker lineage"]); assert x.c1.notna().all()
d = set(zip(x["sample"][x.arm == "F1_das"], x.species[x.arm == "F1_das"])); y = x[(x.arm == "F1_cg") & pd.Series([(s, k) not in d for s, k in zip(x["sample"], x.species)], index=x.index)].assign(arm="F1_cg only"); x = pd.concat([x, y])
b = pd.concat([pd.read_csv(f, sep="\t").assign(sample=os.path.basename(os.path.dirname(os.path.dirname(f))).split(".")[0]) for f in glob.glob(f"{R}/*.combined_031/final/refine_summary.tsv")]); b = b[b.keep_final == 1]
rows = []
for f in glob.glob(f"{R}/*.combined_031/final/refine_summary.tsv"):          # CheckM2 of the accepted iteration, as the keep rule uses it
    r = os.path.dirname(os.path.dirname(f)); acc = json.load(open(f"{r}/refine_state.json"))["accepted"]; rows += [dict(mag=m, comp=t.at[m, "checkm2_completeness"]) for k in set(acc.values()) for t in [pd.read_csv(f"{r}/iter{k}/qc/qc.tsv", sep="\t").set_index("mag")] for m, j in acc.items() if j == k and m in t.index]
b = b.merge(pd.DataFrame(rows), on="mag"); b = pd.DataFrame(dict(arm="production kept (39 samples)", comp=b.comp, c1=b.checkm1_completeness_final, k1=b.checkm1_contamination_final))
a = pd.concat([x, b]); a["band"] = pd.cut(a.comp, [50, 60, 70, 80, 90, 101], right=False); pd.set_option("display.width", 220)
print(a.groupby("arm", sort=False).agg(n=("c1", "size"), checkm2=("comp", "median"), checkm1=("c1", "median"), cont1=("k1", "median"), c1_ge50=("c1", lambda v: (v >= 50).sum()), c1_30_50=("c1", lambda v: ((v >= 30) & (v < 50)).sum()), c1_lt30=("c1", lambda v: (v < 30).sum()), cont1_ge10=("k1", lambda v: (v >= 10).sum())).to_string())
print("CheckM1 median completeness and share >= 50, by CheckM2 band"); print(a.groupby(["arm", "band"], observed=True, sort=False).c1.agg(["size", "median", lambda v: round((v >= 50).mean(), 2)]).unstack(0).to_string())
x[["sample", "arm", "bin", "bp", "comp", "cont", "c1", "k1", "lineage", "cls"]].to_csv(f"{V}/checkm1.tsv", sep="\t", index=False)
print("pass 50/10 by CheckM1 too, per sample"); print(x.assign(ok=(x.c1 >= 50) & (x.k1 < 10)).pivot_table(index="sample", columns="arm", values="ok", aggfunc="sum").to_string()); print(x[x.arm == "F1_cg only"].sort_values("c1")[["sample", "bin", "bp", "comp", "cont", "c1", "k1", "lineage"]].head(25).to_string())
