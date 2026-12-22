"""Tables for RESULT.md: lost/merged MAGs by origin; gains as distinct species (skani among a cell's gain bins, ANI >= 95 and
AF >= 50 on either side, connected components); completeness, HQ. -> results/{lost_by_origin,gains_distinct}.tsv"""
import os, subprocess, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from scores import ROOT
O = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results"); U = ["R2_restored_H2O", "R1_A_D1", "SF2_A_H2O"]; S = U + ["R2_C_D2", "R2A_B_H2O"]
SK = "/home/freiburger/Documents/prFBA/bin/skani"
F = pd.concat([pd.read_csv(f"{ROOT}/{s}/eval/fates.tsv", sep="\t") for s in S], ignore_index=True)
F["origin"] = [{(True, True): "kept from the start", (False, True): "rescued by refinement", (True, False): "kept at the start only"}.get((a, b), "-") for a, b in zip(F.keep_iter0.astype(bool), F.kept_final.astype(bool))]
L = F[F.fate.isin(["lost", "merged"])].groupby(["cell", "sel", "origin", "fate"]).size().unstack(fill_value=0).reset_index(); L.to_csv(f"{O}/lost_by_origin.tsv", sep="\t", index=False)
print(F.drop_duplicates(["sample", "prod_bin"]).origin.value_counts().to_dict()); print(L.to_string(index=False))
B = pd.concat([pd.read_csv(f"{ROOT}/{s}/eval/bins.tsv", sep="\t", low_memory=False) for s in S], ignore_index=True); G = B[B.cls.isin(["new", "rescue"])].copy(); rep = {}
for s in S:
    g = G[G["sample"] == s]; hs = sorted(g.hash.unique()); 
    if not hs: continue
    p = f"{O}/.sk_{s}"; open(p + ".l", "w").write("".join(f"{ROOT}/{s}/bins/fa/{h}.fa\n" for h in hs)); subprocess.run([SK, "triangle", "-l", p + ".l", "-t", "4", "-E", "-o", p + ".t", "--min-af", "10"], check=True, stderr=subprocess.DEVNULL)
    k = pd.read_csv(p + ".t", sep="\t"); k = k[(k.ANI >= 95) & (k[["Align_fraction_ref", "Align_fraction_query"]].max(axis=1) >= 50)]; par = {h: h for h in hs}
    def f(x):
        while par[x] != x: x = par[x]
        return x
    for a, b in zip(k.Ref_file, k.Query_file): par[f(os.path.basename(a)[:-3])] = f(os.path.basename(b)[:-3])
    rep.update({(s, h): f(h) for h in hs}); [os.remove(p + e) for e in (".l", ".t")]
G["sp"] = [rep[s, h] for s, h in zip(G["sample"], G.hash)]
D = G.groupby(["sample", "pool", "sel", "seed"]).agg(gains=("hash", "size"), distinct_species=("sp", "nunique"), new=("cls", lambda v: (v == "new").sum()), hq=("hq", lambda v: (v.astype(str) == "True").sum()), comp_med=("completeness", "median"), cont_med=("contamination", "median")).reset_index(); D.to_csv(f"{O}/gains_distinct.tsv", sep="\t", index=False)
pd.set_option("display.width", 200, "display.max_rows", 200)
for lab, ss in (("judging samples", U), ("all five", S)):
    x = D[D["sample"].isin(ss)].groupby(["pool", "sel", "seed"])[["gains", "distinct_species", "new", "hq"]].sum(); print("==", lab); print(x.to_string())
q = G[(G["sample"].isin(U))]; print(q.groupby(["pool", "sel"]).completeness.median().round(1).unstack().to_string())
for p in ("N", "Q", "A", "B"):
    print(p, "distinct species over seeds and selections, judging samples:", G[(G.pool == p) & G["sample"].isin(U)].groupby("sample").sp.nunique().to_dict(), "all:", G[G.pool == p].groupby("sample").sp.nunique().sum())
