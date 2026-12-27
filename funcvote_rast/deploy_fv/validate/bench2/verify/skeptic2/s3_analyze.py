"""skeptic2: analysis of the exhaustive own-16S nearest-domain search (s2_16s_exhaustive.jsonl)."""
import json, os
import numpy as np, pandas as pd
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
recs = {}
for line in open(os.path.join(OUT, "s2_16s_exhaustive.jsonl")):
    r = json.loads(line); recs[r["genome"]] = r
b1 = json.load(open(os.path.join(OUT, "b1_bench.json")))
ec = json.load(open(os.path.join(OUT, "e1_ec.json")))["per_genome"]
def row(r):
    o = {"genome": r["genome"], "label": r["domain"], "fold": r["fold"], "len16s": r["len16s"], "species": pe[r["genome"]].get("species"),
         "phylum": pe[r["genome"]].get("phylum")}
    for d in ("Archaea", "Bacteria"):
        t = r[f"top10_{d}"]; ti = r[f"top10_{d}_infold"]
        o[f"A_{d}"] = t[0][0] if t else np.nan; o[f"A_{d}_g"] = t[0][1] if t else None
        o[f"I_{d}"] = ti[0][0] if ti else np.nan; o[f"I_{d}_g"] = ti[0][1] if ti else None
    return o
df = pd.DataFrame([row(r) for r in recs.values()]).set_index("genome")
R = {"n_done": len(df), "n_archaea_done": int((df.label == "Archaea").sum())}
A = df[df.label == "Archaea"].copy()
A["bact_nearer_whole"] = A.A_Bacteria > A.A_Archaea
A["bact_nearer_infold"] = A.I_Bacteria > A.I_Archaea
A["margin"] = A.A_Archaea - A.A_Bacteria
R["all_archaea"] = {"n": len(A), "bact_nearer_whole": int(A.bact_nearer_whole.sum()), "bact_nearer_infold": int(A.bact_nearer_infold.sum()),
                    "best_bacterial_identity_quantiles": A.A_Bacteria.quantile([0.5, 0.9, 0.95, 0.99, 1]).round(4).to_dict(),
                    "best_bacterial_identity_of_archaeal_nearer": A[~A.bact_nearer_whole].A_Bacteria.quantile([0.5, 0.9, 0.99, 1]).round(4).to_dict(),
                    "best_bacterial_identity_of_bact_nearer": A[A.bact_nearer_whole].A_Bacteria.describe().round(4).to_dict(),
                    "best_bacterial_hist_0.02": pd.cut(A.A_Bacteria, np.arange(0.6, 1.0001, 0.02)).value_counts().sort_index().rename(str).to_dict(),
                    "archaeal_nearer_with_bestB_gt_0.75": int(((~A.bact_nearer_whole) & (A.A_Bacteria > 0.75)).sum()),
                    "len16s_bact_nearer": A[A.bact_nearer_whole].len16s.describe().round(1).to_dict()}
wb = set(b1["wrong_both"]["src_list"])
A["in_wrong_both"] = A.index.isin(wb)
R["all_archaea"]["bact_nearer_not_in_wrong_both"] = sorted(A[A.bact_nearer_whole & ~A.in_wrong_both].index)
R["all_archaea"]["bact_nearer_not_in_wrong_both_n"] = int((A.bact_nearer_whole & ~A.in_wrong_both).sum())
W = A.loc[sorted(wb & set(A.index))]
CROSS = float(A[~A.bact_nearer_whole].A_Bacteria.quantile(0.99))
R["wrong_both"] = {"n": len(W), "bact_nearer_whole": int(W.bact_nearer_whole.sum()), "bact_nearer_infold": int(W.bact_nearer_infold.sum()),
                   "best_bacterial_min": float(W.A_Bacteria.min()), "best_bacterial_median": float(W.A_Bacteria.median()),
                   "holdout_drop_gt_0.005": int(((W.A_Archaea - W.I_Archaea) > 0.005).sum()),
                   "holdout_drop_list": (W.A_Archaea - W.I_Archaea)[(W.A_Archaea - W.I_Archaea) > 0].round(4).to_dict(),
                   "not_bact_nearer": W[~W.bact_nearer_whole][["species", "A_Archaea", "A_Archaea_g", "A_Bacteria", "A_Bacteria_g", "I_Archaea", "I_Bacteria"]].to_dict("index"),
                   "ec_content_bacterial": sorted(g for g in W.index if ec.get(g, {}).get("top10_archaea", 10) <= 4)}
cb = b1["wrong_both"]["cells_by_src"]
R["wrong_both"]["cells_from_bact_nearer"] = int(sum(cb[g] for g in W[W.bact_nearer_whole].index))
# archaeal-nearer archaea after hold-out (all of them, not a selected control set)
G = A[~A.bact_nearer_whole]
R["archaeal_nearer_after_holdout"] = {"n": len(G), "infold_bestA_median": float(G.I_Archaea.median()), "infold_bestA_min": float(G.I_Archaea.min()),
                                      "infold_bestB_max": float(G.I_Bacteria.max()), "infold_nearer_archaeon": int((G.I_Archaea > G.I_Bacteria).sum())}
# bacterial controls: genuine bacteria-to-archaea identity
Bc = df[(df.label == "Bacteria") & ~df.index.isin(["3024410.26", "2080303.83"])]
R["bacterial_controls"] = {"n": len(Bc), "best_archaeal_quantiles": Bc.A_Archaea.quantile([0.5, 0.9, 0.99, 1]).round(4).to_dict(),
                           "arch_nearer": int((Bc.A_Archaea > Bc.A_Bacteria).sum()), "best_bacterial_median": float(Bc.A_Bacteria.median())}
# named genomes
names = ["3024410.26", "2080303.83", "2250530.17", "2830916.16", "1507183.4", "2691038.6", "35749.83", "2480821.142", "2014372.8", "3037984.259",
         "3045160.94", "2026764.511", "2234.7", "1915633.3"]
R["named"] = {g: {k: (v if not isinstance(v, float) else round(v, 4)) for k, v in df.loc[g].to_dict().items()} for g in names if g in df.index}
for g in names:
    if g in recs:
        R["named"][g]["top5_Archaea"] = recs[g]["top10_Archaea"][:5]; R["named"][g]["top5_Bacteria"] = recs[g]["top10_Bacteria"][:5]
        R["named"][g]["top3_Archaea_infold"] = recs[g]["top10_Archaea_infold"][:3]
# circularity: nearest archaeal excluding archaeal genomes that are themselves bacterial-nearer
flag = set(A[A.bact_nearer_whole].index)
for g in ("2830916.16", "2250530.17", "1507183.4"):
    if g in recs:
        clean = [x for x in recs[g]["top10_Archaea"] if x[1] not in flag]
        R["named"][g]["nearest_archaeal_excluding_flagged"] = clean[:2]
        R["named"][g]["top10_archaeal_all_flagged"] = len(clean) == 0
df.to_csv(os.path.join(OUT, "s3_own16s_exhaustive.tsv"), sep="\t")
json.dump(R, open(os.path.join(OUT, "s3_analyze.json"), "w"), indent=1, default=str)
print(json.dumps(R, indent=1, default=str)[:12000])
