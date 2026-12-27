"""skeptic2: circularity check. Nearest archaeal 16S of the class-(ii) sources after excluding every archaeal-labelled
genome whose own 16S is bacterial-nearer (s3), and which bacteria are the nearest 'bacterial' 16S of the 41 flagged archaea."""
import json, os
import edlib, pandas as pd
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
seqs = json.load(open(os.path.join(SR, "panel_md5_seq.json")))
df = pd.read_csv(os.path.join(OUT, "s3_own16s_exhaustive.tsv"), sep="\t", dtype={"genome": str, "A_Archaea_g": str, "A_Bacteria_g": str}).set_index("genome")
A = df[df.label == "Archaea"]
flag = set(A[A.A_Bacteria > A.A_Archaea].index)
def ident(a, b):
    x, y = seqs[pe[a]["md5"]], seqs[pe[b]["md5"]]
    q, t = (x, y) if len(x) <= len(y) else (y, x)
    return round(1 - edlib.align(q, t, mode="HW", task="distance")["editDistance"] / len(q), 4)
arc = [g for g in pe if pe[g]["domain"] == "Archaea"]
R = {"n_flagged_archaea": len(flag)}
for g in ("2830916.16", "2250530.17", "1507183.4"):
    xs = sorted(((ident(g, h), h) for h in arc if h != g and h not in flag), reverse=True)[:3]
    R[g] = {"nearest_archaeal_excluding_flagged": [(v, h, pe[h].get("species"), pe[h].get("class")) for v, h in xs],
            "vs_A_fulgidus_2234.7": ident(g, "2234.7"), "nearest_bacterial": (df.loc[g].A_Bacteria, df.loc[g].A_Bacteria_g, pe[df.loc[g].A_Bacteria_g]["species"])}
# what are the flagged archaea's nearest bacteria? are any of them the two archaeal-16S bacteria?
F = A.loc[sorted(flag)]
R["flagged_nearest_bacterium_is_arch16S_bacterium"] = sorted(F[F.A_Bacteria_g.isin(["3024410.26", "2080303.83"])].index)
b1 = json.load(open(os.path.join(OUT, "b1_bench.json")))
wb = set(b1["wrong_both"]["src_list"])
R["wrong_both_flagged_whose_nearest_bacterium_is_arch16S_bacterium"] = sorted(set(R["flagged_nearest_bacterium_is_arch16S_bacterium"]) & wb)
R["flagged_nearest_bacteria"] = {g: (F.loc[g].A_Bacteria, F.loc[g].A_Bacteria_g, pe[F.loc[g].A_Bacteria_g]["species"], F.loc[g].A_Archaea) for g in F.index}
json.dump(R, open(os.path.join(OUT, "s4_circular.json"), "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in R.items() if k != "flagged_nearest_bacteria"}, indent=1, default=str))
