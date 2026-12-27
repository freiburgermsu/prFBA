"""skeptic2: is the genome CONTENT of the 16S-discordant genomes of their labelled domain? Plain EC-set F1
(panel EC cache) of each target against every other panel genome; domain make-up of the EC-nearest neighbours,
calibrated on random archaeal and bacterial controls."""
import json, os, random
import numpy as np, scipy.sparse as sp
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
d = json.load(open(os.path.join(SR, "_cache_panel_ec.json")))
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
G = sorted(g for g in pe if g in d)
print("genomes with EC", len(G), "of", len(pe))
ecs = sorted({e for g in G for e in d[g]["ec"]}); ix = {e: i for i, e in enumerate(ecs)}
rows, cols = [], []
for r, g in enumerate(G):
    for e in set(d[g]["ec"]):
        rows.append(r); cols.append(ix[e])
M = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(len(G), len(ecs)))
n = np.asarray(M.sum(1)).ravel()
gi = {g: i for i, g in enumerate(G)}
dom = np.array([pe[g]["domain"] for g in G])
b1 = json.load(open(os.path.join(OUT, "b1_bench.json")))
targets = {"3024410.26": "bact_label_arch16S_classi", "2080303.83": "bact_label_arch16S_classi",
           "2250530.17": "arch_label_classii_src", "2830916.16": "arch_label_classii_src",
           "1507183.4": "arch_label_classii_rank1", "2691038.6": "arch_label_classii_hit", "35749.83": "arch_label_classii_hit", "2480821.142": "arch_label_classii_hit",
           "3037984.259": "classi_truth", "3045160.94": "classi_truth", "2026764.511": "classi_truth", "3107054.7": "classi_kept_archaeal"}
for g in b1["wrong_both"]["src_list"]:
    targets.setdefault(g, "wrong_both_src")
random.seed(7)
for g in random.sample([g for g in G if pe[g]["domain"] == "Archaea" and g not in targets], 60):
    targets[g] = "control_archaea_random"
for g in random.sample([g for g in G if pe[g]["domain"] == "Bacteria" and g not in targets], 60):
    targets[g] = "control_bacteria_random"
res = {}
for g, why in targets.items():
    if g not in gi:
        res[g] = {"why": why, "note": "no EC record"}; continue
    i = gi[g]
    inter = np.asarray((M[i] @ M.T).todense()).ravel()
    f1 = 2 * inter / (n[i] + n)
    f1[i] = -1
    order = np.argsort(-f1)
    top10 = order[:10]; top25 = order[:25]
    res[g] = {"why": why, "label": pe[g]["domain"], "species": pe[g].get("species"), "phylum": pe[g].get("phylum"), "n_ec": int(n[i]),
              "top10_archaea": int((dom[top10] == "Archaea").sum()), "top25_archaea": int((dom[top25] == "Archaea").sum()),
              "nearest": [(G[j], pe[G[j]]["domain"], pe[G[j]].get("species"), round(float(f1[j]), 3)) for j in order[:5]],
              "best_archaea_f1": round(float(f1[dom == "Archaea"].max()), 3), "best_bacteria_f1": round(float(f1[dom == "Bacteria"].max()), 3),
              "mean_top10_f1_archaea": round(float(np.sort(f1[dom == "Archaea"])[-10:].mean()), 3),
              "mean_top10_f1_bacteria": round(float(np.sort(f1[dom == "Bacteria"])[-10:].mean()), 3)}
summ = {}
for why in sorted(set(targets.values())):
    xs = [r for r in res.values() if r.get("why") == why and "top10_archaea" in r]
    summ[why] = {"n": len(xs), "top10_archaea_dist": sorted(r["top10_archaea"] for r in xs),
                 "content_archaeal(top10_arch>=6)": sum(r["top10_archaea"] >= 6 for r in xs)}
json.dump({"summary": summ, "per_genome": res}, open(os.path.join(OUT, "e1_ec.json"), "w"), indent=1)
print(json.dumps(summ, indent=1))
for g, r in res.items():
    if not r["why"].startswith("control") and r["why"] != "wrong_both_src":
        print(g, r["why"], r.get("species"), r.get("n_ec"), "top10A", r.get("top10_archaea"), "bestA", r.get("best_archaea_f1"), "bestB", r.get("best_bacteria_f1"), r.get("nearest", [])[:3])
