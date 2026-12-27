"""skeptic2: specific EC-set F1 pairs and Archaeoglobi fold membership quoted by the claims."""
import json, os, random
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
d = json.load(open(os.path.join(SR, "_cache_panel_ec.json")))
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
E = lambda g: set(d[g]["ec"])
f1 = lambda a, b: round(2 * len(E(a) & E(b)) / (len(E(a)) + len(E(b))), 4)
pairs = [("3037984.259", "3024410.26"), ("3045160.94", "3024410.26"), ("3037984.259", "3107054.7"), ("3045160.94", "3107054.7"),
         ("2026764.511", "2080303.83"), ("2250530.17", "2234.7"), ("2250530.17", "1507183.4"), ("2250530.17", "1621989.13"), ("1507183.4", "2234.7"),
         ("2830916.16", "1507183.4"), ("2830916.16", "2234.7")]
R = {"pairs": {f"{a} vs {b}": f1(a, b) for a, b in pairs}}
# random archaea vs the Bathyarchaeia truths, to calibrate 'bacterial-like' F1
random.seed(11)
arc = [g for g in pe if pe[g]["domain"] == "Archaea" and g in d]
bac = [g for g in pe if pe[g]["domain"] == "Bacteria" and g in d]
for t in ("3037984.259", "3045160.94"):
    xa = sorted(f1(t, b) for b in random.sample(arc, 300)); xb = sorted(f1(t, b) for b in random.sample(bac, 300))
    R[f"calib_{t}"] = {"archaea_median": xa[150], "archaea_p90": xa[270], "bacteria_median": xb[150], "bacteria_p90": xb[270]}
ag = sorted(g for g in pe if pe[g].get("class") == "Archaeoglobi")
f2 = [f for f in plan["folds"] if f["fold"] == 2][0]
refs2 = set(map(str, f2["reference_genomes"]))
gfold = {g: f["fold"] for f in plan["folds"] for g in f["test_genomes"]}
R["archaeoglobi"] = {"n_class_Archaeoglobi": len(ag), "fold2_refs": sum(g in refs2 for g in ag),
                     "fold_of_each": {g: (gfold.get(g), pe[g].get("species")) for g in ag},
                     "fold2_n_ref_arc": f2.get("n_reference_arc"), "fold2_arc_refs_counted": sum(pe[g]["domain"] == "Archaea" for g in refs2 if g in pe),
                     "2234.7_in_fold2_refs": "2234.7" in refs2}
R["fold_of"] = {g: gfold.get(g) for g in ("2250530.17", "2830916.16", "1507183.4", "3037984.259", "3045160.94", "3024410.26", "2080303.83", "2026764.511", "3107054.7")}
json.dump(R, open(os.path.join(OUT, "e2_pairs.json"), "w"), indent=1)
print(json.dumps(R, indent=1))
