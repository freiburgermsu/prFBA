"""Mechanism check, part 7: approximate EC F1 between truth genomes and candidate references (panel EC cache,
plain set F1, not the benchmark's arm output), and the deployments' MiDAS-archaeal ASVs that held a bacterial
genome without the filter."""
import json, os, random
import pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "mechanism")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
d = json.load(open(os.path.join(SR, "_cache_panel_ec.json")))
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
gfold = {g: f["fold"] for f in plan["folds"] for g in f["test_genomes"]}
E = lambda g: set(d[g]["ec"])
f1 = lambda a, b: round(2 * len(E(a) & E(b)) / (len(E(a)) + len(E(b))), 4)
pairs = {"class_i": [("3037984.259", "3024410.26", "dropped bacterial rank-1 (answer before)"),
                     ("3037984.259", "3107054.7", "kept archaeal hit below the floor"),
                     ("3045160.94", "3024410.26", "dropped bacterial rank-1 (answer before)"),
                     ("3045160.94", "3107054.7", "kept archaeal hit below the floor"),
                     ("2026764.511", "2080303.83", "dropped bacterial rank-1 (answer before)"),
                     ("2026764.511", "2586965.4", "kept archaeal hit below the floor (Nanobdella)")],
         "class_ii": [("2250530.17", "1507183.4", "dropped archaeal rank-1 (answer before)"),
                      ("2250530.17", "1621989.13", "bacterial answer after (V3-V4)"),
                      ("2250530.17", "2234.7", "Archaeoglobus fulgidus (not hit: its 16S is archaeal)"),
                      ("2830916.16", "1507183.4", "dropped archaeal rank-1 (answer before)"),
                      ("2830916.16", "1156395.6", "bacterial answer after (V3-V4)"),
                      ("1507183.4", "2234.7", "the dropped rank-1 vs Archaeoglobus fulgidus")]}
res = {k: [{"truth": a, "ref": b, "what": w, "ec_f1": f1(a, b), "ref_species": pe[b]["species"], "ref_fold_as_test": gfold.get(b)}
           for a, b, w in v] for k, v in pairs.items()}
random.seed(1729)
bac = [g for g in pe if pe[g]["domain"] == "Bacteria" and g in d]
res["random_bacteria_baseline"] = {}
for a in ("3037984.259", "3045160.94", "2026764.511", "2250530.17", "2830916.16"):
    xs = sorted(f1(a, b) for b in random.sample(bac, 300))
    res["random_bacteria_baseline"][a] = {"median": xs[150], "p90": xs[270]}
for dep in ("codif", "emilykin"):
    t = pd.read_csv(os.path.join(OUT, f"deploy_{dep}_annotated.tsv"), sep="\t", dtype=str, keep_default_na=False)
    t["share"] = t.share.astype(float)
    A = t[t.midas_domain == "Archaea"]
    hb = A.sel_domains_role_nofilter.str.contains("Bacteria")
    ha = A.sel_domains_after.str.contains("Bacteria")
    res[f"{dep}_midas_archaea"] = {"asvs": int(len(A)), "share": round(float(A.share.sum()), 4),
                                   "decision_Archaea": int((A.domain == "Archaea").sum()),
                                   "held_bacterial_genome_without_filter": int(hb.sum()), "their_share": round(float(A.share[hb].sum()), 6),
                                   "hold_bacterial_genome_with_filter": int(ha.sum()),
                                   "answered_without": int((A.answered_nofilter == "True").sum()), "answered_with": int((A.answered_after == "True").sum())}
json.dump(res, open(os.path.join(OUT, "ec_f1_and_deploy_extra.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
