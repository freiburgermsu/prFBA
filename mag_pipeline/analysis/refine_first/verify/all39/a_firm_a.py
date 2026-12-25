"""Species calls under other skani limits, genomes close to a limit, production MAGs under the CheckM1 >= 30 rule. -> near_limits.tsv, skani_limits.tsv"""
import os
from collections import Counter, defaultdict
import recount_a as R
T = lambda n: R.rows(f"{R.ME}/{n}.tsv"); X, C = T("added"), T("checks"); G = T("genomes"); out = []
S = sorted({x["sample"] for x in X} | {g["sample"] for g in G}); pr = {}
for s in S:
    P = f"{R.PROD}/{s}.combined_031"; pr[s] = {r["mag"]: r for r in R.rows(f"{P}/final/refine_summary.tsv")}
kh = defaultdict(set); [kh[g["sample"]].add(g["hash"]) for g in G if g["arm"] == "R0"]; sk = {}
for s in S:
    d = {}
    for r in R.rows(f"{R.ME}/skani/{s}.tsv"):
        a, b = (os.path.basename(r[k])[:-3] for k in ("Ref_file", "Query_file"))
        if a != b: d.setdefault((min(a, b), max(a, b)), []).append((float(r["ANI"]), max(float(r["Align_fraction_ref"]), float(r["Align_fraction_query"]))))
    sk[s] = d
for ani in (94, 95, 96):
    for af in (20, 50, 70):
        ex = dup = fl = 0
        for x in X:
            s, h = x["sample"], x["hash"]; hit = {o for (a, b), v in sk[s].items() if h in (a, b) and any(i >= ani and f >= af for i, f in v) for o in (b if a == h else a,)}; ex += bool(hit & kh[s]); add = {y["hash"] for y in X if y["sample"] == s and y["hash"] != h}; dup += bool(hit & add); fl += not hit & kh[s] and bool(hit - kh[s] - add or x["holds_failed"])
        out.append(dict(ani=ani, af=af, added_matching_a_kept_mag=ex, added_matching_another_added=dup, rescued=fl, new=len(X) - ex - fl)); print(out[-1])
R.write("skani_limits", out); print("closest added genome to a kept MAG (any AF >= 3):", sorted(((float(x["best_ani_to_kept"]), x["af_at_best_ani"], x["sample"], x["bin"]) for x in X), reverse=True)[:5])
n = [dict(x, why=";".join(w for w, t in (("completeness < 52", float(x["comp"]) < 52), ("contamination > 9", float(x["cont"]) > 9), ("GUNC CSS >= 0.44", R.num(x["css"]) >= .44)) if t)) for x in X]; n = [x for x in n if x["why"]]; R.write("near_limits", n, ["sample", "bin", "cls", "bp", "comp", "cont", "css", "why"]) if False else None
import csv
with open(f"{R.ME}/near_limits.tsv", "w") as o: w = csv.DictWriter(o, ["sample", "bin", "cls", "bp", "comp", "cont", "css", "why"], delimiter="\t", extrasaction="ignore", lineterminator="\n"); w.writeheader(); w.writerows(n)
print("near a limit:", len(n), Counter(x["why"] for x in n)); [print("  ", x["sample"], x["bin"], x["cls"], x["comp"], x["cont"], x["css"], x["why"]) for x in n]
low = [(s, m, r["checkm1_completeness_final"], r["checkm2_completeness_final"]) for s in S for m, r in pr[s].items() if r["keep_final"] == "1" and r["checkm1_completeness_final"] and float(r["checkm1_completeness_final"]) < 30]; no = sum(r["keep_final"] == "1" and not r["checkm1_completeness_final"] for s in S for r in pr[s].values()); print("kept production MAGs with CheckM1 < 30:", low, "without a CheckM1 value:", no)
c = defaultdict(lambda: [0, 0, 0]);
for r in C: c[r["check"]][0] += int(r["ok"]); c[r["check"]][1] += int(r["of"]); c[r["check"]][2] += r["equal"] == "True"
[print(f"{v[0]}/{v[1]} ({v[2]} samples) {k}") for k, v in c.items()]
