"""Causes of the differing values, a test that the comparison sees changed values, and how firm the counts are. Reads the tables of recount_a.py -> diff_causes.tsv, firmness.json"""
import csv, json, os, re, shutil, statistics as st, sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
import recount_a as R
ME = R.ME; T = lambda n: R.rows(f"{ME}/{n}.tsv"); G, D, C, P, X, A, F = T("genomes"), T("diff"), T("candidates"), T("picks"), T("added"), T("arms"), T("fates")
# ---- 1. differing values: the exact number before rounding, from the two-decimal tool values
out = []
for d in D:
    s, col = d["sample"], d["column"]
    if d["table"] == "arms": v = [Fr(g["comp" if col.startswith("comp") else "cont"]) for g in G if g["sample"] == s and g["arm"] == d["key"]]; x = sum(v) / len(v)
    else:
        z = d["key"].split("|")[1]; v = sorted(Fr(c["cont"]) - Fr(c["cont0"]) for c in C if c["sample"] == s and c["set"] == z); m = len(v) // 2; x = v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2
    tie = (x * 1000).denominator == 1 and abs(x * 1000) % 10 == 5
    out.append(dict(d, exact_value=float(x), n=len(v), exact_third_decimal_is_a_5_and_nothing_follows=tie, cause="UNEXPLAINED" if not tie else "exact half; numpy rounds by x100 and round-half-even, Python rounds the stored binary value; the medians are the same number" if "median" in col else "exact half; pandas' mean and a plain Python sum differ in the last binary digit, one lands just below the half, the other on or above it")); print(out[-1])
R.write("diff_causes", out)
# ---- 2. does the comparison see a change? one value changed in every column of a copy of one sample
real, tmp = R.OUT, f"{ME}/mutation"; s = "R2A_B_D1"; shutil.rmtree(tmp, ignore_errors=True)
mine = {k: [r for r in T(k) if r["sample"] == s] for k in ("arms", "genomes", "fates", "refinement", "candidates", "picks")}
files = ("eval/arms.tsv", "eval/genomes.tsv", "eval/fates.tsv", "eval/refinement.tsv", "arm/F1/candidates.tsv", "arm/F1_das/picks.tsv")
for f in files: os.makedirs(os.path.dirname(f"{tmp}/{s}/{f}"), exist_ok=True); shutil.copy(f"{real}/{s}/{f}", f"{tmp}/{s}/{f}")
R.OUT = tmp; base, _ = R.compare(s, mine); seen = tried = 0; missed = []
for f in files:
    p = f"{tmp}/{s}/{f}"; t = R.rows(p); keep = open(p).read(); keys = {"arms": ("arm",), "genomes": ("arm", "bin"), "fates": ("arm", "mag"), "refinement": ("arm", "set"), "candidates": ("set", "bin"), "picks": ("bin",)}[os.path.basename(f)[:-4]]
    for c in t[0]:
        if c == "sample" or c in keys: continue
        q = [dict(r) for r in t]; v = q[-1][c]
        try: q[-1][c] = str(float(v) + .01)
        except ValueError: q[-1][c] = {"True": "False", "False": "True"}.get(v, v + "x")
        with open(p, "w", newline="") as o: w = csv.DictWriter(o, t[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(q)
        e, _ = R.compare(s, mine); tried += 1; ok = len(e) > len(base); seen += ok
        if not ok: missed.append(f"{f}:{c}")
    open(p, "w").write(keep)
R.OUT = real; shutil.rmtree(tmp); print("mutation test:", seen, "of", tried, "changed values seen; not seen:", missed)
# ---- 3. how firm the counts are
k0 = {(c["sample"], c["set"], c["bin"]): c for c in C}; add = [p for p in P if p["keep"] == "True"]; src = Counter("score store (trimmed pick)" if p["trimmed"] == "True" else "iteration 0: qc.tsv, confirmed by the score store" if p["accepted_iteration"] == "0" else "later iteration: qc.tsv and trajectory.tsv only" for p in add)
print("where the scores of the added genomes come from", dict(src))
near = [x for x in X if float(x["comp"]) < 52 or float(x["cont"]) > 9]; print("added within 2 points of completeness 50 or 1 point of contamination 10:", len(near)); print("completeness 50-51:", sum(float(x["comp"]) < 51 for x in X), "css >= 0.44:", sum(R.num(x["css"]) >= .44 for x in X))
sc = [r for s in sorted({a["sample"] for a in A}) for r in R.rows(f"{real}/{s}/eval/self_check.tsv")]; eq = [r for r in sc if r["contigs_equal"] == "True"]; dc = [abs(float(r["comp_here"]) - float(r["comp_production"])) for r in eq]; dk = [abs(float(r["cont_here"]) - float(r["cont_production"])) for r in eq]
print("self check, MAGs with equal contigs:", len(eq), "of", len(sc), "| completeness differs in", sum(x > 1e-9 for x in dc), "max", max(dc), "> 1 point:", sum(x > 1 for x in dc), "| contamination differs in", sum(x > 1e-9 for x in dk), "max", max(dk))
print("holds a failed MAG or shares its species:", Counter(x["cls"] for x in X), "| any bp in kept MAGs:", sum(int(x["bp_in_kept_mags"]) > 0 for x in X))
print("added genome with ANI >= 95 to a kept MAG but AF < 50:", [(x["sample"], x["bin"], x["cls"], x["best_af_to_kept_at_ani95"]) for x in X if x["best_af_to_kept_at_ani95"]])
print("sizes of added genomes (kb): min", min(int(x["bp"]) for x in X) / 1e3, "median", st.median(int(x["bp"]) for x in X) / 1e3, "< 500 kb:", sum(int(x["bp"]) < 5e5 for x in X)); cm, ct = [float(x["comp"]) for x in X], [float(x["cont"]) for x in X]; print("median completeness / contamination", st.median(cm), st.median(ct))
pf = [c for c in C if c["keep0"] == "True" and c["keep"] == "False"]; print("pass to fail", len(pf)); [print("  ", c["sample"], c["bin"], c["comp0"], c["cont0"], c["gunc0"], "->", c["comp"], c["cont"], c["gunc"], c["status"]) for c in pf]
print("max_iter:", [(c["sample"], c["bin"], c["keep"]) for c in C if c["status"] == "MAX_ITER"]); print("status:", Counter(c["status"] for c in C)); print("candidates smaller than 250 kb after refinement:", sum(int(c["bp"]) < 250000 for c in C), "| added < 250 kb:", sum(int(x["bp"]) < 250000 for x in X))
print("R2_A_D2 rescued:", [(x["bin"], x["cls"], x["holds_failed"]) for x in X if x["sample"] == "R2_A_D2"])
json.dump(dict(score_source=src, near_limits=len(near), mutation=[seen, tried, missed]), open(f"{ME}/firmness.json", "w"), indent=1)
