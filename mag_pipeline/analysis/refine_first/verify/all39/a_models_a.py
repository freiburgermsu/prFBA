"""How much the added genomes depend on which model CheckM2 chose, and where this run and production score the same contigs differently. -> model_choice.tsv, selfcheck_differences.tsv"""
import glob, json, re
from collections import Counter
import recount_a as R
T = lambda n: R.rows(f"{R.ME}/{n}.tsv"); O = R.OUT; X = {(x["sample"], x["bin"]): x for x in T("added")}; C = {(c["sample"], c["bin"]): c for c in T("candidates")}; out = []; qc = {}
def q(s, z, k):
    if (s, z, k) not in qc: qc[s, z, k] = {r["mag"].split("__", 1)[1]: r for r in R.rows(f"{O}/{s}/run/F1.{z}/iter{k}/qc/qc.tsv")}
    return qc[s, z, k]
for (s, b), x in X.items():
    c = C[s, re.sub("_sub$", "", b)]; k = int(c["accepted_iteration"]); a, e = q(s, c["set"], 0)[c["bin"]], q(s, c["set"], k)[c["bin"]]; oth = lambda r: float(r["checkm2_general_completeness" if r["checkm2_model"] == "specific" else "checkm2_specific_completeness"]); trimmed = b.endswith("_sub") and x["hash"] != c["hash"]
    out.append(dict(sample=s, bin=b, trimmed=trimmed, bp=x["bp"], accepted_iteration=k, model_before=a["checkm2_model"], comp_before=a["checkm2_completeness"], other_model_before=oth(a), cont_before=a["checkm2_contamination"], gunc_before=a["gunc_pass"], model=e["checkm2_model"], comp=e["checkm2_completeness"], other_model=oth(e), cont=e["checkm2_contamination"], comp_of_pick=x["comp"], passed_before=c["keep0"], model_changed=a["checkm2_model"] != e["checkm2_model"], other_model_below_50=oth(e) < 50,
        passes_only_through_model_change=c["keep0"] == "False" and a["checkm2_model"] != e["checkm2_model"] and float(e["checkm2_completeness"]) >= 50 and (float(e["checkm2_general_completeness"]) if a["checkm2_model"] == "general" else float(e["checkm2_specific_completeness"])) < 50))
R.write("model_choice", out); print("added", len(out), "| model changed between raw and refined bin", sum(r["model_changed"] for r in out), "| the other model says < 50:", sum(r["other_model_below_50"] for r in out), "by model", Counter(r["model"] for r in out if r["other_model_below_50"]), "| pass only because the model changed", sum(r["passes_only_through_model_change"] for r in out)); [print("  ", r) for r in out if r["passes_only_through_model_change"]]
print("before refinement: passed", sum(r["passed_before"] == "True" for r in out), "failed", sum(r["passed_before"] == "False" for r in out))
f2p = [c for c in C.values() if c["keep0"] == "False" and c["keep"] == "True"]; w = Counter()
for c in f2p: w["+".join(n for n, t in (("contamination", float(c["cont0"]) >= 10), ("GUNC", c["gunc0"] != "True"), ("completeness", float(c["comp0"]) < 50)) if t)] += 1
print("what the fail-to-pass candidates failed on before", dict(w))
# production's kept MAGs, the same question
n = o = 0
for d in sorted({s for s, _ in C}):
    P = f"{R.PROD}/{d}.combined_031"; acc = json.load(open(f"{P}/refine_state.json"))["accepted"]; t = {}
    for r in R.rows(f"{P}/final/refine_summary.tsv"):
        if r["keep_final"] != "1": continue
        k = acc[r["mag"]]; t[k] = t.get(k) or {y["mag"]: y for y in R.rows(f"{P}/iter{k}/qc/qc.tsv")}; y = t[k][r["mag"]]; n += 1; o += min(float(y["checkm2_general_completeness"]), float(y["checkm2_specific_completeness"])) < 50
print("production's kept MAGs with the other model < 50:", o, "of", n)
big = sorted(out, key=lambda r: -int(r["bp"]))[:6]; print("largest added", [(r["sample"], r["bin"], r["bp"], r["comp_of_pick"]) for r in big])
# self check
S = [];
for s in sorted({s for s, _ in C}):
    for r in R.rows(f"{O}/{s}/eval/self_check.tsv"):
        a, b = abs(float(r["comp_here"]) - float(r["comp_production"])), abs(float(r["cont_here"]) - float(r["cont_production"]))
        if a > 1 or b > .5 or r["contigs_equal"] == "False" or r["keep_production"] != r["keep_here"]: S.append(r)
R.write("selfcheck_differences", S); print(len(S)); [print("  ", list(r.values())) for r in S]
