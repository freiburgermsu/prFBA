"""compare.py DIR: PLAN.md criteria C1-C3 and the reported effects, from DIR/{fm_stored,ff_stored,G1..G4}.json. Writes result.json."""
import json
import os
import sys

D = sys.argv[1]
H = {k: json.load(open(os.path.join(D, f"{k}.json"))) for k in ("fm_stored", "ff_stored", "G1_fm_stock", "G2_ff_stock", "G3_fm_sorted", "G4_ff_sorted")}


def diff(a, b):
    fa, fb = H[a]["files"], H[b]["files"]
    keys = sorted(set(fa) | set(fb))
    d = [k for k in keys if fa.get(k) != fb.get(k)]
    return {"files": len(keys), "differing": d, "gene_counts_equal": H[a]["gene_counts"] == H[b]["gene_counts"],
            "equal": not d and H[a]["gene_counts"] == H[b]["gene_counts"]}


def table(k):
    rows = H[k]["maxcss"]
    hdr = rows[0].split("\t")
    return hdr, {r.split("\t")[0]: dict(zip(hdr, r.split("\t"))) for r in rows[1:]}


def css_changes(a, b):
    _, ta = table(a)
    _, tb = table(b)
    out = []
    for g in sorted(set(ta) | set(tb)):
        ra, rb = ta.get(g, {}), tb.get(g, {})
        if ra != rb:
            out.append({"genome": g, a: {c: ra.get(c) for c in ("clade_separation_score", "contamination_portion", "pass.GUNC")},
                        b: {c: rb.get(c) for c in ("clade_separation_score", "contamination_portion", "pass.GUNC")},
                        "pass_flip": ra.get("pass.GUNC") != rb.get("pass.GUNC")})
    return out


res = {"C1_G1_eq_fm_stored": diff("G1_fm_stock", "fm_stored"), "C2_G2_eq_ff_stored": diff("G2_ff_stock", "ff_stored"),
       "C3_G3_eq_G4": diff("G3_fm_sorted", "G4_ff_sorted"),
       "reported": {"G3_vs_fm_stored": diff("G3_fm_sorted", "fm_stored"), "G4_vs_ff_stored": diff("G4_ff_sorted", "ff_stored"),
                    "fm_stored_vs_ff_stored": diff("fm_stored", "ff_stored"),
                    "maxcss_changes_G3_vs_fm_stored": css_changes("fm_stored", "G3_fm_sorted"),
                    "maxcss_changes_fm_vs_ff_stored": css_changes("fm_stored", "ff_stored")}}
res["C1"], res["C2"], res["C3"] = (res[k]["equal"] for k in ("C1_G1_eq_fm_stored", "C2_G2_eq_ff_stored", "C3_G3_eq_G4"))
json.dump(res, open(os.path.join(D, "result.json"), "w"), indent=1)
for k in ("C1", "C2", "C3"):
    print(k, res[k])
r = res["reported"]
print("G3 vs FM stored: differing", len(r["G3_vs_fm_stored"]["differing"]), "files;", len(r["maxcss_changes_G3_vs_fm_stored"]), "maxCSS rows changed;",
      sum(x["pass_flip"] for x in r["maxcss_changes_G3_vs_fm_stored"]), "pass flips")
print("FM stored vs FF stored: differing", r["fm_stored_vs_ff_stored"]["differing"])
