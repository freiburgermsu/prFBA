"""Step-6 CheckM2 parity: comparisons added after the result (2026-12-28 ~11:20 PM CST), not criteria.

S3 (FF, recipe) against FF's own stock run; differences counted by column and in the two values the pipeline
uses (qc.parse_checkm2: the completeness of the model CheckM2 chose, and Contamination); the stock runs' DIAMOND
files by hash. Reads reports/step6_*.quality_report.tsv.gz (the stock reports were copied there from the gate
sample's .rf_merged and .rf_ffcheck runs). Writes result_step6_addendum.json.
"""
import csv, gzip, hashlib, json, sys

def load(a):
    with gzip.open(f"reports/step6_{a}.quality_report.tsv.gz", "rt") as f:
        return {r["Name"]: r for r in csv.DictReader(f, delimiter="\t")}

def used(r):
    c = r["Completeness_Specific"] if "specific" in r["Completeness_Model_Used"].lower() else r["Completeness_General"]
    return c, r["Contamination"]

R = {a: load(a) for a in ["S1", "S2", "S3", "FM_stock", "FF_stock"]}
cols = [c for c in next(iter(R["S1"].values())) if c != "Name"]
out = {"what": __doc__.strip().splitlines()[0], "pairs": []}
for a, b in [("S3", "FF_stock"), ("FF_stock", "FM_stock"), ("S3", "S1"), ("S1", "FM_stock"), ("S1", "S2")]:
    names = sorted(set(R[a]) | set(R[b]))
    per = {c: sum(R[a].get(n, {}).get(c) != R[b].get(n, {}).get(c) for n in names) for c in cols}
    rows = sum(any(R[a].get(n, {}).get(c) != R[b].get(n, {}).get(c) for c in cols) for n in names)
    u = [n.split("__")[-1] for n in names if used(R[a][n]) != used(R[b][n])]
    out["pairs"].append({"a": a, "b": b, "n": len(names), "rows_differ_any_column": rows,
                         "rows_differ_by_column": {c: k for c, k in per.items() if k},
                         "mags_differ_in_used_values": len(u), "mags": u})
run = sys.argv[1]
out["stock_diamond_sha256"] = {}
for tag, sfx in [("FM_stock", ".rf_merged"), ("FF_stock", ".rf_ffcheck")]:
    p = f"{run}{sfx}/recruit/qc/checkm2/out/diamond_output/DIAMOND_RESULTS.tsv"
    out["stock_diamond_sha256"][tag] = hashlib.sha256(open(p, "rb").read()).hexdigest()
out["note"] = ("S3's DIAMOND file was deleted with the raw outputs before this comparison, so S3 = FF_stock is shown "
               "on the reports only. The criteria's background line '4 of the 18 reports differ' (stock FF vs stock FM) "
               "was read off the first hunk of a truncated diff; the full count is the FF_stock/FM_stock pair here.")
json.dump(out, open("result_step6_addendum.json", "w"), indent=1)
for p in out["pairs"]:
    print(p["a"], "vs", p["b"], "rows:", p["rows_differ_any_column"], p["rows_differ_by_column"], "used:", p["mags_differ_in_used_values"])
