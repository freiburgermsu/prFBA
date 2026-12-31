"""PLAN.md P1-P3 for I1 (FM) and I2 (FF), and the DIAMOND sha256 (reported only). Writes result.json."""
import gzip
import json
import os
import sys

W, OUT = sys.argv[1:3]
HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "..", "diamond_ff_2026-12-29", "e2e", "E2_fm.quality_report.tsv.gz")
REF_DIAMOND = open(os.path.join(HERE, "..", "diamond_ff_2026-12-29", "e2e", "E2_fm.diamond_sha256.txt")).read().split()[0]
ref = gzip.open(REF, "rt").read().splitlines()
want = "\n".join([ref[0], *sorted(ref[1:], key=lambda r: r.split("\t")[0])]) + "\n"
REAL_L3 = {"I1_fm": 16777216, "I2_ff": 33554432}
res = {"reference": "diamond_ff_2026-12-29/e2e/E2_fm.quality_report.tsv.gz", "arms": {}}
for arm, l3 in REAL_L3.items():
    d = os.path.join(W, arm)
    got = open(os.path.join(d, "out", "quality_report.tsv")).read()
    rows = got.splitlines()[1:]
    rec = json.load(open(os.path.join(d, "checkm2_recipe.json")))
    env = rec.get("env", {})
    p3 = (rec.get("recipe") == 1 and env.get("L3SHIM_BYTES") == "16777216"
          and "l3shim" in os.path.basename(env.get("LD_PRELOAD", "").split(":")[0])
          and env.get("TF_ENABLE_ONEDNN_OPTS") == "0" and env.get("ONEDNN_MAX_CPU_ISA") == "AVX2"
          and rec.get("machine", {}).get("l3_bytes") == l3 and rec.get("rows_sorted") is True)
    dia = open(os.path.join(d, "diamond_sha256.txt")).read().split()[0]
    a = {"P1_report_equals_reference_sorted": got == want,
         "P2_rows_in_name_order": [r.split("\t")[0] for r in rows] == sorted(r.split("\t")[0] for r in rows),
         "P3_recipe_record": p3, "rows": len(rows), "machine": rec.get("machine"),
         "diamond_sha256_equals_E2": dia == REF_DIAMOND, "diamond_sha256": dia}
    if not a["P1_report_equals_reference_sorted"]:
        a["rows_differing"] = sorted(set(want.splitlines()) ^ set(got.splitlines()))[:20]
    a["pass"] = all(a[k] for k in ("P1_report_equals_reference_sorted", "P2_rows_in_name_order", "P3_recipe_record"))
    res["arms"][arm] = a
res["pass"] = all(a["pass"] for a in res["arms"].values())
json.dump(res, open(OUT, "w"), indent=1)
for arm, a in res["arms"].items():
    print(f"{arm}: P1 {a['P1_report_equals_reference_sorted']}, P2 {a['P2_rows_in_name_order']}, P3 {a['P3_recipe_record']}, "
          f"DIAMOND = E2 {a['diamond_sha256_equals_E2']}, l3 {a['machine'] and a['machine'].get('l3_bytes')} -> {'PASS' if a['pass'] else 'FAIL'}")
print("ALL PASS" if res["pass"] else "NOT PASSED")
