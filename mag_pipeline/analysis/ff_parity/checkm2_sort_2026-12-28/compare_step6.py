"""Compare the step-6 arms (VALIDATION_CRITERIA_STEP6.md) and write result_step6.{json,txt}; also step 6's gate
decision per MAG under each report (before values from before_after.tsv, limits from gate.json). Reads only.

  ~/Documents/py_venv/bin/python compare_step6.py ARMS_STEP6.json OUT_PREFIX
"""
import csv
import json
import os
import sys

import compare as c


def gate_rows(report, before, lim):
    r = c.report(report)
    out = {}
    for m, b in before.items():
        if m not in r or b["completeness_before"] == "":
            continue
        model = b["checkm2_model"]
        ca = float(r[m]["Completeness_Specific" if model == "specific" else "Completeness_General"])
        ka = float(r[m]["Contamination"])
        dc, dk = ca - float(b["completeness_before"]), ka - float(b["contamination_before"])
        out[m] = dict(completeness_after=ca, contamination_after=ka, d_completeness=round(dc, 2),
                      d_contamination=round(dk, 2),
                      reverted=dc < -lim["max_completeness_drop"] or dk > lim["max_contamination_rise"])
    return out


def main():
    arms = json.load(open(sys.argv[1]))
    pre = sys.argv[2]
    before = {r["mag"]: r for r in csv.DictReader(open(arms.pop("before_after")), delimiter="\t")}
    lim = json.load(open(arms.pop("gate")))["gate"]
    out = dict(arms=arms, gate_limits=lim, pairs=[])
    for a, b, what in [("S1", "S2", "S-L"), ("S3", "S1", "S-C"), ("S1", "FM_stock", "recipe vs production (FM stock)"),
                       ("FF_stock", "FM_stock", "the known difference")]:
        r = c.compare(a, b, arms[a], arms[b])
        r["what"] = what
        out["pairs"].append(r)
    p = {(r["a"], r["b"]): r for r in out["pairs"]}
    out["criteria"] = {k: p[ab]["content_equal"] and all(p[ab]["chunks"]["files_equal"]) and p[ab]["chunks"]["n_a"] > 0
                       for k, ab in (("S-L", ("S1", "S2")), ("S-C", ("S3", "S1")))}
    g = {a: gate_rows(arms[a], before, lim) for a in arms}
    out["gate"] = g
    out["gate_decisions_differ_from_FM_stock"] = {a: sorted(m for m in g[a] if g[a][m]["reverted"] != g["FM_stock"][m]["reverted"])
                                                  for a in arms}
    json.dump(out, open(pre + ".json", "w"), indent=1)
    with open(pre + ".txt", "w") as fh:
        for k, v in out["criteria"].items():
            fh.write(f"criterion {k}: {'PASS' if v else 'FAIL'}\n")
        for r in out["pairs"]:
            fh.write(f"\n{r['a']} vs {r['b']} ({r['what']}): same rows {r['content_equal']} (bytes {r['bytes_equal']}); "
                     f"rows differing {r['rows_differ']}; DIAMOND file equal {all(r['chunks']['files_equal'])}\n")
            fh.write("  max |diff|: " + ", ".join(f"{k} {v:g}" for k, v in r["max_abs_diff"].items() if v) + "\n")
        fh.write("\nstep-6 gate, MAGs reverted under each report: "
                 + "; ".join(f"{a}: {sorted(m for m in g[a] if g[a][m]['reverted'])}" for a in arms) + "\n")
        fh.write("gate decisions that differ from FM stock (production): " + json.dumps(out["gate_decisions_differ_from_FM_stock"]) + "\n")
        fh.write("\ncontamination rise per reverted-or-close MAG (d_contamination by report):\n")
        for m in sorted(g["FM_stock"]):
            ds = {a: g[a][m]["d_contamination"] for a in arms if m in g[a]}
            if max(ds.values()) > 0.5 or any(g[a][m]["reverted"] for a in arms if m in g[a]):
                fh.write(f"  {m}: " + ", ".join(f"{a} {v:+.2f}" for a, v in ds.items()) + "\n")
    print(open(pre + ".txt").read())


if __name__ == "__main__":
    main()
