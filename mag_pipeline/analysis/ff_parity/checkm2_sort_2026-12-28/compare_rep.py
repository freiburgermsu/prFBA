"""Compare the replication arms (VALIDATION_CRITERIA_REPLICATION.md) and write result_replication.{json,txt}.

  ~/Documents/py_venv/bin/python compare_rep.py ARMS_REP.json OUT_PREFIX

"Equal" is the same rows: the report's lines, header included, as sorted lists. Reads only.
"""
import json
import os
import sys

import compare as c


def main():
    arms = json.load(open(sys.argv[1]))
    pre = sys.argv[2]
    missing = [a for a, f in arms.items() if not os.path.isfile(os.path.join(f, "quality_report.tsv"))]
    if missing:
        sys.exit(f"no quality_report.tsv for {missing}: nothing written")
    pairs = [("R1", "R2", "R-L: listing order fixed (FM, two file systems)"),
             ("R3", "R1", "R-C: machine-independent with the recipe (FF against FM)"),
             ("R1", "stock", "descriptive: the recipe against the lane's stock report (production's settings)")]
    out = dict(arms=arms, pairs=[])
    for a, b, what in pairs:
        r = c.compare(a, b, arms[a], arms[b])
        r["what"] = what
        out["pairs"].append(r)
    p = {(r["a"], r["b"]): r for r in out["pairs"]}
    out["criteria"] = {k: p[ab]["content_equal"] and all(p[ab]["chunks"]["files_equal"])
                       and p[ab]["chunks"]["n_a"] == p[ab]["chunks"]["n_b"] > 0
                       for k, ab in (("R-L", ("R1", "R2")), ("R-C", ("R3", "R1")))}
    out["machine_independent_on_this_sample"] = all(out["criteria"].values())
    json.dump(out, open(pre + ".json", "w"), indent=1)
    with open(pre + ".txt", "w") as fh:
        for k, v in out["criteria"].items():
            fh.write(f"criterion {k}: {'PASS' if v else 'FAIL'}\n")
        fh.write(f"machine-independent on this sample: {out['machine_independent_on_this_sample']}\n")
        for r in out["pairs"]:
            fh.write(f"\n{r['a']} vs {r['b']} ({r['what']}): same rows {r['content_equal']} (bytes {r['bytes_equal']}); "
                     f"rows {r['n_a']}/{r['n_b']}; rows differing {r['rows_differ']}; model changed {r['model_changed']}; "
                     f"chunk files equal {sum(r['chunks']['files_equal'])}/{len(r['chunks']['files_equal'])}, "
                     f"chunk genome sets equal {sum(r['chunks']['genome_sets_equal'])}/{len(r['chunks']['genome_sets_equal'])}\n")
            fh.write("  max |diff|: " + ", ".join(f"{k} {v:g}" for k, v in r["max_abs_diff"].items() if v) + "\n")
            fh.write(f"  threshold crossings: {len(r['threshold_crossings'])}"
                     + "".join(f"\n    {x['name']}: {x['a']} -> {x['b']}" for x in r["threshold_crossings"]) + "\n")
    print(open(pre + ".txt").read())


if __name__ == "__main__":
    main()
