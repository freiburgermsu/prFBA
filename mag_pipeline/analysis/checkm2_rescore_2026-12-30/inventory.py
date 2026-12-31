"""Read-only inventory of the stored CheckM2 outputs behind the 39 adopted runs (38 salterns_rf/<S>.rf_merged and
production's SF2_C_D1.combined_031): for each, the stage, the folder that holds it, what it contains, and the machine that
made it with the record that shows it. Writes inventory.tsv and inventory.json beside this script. Opens no file for
writing outside this folder.

Run: ~/Documents/py_venv/bin/python mag_pipeline/analysis/checkm2_rescore_2026-12-30/inventory.py
"""
import collections
import glob
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(PKG, "runs")
RF = os.path.join(RUNS, "salterns_rf")
PROD = os.path.join(RUNS, "salterns_all")

# How each kind of source was made (records, not guesses):
HOST = {
    "production_refine": ("FM", "salterns_all refine lanes ran as FM user units (refine_lane.sh); Andrew's option C "
                                "kept TF out of refine (runs/ORCHESTRATOR_TODO.md, 12-10 12:40 PM entry)"),
    "rf_prep_refine": ("FM", "salterns_rf/prep_all_2026-12-28/driver.log: one FM driver for all 38 preps "
                             "(its memory guard reads 215 GB available, FM's figure)"),
    "rf_step6_qc": ("FM", "step 6 (recruit, recruit-qc) runs on FM in every lane; the FF split leaves it to FM and "
                          "each pull checks 'step 6 equal' (ff_split_accepted_2026-12-28, ff_widen_2026-12-28 rf_ff.log)"),
    "rf_pool_qc": ("FM", "the pool (cluster-pool: CheckM2 + GUNC) runs on FM; the FF split mounts CheckM2's and GUNC's "
                         "envs empty and each pull checks 'no pool or clearinghouse on FF'"),
    "production_step6_qc": ("FM", "production step 6 ran in the FM step-7/8 lane (magp-s78 units)"),
    "production_pool_qc": ("FM", "production pool QC ran in the FM greedy redo lanes (magp-greedyL2-lanes)"),
}


def first_log_time(d):
    """The first time stamp of the CheckM2 log beside the output. Production's iteration 0 (<S>.combined_031/iter0) is
    hard-linked from the base run <S>/iter0, whose folder keeps the log: the base's log is read when its report is the
    same file."""
    p = os.path.join(d, "checkm2.log")
    if not os.path.isfile(p):
        m = re.search(r"/salterns_all/([^/]+)\.combined_031/iter0/qc/checkm2$", d)
        base = os.path.join(PROD, m.group(1), "iter0", "qc", "checkm2") if m else None
        rep = os.path.join(d, "out", "quality_report.tsv")
        if base and os.path.isfile(os.path.join(base, "out", "quality_report.tsv")) and os.path.isfile(rep) \
                and os.path.samefile(rep, os.path.join(base, "out", "quality_report.tsv")):
            p = os.path.join(base, "checkm2.log")
    if not os.path.isfile(p):
        return None
    with open(p, errors="replace") as fh:
        m = re.match(r"\[([^\]]+)\]", fh.readline())
    return m.group(1) if m else None


def describe(d, inp):
    """d: the checkm2 folder; inp: the folder of FASTAs it was run on (iteration and step-6 QC: qc/input; pool QC:
    pool/cluster_bins). Step-6 and pool QC call qc.run_checkm2 directly, so they have no qc_input_stamp.json."""
    rep = os.path.join(d, "out", "quality_report.tsv")
    st = os.path.join(d, "qc_input_stamp.json")
    rec = {"dir": os.path.realpath(d), "exists": os.path.isdir(d),
           "report_rows": (sum(1 for _ in open(rep)) - 1) if os.path.isfile(rep) else None,
           "stamp_created": None, "stamp_mags": None, "log_first_time": first_log_time(d),
           "input_dir": os.path.realpath(inp),
           "input_fastas": len(glob.glob(os.path.join(inp, "*.fa"))) if os.path.isdir(inp) else None,
           "protein_files": os.path.isdir(os.path.join(d, "out", "protein_files")),
           "recipe_record": os.path.isfile(os.path.join(d, "checkm2_recipe.json"))}
    if os.path.isfile(st):
        s = json.load(open(st))
        rec["stamp_created"], rec["stamp_mags"] = s.get("created"), len(s.get("mags") or [])
    return rec


def adopted_runs():
    runs = sorted(glob.glob(os.path.join(RF, "*.rf_merged")))
    out = [(os.path.basename(r).split(".")[0], r, "rf_merged") for r in runs]
    out.append(("SF2_C_D1", os.path.join(PROD, "SF2_C_D1.combined_031"), "production"))
    return out


rows = []
for sample, run, kind in adopted_runs():
    for it in sorted(glob.glob(os.path.join(run, "iter*")), key=lambda p: int(p.rsplit("iter", 1)[1])):
        name = os.path.basename(it)
        mf = os.path.join(it, "MERGED_FROM.json")
        src = os.path.realpath(json.load(open(mf))["source"]) if os.path.isfile(mf) else os.path.realpath(it)
        made = "rf_prep_refine" if ".rf_prep/" in src + "/" else "production_refine"
        r = describe(os.path.realpath(os.path.join(src, "qc", "checkm2")), os.path.join(src, "qc", "input"))
        rows.append(dict(sample=sample, adopted_run=os.path.basename(run), stage=name, source=made, **r))
    for stage, sub, inp in (("step6_qc", "recruit", "recruit/qc/input"), ("pool_qc", "pool", "pool/cluster_bins")):
        made = ("rf_" if kind == "rf_merged" else "production_") + stage
        r = describe(os.path.join(run, sub, "qc", "checkm2"), os.path.join(run, inp))
        rows.append(dict(sample=sample, adopted_run=os.path.basename(run), stage=stage, source=made, **r))
for r in rows:
    r["host"], r["host_record"] = HOST[r["source"]]

cols = ["sample", "adopted_run", "stage", "source", "host", "exists", "report_rows", "stamp_mags", "stamp_created",
        "log_first_time", "input_fastas", "protein_files", "recipe_record", "dir", "input_dir"]
with open(os.path.join(HERE, "inventory.tsv"), "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
by = collections.Counter((r["source"], r["host"]) for r in rows)
summary = {
    "samples": len({r["sample"] for r in rows}), "outputs": len(rows),
    "distinct_folders": len({r["dir"] for r in rows}),
    "by_source": {f"{s} ({h})": n for (s, h), n in sorted(by.items())},
    "missing_or_empty": [(r["sample"], r["stage"]) for r in rows if not r["exists"] or not r["report_rows"]],
    "no_input_fastas": [(r["sample"], r["stage"]) for r in rows if r["exists"] and not r["input_fastas"]],
    "input_vs_report_mismatch": [(r["sample"], r["stage"], r["input_fastas"], r["report_rows"]) for r in rows
                                 if r["input_fastas"] and r["report_rows"] is not None
                                 and r["input_fastas"] != r["report_rows"]],
    "stamp_vs_report_mismatch": [(r["sample"], r["stage"], r["stamp_mags"], r["report_rows"]) for r in rows
                                 if r["stamp_mags"] is not None and r["report_rows"] is not None
                                 and r["stamp_mags"] != r["report_rows"]],
    "no_stamp_by_stage": dict(collections.Counter(r["stage"] if r["stage"].endswith("_qc") else "iteration"
                                                  for r in rows if r["exists"] and r["stamp_created"] is None)),
    "no_log": [(r["sample"], r["stage"]) for r in rows if r["exists"] and r["log_first_time"] is None],
    "report_rows_total": sum(r["report_rows"] or 0 for r in rows),
    "with_recipe_record": sum(r["recipe_record"] for r in rows),
    "hosts": sorted({r["host"] for r in rows}), "host_records": {k: v[1] for k, v in HOST.items()},
}
json.dump({"summary": summary, "rows": rows}, open(os.path.join(HERE, "inventory.json"), "w"), indent=1)
print(json.dumps(summary, indent=1)[:4000])
