"""Numbers for the refine-first merge gate report (2026-12-27): per stage wall time, peak RSS and FM load for the
control (full recompute), the merged run (step 7 linked from production) and production, and the disk each run adds.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/gate_numbers.py [--json OUT]

Reads pipeline.json of the runs (stage wall_s, max_rss_gb), the lanes' rf_lane.timing.tsv (steps outside pipeline
run: GPU wait, reads, clearinghouse import) and du; writes nothing but OUT.
"""
import argparse
import csv
import json
import os
import subprocess

RUNS = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "runs"))
PROD = os.path.join(RUNS, "salterns_all", "R2_restored_D_shore.combined_031")
CTRL = os.path.join(RUNS, "salterns_rf", "R2_restored_D_shore.rf_control")
MERG = os.path.join(RUNS, "salterns_rf", "R2_restored_D_shore.rf")
STAGES = ("recruit", "recruit-qc", "fragments", "cluster", "greedy", "cluster-pool", "clearinghouse")
DIRS = ("recruit", "fragments", "clusters", "greedy", "pool", "clearinghouse")


def stages(run):
    st = json.load(open(os.path.join(run, "pipeline.json")))["stages"]
    return {s: {k: st[s].get(k) for k in ("status", "wall_s", "max_rss_gb", "started")} for s in STAGES if s in st}


def lane(run):
    p = os.path.join(run, "logs", "rf_lane.timing.tsv")
    if not os.path.isfile(p):
        return []
    # fixed field names: the control lane's header predates the load columns its later rows carry
    cols = ("step", "start", "end", "wall_s", "maxrss_kb", "rc", "load_start", "load_end")
    with open(p) as fh:
        rows = list(csv.reader(fh, delimiter="\t"))[1:]
    return [dict(zip(cols, r + [""] * (len(cols) - len(r)))) for r in rows if r]


def du_k(*paths):
    out = subprocess.run(["du", "-sk", *paths], capture_output=True, text=True).stdout.split("\n")
    return [int(x.split("\t")[0]) for x in out if x.strip()]


def disk(run, ref=None):
    """{dir: (apparent kB, new kB)}: new = blocks not shared with ref's same dir (du counts a linked inode once)."""
    res = {}
    for d in DIRS:
        p = os.path.realpath(os.path.join(run, d))
        if not os.path.isdir(p):
            continue
        app = int(subprocess.run(["du", "-sk", "--apparent-size", p], capture_output=True, text=True)
                  .stdout.split("\t")[0])
        new = du_k(p)[0]
        if ref:
            q = os.path.realpath(os.path.join(ref, d))
            if os.path.isdir(q) and q != p:
                new = du_k(q, p)[1]
        res[d] = (app, new)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    a = ap.parse_args()
    res = {"production": {"stages": stages(PROD), "disk": disk(PROD)},
           "control": {"stages": stages(CTRL), "lane": lane(CTRL), "disk": disk(CTRL)},
           "merged": {"stages": stages(MERG), "lane": lane(MERG), "disk": disk(MERG, PROD)}}
    for name, r in res.items():
        print(f"== {name}")
        for s, v in r["stages"].items():
            w = v.get("wall_s")
            print(f"  {s:14s} {v.get('status'):8s} {('%.1f min' % (w / 60)) if w else '':>10s} "
                  f"{(str(v.get('max_rss_gb')) + ' GB') if v.get('max_rss_gb') is not None else '':>9s} "
                  f"{v.get('started') or ''}")
        for row in r.get("lane", []):
            if row["step"] in ("gpu_wait", "reads_gpu", "reads_import", "ch_import", "ch_summarize",
                               "ch_poplar_skani", "steps7_ch") and row["rc"] == "0":
                print(f"  lane {row['step']:12s} {float(row['wall_s']) / 60:6.1f} min  rss "
                      f"{row['maxrss_kb'] or '-'} kB  load {row['load_start']} -> {row['load_end']}")
        tot_app = sum(x[0] for x in r["disk"].values())
        tot_new = sum(x[1] for x in r["disk"].values())
        print("  disk " + "; ".join(f"{d} {x[0] / 1e6:.2f}/{x[1] / 1e6:.2f} GB" for d, x in r["disk"].items())
              + f"; total apparent {tot_app / 1e6:.2f} GB, new {tot_new / 1e6:.2f} GB")
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
