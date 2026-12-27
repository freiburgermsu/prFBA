"""Time and disk of the remaining salterns samples (38 besides the gate; those with no added genome are not rerun) under the merge options, scaled per sample from production
(the refine-first merge gate, 2026-12-27).

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/project_38.py [--json OUT] [--refresh]

The gate sample R2_restored_D_shore was run twice with today's code: the control (everything recomputed, option B)
and the merged run (step-7 genomes linked from production, option A). Each other sample is scaled from its own
production measurements, not from 38 x the gate sample:
  - recruit + recruit-qc time: production's recruit-qc wall_s x (control / production for the gate sample);
  - reads on the GPU: the gate sample's 4.7 min (GPU map + import) x the sample's recruit/db size ratio;
  - step 7: production's fragments wall_s x (control or merged / production for the gate sample);
  - step 8: production's step-8 span (clusters/work: queries_contigs.fa written -> tophits.json written; production's
    cluster stage record was adopted and holds no wall time) x (control / production for the gate sample);
  - greedy + cluster-pool + clearinghouse: the control's 43.6 min x the sample's step-8 read PAF size ratio
    (production's records of these stages are a 12-20 rerun over saved tables, not compute times);
  - clearinghouse contig search on poplar: 4-9 min per sample in the gate (saved tables refused, the queries differ).
Disk (du, kB on disk): every output a run writes, by filesystem. Under A step 7 adds the merged run's share of
new blocks (0.69 of 16.94 GB for the gate sample); under B (and C written) the control's whole step 7. The other
stages are recomputed under every option. New outputs go to the filesystem of production's fragments (rf_lane.sh:
HOT defaults to it, which step-7 hard links need). The per-sample du of production is cached in OUT's directory
(production_per_sample.json; --refresh measures again). Reads only.
"""
import argparse
import csv
import datetime as dt
import json
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.abspath(os.path.join(HERE, "..", "..", "runs"))
PROD = os.path.join(RUNS, "salterns_all")
GATE = "R2_restored_D_shore"
CACHE = os.path.join(HERE, "gate_R2D", "production_per_sample.json")
#: taxfold's table of the 267 added genomes (read only): a sample with no kept added genome and none of the three
#: MAGs under the CheckM1 30% floor (Andrew 12-24) keeps its production outputs and is not rerun
KEEP = os.path.expanduser("~/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results/all39_keep.tsv")
FLOOR_SAMPLES = ("R2A_B_H2O", "SF2_B_H2O", "SF2_C_H2O")
DIRS = ("recruit", "fragments", "clusters", "greedy", "pool", "clearinghouse")


def du_k(p):
    out = subprocess.run(["du", "-sk", p], capture_output=True, text=True).stdout
    return int(out.split("\t")[0]) if out else 0


def fs_of(p):
    return subprocess.run(["df", "--output=target", p], capture_output=True, text=True).stdout.split("\n")[1].strip()


def step8_span_s(work):
    """Seconds from queries_contigs.fa written to tophits.json written (production's step 8)."""
    a = os.path.getmtime(os.path.join(work, "queries_contigs.fa"))
    b = os.path.getmtime(os.path.join(work, "tophits.json"))
    return b - a


def measure(sample):
    run = os.path.join(PROD, f"{sample}.combined_031")
    st = json.load(open(os.path.join(run, "pipeline.json")))["stages"]
    work = os.path.join(run, "clusters", "work")
    rec = {"sample": sample,
           "recruit_qc_s": st["recruit-qc"].get("wall_s"), "recruit_s": st["recruit"].get("wall_s"),
           "fragments_s": st["fragments"].get("wall_s"), "fragments_rss_gb": st["fragments"].get("max_rss_gb"),
           "step8_s": step8_span_s(work),
           "reads_paf_bytes": os.path.getsize(os.path.join(work, "reads.paf.gz")),
           "recruit_db_kb": du_k(os.path.join(run, "recruit", "db")),
           "fragments_fs": fs_of(os.path.realpath(os.path.join(run, "fragments"))),
           "du_kb": {d: du_k(os.path.realpath(os.path.join(run, d))) for d in DIRS}}
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args()
    samples = sorted(re.sub(r"\.combined_031$", "", x) for x in os.listdir(PROD) if x.endswith(".combined_031"))
    if os.path.isfile(CACHE) and not a.refresh:
        per = json.load(open(CACHE))
    else:
        per = {s: measure(s) for s in samples}
        with open(CACHE, "w") as fh:
            json.dump(per, fh, indent=1)
    g = per[GATE]
    gn = json.load(open(os.path.join(HERE, "gate_R2D", "gate_numbers.json")))

    def wall(run, stage):
        return gn[run]["stages"][stage]["wall_s"]

    # gate-sample ratios (today's code / production) and the control's own stage times
    r_recruit = (wall("control", "recruit") + wall("control", "recruit-qc")) / (g["recruit_s"] + g["recruit_qc_s"])
    r_frag_b = wall("control", "fragments") / g["fragments_s"]
    r_frag_a = wall("merged", "fragments") / g["fragments_s"]
    r_step8 = wall("control", "cluster") / g["step8_s"]
    post8 = sum(wall("control", s) for s in ("greedy", "cluster-pool", "clearinghouse"))
    reads_s = 232.8 + 39.7 + 2.8           # merged lane: reads_gpu + reads_import + reads_job
    skani_s = (245 + 525) / 2              # poplar contig search, the two gate lanes
    # disk ratios (new kB / production kB, gate sample)
    def lane_du(run):
        rows = {}
        p = os.path.join(RUNS, "salterns_rf", f"{GATE}.{run}", "logs", "rf_lane.du.tsv")
        for line in open(p).read().splitlines()[1:]:
            w, b, k = line.split("\t")
            rows[os.path.basename(w)] = int(k)
        return rows
    du_m, du_c = lane_du("rf"), lane_du("rf_control")
    rd = g["du_kb"]
    ratio = {"frag_a": du_m["fragments"] / rd["fragments"], "frag_b": du_c["fragments"] / rd["fragments"],
             "post8": sum(du_c[d] for d in ("clusters", "greedy", "pool", "clearinghouse"))
             / sum(rd[d] for d in ("clusters", "greedy", "pool", "clearinghouse")),
             "run_dir": du_c[f"{GATE}.rf_control"] / rd["recruit"]}
    ch_search_kb = du_c["ch_search"]
    added = {}
    with open(KEEP) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["keep"] == "True":
                added[r["sample"]] = added.get(r["sample"], 0) + 1
    not_rerun = [s for s in samples if s != GATE and not added.get(s) and s not in FLOOR_SAMPLES]
    out = {"not_rerun": not_rerun, "added_per_sample": added, "ratios": {"recruit": r_recruit, "frag_b": r_frag_b, "frag_a": r_frag_a, "step8": r_step8,
                      "disk": ratio}, "samples": {}, "totals": {}}
    tot = {}
    for s in samples:
        if s == GATE or s in not_rerun:
            continue
        p = per[s]
        sc_reads = p["recruit_db_kb"] / g["recruit_db_kb"]
        sc_post = p["reads_paf_bytes"] / g["reads_paf_bytes"]
        t_common = ((p["recruit_s"] or 0) + p["recruit_qc_s"]) * r_recruit + reads_s * sc_reads \
            + p["step8_s"] * r_step8 + post8 * sc_post + skani_s
        t = {"A": t_common + p["fragments_s"] * r_frag_a, "B": t_common + p["fragments_s"] * r_frag_b}
        fs = p["fragments_fs"]
        d_common = {"/": p["du_kb"]["recruit"] * ratio["run_dir"],
                    fs: sum(p["du_kb"][d] for d in ("clusters", "greedy", "pool", "clearinghouse")) * ratio["post8"]
                    + ch_search_kb + p["recruit_db_kb"] * (du_c["reads_route"] / g["recruit_db_kb"])}
        d = {"A": dict(d_common), "B": dict(d_common)}
        d["A"][fs] += p["du_kb"]["fragments"] * ratio["frag_a"]
        d["B"][fs] += p["du_kb"]["fragments"] * ratio["frag_b"]
        reads_db = p["recruit_db_kb"] * (du_c["reads_route"] / g["recruit_db_kb"])
        out["samples"][s] = {"time_s": t, "disk_kb": d, "fs": fs, "reads_route_kb": reads_db,
                             "peak_rss_gb_step8": 54}
        for o in ("A", "B"):
            tot.setdefault(o, {"time_s": 0, "disk_kb": {}})
            tot[o]["time_s"] += t[o]
            for k, v in d[o].items():
                tot[o]["disk_kb"][k] = tot[o]["disk_kb"].get(k, 0) + v
        tot.setdefault("reads_route_kb", {})
        tot["reads_route_kb"][fs] = tot["reads_route_kb"].get(fs, 0) + reads_db
    out["totals"] = tot
    print(f"ratios (gate sample, today / production): recruit {r_recruit:.2f}, step 7 B {r_frag_b:.2f} "
          f"A {r_frag_a:.2f}, step 8 {r_step8:.2f}; disk step 7 A {ratio['frag_a']:.3f} B {ratio['frag_b']:.3f}, "
          f"steps 8+ {ratio['post8']:.2f}")
    print(f"not rerun (no added genome, no floor MAG): {', '.join(not_rerun) or 'none'}; "
          f"rerun: {len(out['samples'])} samples")
    for o in ("A", "B"):
        print(f"option {o}: {tot[o]['time_s'] / 3600:.1f} lane-hours for {len(out['samples'])} samples; disk "
              + ", ".join(f"{k} {v / 1e6:.0f} GB" for k, v in sorted(tot[o]["disk_kb"].items())))
    print("  of which reads_route (step-6 read DB copy + calls): "
          + ", ".join(f"{k} {v / 1e6:.0f} GB" for k, v in sorted(tot["reads_route_kb"].items())))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
