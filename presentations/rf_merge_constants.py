#!/usr/bin/env python
"""Snapshot of the refine-first merge's checks behind the full deck's s18n_rf_merge slide (make_deck.py D["rfm"]).

The records are the MAG pipeline session's, in mag_pipeline/analysis/refine_first_merge (note for the slides:
VALIDATION_FOR_PAPER_AND_SLIDES.md); they stay when the raw validation runs are deleted. The spot checks of the
samples merged so far are read from the run folders (runs/salterns_rf/<sample>.rf_merged/logs/spot.json), and so are the
merged set's genome counts. Two comparisons need the gate sample's full rebuild (.rf_control_pinned): the reused genomes byte
for byte, and the clearinghouse's read tables. They were made on 2026-12-28 and are not computed again, because that run is
to be deleted; a frozen copy is gate_R2D/rf_merge_constants_2026-12-28.json. The change of the step-8 contig map by one more
reference is counted by contig name (gate_R2D/raw_run_residue_more.json): the map names contigs by their place in the pool, so a
line-by-line count (12%) also counts renumbered contigs. Run it again when more samples have finished, then
make_deck.py.

    ~/Documents/py_venv/bin/python presentations/rf_merge_constants.py
"""
import csv
import filecmp
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "rf_merge_constants.json")
PIPE = os.path.join(os.path.dirname(HERE), "mag_pipeline")
REC = os.path.join(PIPE, "analysis", "refine_first_merge")
RUNS = os.path.join(PIPE, "runs")


def j(*p):
    with open(os.path.join(REC, *p)) as fh:
        return json.load(fh)


def tables(name):
    """(tables equal, tables compared, the row about the step-7 genomes) of one run-against-run comparison."""
    r = j("gate_R2D", name)["results"]
    t = [x for x in r if x["table"] != "fragments/synth genomes" and x["status"] != "missing"]
    return {x["table"]: x for x in t}, next(x for x in r if x["table"] == "fragments/synth genomes")


def against_rebuild():
    """The final merged run's reused genomes and production's read tables, each against the gate sample's full rebuild."""
    g = "R2_restored_D_shore"
    prod, full, lane = (os.path.join(RUNS, x) for x in (f"salterns_all/{g}.combined_031", f"salterns_rf/{g}.rf_control_pinned",
                                                        f"salterns_rf/{g}.rf_merged"))
    if not all(os.path.isdir(x) for x in (prod, full, lane)):
        return None
    synth = [os.path.relpath(f, lane) for f in glob.glob(os.path.join(lane, "fragments", "synth", "*.json"))]
    link = [f for f in synth if os.path.exists(os.path.join(prod, f)) and os.path.samefile(os.path.join(prod, f), os.path.join(lane, f))]
    same = [f for f in link if filecmp.cmp(os.path.join(lane, f), os.path.join(full, f), shallow=False)]
    reads = {}
    for t in ("profile_gtdb_r232.tsv", "profile_joint.tsv", "read_taxonomy.tsv"):
        a, b = ([ln.replace(d, "") for ln in open(os.path.join(d, "clearinghouse", "reads", t))] for d in (prod, full))
        reads[t] = {"rows": len(a) - 1, "rows_rebuild": len(b) - 1, "differ": len(set(a) - set(b)), "differ_rebuild": len(set(b) - set(a))}
    return {"linked": len(link), "byte_identical": len(same), "read_tables": reads}


def merged_set():
    """KEEP and HQ genomes after the merge, with the 30% CheckM1 floor, from every sample's refine_summary.tsv."""
    def rows(d):
        with open(os.path.join(d, "final", "refine_summary.tsv")) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def keep(r):
        return r["keep_final"] == "1" and float(r["checkm1_completeness_final"]) >= 30
    o = dict.fromkeys(("before", "before_hq", "after", "after_hq", "added", "added_keep", "added_hq", "now_pass", "merged_samples"), 0)
    prod = sorted(glob.glob(os.path.join(RUNS, "salterns_all", "*.combined_031")))
    prod = [d for d in prod if os.path.exists(os.path.join(d, "final", "refine_summary.tsv"))]
    merged = {os.path.basename(d).split(".")[0]: d for d in glob.glob(os.path.join(RUNS, "salterns_rf", "*.rf_merged"))}
    if len(prod) != 39 or len(merged) != 38:
        return None
    for d in prod:
        old = {r["mag"]: keep(r) for r in rows(d)}
        o["before"] += sum(old.values())
        o["before_hq"] += sum(keep(r) and r["hq_final"] == "1" for r in rows(d))
        m = merged.get(os.path.basename(d).split(".")[0])
        o["merged_samples"] += bool(m)
        for r in rows(m or d):
            k, new = keep(r), "__rf." in r["mag"]
            hq = k and r["hq_final"] == "1"
            o["after"] += k
            o["after_hq"] += hq
            o["added"] += new
            o["added_keep"] += new and k
            o["added_hq"] += new and hq
            o["now_pass"] += k and not new and not old.get(r["mag"])
    return o


def main():
    pin, g_pin = tables("pinned_vs_production.json")
    one, _ = tables("control_vs_production.json")
    _, g_link = tables("merged_vs_control.json")
    lane, g_lane = tables("lane_vs_pinned_reuse.json")
    n = lambda t: t["n_a"]                                                                       # noqa: E731
    contigs = j("gate_R2D", "raw_run_residue_more.json")["J_contig_map_by_name"]
    assert contigs["raw_only_prod"] == one["clusters/work/contigs.paf.gz"]["only_a"]      # the same two runs
    labels, proj = j("header_pass", "totals.json"), j("gate_R2D", "project_38.json")
    last = json.load(open(OUT)) if os.path.exists(OUT) else {}
    spots = last.get("spot", {})
    with open(os.path.join(REC, "per_sample_totals", "per_sample_totals.json")) as fh:
        tot = json.load(fh)["total"]
    sys.path.insert(0, os.path.dirname(PIPE))
    from mag_pipeline import adopted
    acts = {"withdraw": 0, "trim": 0}
    for f in glob.glob(os.path.join(RUNS, "salterns_rf", "*.rf_plan", "actions.tsv")):
        with open(f) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                acts[r["action"]] += 1
    final, mags = last.get("final_run") or against_rebuild() or j("gate_R2D", "rf_merge_constants_2026-12-28.json")["final_run"], merged_set() or last["mags"]
    for f in sorted(glob.glob(os.path.join(PIPE, "runs", "salterns_rf", "*.rf_merged", "logs", "spot.json"))):
        with open(f) as fh:
            r = json.load(fh)
        spots[f.split(os.sep)[-3].split(".")[0]] = {
            "n": r["n"], "equal": sum(x["status"] == "equal" for x in r["keys"]), "linked": r["n_linked"], "recorded": r["recorded"]}
    out = {
        "gate_sample": "R2_restored_D_shore",
        "pinned": {"tables": len(pin), "equal": sum(x["status"] == "equal" for x in pin.values()),
                   "references": n(pin["clusters/work/targets.tsv"]), "contig_map": n(pin["clusters/work/contigs.paf.gz"]),
                   "read_map": n(pin["clusters/work/reads.paf.gz"]), "read_calls": n(pin["recruit/read_assignments.parquet"]),
                   "greedy_clusters": n(pin["greedy/clusters.tsv"]), "clearinghouse_calls": n(pin["clearinghouse/contig_calls.tsv"]),
                   "genomes": g_pin["masked"]["n"], "genomes_equal_masked": g_pin["masked"]["masked_equal"]},
        "one_more_reference": {"references": one["clusters/work/targets.tsv"]["n_b"], "equal": sum(x["status"] == "equal" for x in one.values()),
                               "tables": len(one), "contig_map_share": contigs["named_only_prod"] / contigs["lines_prod"],
                               "contigs_changed": contigs["contigs_lines_differ"], "contigs_with_hits": contigs["contigs_with_hits_in_both"],
                               "credit_rows": one["greedy/mag_credit.tsv"]["only_a"], "credit_rows_of": n(one["greedy/mag_credit.tsv"]),
                               "calls": one["clearinghouse/contig_calls.tsv"]["only_a"], "calls_of": n(one["clearinghouse/contig_calls.tsv"])},
        "reuse": {"shared": g_link["both"], "linked": g_link["b_reused"], "equal_masked": g_link["masked"]["masked_equal"]},
        "lane": {"tables": len(lane), "equal": sum(x["status"] == "equal" for x in lane.values()), "genomes": g_lane["both"],
                 "genomes_equal_masked": g_lane["masked"]["masked_equal"]},
        "labels": {k: labels[k] for k in ("built", "equal", "skipped", "other", "samples", "name_same", "name_descendant",
                                          "name_placeholder", "name_other", "name_ancestor", "name_unknown", "domain_moves")},
        "added": {"genomes": sum(proj["added_per_sample"].values()), "samples": sum(v > 0 for v in proj["added_per_sample"].values()),
                  "samples_all": len(proj["added_per_sample"]) + len(proj["not_rerun"])},
        "final_run": final, "mags": mags, "bins": acts,
        # production against the 39 current runs (per_sample_totals, 2026-12-29)
        "totals": {k: [tot["prod_" + k], tot["rf_" + k]] for k in ("mags", "mags_hq", "greedy_genomes", "pooled", "pooled_hq",
                                                                   "a1_contigs", "a1_pairs", "ch_contigs", "ch_contig_calls")},
        "gate_mags": {"before": 38, "unchanged": 32, "trimmed": 4, "withdrawn": 2, "added": 5, "after": 41, "source": "GATE_R2D_REPORT.md"},
        "spot": spots}
    m, g = out["mags"], out["gate_mags"]
    assert m["before"] + m["added_keep"] + m["now_pass"] == m["after"] and m["added"] == out["added"]["genomes"]
    assert g["unchanged"] + g["trimmed"] + g["withdrawn"] == g["before"] and g["before"] - g["withdrawn"] + g["added"] == g["after"]
    assert sum(labels["domain_moves"].values()) == labels["domain_changed"]
    assert (m["after"], m["after_hq"]) == (adopted.TOTALS["pool_mags"], adopted.TOTALS["pool_mags_hq"]) == (tot["rf_mags"], tot["rf_mags_hq"])
    assert len(adopted.ADOPTED) == 39 and len(spots) == out["added"]["samples"]
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: v for k, v in out.items()}, indent=1))


if __name__ == "__main__":
    main()
