#!/usr/bin/env python
"""Summarise the truth-only pilot (pilot.py rows) per template x gapfill medium: gate passes,
growth on the gapfill medium, Biolog positives per prefix, ATP-media positives, sinks added
and timing. Writes <pilot>/pilot_summary.json and prints a table."""
import argparse
import collections
import json
import os
import statistics


def rng(xs):
    xs = list(xs)
    return [min(xs), max(xs)] if xs else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", default=os.path.join(os.path.dirname(__file__), "..", "data", "pilot"))
    args = ap.parse_args()
    rows = [json.loads(l) for l in open(os.path.join(args.pilot, "pilot_rows.jsonl"))]
    grp = collections.defaultdict(list)
    for r in rows:
        grp[(r["template"], r["gf_medium"])].append(r)
    out = {}
    for (tk, gfm), rs in sorted(grp.items()):
        ok = [r for r in rs if r.get("status") == "ok"]
        gate = [r for r in ok if r["sanity_gate"]["pass"]]
        grow = [r for r in ok if r["growth"]["gf_medium"] > 0]
        usable = [r for r in ok if r["sanity_gate"]["pass"] and r["growth"]["gf_medium"] > 0
                  and not r["gapfill"].get("error") and r["gs_atp_post"].get("empty", 0) <= 1e-6]
        bio = {p: rng(sum(1 for v in r["biolog"][p].values() if v > 0) for r in usable)
               for p in ("Carbon", "Nitrogen", "Phosphate", "Sulfate")} if usable else {}
        out[f"{tk}|{gfm}"] = {
            "n": len(rs), "n_ok": len(ok), "n_gate_pass": len(gate), "n_grow_gf_medium": len(grow),
            "n_usable": len(usable),
            "failed": {r["genome_id"]: {"gate": r["sanity_gate"], "growth": r["growth"],
                                        "gs_atp_empty": r["gs_atp_post"].get("empty"),
                                        "n_functions": r.get("n_functions"),
                                        "n_gapfill": r["gapfill"]["n_new_rxn"]}
                       for r in ok if r not in usable},
            "errors": {r["genome_id"]: r.get("error") for r in rs if r.get("status") != "ok"},
            "biolog_positive_range_usable": bio,
            "core_atp_positive_range": rng(sum(1 for k, v in r["core_atp"].items()
                                               if k != "empty" and v > 1e-6) for r in ok),
            "gs_atp_post_positive_range_usable": rng(sum(1 for k, v in r["gs_atp_post"].items()
                                                         if k != "empty" and v > 1e-6)
                                                     for r in usable),
            "sinks": dict(collections.Counter(s for r in ok for s in r["gapfill"].get("sinks", []))),
            "n_gapfill_range": rng(r["gapfill"]["n_new_rxn"] for r in ok),
            "t_total_median": statistics.median(r["t"]["total"] for r in ok) if ok else None,
            "t_gapfill_range": rng(r["t"]["gapfill"] for r in ok),
            "t_atp_correct_range": rng(r["t"]["atp_correct"] for r in ok),
        }
    json.dump(out, open(os.path.join(args.pilot, "pilot_summary.json"), "w"), indent=1)
    for k, v in out.items():
        print(k, {x: v[x] for x in ("n", "n_ok", "n_gate_pass", "n_grow_gf_medium", "n_usable",
                                    "biolog_positive_range_usable", "core_atp_positive_range",
                                    "gs_atp_post_positive_range_usable", "sinks",
                                    "n_gapfill_range", "t_total_median")})
        for g, f in v["failed"].items():
            print("   failed", g, f)
        for g, e in v["errors"].items():
            print("   error", g, e)


if __name__ == "__main__":
    main()
