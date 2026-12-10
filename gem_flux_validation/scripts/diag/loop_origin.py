#!/usr/bin/env python
"""Where the main run's ATP loops come from.

For every distinct gated model of a run (score.model_gates), load the saved final model, switch
off the reactions the glucose gapfill added to it (rows' gapfill.new_rxn and gapfill.sinks),
and rerun the scorer's sanity gate (phenotype_arm.sanity_gate: biomass and ATP on water and
protons alone). Reversals the gapfiller opened are left open, which can only allow more flux,
so a model that makes no ATP with the added reactions off had a loop-free ATP-corrected draft
and its loop needs at least one gapfilled reaction. Reported in the paper's gate sentences.

Run under the pins: PYTHONPATH=<ModelSEEDpy c2e31a0> python scripts/diag/loop_origin.py
Writes <run>/loop_origin.json."""
import argparse
import glob
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import gf_core as G  # noqa: E402  (puts phenotype_arm on sys.path)
import score as S  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=os.path.join(HERE, "..", "..", "data", "main"))
    args = ap.parse_args()
    import cobra
    import phenotype_arm as pa
    assert G.REPO, "gf_core did not resolve the repository"
    out, seen = [], set()
    for f in sorted(glob.glob(os.path.join(args.run, "rows", "*.json"))):
        r = json.load(open(f))
        for arm, a in r["arms"].items():
            dig = a.get("model")
            if not dig or dig not in r["models"]:
                continue
            rec = r["models"][dig]
            ok, why = S.model_gates(rec)
            key = (r["template"], dig)
            if ok:
                continue
            if key in seen:
                for o in out:
                    if (o["template"], o["digest"]) == key:
                        o["cells"].append([r["genome_id"], arm])
                continue
            seen.add(key)
            with gzip.open(os.path.join(args.run, "models", f"{r['template']}_{dig}.json.gz"),
                           "rt") as fh:
                m = cobra.io.model_from_dict(json.load(fh))
            m.solver = "gurobi"
            g0 = pa.sanity_gate(m)
            gf = rec["gapfill"]
            added = [x + "0" for x in gf["new_rxn"]] + list(gf["sinks"])
            absent = [x for x in added if x not in m.reactions]
            with m:
                for rid in added:
                    if rid in m.reactions:
                        m.reactions.get_by_id(rid).bounds = (0, 0)
                g1 = pa.sanity_gate(m)
            out.append({"template": r["template"], "digest": dig, "why": why,
                        "cells": [[r["genome_id"], arm]],
                        "atp_final": g0["empty_atp"], "biomass_final": g0["empty_biomass"],
                        "atp_without_added": g1["empty_atp"],
                        "biomass_without_added": g1["empty_biomass"],
                        "n_added": len(added), "n_added_absent": len(absent),
                        "n_reversed_left_open": len(gf.get("reversed_applied") or [])})
            print(json.dumps({k: out[-1][k] for k in ("template", "digest", "atp_final",
                                                       "atp_without_added")}), flush=True)
    tol = 1e-6
    is_truth = lambda o: any(a == "truth" for _, a in o["cells"])  # noqa: E731
    summ = {"n_models": len(out),
            "n_cells": sum(len(o["cells"]) for o in out),
            "n_loop_needs_added": sum(1 for o in out if o["atp_final"] > tol
                                      and o["atp_without_added"] <= tol
                                      and o["biomass_without_added"] <= tol),
            "n_truth_models": sum(1 for o in out if is_truth(o)),
            "n_truth_loop_needs_added": sum(1 for o in out if is_truth(o) and o["atp_final"] > tol
                                            and o["atp_without_added"] <= tol
                                            and o["biomass_without_added"] <= tol),
            "models": out}
    json.dump(summ, open(os.path.join(args.run, "loop_origin.json"), "w"), indent=1)
    print({k: v for k, v in summ.items() if k != "models"})


if __name__ == "__main__":
    main()
