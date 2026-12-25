#!/usr/bin/env python
"""Controls of the nine-reaction tests: the repeated A9/A10 builds must equal the December 22 ones."""
import json, os, glob
for ctl, refs in (("A9_ctl9", ["A9"]), ("A10_ctl9", ["A10", "A10_arch"])):
    for p in sorted(glob.glob(f"data/arms/{ctl}/*.json")):
        u = os.path.basename(p); q = next(f"data/arms/{r}/{u}" for r in refs if os.path.exists(f"data/arms/{r}/{u}"))
        a, b = json.load(open(p)), json.load(open(q)); x, y = a["record"], b["record"]
        bad = [k for k in ("final", "sanity_gate", "growth", "biolog", "gs_atp", "core_atp", "pfba") if x[k] != y[k]] + (["new_rxn"] if x["gapfill"]["new_rxn"] != y["gapfill"]["new_rxn"] else [])
        print(ctl, u[:-5], "IDENTICAL" if a["status"] == b["status"] and not bad else ("DIFFERS", bad))
