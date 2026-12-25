#!/usr/bin/env python
"""The full edited template set (TA) against the same + rxn00145, rxn48583, rxn48586 forward-only (TB).
  control   12 trial units: TA built on FM against the slideshow session's own build on TF
  users     100 random truth models that ran rxn48586 backwards on glucose: TA against TB
  sample    the slideshow session's 260 trial truth models (200 random, 60 archaea): its TF build of the full set against TB
Copy of its records: data/arms_split/TF_all (rsync from TF, read only there).  -> data/all3_tests.json"""
import json, collections, sys
from nine_pairs import pair, rec
src = open("cytc_routes.py").read().split("dep = open")[0]; exec(src)       # routes(): cytochrome c sinks without O2
A, B, F, S = "data/arms_split/TA", "data/arms_split/TB", "data/arms_split/TF_all", "../data/panel10k_fix/models_split"
rd = lambda f: open(f).read().split(); ctl, us, tr = rd("data/units_ctl_fmtf.txt"), rd("data/units_split_tetra.txt"), rd("../data/panel10k_fix/tpl_trial_units.txt")
W = ["rxn00145", "rxn48583", "rxn48586", "rxn48585", "rxn48579", "rxn00023", "rxn00378", "rxn00359", "rxn00146"]
def back(d, U):
    o = {}
    R = [r["record"] for r in (rec(d, u) for u in U) if r and r["status"] == "ok"]
    for m in ("glucose", "complete"):
        c = collections.Counter(); n3 = 0; sink = 0
        for r in R:
            f = r["pfba"][m]["internal"]; b = {w for w in W if f.get(w + "_c0", 0) < -1e-7}; c.update(b); n3 += bool(b & {"rxn00145", "rxn48583", "rxn48586"}); sink += any(v < 0 for v in routes(r, m).values())
        o[m] = {"n": len(R), "any_of_the_three": n3, "any_cytc_sink": sink, **dict(c)}
    return o
O = {"control_FM_vs_TF": pair(ctl, F, A), "users": {"all_vs_all+3": pair(us, A, B), "saved_vs_all": pair(us, S, A), "back": {k: back(d, us) for k, d in (("saved", S), ("all", A), ("all+3", B))}},
     "sample": {"all_vs_all+3": pair(tr, F, B), "saved_vs_all": pair(tr, S, F), "back": {k: back(d, tr) for k, d in (("saved", S), ("all", F), ("all+3", B))}}}
json.dump(O, open("data/all3_tests.json", "w"), indent=1); print(json.dumps(O, indent=1) if "-v" in sys.argv else json.dumps(O)[:6000])
