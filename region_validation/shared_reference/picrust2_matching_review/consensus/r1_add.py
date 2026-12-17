#!/usr/bin/env python
"""Rule clarification 12: R1 additions = {r : q_r >= 0.5} - (union of pgfam_rxn over the consensus
PGFams), per GEM organism, FL. From work/flux_gem/hoods.pkl; writes work/flux_gem/r1_add.json."""
import json, os, pickle, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.join(HERE, "work")
FMAPS = os.path.expanduser("~/Documents/prFBA/region_validation_d100/picrust2_comparison/data/function_maps.json")
THR = 0.5 - 1e-12
hoods = pickle.load(open(os.path.join(W, "flux_gem", "hoods.pkl"), "rb"))["hoods"]
vocab = pickle.load(open(os.path.join(W, "pgfam_sets.pkl"), "rb"))["vocab"]
prx = json.load(open(FMAPS))["pgfam_rxn"]
out, n_add, n_rrxn, n_rfam = {}, [], [], []
for key, h in hoods.items():
    if not key.endswith("__FullLength16S"):
        continue
    rfam = set()
    for f in h["carriers"]:
        rfam.update(prx.get(vocab[f], ()))
    rrxn = {r for r, q in h["rq"].items() if q >= THR}
    assert rfam <= rrxn or not h["nbrs"], key      # q_r >= q_p: R_rxn contains R_fam
    add = {r: h["rq"][r] for r in sorted(rrxn - rfam)}
    out[h["gid"]] = add
    n_add.append(len(add)); n_rrxn.append(len(rrxn)); n_rfam.append(len(rfam))
json.dump(out, open(os.path.join(W, "flux_gem", "r1_add.json"), "w"))
print(f"organisms {len(out)}; additions per organism median {st.median(n_add)} (min {min(n_add)}, max {max(n_add)}); "
      f"R_fam median {st.median(n_rfam)}, R_rxn median {st.median(n_rrxn)}")
