#!/usr/bin/env python
"""Check one built genome set: blank functions, probabilities outside [0, 1], duplicate feature
ids, and the manifest's stamps. Prints one JSON block; exits 1 if any check fails.

    ~/Documents/py_venv/bin/python check_build.py OUT_DIR
"""
import json
import os
import sys

out = os.path.abspath(sys.argv[1])
man = json.load(open(os.path.join(out, "synthetic_genome_manifest.json")))
meta = man.pop("_meta")
bad = {"blank_function": [], "p_out_of_range": [], "p_missing": [], "duplicate_feature_ids": [],
       "empty_genome": [], "duplicate_functions": [], "no_aliases": []}
n_feat = n_priced = 0
pmin, pmax = 2.0, -1.0
for asv, entry in man.items():
    if entry.get("status") != "built":
        continue
    g = json.load(open(os.path.join(out, "genome_objects", f"{asv}.json")))
    feats = g.get("features") or []
    if not feats:
        bad["empty_genome"].append(asv)
    ids, fns = set(), set()
    for f in feats:
        n_feat += 1
        fid = f.get("id")
        if fid in ids:
            bad["duplicate_feature_ids"].append((asv, fid))
        ids.add(fid)
        fn = (f.get("functions") or [""])[0]
        if not str(fn).strip():
            bad["blank_function"].append((asv, fid))
        if fn in fns:
            bad["duplicate_functions"].append((asv, fn))
        fns.add(fn)
        if not f.get("aliases"):
            bad["no_aliases"].append((asv, fid))
        p = f.get("probability")
        if p is None:
            bad["p_missing"].append((asv, fid))
            continue
        p = float(p)
        pmin, pmax = min(pmin, p), max(pmax, p)
        if not 0.0 <= p <= 1.0:
            bad["p_out_of_range"].append((asv, fid, p))
    c = entry.get("content") or {}
    n_priced += sum(v for k, v in (c.get("pricing") or {}).items() if k.startswith("E3"))
rep = {
    "out_dir": out,
    "n_built": sum(1 for e in man.values() if e.get("status") == "built"),
    "n_features": n_feat, "n_features_priced_by_the_hook": n_priced,
    "probability_range": [round(pmin, 12), round(pmax, 12)],
    "manifest": {k: meta.get(k) for k in ("gene_data", "annotation", "content")},
    "selection_key": meta.get("selection_key", {}).get("key"),
    "content_pricing": (meta.get("content_meta") or {}).get("pricing"),
    "content_sources": ((meta.get("content_meta") or {}).get("annotation_sources") or {}).get("accepted"),
    "pricing_errors": (meta.get("content_meta") or {}).get("n_pricing_errors"),
    "pfunc_applied": [e.get("pfunc", {}).get("applied") for e in man.values()
                      if e.get("status") == "built"],
    "failures": {k: v[:5] for k, v in bad.items() if v},
    "n_failures": {k: len(v) for k, v in bad.items() if v},
}
print(json.dumps(rep, indent=1))
sys.exit(1 if rep["failures"] else 0)
