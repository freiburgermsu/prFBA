#!/usr/bin/env python
"""The staged build made before the review fixes (try1) against the one made after them (final),
file by file: the per-ASV genome files, genome_objects/, provenance/ and the selection audit's
records. The fixes were not meant to change any output of these inputs (every taxid came from
the domain map; the selection key is role, not PGFam), so everything but the stamps should be
byte-identical. Prints counts and the first differences.

    python try1_vs_final.py TRY1_DIR FINAL_DIR OUT.json
"""
import hashlib
import json
import os
import sys


def h(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main(a, b, out):
    res = {}
    for sub in ("", "genome_objects", "provenance", "taxonomies"):
        da, db = os.path.join(a, sub), os.path.join(b, sub)
        if not os.path.isdir(da):
            continue
        fa = {f for f in os.listdir(da) if f.endswith(".json")}
        fb = {f for f in os.listdir(db) if f.endswith(".json")}
        skip = {"synthetic_genome_manifest.json", "asv_reference_selection_d100.json",
                "mapping_provenance.json", "deployment_stats_d100.json"} if sub == "" else set()
        both = sorted((fa & fb) - skip)
        diff = [f for f in both if h(os.path.join(da, f)) != h(os.path.join(db, f))]
        res[sub or "top"] = {"n_a": len(fa - skip), "n_b": len(fb - skip), "identical": len(both) - len(diff),
                             "different": len(diff), "examples": diff[:5],
                             "only_a": sorted((fa - fb) - skip)[:5], "only_b": sorted((fb - fa) - skip)[:5]}
    sa = json.load(open(os.path.join(a, "asv_reference_selection_d100.json")))
    sb = json.load(open(os.path.join(b, "asv_reference_selection_d100.json")))
    ma, mb = sa.pop("_meta"), sb.pop("_meta")
    rd = [k for k in sa if sa[k] != sb.get(k)]
    res["selection_records"] = {"n": len(sa), "identical": len(sa) - len(rd), "different": len(rd),
                                "examples": rd[:5],
                                "meta_keys_that_differ": sorted(k for k in set(ma) | set(mb)
                                                                if ma.get(k) != mb.get(k))}
    na = json.load(open(os.path.join(a, "synthetic_genome_manifest.json")))
    nb = json.load(open(os.path.join(b, "synthetic_genome_manifest.json")))
    xa, xb = na.pop("_meta"), nb.pop("_meta")
    ed = [k for k in na if na[k] != nb.get(k)]
    res["manifest_entries"] = {"n": len(na), "identical": len(na) - len(ed), "different": len(ed),
                               "examples": ed[:5],
                               "meta_keys_that_differ": sorted(k for k in set(xa) | set(xb)
                                                               if xa.get(k) != xb.get(k))}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
