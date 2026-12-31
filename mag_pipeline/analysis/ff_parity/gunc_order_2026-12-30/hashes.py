"""hashes.py GUNC_OUT_DIR OUT_JSON: sha256 of the compared files of one GUNC output (PLAN.md), gene_counts.json as a mapping,
and the maxCSS table's rows."""
import glob
import hashlib
import json
import os
import sys

d, out = sys.argv[1:3]
res = {"files": {}, "gene_counts": json.load(open(os.path.join(d, "gene_calls", "gene_counts.json")))}
for pat in ("gene_calls/*.faa", "diamond_output/*", "gunc_output/*", "GUNC.progenomes_2.1.maxCSS_level.tsv"):
    for p in sorted(glob.glob(os.path.join(d, pat))):
        res["files"][os.path.relpath(p, d)] = hashlib.sha256(open(p, "rb").read()).hexdigest()
res["maxcss"] = open(os.path.join(d, "GUNC.progenomes_2.1.maxCSS_level.tsv")).read().splitlines()
json.dump(res, open(out, "w"))
print(f"{d}: {len(res['files'])} files")
