#!/usr/bin/env python3
"""db_fingerprint.py DB_DIR -- host-independent fingerprint of a mag_read_lca tier-2 database (2026-12-03), to check that a
database rebuilt on another host (poplar) is the same as FM's: md5 of db.contigs.tsv, of genomes.tsv without its path column,
of taxa.tsv, and of the GPU index part list (bases, contigs, minimizers per part)."""
import hashlib, json, os, sys
d = sys.argv[1]
def md5(b): return hashlib.md5(b).hexdigest()
out = {"db.contigs.tsv": md5(open(os.path.join(d, "db.contigs.tsv"), "rb").read())}
rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "genomes.tsv"))]
i = rows[0].index("path")
out["genomes.tsv(-path)"] = md5("\n".join("\t".join(r[:i] + r[i + 1:]) for r in rows).encode())
out["taxa.tsv"] = md5(open(os.path.join(d, "taxa.tsv"), "rb").read())
idx = json.load(open(os.path.join(d, "gpu_index_k19w10", "index.json")))
parts = [(p["bases"], p["contigs"], p["minimizers"]) for p in idx["parts"]]
out["index"] = f"{len(parts)} parts, {sum(p[0] for p in parts):,} bp, md5 {md5(json.dumps([idx['k'], idx['w'], parts]).encode())}"
print(json.dumps(out, indent=1))
