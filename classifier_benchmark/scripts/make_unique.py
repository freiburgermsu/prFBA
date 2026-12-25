#!/usr/bin/env python
"""make_unique.py: one FASTA of the distinct query sequences over all panels (>seq_md5).

Identity to a reference depends only on the sequence, so the exclusion search runs once per
distinct sequence; the per-key genome/taxon parts are added later.
Usage: make_unique.py INPUTS_DIR [--sample N --seed S --out FILE]
"""
import argparse, os, random

ap = argparse.ArgumentParser()
ap.add_argument("inputs")
ap.add_argument("--sample", type=int, default=0)
ap.add_argument("--seed", type=int, default=1729)
ap.add_argument("--panels", default="original,kmeans,random")
ap.add_argument("--out", default=None)
a = ap.parse_args()

seqs, region = {}, {}
for p in a.panels.split(","):
    tsv = os.path.join(a.inputs, f"queries_{p}.tsv")
    fa = os.path.join(a.inputs, f"queries_{p}.fasta")
    k2md5 = {}
    with open(tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            k2md5[f[0]] = (f[5], f[3])
    key = None
    for line in open(fa):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:]
        else:
            md5, reg = k2md5[key]
            seqs.setdefault(md5, line)
            region.setdefault(md5, reg)
ids = sorted(seqs)
if a.sample:
    rng = random.Random(a.seed)
    by_reg = {}
    for m in ids:
        by_reg.setdefault(region[m], []).append(m)
    per = max(1, a.sample // len(by_reg))
    ids = sorted(x for v in by_reg.values() for x in rng.sample(v, min(per, len(v))))
out = a.out or os.path.join(a.inputs, "unique_queries.fasta")
with open(out, "w") as fh:
    for m in ids:
        fh.write(f">{m}\n{seqs[m]}\n")
print(out, len(ids))
