#!/usr/bin/env python
"""resolve_taxids.py: make the Kraken 2 and Emu reference taxids valid in the shipped nodes.dmp.

The references carry the taxid of their representative genome; 4,794 of 459,301 are merged ids
(merged.dmp) and 3 were deleted. Kraken 2 gets the merged-resolved id; Emu also needs an id whose
rank it accepts (emu TAXONOMY_RANKS), so its id is walked up past strain / no-rank nodes.
Deleted ids are dropped from both (their references carry no lineage in prFBA either).
Rewrites tools/kraken/library.fasta and tools/emu/seq2tax.tsv in place (originals kept as *.orig).
Usage (on TF, in ~/tf_runs/clfbench): resolve_taxids.py
"""
import collections
import os
import shutil

EMU_RANKS = {"species", "genus", "family", "order", "class", "phylum", "clade", "superkingdom"}
nodes = {}
for line in open("inputs/nodes.dmp"):
    f = line.split("\t|\t")
    nodes[int(f[0])] = (int(f[1]), f[2])
merged = {}
for line in open("inputs/merged.dmp"):
    a, b = line.split("\t|\t")[:2]
    merged[int(a)] = int(b.strip().rstrip("|").strip())


def emu_tid(t):
    while t in nodes and nodes[t][1] not in EMU_RANKS and t != 1:
        t = nodes[t][0]
    return None if t == 1 or t not in nodes else t


stats = collections.Counter()
for p in ("tools/kraken/library.fasta", "tools/emu/seq2tax.tsv"):
    if not os.path.exists(p + ".orig"):
        shutil.copy(p, p + ".orig")
with open("tools/kraken/library.fasta.orig") as fi, open("tools/kraken/library.fasta", "w") as fo:
    keep = True
    for line in fi:
        if line.startswith(">"):
            md5, _, t = line[1:].strip().split("|")
            t = int(t)
            r = merged.get(t, t)
            keep = r in nodes
            stats["kraken_dropped" if not keep else ("kraken_merged" if r != t else "kraken_same")] += 1
            if keep:
                fo.write(f">{md5}|kraken:taxid|{r}\n")
        elif keep:
            fo.write(line)
with open("tools/emu/seq2tax.tsv.orig") as fi, open("tools/emu/seq2tax.tsv", "w") as fo:
    for line in fi:
        md5, t = line.split()
        t = int(t)
        r = merged.get(t, t)
        e = emu_tid(r) if r in nodes else None
        if e is None:
            stats["emu_dropped"] += 1
            continue
        stats["emu_walked_up" if e != r else "emu_same"] += 1
        fo.write(f"{md5}\t{e}\n")
print(dict(stats))
