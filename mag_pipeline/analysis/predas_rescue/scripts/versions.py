#!/usr/bin/env python
"""Stage the bins to score. Adds rows to score/bins/index.tsv and writes score/bins/todo.txt (bins without CheckM2 yet).
usage: versions.py initial          whole + exclusive version of every candidate
Bin ids are <mag>.w (whole) and <mag>.x (exclusive: no contig that sits in a keep_final MAG of the sample)."""
import glob, os, sys
import pandas as pd
O = "/mnt/hot/prfba_taxfold_runs/explore_ab/predas"; S = f"{O}/score"; RUNS = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"


def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l[0] == ">": n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def kept_contigs(s):
    """{contig: mag} over the sample's keep_final MAGs (final/bins; contigs are named <mag>|<contig>)."""
    f = f"{RUNS}/{s}.combined_031/final"; q = pd.read_csv(f"{f}/refine_summary.tsv", sep="\t"); out = {}
    for m in q[q.keep_final.astype(float) == 1].mag:
        for l in open(f"{f}/bins/{m}.fa"):
            if l[0] == ">": out[l[1:].split()[0].split("|", 1)[1]] = m
    return out


def write(bid, seqs):
    os.makedirs(f"{S}/bins/fa", exist_ok=True)
    with open(f"{S}/bins/fa/{bid}.fa", "w") as fh:
        for c in sorted(seqs): fh.write(f">{c}\n{seqs[c]}\n")


def add(rows):
    p = f"{S}/bins/index.tsv"; d = pd.DataFrame(rows)
    if os.path.exists(p): d = pd.concat([pd.read_csv(p, sep="\t", dtype={"hash": str}), d]).drop_duplicates("hash", keep="last")
    d.to_csv(p, sep="\t", index=False); q = f"{S}/checkm2/all.tsv"
    done = set(pd.read_csv(q, sep="\t", dtype={"Name": str}).Name) if os.path.exists(q) else set()
    todo = [h for h in d.hash if h not in done]; open(f"{S}/bins/todo.txt", "w").write("".join(h + "\n" for h in todo)); return len(d), len(todo)


if __name__ == "__main__":
    c = pd.read_csv(f"{O}/candidates.tsv", sep="\t"); rows, same, gone = [], 0, 0
    for s, g in c.groupby("sample"):
        k = kept_contigs(s)
        for m in g.mag:
            q = read_fa(f"{O}/fa/{m}.fa"); x = {n: v for n, v in q.items() if n.split("|", 1)[1] not in k}
            bp, bx = sum(map(len, q.values())), sum(map(len, x.values())); write(m + ".w", q); rows.append(dict(hash=m + ".w", mag=m, version="whole", sample=s, n_contigs=len(q), bp=bp, bp_in_kept=bp - bx))
            if not x: gone += 1; continue
            same += len(x) == len(q); write(m + ".x", x); rows.append(dict(hash=m + ".x", mag=m, version="exclusive", sample=s, n_contigs=len(x), bp=bx, bp_in_kept=0))
    d = pd.DataFrame(rows); print("versions", len(d), "| exclusive identical to whole", same, "| nothing left", gone, "| share of whole bp already in kept MAGs, median", round((d[d.version == "whole"].bp_in_kept / d[d.version == "whole"].bp).median(), 3)); print("index, todo", add(rows))
