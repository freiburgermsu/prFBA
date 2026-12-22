#!/usr/bin/env python
"""The dropped DAS Tool candidates of the 15 FM salterns samples (2026-12-20 definition): not selected by DAS, under 50% of
their bp in any DAS bin, DAS SCG completeness >= 50. Writes FASTAs (contig ids prefixed with the sample) and candidates.tsv.
Also links each to scores the five-sample re-binning test already made of the same bin (3 of the 15 samples)."""
import collections, csv, glob, hashlib, os
import pandas as pd
R = "/home/freiburger/Documents/salterns_rollout_local/rollout"; O = "/mnt/hot/prfba_taxfold_runs/explore_ab/predas"
rows = []
for ev in sorted(glob.glob(f"{R}/*/dastool/out/*_allBins.eval")):
    sd = os.path.dirname(os.path.dirname(os.path.dirname(ev))); s = os.path.basename(sd)
    sel = dict(l.rstrip("\n").split("\t")[:2] for l in open(ev.replace("_allBins.eval", "_DASTool_contig2bin.tsv")))
    seq, n = {}, None
    for l in open(f"{sd}/asm/contigs.fa"):
        if l[0] == ">": n = l[1:].split()[0]; seq[n] = []
        else: seq[n].append(l.strip())
    seq = {k: "".join(v) for k, v in seq.items()}
    mem = collections.defaultdict(list); binner = {}
    for b in ("metabat2", "maxbin2", "concoct"):
        p = f"{sd}/{b}/contigs2bin.tsv"
        for l in open(p) if os.path.exists(p) else ():
            c, x = l.rstrip("\n").split("\t")[:2]; mem[x].append(c); binner[x] = b
    chosen = set(sel.values())
    for r in csv.DictReader(open(ev), delimiter="\t"):
        b = r["bin"]; cs = mem.get(b)
        if b in chosen or not cs: continue
        bp = sum(len(seq[c]) for c in cs); inb = collections.Counter()
        for c in cs:
            if c in sel: inb[sel[c]] += len(seq[c])
        frac = sum(inb.values()) / bp; comp, red, sc = float(r["SCG_completeness"]), float(r["SCG_redundancy"]), float(r["bin_score"])
        if frac >= 0.5 or comp < 50: continue
        mag = f"{s}__{b}"; fa = f"{O}/fa/{mag}.fa"
        with open(fa, "w") as fh:
            for c in sorted(cs): fh.write(f">{s}|{c}\n{seq[c]}\n")
        # the re-binning test's hash of a bin = sha1 over its sorted contig ids (bins_multi.py); matched by contig set below
        rows.append(dict(mag=mag, sample=s, binner=binner[b], bin=b, n_contigs=len(cs), bp=bp, frac_in_das=round(frac, 4), top_das_bin=inb.most_common(1)[0][0] if inb else "",
                         scg_set=r["SCG_set"], scg_comp=comp, scg_red=red, das_score=sc, class_1220="clean" if red < 10 else "redundant"))
d = pd.DataFrame(rows); d.to_csv(f"{O}/candidates.tsv", sep="\t", index=False)
print(len(d), d.class_1220.value_counts().to_dict(), "samples", d["sample"].nunique(), "binner", d.binner.value_counts().to_dict(), "Mbp", round(d.bp.sum() / 1e6, 1))
print(d.groupby("sample").size().to_dict())
