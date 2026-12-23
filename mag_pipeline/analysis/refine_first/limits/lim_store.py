#!/usr/bin/env python
"""Per-bin feature store at iteration 0, one pickle per bin: what CheckM2, GUNC and the audit read, by contig, so that any
contig subset can be rescored without gene calling or DIAMOND.   usage: lim_store.py [--sets prod,near] [--procs 12]

<OUT>/store/<set>/<mag>.pkl
  contigs  DataFrame, index contig: length gc cds aalen + 20 amino-acid counts (CheckM2's protein file) + gcalled (genes GUNC called)
  tnf      {contig: 136-dim CLR tetranucleotide profile}, contigs >= 1 kb (contig_audit.tnf_clr)
  cov      DataFrame contig x library (mean depth), contigs >= 1 kb; own_lib = the sample's own library
  ko       DataFrame contig gene ko: every DIAMOND row CheckM2 counts
  gunc     DataFrame gene contig genome id: every DIAMOND row GUNC maps (the raw line's 3 columns)
  evid     the stored contig_evidence rows of iteration 0 (index contig, without the MAG prefix)
Contigs under 2.5 kb never give composition evidence in production; their profiles are kept for the tests here."""
import argparse, pickle
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from lim_common import *
AAS = list("ACDEFGHIKLMNPQRSTVWY")


def fasta(p):
    n, b = None, []
    for l in open(p):
        if l[0] == ">":
            if n is not None: yield n, "".join(b)
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    if n is not None: yield n, "".join(b)


def one(a):
    A = audit()
    st, s, run = a; it = f"{run}/iter0"; od = f"{OUT}/store/{st}"; os.makedirs(od, exist_ok=True)
    inp = tj(f"{run}/run.json")["inputs"]; mags = [f[:-3] for f in sorted(os.listdir(f"{it}/bins")) if f.endswith(".fa")]
    todo = [m for m in mags if not os.path.exists(f"{od}/{m}.pkl")]
    if not todo: return st, s, 0, len(mags)
    dep, libs = A.load_depth(inp["depth_dir"]); own = os.path.basename(inp.get("own_library") or s)      # a path in the near-miss runs
    ko = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1], names=["h", "a"]) for p in sorted(glob.glob(f"{it}/qc/checkm2/out/diamond_output/DIAMOND_RESULTS*"))])
    ko[["mag", "gene"]] = ko.h.str.split("Ω", n=1, expand=True); ko["ko"] = ko.a.str.split("~", n=1).str[1]; ko["contig"] = ko.gene.str.rpartition("_")[0]
    ko = dict(list(ko[["mag", "contig", "gene", "ko"]].groupby("mag"))); ev = evidence(run, 0); ev["c"] = ev.contig.str.split("|", n=1).str[1]; ev = dict(list(ev.groupby("mag")))
    for m in todo:
        sq = {n.split("|", 1)[-1]: q for n, q in fasta(f"{it}/bins/{m}.fa")}
        c = pd.DataFrame({"length": {k: len(v) for k, v in sq.items()}, "gc": {k: A.gc_frac(v) for k, v in sq.items()}})
        aa, cds, al = {k: np.zeros(20, int) for k in sq}, dict.fromkeys(sq, 0), dict.fromkeys(sq, 0)
        for n, q in fasta(f"{it}/qc/checkm2/out/protein_files/{m}.faa"):
            k = n.rpartition("_")[0]; cds[k] += 1; al[k] += len(q); aa[k] += [q.count(x) for x in AAS]
        c["cds"], c["aalen"] = pd.Series(cds), pd.Series(al); c = c.join(pd.DataFrame(aa, index=AAS).T)
        gc = dict.fromkeys(sq, 0)
        for l in open(f"{it}/qc/gunc/gene_calls/{m}.genecalls.faa"):
            if l[0] == ">": gc[l[1:].split()[0].rpartition("_")[0]] += 1
        c["gcalled"] = pd.Series(gc)
        gp = f"{it}/qc/gunc/diamond_output/{m}.diamond.progenomes_2.1.out"
        g = pd.read_csv(gp, sep="\t", header=None, usecols=[0, 1, 2], names=["gene", "genome", "id"], dtype={"gene": str, "genome": str}) if os.path.getsize(gp) else pd.DataFrame(columns=["gene", "genome", "id"])
        g["contig"] = g.gene.str.rpartition("_")[0]
        cv = pd.DataFrame({k: dep[k] for k in sq if k in dep}, index=libs).T if libs else pd.DataFrame()
        o = dict(set=st, sample=s, mag=m, contigs=c, tnf={k: A.tnf_clr(v) for k, v in sq.items() if len(v) >= 1000}, cov=cv, own_lib=own,
                 ko=ko.get(m, pd.DataFrame(columns=["contig", "gene", "ko"]))[["contig", "gene", "ko"]].reset_index(drop=True), gunc=g, evid=ev[m].set_index("c") if m in ev else None)
        assert o["ko"].contig.isin(c.index).all() and g.contig.isin(c.index).all() and (o["evid"] is None or set(o["evid"].index) == set(c.index)), m
        t = f"{od}/{m}.pkl.tmp"; pickle.dump(o, open(t, "wb"), protocol=4); os.replace(t, f"{od}/{m}.pkl")
    return st, s, len(todo), len(mags)


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--procs", type=int, default=12); p.add_argument("--sets", default="prod,near"); a = p.parse_args()
    jobs = [r for r in run_dirs() if r[0] in a.sets.split(",")]
    with ProcessPoolExecutor(a.procs) as ex:
        for r in ex.map(one, jobs): print(*r, flush=True)
    print("STORE DONE", flush=True)
