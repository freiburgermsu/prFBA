"""L0.5 inputs: arm (>= 1 kb, production depth) + the 500-999 bp scaffolds (depth from the pilot's bowtie2 mapping to
the >= 500 bp set, map/depth_filt/). Writes sets/<A>05.fa, mx/<A>05/abund_*.txt + abund_list.txt,
cc/<A>05.split.fa + cc/<A>05.cov.tsv for A in R, U (and F if asked). Also concordance checks (map/concordance.json):
filtered vs full mapping of one library on the short scaffolds, and full mapping vs production d1000 on >= 1 kb.
usage: prep05.py S ARM [ARM ...]
"""
import json, os, sys
import numpy as np
import pandas as pd

S, arms = sys.argv[1], sys.argv[2:]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}"
ROLL = os.path.expanduser(f"~/Documents/salterns_rollout_local/rollout/{S}")
libs = json.load(open(f"{P}/prep_info.json"))["libs"]
short = pd.read_csv(f"{P}/map/short.bed", sep="\t", header=None, names=["c", "s", "e", "part"])
sset = set(short.c)
dep, ccs = {}, {}
def dsrc(lb):   # libraries 1-6 were mapped after the BBDuk prefilter, 7-12 unfiltered (FM memory floor); short-scaffold
    # depth of the two modes was identical on R2_C_D2 (232,326/232,326 scaffolds, max |diff| 0)
    return "depth_filt" if os.path.exists(f"{P}/map/depth_filt/{lb}.d500.txt") else "depth_full"


src = {lb: dsrc(lb) for lb in libs}
for lb in libs:
    t = pd.read_csv(f"{P}/map/{src[lb]}/{lb}.d500.txt", sep="\t")
    t = t[t.contigName.isin(sset)].set_index("contigName")
    assert len(t) == len(sset), (lb, len(t))
    dep[lb] = t[t.columns[2]]                     # the library's mean depth (single-BAM table: col 3 == col 4)
    c = pd.read_csv(f"{P}/map/{src[lb]}/{lb}.cc_short.tsv", sep="\t").set_index("contig")
    ccs[lb] = c[c.columns[0]]
conc = {}
# (1) filter exactness on the library mapped both ways
full_libs = [f[:-9] for f in os.listdir(f"{P}/map/depth_full") if f.endswith(".d500.txt")] if os.path.isdir(
    f"{P}/map/depth_full") else []
for lb in full_libs:
    fu = pd.read_csv(f"{P}/map/depth_full/{lb}.d500.txt", sep="\t").set_index("contigName")
    a = fu.loc[short.c, fu.columns[2]].to_numpy(float)
    fc = pd.read_csv(f"{P}/map/depth_full/{lb}.cc_short.tsv", sep="\t").set_index("contig")
    ca = fc.loc[short.part, fc.columns[0]].to_numpy(float)
    if os.path.exists(f"{P}/map/depth_filt/{lb}.d500.txt"):
        fi = pd.read_csv(f"{P}/map/depth_filt/{lb}.d500.txt", sep="\t").set_index("contigName")
        b = fi.loc[short.c, fi.columns[2]].to_numpy(float)
        gc = pd.read_csv(f"{P}/map/depth_filt/{lb}.cc_short.tsv", sep="\t").set_index("contig")
        cb = gc.loc[short.part, gc.columns[0]].to_numpy(float)
    else:
        b, cb = a, ca
    # (2) full >= 500 mapping vs production d1000 on >= 1 kb contigs
    pr = pd.read_csv(f"{ROLL}/depth/{lb}.d1000.txt", sep="\t").set_index("contigName")
    x = pr[pr.columns[2]]
    y = fu.loc[x.index, fu.columns[2]]
    w = pr.contigLen
    rel = (y - x).abs() / x.clip(lower=1e-9)
    conc[lb] = dict(
        depth_source_used=src[lb], filt_and_full=bool(os.path.exists(f"{P}/map/depth_filt/{lb}.d500.txt")),
        short_filt_vs_full_jgi=dict(n=len(a), pearson=float(np.corrcoef(a, b)[0, 1]),
                                    max_abs=float(np.abs(a - b).max()), sum_full=float(a.sum()), sum_filt=float(b.sum()),
                                    frac_exact=float(np.mean(np.isclose(a, b, rtol=1e-6, atol=1e-6)))),
        short_filt_vs_full_concoct=dict(pearson=float(np.corrcoef(ca, cb)[0, 1]), max_abs=float(np.abs(ca - cb).max()),
                                        frac_exact=float(np.mean(np.isclose(ca, cb, rtol=1e-6, atol=1e-6)))),
        ge1k_full500_vs_prod1000=dict(n=len(x), pearson=float(np.corrcoef(x, y)[0, 1]),
                                      bp_weighted_depth_ratio=float((y * w).sum() / (x * w).sum()),
                                      median_rel_diff=float(rel[x > 0.5].median()),
                                      frac_rel_diff_gt10pct=float((rel[x > 0.5] > 0.10).mean()),
                                      n_depth_gt_0p5=int((x > 0.5).sum())))
json.dump(conc, open(f"{P}/map/concordance.json", "w"), indent=1)
print(json.dumps(conc, indent=1))

with open(f"{P}/map/short.fa") as f:
    short_fa = f.read()
for A in arms:
    A5 = f"{A}05"
    with open(f"{P}/sets/{A5}.fa", "w") as o:
        o.write(open(f"{P}/sets/{A}.fa").read())
        o.write(short_fa)
    od = f"{P}/mx/{A5}"
    os.makedirs(od, exist_ok=True)
    with open(f"{od}/abund_list.txt", "w") as al:
        for lb in libs:
            a = pd.read_csv(f"{P}/mx/{A}/abund_{lb}.txt", sep="\t", header=None)
            s = dep[lb].loc[short.c]
            b = pd.DataFrame({0: s.index, 1: s.to_numpy()})
            pd.concat([a, b]).to_csv(f"{od}/abund_{lb}.txt", sep="\t", header=False, index=False)
            al.write(f"{od}/abund_{lb}.txt\n")
    cov = pd.read_csv(f"{P}/cc/{A}.cov.tsv", sep="\t")
    add = pd.DataFrame({"contig": short.part.to_numpy()})
    for col in cov.columns[1:]:
        lb = col.replace("cov_mean_sample_", "")
        add[col] = ccs[lb].loc[short.part].to_numpy()
    pd.concat([cov, add]).to_csv(f"{P}/cc/{A5}.cov.tsv", sep="\t", index=False, float_format="%.3f")
    with open(f"{P}/cc/{A5}.split.fa", "w") as o:
        o.write(open(f"{P}/cc/{A}.split.fa").read())
        with open(f"{P}/map/short.fa") as f:
            for line in f:
                o.write(f">{line[1:].split()[0]}.concoct_part_0\n" if line.startswith(">") else line)
    print(A5, "written", flush=True)
