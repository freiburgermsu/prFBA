"""Re-binning pilot inputs (explore_ab part b, contig-length sweep). Read-only on the rollout and the MAG pipeline;
writes only under PILOT=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/<S>/.

Arms (contigs >= 1 kb, membership frozen from rebin/<S>/labels.parquet, built 2026-12-17 10:19 AM CST):
  F  every assembly contig >= 1 kb
  U  every contig in no final MAG (category != MAG; includes step-6 recruits, step-7 own-genome, step-8 greedy and
     unclustered, A1, OTHER, RESIDUAL)
  R  category == RESIDUAL (no step-6 credit, no step-7/8 credit, not A1) == landing-2 clearinghouse queries.fa
Writes per arm: sets/<A>.ids, sets/<A>.fa, mb/<A>.depth.txt (per-library d1000 tables merged as btlib merge-depth,
totalAvgDepth = sum of library means), mx/<A>/abund_<lib>.txt + abund_list.txt, cc/<A>.split.fa + cc/<A>.cov.tsv
(subsets of the production cut-up FASTA and coverage table, which cover every contig >= 1 kb).
Checks: merged d1000 depth == production metabat_depth.txt (d2500) on contigs >= 2.5 kb; R == queries.fa.
usage: prep.py S
"""
import json, os, shutil, sys
import numpy as np
import pandas as pd

S = sys.argv[1]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}"
ROLL = os.path.expanduser(f"~/Documents/salterns_rollout_local/rollout/{S}")
RUN = os.path.expanduser(f"~/Documents/prFBA/mag_pipeline/runs/salterns_all/{S}.combined_031")
SRC_LABELS = f"/mnt/hot/prfba_taxfold_runs/explore_ab/rebin/{S}/labels.parquet"
for d in ("sets", "mb", "mx", "cc", "logs"):
    os.makedirs(f"{P}/{d}", exist_ok=True)
if not os.path.exists(f"{P}/labels.parquet"):
    shutil.copy2(SRC_LABELS, f"{P}/labels.parquet")
L = pd.read_parquet(f"{P}/labels.parquet")
arms = {"F": L, "U": L[L.category != "MAG"], "R": L[L.category == "RESIDUAL"]}
info = {"labels_src": SRC_LABELS, "labels_mtime": os.path.getmtime(SRC_LABELS)}

# R vs landing-2 queries
q = f"{RUN}/clearinghouse/contigs/queries.fa"
if os.path.exists(q):
    qs = {l[1:].split()[0] for l in open(q) if l.startswith(">")}
    rs = set(arms["R"].contig)
    info["R_vs_queries"] = dict(R=len(rs), queries=len(qs), both=len(rs & qs), q_mtime=os.path.getmtime(q))
    print("R vs landing-2 queries:", info["R_vs_queries"], flush=True)

ids = {a: set(x.contig) for a, x in arms.items()}
for a, x in arms.items():
    x.contig.to_csv(f"{P}/sets/{a}.ids", index=False, header=False)
    info[a] = dict(n=len(x), bp=int(x.length.sum()), n_ge2500=int((x.length >= 2500).sum()),
                   bp_ge2500=int(x.length[x.length >= 2500].sum()),
                   bp_by_cat={k: int(v) for k, v in x.groupby("category").length.sum().items()})
    print(a, info[a]["n"], info[a]["bp"], flush=True)

# FASTAs
fh = {a: open(f"{P}/sets/{a}.fa", "w") for a in arms}
keep = {}
with open(f"{ROLL}/asm/contigs.fa") as f:
    for line in f:
        if line.startswith(">"):
            name = line[1:].split()[0]
            keep = [a for a in arms if name in ids[a]]
        for a in keep:
            fh[a].write(line)
for h in fh.values():
    h.close()

# MetaBAT2 depth (merged d1000) and MaxBin2 abund
libs = [os.path.basename(l.strip()).replace("abund_", "").replace(".txt", "")
        for l in open(f"{ROLL}/depth/abund_list.txt") if l.strip()]
info["libs"] = libs
tabs = [pd.read_csv(f"{ROLL}/depth/{lb}.d1000.txt", sep="\t") for lb in libs]
base = tabs[0][["contigName", "contigLen"]].copy()
tot = 0
for t in tabs:
    assert (t["contigName"].to_numpy() == base["contigName"].to_numpy()).all()
    base[t.columns[3]] = t[t.columns[3]].to_numpy()
    base[t.columns[4]] = t[t.columns[4]].to_numpy()
    tot = tot + t[t.columns[3]].to_numpy()
base.insert(2, "totalAvgDepth", tot)
assert set(base.contigName) == ids["F"], "d1000 tables do not cover exactly the >= 1 kb contigs"
prod = pd.read_csv(f"{ROLL}/depth/metabat_depth.txt", sep="\t").set_index("contigName")
b = base.set_index("contigName").loc[prod.index]
cols = [c for c in prod.columns if c != "contigLen"]
diff = float(np.abs(b[cols].to_numpy(float) - prod[cols].to_numpy(float)).max())
info["merged_d1000_vs_prod_d2500_maxabsdiff"] = diff
print("merged d1000 vs production metabat_depth (>=2.5 kb):", len(prod), "contigs, max |diff|", diff, flush=True)
for a in arms:
    base[base.contigName.isin(ids[a])].to_csv(f"{P}/mb/{a}.depth.txt", sep="\t", index=False)
    od = f"{P}/mx/{a}"
    os.makedirs(od, exist_ok=True)
    with open(f"{od}/abund_list.txt", "w") as al:
        for lb, t in zip(libs, tabs):
            sub = t[t.contigName.isin(ids[a])]
            sub[["contigName", t.columns[3]]].to_csv(f"{od}/abund_{lb}.txt", sep="\t", index=False, header=False)
            al.write(f"{od}/abund_{lb}.txt\n")
# production abund == d1000 column 3 (btlib abund): spot check one library
pa = pd.read_csv(f"{ROLL}/depth/abund_{libs[0]}.txt", sep="\t", header=None, names=["c", "d"]).set_index("c").d
info["abund_check_maxabsdiff"] = float((pa - tabs[0].set_index("contigName")[tabs[0].columns[3]].loc[pa.index]).abs().max())

# CONCOCT subsets
cov = pd.read_csv(f"{ROLL}/concoct/coverage_table.tsv", sep="\t")
orig = cov["contig"].str.replace(r"\.concoct_part_\d+$", "", regex=True)
assert set(orig) == ids["F"]
for a in arms:
    cov[orig.isin(ids[a]).to_numpy()].to_csv(f"{P}/cc/{a}.cov.tsv", sep="\t", index=False)
    with open(f"{ROLL}/concoct/split_contigs.fa") as f, open(f"{P}/cc/{a}.split.fa", "w") as o:
        w = False
        for line in f:
            if line.startswith(">"):
                w = line[1:].split()[0].rsplit(".concoct_part_", 1)[0] in ids[a]
            if w:
                o.write(line)
json.dump(info, open(f"{P}/prep_info.json", "w"), indent=1, default=str)
print("done", flush=True)
