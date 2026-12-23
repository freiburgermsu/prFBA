"""Inputs of the fresh samples of the refine-first pilot (copy of rebin_multi/scripts/prep_multi.py; only the output
root, the DAS Tool resume files (copied, not linked), sha256-checked atomic copies and the dropped R2_C_D2 reuse differ). Read-only on the rollout, the poplar copies
and the MAG pipeline runs; writes only under W=~/magp_refine_first/multi/<S>/.

Pools (contigs >= 1 kb, i.e. the contigs of the rollout's per-library d1000 depth tables):
  N  in no final MAG (final/membership.tsv original_contig)
  Q  N plus the contigs of final MAGs with keep_final == 0 (final/refine_summary.tsv)
  A  all
Writes per pool: sets/<P>.ids, sets/<P>.fa, mb/<P>.depth.txt, mx/<P>/abund_<lib>.txt + abund_list.txt,
cc/<P>.split.fa + cc/<P>.cov.tsv. Production bin sets: c2b/{mb2500_prod,mx1000_prod,cc2500_prod}.tsv.
DAS Tool --resume inputs: das/prot.faa (+ .archaea.scg, .bacteria.scg), copies of production's.
Frozen membership: frozen/{membership.tsv,refine_summary.tsv} + SHA256SUMS.
usage: prep_fresh.py S
"""
import hashlib, json, os, shutil, sys
import numpy as np
import pandas as pd

S = sys.argv[1]
W = os.path.expanduser(f"~/magp_refine_first/multi/{S}")
DOCS = os.path.expanduser("~/Documents")
RUN = f"{DOCS}/prFBA/mag_pipeline/runs/salterns_all/{S}.combined_031"
LOCAL = f"{DOCS}/salterns_rollout_local/rollout/{S}"
POPLAR = f"{DOCS}/salterns_rollout_local/rollout_poplar/{S}"
if os.path.isdir(f"{LOCAL}/concoct"):
    ROLL = LOCAL
    CC = f"{LOCAL}/concoct"
    SETS = {"mb2500_prod": f"{LOCAL}/metabat2/contigs2bin.tsv", "mx1000_prod": f"{LOCAL}/maxbin2/contigs2bin.tsv",
            "cc2500_prod": f"{LOCAL}/concoct/contigs2bin.tsv"}
    PROT = f"{LOCAL}/dastool/out/{S}_proteins.faa"
    DAS_C2B = f"{LOCAL}/dastool/out/{S}_DASTool_contig2bin.tsv"
else:
    ROLL = POPLAR
    PC = f"{W}/poplar_copy"
    CC = f"{PC}/concoct"
    SETS = {"mb2500_prod": f"{PC}/metabat2/contigs2bin.tsv", "mx1000_prod": f"{PC}/maxbin2/contigs2bin.tsv",
            "cc2500_prod": f"{PC}/concoct/contigs2bin.tsv"}
    PROT = f"{PC}/dastool/{S}_proteins.faa"
    DAS_C2B = f"{POPLAR}/dastool/out/{S}_DASTool_contig2bin.tsv"
for d in ("sets", "mb", "mx", "cc", "c2b", "das", "frozen", "logs"):
    os.makedirs(f"{W}/{d}", exist_ok=True)
if os.path.exists(f"{W}/prep_info.json"):
    os.remove(f"{W}/prep_info.json")                 # written last: its presence means a complete preparation


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def copy_checked(src, dst):
    shutil.copy2(src, dst + ".part")
    a, b = sha(src), sha(dst + ".part")
    assert a == b, f"copy of {src} differs"
    os.replace(dst + ".part", dst)
    return b



# frozen membership
info = {"sample": S, "roll": ROLL, "run": RUN}
sums = []
for f in ("membership.tsv", "refine_summary.tsv"):
    dst = f"{W}/frozen/{f}"
    sums.append(f"{copy_checked(f'{RUN}/final/{f}', dst)}  {f}")
open(f"{W}/frozen/SHA256SUMS", "w").write("\n".join(sums) + "\n")
mem = pd.read_csv(f"{W}/frozen/membership.tsv", sep="\t")
rs = pd.read_csv(f"{W}/frozen/refine_summary.tsv", sep="\t")
kf = rs.set_index("mag")["keep_final"].astype(int)
assert set(mem.mag) <= set(kf.index), "membership MAG missing from refine_summary"
mag_contigs = set(mem.original_contig)
fail_contigs = set(mem.original_contig[mem.mag.map(kf) == 0])

# depth tables define the >= 1 kb contig set
libs = [os.path.basename(l.strip()).replace("abund_", "").replace(".txt", "")
        for l in open(f"{ROLL}/depth/abund_list.txt") if l.strip()]
tabs = [pd.read_csv(f"{ROLL}/depth/{lb}.d1000.txt", sep="\t") for lb in libs]
base = tabs[0][["contigName", "contigLen"]].copy()
tot = 0
for t in tabs:
    assert (t["contigName"].to_numpy() == base["contigName"].to_numpy()).all()
    base[t.columns[3]] = t[t.columns[3]].to_numpy()
    base[t.columns[4]] = t[t.columns[4]].to_numpy()
    tot = tot + t[t.columns[3]].to_numpy()
base.insert(2, "totalAvgDepth", tot)
F = set(base.contigName)
assert mag_contigs <= F, f"{len(mag_contigs - F)} MAG contigs not in the >= 1 kb depth set"
length = base.set_index("contigName").contigLen
pools = {"A": F, "N": F - mag_contigs, "Q": (F - mag_contigs) | fail_contigs}
info["libs"] = libs
info["mags"] = {"n": int(len(kf)), "keep_final": int(kf.sum()), "fail": int((kf == 0).sum())}
for p, ids in pools.items():
    info[p] = {"n": len(ids), "bp": int(length[list(ids)].sum())}
    with open(f"{W}/sets/{p}.ids", "w") as fh:
        fh.write("\n".join(sorted(ids)) + "\n")
print(json.dumps({k: info[k] for k in ("mags", "A", "N", "Q")}), flush=True)

# production depth check (>= 2.5 kb), as the pilot
prod = pd.read_csv(f"{ROLL}/depth/metabat_depth.txt", sep="\t").set_index("contigName")
b = base.set_index("contigName").loc[prod.index]
cols = [c for c in prod.columns if c != "contigLen"]
info["merged_d1000_vs_prod_d2500_maxabsdiff"] = float(np.abs(b[cols].to_numpy(float) - prod[cols].to_numpy(float)).max())

# FASTAs
fh = {p: open(f"{W}/sets/{p}.fa", "w") for p in pools}
with open(f"{ROLL}/asm/contigs.fa") as f:
    keep = []
    for line in f:
        if line.startswith(">"):
            name = line[1:].split()[0]
            keep = [p for p in pools if name in pools[p]]
        for p in keep:
            fh[p].write(line)
for h in fh.values():
    h.close()

# MetaBAT2 depth and MaxBin2 abund
for p, ids in pools.items():
    base[base.contigName.isin(ids)].to_csv(f"{W}/mb/{p}.depth.txt", sep="\t", index=False)
    od = f"{W}/mx/{p}"
    os.makedirs(od, exist_ok=True)
    with open(f"{od}/abund_list.txt", "w") as al:
        for lb, t in zip(libs, tabs):
            sub = t[t.contigName.isin(ids)]
            sub[["contigName", t.columns[3]]].to_csv(f"{od}/abund_{lb}.txt", sep="\t", index=False, header=False)
            al.write(f"{od}/abund_{lb}.txt\n")

# CONCOCT subsets of the production cut-up table
cov = pd.read_csv(f"{CC}/coverage_table.tsv", sep="\t")
orig = cov["contig"].str.replace(r"\.concoct_part_\d+$", "", regex=True)
assert set(orig) == F, "CONCOCT coverage table does not cover exactly the >= 1 kb contigs"
for p, ids in pools.items():
    cov[orig.isin(ids).to_numpy()].to_csv(f"{W}/cc/{p}.cov.tsv", sep="\t", index=False)
    with open(f"{CC}/split_contigs.fa") as f, open(f"{W}/cc/{p}.split.fa", "w") as o:
        w = False
        for line in f:
            if line.startswith(">"):
                w = line[1:].split()[0].rsplit(".concoct_part_", 1)[0] in ids
            if w:
                o.write(line)

# production sets and DAS Tool resume files
info["sources"] = {}
for name, src in SETS.items():
    info["sources"][f"c2b/{name}.tsv"] = [src, copy_checked(src, f"{W}/c2b/{name}.tsv")]
for ext in ("", ".archaea.scg", ".bacteria.scg"):
    info["sources"][f"das/prot.faa{ext}"] = [PROT + ext, copy_checked(PROT + ext, f"{W}/das/prot.faa{ext}")]
info["das_c2b_prod"] = DAS_C2B

json.dump(info, open(f"{W}/prep_info.json.part", "w"), indent=1, default=str)
os.replace(f"{W}/prep_info.json.part", f"{W}/prep_info.json")
print("done", S, "merged_d1000_vs_prod_d2500_maxabsdiff", info["merged_d1000_vs_prod_d2500_maxabsdiff"], flush=True)
