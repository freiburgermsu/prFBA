#!/usr/bin/env python3
"""Hit-space map of the FULL cluster_sim design (2026-12-04, exploratory). Each informative read pair or contig is
placed among the reference genomes in its top-hit set. The references are laid out only from what step 8 uses:
co-occurrence in top-hit sets and skani ANI >= 85% with AF >= 15% links. References that share no fragment and no ANI
link are only placed near their NCBI relatives (lineage-based start positions); distance between such separate groups
carries no meaning. Reads with no hit or > 50 hit genomes are not drawn. Writes site/*.json, site/points.csv and a
static figure."""
import json, math, os, sys, time, glob
import numpy as np, pandas as pd, scipy.sparse as sp

PRFBA = "/home/freiburger/Documents/prFBA"
sys.path.insert(0, PRFBA)
from mag_pipeline import cluster as CL  # read-only use

W = PRFBA + "/mag_pipeline/validation/cluster_sim/work/full"
HERE = os.path.dirname(os.path.abspath(__file__))
SITE = HERE + "/site"
RANKS = ["Phylum", "Class", "Order", "Family", "Genus"]
t00 = time.time()
def log(*a): print(f"[hitspace {time.strftime('%-I:%M:%S %p %Z')}]", *a, flush=True)

# ---------- inputs and truth join (by fragment name) ----------
import pyarrow.parquet as pq
th = {k: v for k, v in np.load(W + "/run/clusters/work/tophits.npz").items()}
pool = np.load(W + "/run/clusters/work/pool.npz")
nC = len(pool["contig_names"])
lengths = np.concatenate([pool["contig_len"], pool["read_len"]]).astype(np.int64)
names = pq.read_table(W + "/run/clusters/fragment_clusters.parquet", columns=["fragment"]).column("fragment").to_pylist()
fr = pd.read_csv(W + "/truth/fragments.tsv", sep="\t", usecols=["fragment", "src"], dtype={"src": str})
pr = pd.read_csv(W + "/truth/pairs.tsv.gz", sep="\t", usecols=["ordinal", "src"], dtype={"src": str})
cmap = dict(zip(fr.fragment, fr.src)); pmap = dict(zip(pr.ordinal.astype(int), pr.src))
srcs = pd.read_csv(W + "/sources.tsv", sep="\t", dtype={"gid": str})
sidx = {g: i for i, g in enumerate(srcs.gid)}
src = np.empty(len(names), np.int64); kind = np.zeros(len(names), np.int8)
for i, nm in enumerate(names):
    if nm.startswith("sim__reads|"):
        kind[i] = 1; src[i] = sidx[pmap[int(nm.rsplit("|", 1)[1])]]
    else:
        src[i] = sidx[cmap[nm]]
st = th["status"]; indptr = th["indptr"]; gidx = th["gidx"]; w = th["w"]; vocab = [str(x) for x in th["vocab"]]
ok = np.flatnonzero(st == CL.TH_OK)
cl = np.load(W + "/run/clusters/work/clustering.npz")
assert np.array_equal(cl["rows"], ok)
lab_ok = cl["labels"]
ctab = pd.read_csv(W + "/run/clusters/clusters.tsv", sep="\t", dtype={"top_gids": str})
L = json.load(open(W + "/lineages.json"))
log("loaded", len(ok), "informative rows")

# ---------- harness check: reproduce purity and ARI from this join ----------
from sklearn.metrics import adjusted_rand_score
rp = kind[ok] == 1
s_rp, l_rp = src[ok][rp], lab_ok[rp]
dfc = pd.DataFrame({"c": l_rp, "s": s_rp}).value_counts().reset_index(name="n")
purity = dfc.groupby("c").n.max().sum() / rp.sum(); ari = adjusted_rand_score(s_rp, l_rp)
log("purity", round(purity, 4), "ARI", round(ari, 4), "read pairs", int(rp.sum()))
assert abs(purity - 0.8728) < 6e-4 and abs(ari - 0.7229) < 6e-4

# ---------- neighbourhoods (production rule) ----------
edges = CL.parse_skani_triangle(glob.glob(W + "/run/clusters/work/ani/skani_triangle.*.tsv.gz")[0])
comp, nbrec = CL.neighbourhoods(th, "nbhd-pre-85", ani_edges=edges)
log("neighbourhoods", nbrec["n_neighbourhoods"], "multi", nbrec["n_multi"])

# ---------- per-organism spread (genomes, neighbourhoods, clusters covering 90%) ----------
bg = th["best_g"][ok]
def cover90(s, g):
    d = pd.DataFrame({"s": s, "g": g}).value_counts().reset_index(name="n")
    out = {}
    for sv, grp in d.groupby("s"):
        c = np.sort(grp.n.values)[::-1]; cs = np.cumsum(c) / c.sum()
        out[int(sv)] = int(np.searchsorted(cs, 0.9 - 1e-12) + 1)
    return out
cg = cover90(s_rp, bg[rp]); cn = cover90(s_rp, comp[bg[rp]]); ccl = cover90(s_rp, l_rp)

# counts per organism over all its pool rows
allc = pd.DataFrame({"s": src, "k": kind, "st": st}).value_counts().reset_index(name="n")
def cnt(sv, k, stv): x = allc[(allc.s == sv) & (allc.k == k) & (allc.st == stv)].n; return int(x.sum())

# cluster majority and eligibility
elig = (ctab.status != "too_small").values  # eligible = not too_small (not_built here)
# cluster leader as in validation/cluster_sim/score.py (cluster_cells): plurality by fragment count over all kinds,
# ties to more bp, then the larger gid string
_cm = pd.DataFrame({"c": lab_ok, "s": src[ok], "bp": lengths[ok]})
clmaj = _cm.groupby(["c", "s"]).agg(n=("bp", "size"), bp=("bp", "sum")).reset_index()
clmaj["gid"] = srcs.gid.values[clmaj.s.values].astype(str)
clmaj = clmaj.sort_values(["c", "n", "bp", "gid"], ascending=[True, False, False, False])
csize = clmaj.groupby("c").n.sum()
cmaj = clmaj.drop_duplicates("c").set_index("c")
lead_counts = cmaj[elig[cmaj.index.values]].s.value_counts()

orgs = []
for i, r in srcs.iterrows():
    lin = L.get(r.gid, {})
    o = dict(i=i, gid=r.gid, species=r.species, genus=r.genus if isinstance(r.genus, str) else None,
             family=r.family if isinstance(r.family, str) else None, phylum=r.phylum, role=r.role,
             relative=int(r.related), n_rel_targets=int(r.n_rel_targets), sim_pairs=int(r.n_pairs),
             pairs_clustered=cnt(i, 1, 0), pairs_nohit=cnt(i, 1, 1), pairs_uninf=cnt(i, 1, 2),
             contigs=int(cnt(i, 0, 0) + cnt(i, 0, 1) + cnt(i, 0, 2)), contigs_clustered=cnt(i, 0, 0),
             cover90_genomes=cg.get(i), cover90_nbhds=cn.get(i), cover90_clusters=ccl.get(i),
             clusters_led=int(lead_counts.get(i, 0)))
    # top best-hit genomes and clusters for this organism's clustered read pairs
    m = s_rp == i
    if m.any():
        gs = pd.Series(bg[rp][m]).value_counts()
        o["top_genomes"] = [[int(g), int(n)] for g, n in gs.head(8).items()]
        cs = pd.Series(l_rp[m]).value_counts()
        o["top_clusters"] = [[int(c), int(n)] for c, n in cs.head(8).items()]
    orgs.append(o)
O = pd.DataFrame(orgs)
for grp, msk in (("with a relative", O.relative == 1), ("no relative", O.relative == 0)):
    sub = O[msk]
    log(grp, len(sub), "median cover90 genomes/nbhds/clusters:",
        sub.cover90_genomes.median(), sub.cover90_nbhds.median(), sub.cover90_clusters.median())

# exemplars: the median organism of each group by clusters covering 90%, among organisms with >= 1,000 clustered pairs
ex = {}
for grp, rv in (("relative", 1), ("norelative", 0)):
    sub = O[(O.relative == rv) & (O.pairs_clustered >= 1000)].sort_values(["cover90_clusters", "gid"])
    ex[grp] = int(sub.iloc[(len(sub) - 1) // 2].i)
log("exemplars", {k: (O.loc[v, "species"], O.loc[v, "cover90_clusters"]) for k, v in ex.items()})

# ---------- reference layout ----------
used = np.unique(gidx[CL._ranges(indptr[ok], np.diff(indptr)[ok])])
B = sp.csr_matrix((np.ones(len(gidx)), gidx, indptr), shape=(len(st), len(vocab)))[ok]
B.data[:] = 1.0
Co = (B.T @ B).tocsr()  # co-occurrence counts; diagonal = fragments holding the genome
mass = Co.diagonal().astype(np.int64)
Co.setdiag(0); Co.eliminate_zeros()
gi = {g: i for i, g in enumerate(vocab)}
Ar, Ac = [], []
for g, h, ani, afq, afr in edges:
    if ani >= 85 and max(afq, afr) >= 15 and g in gi and h in gi:
        Ar += [gi[g], gi[h]]; Ac += [gi[h], gi[g]]
A = sp.csr_matrix((np.ones(len(Ar)), (Ar, Ac)), shape=Co.shape)
A.data[:] = 1.0
# affinity: Jaccard of co-occurrence, plus 1 for an ANI-85 link, plus self
D = mass.astype(float)
Cc = Co.tocoo()
jac = Cc.data / (D[Cc.row] + D[Cc.col] - Cc.data)
J = sp.csr_matrix((jac, (Cc.row, Cc.col)), shape=Co.shape)
F = (J + A + sp.identity(len(vocab), format="csr")).tocsr()[used][:, used]
isolated = int(((F > 0).sum(axis=1).A1 == 1).sum())
log("layout nodes", len(used), "isolated (no co-hit, no ANI link)", isolated)
# lineage start positions (NCBI; used only to place otherwise unconnected references)
def tok(g, r):
    v = (L.get(vocab[g]) or {}).get(r)
    return f"{r}:{v}" if v else None
toks = {}
rows_, cols_, vals_ = [], [], []
wt = {"Phylum": 1.0, "Class": 0.8, "Order": 0.6, "Family": 0.45, "Genus": 0.3}
for j, g in enumerate(used):
    for r in RANKS:
        t = tok(g, r)
        if t is None: continue
        rows_.append(j); cols_.append(toks.setdefault(t, len(toks))); vals_.append(wt[r])
T = sp.csr_matrix((vals_, (rows_, cols_)), shape=(len(used), len(toks)))
import umap
os.environ.setdefault("NUMBA_NUM_THREADS", "4")
init = umap.UMAP(n_components=2, metric="cosine", n_neighbors=30, min_dist=0.5, random_state=1729,
                 n_jobs=1).fit_transform(T)
init = (init - init.mean(0)) / init.std(0) * 3
# lineage enters only as a weak tie-breaker (weight EPS): a reference with no co-hit and no ANI link has an all-zero
# data row, so without it UMAP would attach it to arbitrary neighbours; with it, such a reference sits among its
# NCBI relatives. Where co-hit or ANI links exist they dominate (EPS**2 << 1).
EPS = 0.05
Tn = sp.csr_matrix(T.multiply(1.0 / np.maximum(np.sqrt(T.multiply(T).sum(axis=1)).A1, 1e-12)[:, None]))
Fn = sp.csr_matrix(F.multiply(1.0 / np.sqrt(F.multiply(F).sum(axis=1)).A1[:, None]))
X = sp.hstack([Fn, EPS * Tn]).tocsr()
pos = umap.UMAP(n_components=2, metric="cosine", n_neighbors=15, min_dist=0.15, random_state=1729, init=init,
                n_jobs=1).fit_transform(X)
log("layout done")
gpos = np.full((len(vocab), 2), np.nan); gpos[used] = pos
# normalise to a 0..1000 square
lo, hi = np.nanmin(gpos, 0), np.nanmax(gpos, 0); span = (hi - lo).max()
gpos = (gpos - lo) / span * 1000

# ---------- fragment positions: weighted centroid of hit genomes + pile jitter ----------
rng = np.random.default_rng(1729)
sets = [tuple(gidx[indptr[r]:indptr[r + 1]]) for r in ok]
pile = pd.Series(sets).map(pd.Series(sets).value_counts()).values
cx = np.zeros(len(ok)); cy = np.zeros(len(ok))
for j, r in enumerate(ok):
    a, b = indptr[r], indptr[r + 1]
    ww = w[a:b].astype(float); gg = gidx[a:b]
    cx[j] = (gpos[gg, 0] * ww).sum() / ww.sum(); cy[j] = (gpos[gg, 1] * ww).sum() / ww.sum()
R = 0.06 * np.sqrt(pile)  # the largest pile (~63,600) gets radius ~15 of 1000
ang = rng.random(len(ok)) * 2 * np.pi; rad = R * np.sqrt(rng.random(len(ok)))
fx = cx + rad * np.cos(ang); fy = cy + rad * np.sin(ang)

# ---------- sample for drawing: all contigs, read pairs proportional with a floor per organism ----------
TARGET = 120_000
okc = kind[ok] == 0
sel = np.zeros(len(ok), bool); sel[okc] = True
rpi = np.flatnonzero(~okc)
per = pd.Series(src[ok][rpi]).value_counts()
budget = TARGET - okc.sum()
frac = budget / len(rpi)
for s_, n_ in per.items():
    idx = rpi[src[ok][rpi] == s_]
    k = min(len(idx), max(300, int(round(n_ * frac))))
    sel[rng.choice(idx, size=k, replace=False)] = True
log("drawn", int(sel.sum()), "of", len(ok))
P = pd.DataFrame({"x": np.round(fx[sel], 1), "y": np.round(fy[sel], 1), "o": src[ok][sel], "c": lab_ok[sel],
                  "k": kind[ok][sel], "b": bg[sel], "id": np.round(th["best_id"][ok][sel] * 1000).astype(int),
                  "n": np.diff(indptr)[ok][sel]})
os.makedirs(SITE, exist_ok=True)
P.to_csv(SITE + "/points.csv", index=False)

# ---------- side tables ----------
def lin(g, r): return (L.get(vocab[g]) or {}).get(r)
G = [dict(i=int(g), gid=vocab[g], sp=lin(g, "Species"), ge=lin(g, "Genus"), fa=lin(g, "Family"), ph=lin(g, "Phylum"),
          x=round(float(gpos[g, 0]), 1), y=round(float(gpos[g, 1]), 1), m=int(mass[g]), nb=int(comp[g]))
     for g in used]
with open(SITE + "/genomes.json", "w") as fh:
    fh.write("[\n" + ",\n".join(json.dumps(x, separators=(",", ":")) for x in G) + "\n]\n")
clist = []
for c in range(int(lab_ok.max()) + 1):
    row = ctab.iloc[c]; assert int(row.cluster) == c
    mj = cmaj.loc[c] if c in cmaj.index else None
    clist.append(dict(c=c, n=int(row.n_members), el=bool(elig[c]), tier=row.tier,
                      lead=(str(row.top_gids).split(";")[0] if isinstance(row.top_gids, str) else None),
                      mo=int(mj.s) if mj is not None else None,
                      ms=round(float(mj.n) / float(csize.loc[c]), 3) if mj is not None else None))
with open(SITE + "/clusters.json", "w") as fh:
    fh.write("[\n" + ",\n".join(json.dumps(x, separators=(",", ":")) for x in clist) + "\n]\n")
with open(SITE + "/organisms.json", "w") as fh:
    fh.write("[\n" + ",\n".join(json.dumps(x, separators=(",", ":"), default=lambda v: None) for x in orgs) + "\n]\n")
meta = dict(pairs_total=int((kind == 1).sum()), pairs_clustered=int(rp.sum()),
            pairs_nohit=int(((kind == 1) & (st == 1)).sum()), pairs_uninf=int(((kind == 1) & (st == 2)).sum()),
            contigs_total=int((kind == 0).sum()), contigs_clustered=int(okc.sum()), drawn=int(sel.sum()),
            floor=300, purity=round(float(purity), 4), ari=round(float(ari), 4), n_clusters=int(lab_ok.max()) + 1,
            n_eligible=int(elig.sum()), n_neighbourhoods=int(nbrec["n_neighbourhoods"]), layout_nodes=int(len(used)),
            isolated_nodes=isolated, exemplars=ex,
            median_cover90={grp: {k: float(O[O.relative == rv][f"cover90_{k}"].median())
                                  for k in ("genomes", "nbhds", "clusters")}
                            for grp, rv in (("relative", 1), ("norelative", 0))})
json.dump(meta, open(SITE + "/meta.json", "w"), indent=1)
O.drop(columns=["top_genomes", "top_clusters"], errors="ignore").to_csv(HERE + "/organisms_table.tsv", sep="\t", index=False)
np.savez_compressed(HERE + "/positions_all.npz", rows=ok, x=fx, y=fy, cx=cx, cy=cy, pile=pile)
log("written", SITE, "seconds", round(time.time() - t00, 1))
