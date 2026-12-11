"""How close step 8's clustering of R2A_B_H2O.v2 is to maximizing the total similarity of fragments to their
clusters: sum over fragments of cos(x_f, normalized centroid of its cluster), x_f = step 8's tf-idf rows
(nbhd-pre-85). Read only; rebuilds X with cluster.py's own functions."""
import os, sys, json, time, numpy as np, scipy.sparse as sp
sys.path.insert(0, os.path.expanduser("~/Documents/prFBA-taxfold"))
from mag_pipeline import cluster as K
RUN = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2")
W = f"{RUN}/clusters/work"
t0 = time.time()
th = K._load_npz(f"{W}/tophits.npz"); th["vocab"] = np.asarray([str(x) for x in th["vocab"]], dtype=object)
ani = json.load(open(f"{W}/ani.json")); path = (ani.get("result", ani).get("output") or ani.get("output"))["path"]
edges = K.parse_skani_triangle(path)
comp, nb = K.neighbourhoods(th, "nbhd-pre-85", ani_edges=edges)
ok, sub, ent = K._informative(th)
pi, pc, pw = K.project_rows(sub, th["gidx"][ent], th["w"][ent], comp, nb["n_neighbourhoods"])
X, idf, df, nfb = K.tfidf_rows(pi, pc, pw, nb["n_neighbourhoods"])
cl = K._load_npz(f"{W}/clustering.npz")
assert np.array_equal(cl["rows"], ok), "rows differ"
lab = cl["labels"]; k = int(lab.max()) + 1; n = X.shape[0]
print(f"X {X.shape}, nnz {X.nnz}, clusters {k}, neighbourhoods {nb['n_neighbourhoods']} ({time.time()-t0:.0f} s)")
lengths = np.load(f"{W}/pool.npz")
nc = len(lengths["contig_len"]); L = np.concatenate([lengths["contig_len"], lengths["read_len"]])[ok].astype(float)

def centroids(lab):
    M = sp.csr_matrix((np.ones(n), (lab, np.arange(n))), shape=(k, n))
    S = (M @ X).toarray()
    nr = np.linalg.norm(S, axis=1); nr[nr == 0] = 1
    return S / nr[:, None], nr

def sims(C, lab):
    own = np.asarray(X.multiply(C[lab]).sum(axis=1)).ravel()
    best = np.empty(n); arg = np.empty(n, np.int64)
    for a in range(0, n, 20000):
        P = (X[a:a + 20000] @ C.T)
        P = np.asarray(P)
        arg[a:a + 20000] = P.argmax(axis=1); best[a:a + 20000] = P.max(axis=1)
    return own, best, arg

C0, _ = centroids(lab)
own, best, arg = sims(C0, lab)
print(f"current: total similarity {own.sum():,.0f} of {n:,} (mean {own.mean():.4f}); length-weighted mean {np.average(own, weights=L):.4f}")
mv = arg != lab; gap = best - own
print(f"fragments whose most similar centroid is another cluster's: {mv.sum():,} ({mv.mean():.3%}); total gain if moved {gap[mv].sum():,.0f}")
# per cluster mean similarity, clusters 2 / 62 / 34 and the distribution
mean_c = np.bincount(lab, weights=own, minlength=k) / np.maximum(np.bincount(lab, minlength=k), 1)
size = np.bincount(lab, minlength=k)
for c in (2, 62, 34, 74, 152, 4, 0, 1):
    m = lab == c
    print(f"  cluster {c}: members {size[c]}, mean cos to own centroid {mean_c[c]:.4f}, median {np.median(own[m]):.4f}, "
          f"share with cos<0.1 {(own[m] < 0.1).mean():.3f}, share preferring another centroid {mv[m].mean():.3f}")
q = np.quantile(mean_c[size >= 20], [0.01, 0.05, 0.1, 0.5])
print("per-cluster mean cos (clusters >= 20 members): 1/5/10/50th pct", np.round(q, 4), " clusters below 0.2:", int(((mean_c < 0.2) & (size >= 20)).sum()))
low = np.argsort(mean_c + (size < 20) * 9)[:8]
print("lowest clusters (>=20 members):", [(int(c), int(size[c]), round(float(mean_c[c]), 4)) for c in low])
print("fragments with cos < 0.1 to own centroid:", int((own < 0.1).sum()), "of which in cluster 2:", int(((own < 0.1) & (lab == 2)).sum()))
# Lloyd iterations to a local optimum (spherical k-means, k fixed, empty clusters allowed)
lab2 = lab.copy(); hist = []
for it in range(30):
    C, _ = centroids(lab2)
    o, b, a = sims(C, lab2)
    hist.append((it, round(float(o.sum())), int((a != lab2).sum())))
    if (a == lab2).all(): break
    lab2 = a
C, _ = centroids(lab2); o, _, _ = sims(C, lab2)
print("Lloyd iterations (it, total sim, moved):", hist)
print(f"converged: total {o.sum():,.0f} (+{(o.sum()-own.sum())/own.sum():.2%}); fragments relabelled vs step 8 {(lab2 != lab).sum():,}; non-empty {len(np.unique(lab2))}")
for c in (2, 62, 34):
    m = lab == c
    dest = np.bincount(lab2[m]); print(f"  step-8 cluster {c}: members now spread over {int((dest>0).sum())} clusters, largest share {dest.max()/m.sum():.3f}; mean cos {o[m].mean():.4f}")
np.savez("kmeans_obj.npz", rows=ok, lab=lab, lab_lloyd=lab2, own=own, own_lloyd=o, best=best)
print(f"done {time.time()-t0:.0f} s")
