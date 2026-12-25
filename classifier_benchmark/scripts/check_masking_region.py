#!/usr/bin/env python
"""check_masking_region.py: the region-trained q2 NB port's masked runs (gpu_classify --method q2nb_region,
exclude_<tau>) equal a classifier retrained on the region's extracted reads without E(key) (CPU, numpy).

Per key: kept = references the primers amplified (non-empty row in ref_hash7_<region>.npz; FullLength16S:
every reference) and not in E. The model is rebuilt from the kept references only (per-leaf feature
counts and row totals, leaves without a kept reference removed) and the call and per-rank confidence are
compared with the GPU output. Keys are drawn among those whose call changed between include and
exclude_<tau> (the masking did something), N_V4 from V4 and one from each other region.
Usage: check_masking_region.py INPUTS REGION_DIR EXCL_NPZ GPU_OUT PANEL TAU N_V4
"""
import os
import sys

import numpy as np
import scipy.sparse as sp
from sklearn.feature_extraction.text import HashingVectorizer

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

inputs, rdir, exf, gout, panel, tau, nv4 = sys.argv[1:8]
nv4 = int(nv4)
refs = BC.Refs(inputs)
L, anc, NREF = refs.L, refs.anc, refs.n
leaf_of = refs.leaf_of_ref.astype(np.int64)
Q = BC.Queries(inputs, panel)
ex = np.load(exf)
ip, rr = ex[f"indptr_{tau}"], ex[f"refs_{tau}"]
inc = np.load(os.path.join(gout, f"q2nb_region_{panel}_include.npz"))
exc = np.load(os.path.join(gout, f"q2nb_region_{panel}_exclude_{tau}.npz"))
assert list(exc["keys"]) == Q.key and list(inc["keys"]) == Q.key
region = np.array(Q.region)
changed = (inc["leaf"] != exc["leaf"]) & (np.diff(ip) > 0)
rng = np.random.default_rng(7)
pick = []
for R in sorted(set(Q.region)):
    c = np.nonzero(changed & (region == R))[0]
    pick += list(rng.choice(c, size=min(nv4 if R == "V4" else 1, len(c)), replace=False))
hv = HashingVectorizer(analyzer="char_wb", n_features=8192, ngram_range=(7, 7), alternate_sign=False)
ALPHA = 0.001
res = []
for R in sorted(set(region[pick])):
    path = os.path.join(inputs, "ref_hash7.npz") if R == "FullLength16S" else os.path.join(rdir, f"ref_hash7_{R}.npz")
    X = sp.load_npz(path).tocsr()
    X.data = X.data.astype(np.float64)
    present = np.diff(X.indptr) > 0
    rowtot = np.asarray(X.sum(1)).ravel()
    Xc = X.tocsc()
    del X
    for i in [k for k in pick if region[k] == R]:
        E = rr[ip[i]: ip[i + 1]]
        keep = present.copy()
        keep[E] = False
        M = np.bincount(leaf_of[keep], minlength=L)
        x = hv.transform([Q.seq[i]])
        fx, vx = x.indices, x.data
        S = Xc[:, fx].tocoo()
        k = keep[S.row]
        F = np.bincount(S.col[k].astype(np.int64) * L + leaf_of[S.row[k]], weights=S.data[k],
                        minlength=len(fx) * L).reshape(len(fx), L)
        Tl = np.bincount(leaf_of[keep], weights=rowtot[keep], minlength=L)
        jll = vx @ np.log(F + ALPHA) - vx.sum() * np.log(Tl + 8192 * ALPHA)
        jll[M <= 0] = -np.inf
        p = np.exp(jll - jll.max())
        p /= p.sum()
        c = int(np.argmax(p))
        qc = np.array([p[anc[r] == anc[r, c]].sum() for r in range(7)])
        same = c == exc["leaf"][i]
        d = float(np.abs(qc - exc["conf"][i]).max())
        res.append((same, d))
        print(f"key {i} {R} |E|={E.size} kept={int(keep.sum())}: include leaf {inc['leaf'][i]} -> exclude leaf "
              f"{exc['leaf'][i]}; retrained leaf {c} same={bool(same)} max|dconf|={d:.4f}", flush=True)
print(f"q2nb_region {panel} exclude_{tau}: same leaf {sum(a for a, _ in res)}/{len(res)}; "
      f"max |conf diff| {max(b for _, b in res):.4f}")
