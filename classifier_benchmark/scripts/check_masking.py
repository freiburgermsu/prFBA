#!/usr/bin/env python
"""check_masking.py: the GPU ports' masked runs equal a model retrained without E(key) (CPU, numpy).

For keys with a non-empty exclusion set E, each model is rebuilt from the kept references only and the
call and per-rank confidence are compared with gpu_classify's exclude_<tau> output:
  RDP     word-presence counts per leaf, word priors, leaf sizes (for the query's words), bootstrap
  q2 NB   per-leaf feature counts and row totals of the kept references (for the query's features)
  SINTAX  the kept database (best hit per bootstrap sample: most shared words, then shortest, then first)
Only the matrix entries a query touches are rebuilt; the result equals a full retrain for that query,
because every other entry multiplies a zero (q2 NB) or is never read (RDP, SINTAX).
One line per key is printed as it finishes.
Usage: check_masking.py INPUTS EXCL_NPZ GPU_OUT PANEL TAU NKEYS
"""
import os
import sys
import types

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402
import gpu_classify as G  # noqa: E402

inputs, exf, gout, panel, tau, nk = sys.argv[1:7]
nk = int(nk)
refs = BC.Refs(inputs)
L, anc, NREF = refs.L, refs.anc, refs.n
leaf_of = refs.leaf_of_ref.astype(np.int64)

# q2 NB: reference x hashed 7-mer counts, column-major (float32), plus per-reference row totals
X = sp.load_npz(os.path.join(inputs, "ref_hash7.npz")).tocsr()
X.data = X.data.astype(np.float32)
rowtot = np.asarray(X.sum(1)).ravel().astype(np.float64)
Xc = X.tocsc()
del X
# RDP / SINTAX: reference x word presence, column-major (float32 data, int32 indices)
indptr, words = BC.ref_word_csr(refs, os.path.join(inputs, "ref_words8.npz"))
Rc = sp.csr_matrix((np.ones(words.size, np.float32), words.astype(np.int32), indptr.astype(np.int64)),
                   shape=(NREF, 65536))
del indptr, words
Rc = Rc.tocsc()
print("matrices ready", flush=True)

Q = BC.Queries(inputs, panel)
ex = np.load(exf)
ip, rr = ex[f"indptr_{tau}"], ex[f"refs_{tau}"]
out = {m: np.load(os.path.join(gout, f"{m}_{panel}_exclude_{tau}.npz")) for m in ("rdp", "q2nb", "sintax")}
nlim = len(out["rdp"]["keys"])
assert list(out["rdp"]["keys"]) == list(ex["keys"][:nlim])
cand = [i for i in range(nlim) if ip[i + 1] > ip[i]]
rng = np.random.default_rng(5)
pick = sorted(rng.choice(cand, size=min(nk, len(cand)), replace=False))

from sklearn.feature_extraction.text import HashingVectorizer  # noqa: E402

hv = HashingVectorizer(analyzer="char_wb", n_features=8192, ngram_range=(7, 7), alternate_sign=False)
sx = types.SimpleNamespace(anc=anc)
lens = np.minimum(refs.length, 65535)
ALPHA = 0.001


def leaf_counts(Ac, cols, keep):
    """[len(cols), L] summed column values of the kept references, per leaf."""
    S = Ac[:, cols].tocoo()
    k = keep[S.row]
    return np.bincount(S.col[k].astype(np.int64) * L + leaf_of[S.row[k]], weights=S.data[k],
                       minlength=len(cols) * L).reshape(len(cols), L)


res = {m: [] for m in out}
for i in pick:
    E = rr[ip[i]: ip[i + 1]]
    keep = np.ones(NREF, bool)
    keep[E] = False
    M = np.bincount(leaf_of[keep], minlength=L).astype(np.float64)   # kept references per leaf
    seq = Q.seq[i]
    # ---- RDP retrained
    pos = BC.words8(seq)
    Gn = pos.size
    U, inv, cnt = np.unique(pos, return_inverse=True, return_counts=True)
    C = leaf_counts(Rc, U, keep)                                       # |U| x L
    nw = C.sum(1)
    N = float(keep.sum())
    Pw = ((nw + 0.5) / (N + 1.0)).astype(np.float32)
    Mf = M.astype(np.float32)
    T = np.where(C > 0, np.log((C.astype(np.float32) + Pw[:, None]) / (Mf[None, :] + 1.0)),
                 np.log(Pw)[:, None] - np.log(Mf + 1.0)[None, :]).astype(np.float32)
    T[:, M <= 0] = np.float32(-1e30)
    det = int(np.argmax(cnt.astype(np.float32) @ T))
    S = max(Gn // 8, 5)
    idx = G.java_next_ints(Gn, G.NRUN * S).reshape(G.NRUN, S)
    flat = (np.arange(G.NRUN)[:, None] * U.size + inv[idx]).ravel()
    B = np.bincount(flat, minlength=G.NRUN * U.size).reshape(G.NRUN, U.size).astype(np.float32)
    Sc = B @ T
    best = np.argmax(Sc, axis=1)
    tie = Sc == Sc.max(axis=1, keepdims=True)
    k = tie.sum(1)
    if (k > 1).any():
        r = np.random.default_rng(BC.seed_of(seq)).integers(0, 1 << 30, G.NRUN) % k
        best = np.where(k > 1, np.argmax(np.cumsum(tie, 1) > r[:, None], 1), best)
    conf = (anc[:, best] == anc[:, det][:, None]).mean(1)
    res["rdp"].append((det == out["rdp"]["leaf"][i], np.abs(conf - out["rdp"]["conf"][i]).max()))
    # ---- q2 NB retrained: jll_l = sum_f x_f log(F_lf + a) - sum_f x_f * log(T_l + 8192 a)
    x = hv.transform([seq])
    fx, vx = x.indices, x.data
    F = leaf_counts(Xc, fx, keep)                                      # |fx| x L
    Tl = np.bincount(leaf_of[keep], weights=rowtot[keep], minlength=L)
    jll = vx @ np.log(F + ALPHA) - vx.sum() * np.log(Tl + 8192 * ALPHA)
    jll[M <= 0] = -np.inf
    p = np.exp(jll - jll.max())
    p /= p.sum()
    c = int(np.argmax(p))
    qc = np.array([p[anc[r] == anc[r, c]].sum() for r in range(7)])
    res["q2nb"].append((c == out["q2nb"]["leaf"][i], np.abs(qc - out["q2nb"]["conf"][i]).max()))
    # ---- SINTAX on the kept database
    sm = G.SINTAX._samples(None, seq, BC.seed_of(Q.seq_md5[i]))
    if sm is None:
        res["sintax"].append((out["sintax"]["leaf"][i] == -1, 0.0))
    else:
        wins = []
        for s in sm:
            s = s[s >= 0]
            cntr = np.asarray(Rc[:, s].sum(1)).ravel()
            cntr[~keep] = 0
            if cntr.max() == 0:
                continue
            top = np.nonzero(cntr == cntr.max())[0]
            top = top[lens[top] == lens[top].min()]
            wins.append(top.min())
        lf, sc = G.SINTAX._vote(sx, leaf_of[np.array(wins, dtype=np.int64)]) if wins else (-1, np.zeros(7))
        res["sintax"].append((lf == out["sintax"]["leaf"][i], np.abs(sc - out["sintax"]["conf"][i]).max()))
    print(f"key {i} |E|={E.size}: " + "; ".join(f"{m} same={bool(v[-1][0])} dconf={v[-1][1]:.4f}"
                                               for m, v in res.items()), flush=True)
for m, v in res.items():
    same = sum(bool(a) for a, _ in v)
    print(f"{m} {panel} exclude_{tau}: same leaf {same}/{len(v)}; max |conf diff| {max(b for _, b in v):.4f}")
