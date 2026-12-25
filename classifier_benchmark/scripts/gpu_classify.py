#!/usr/bin/env python
"""gpu_classify.py: RDP naive Bayes, QIIME 2 naive Bayes and SINTAX with per-query reference masking.

Each method is a faithful GPU port of the official algorithm, trained once on the shared
BV-BRC reference (bench_common.Refs). A query's excluded references are then removed from
the trained model *for that query only*, which equals retraining without them:

  rdp   RDP Classifier 2.x (Wang et al. 2007; rdpstaff/classifier Classifier.java,
        TreeFactory.java): 8-mer presence counts per leaf, word prior (n(w)+0.5)/(N+1),
        log((n(w,g)+P_w)/(M_g+1)), the leaf from all words, 100 bootstraps of
        max(G/8, 5) words drawn with java.util.Random(seed=1) (replicated exactly); a bootstrap
        whose top score is tied picks one tied leaf at random, as RDP does (RDP's draw is
        unseeded, so tied cases match only in distribution). A tied leaf from all words goes
        to the first leaf in label order (RDP: first in its node list).
        Masking subtracts the excluded references' word counts, leaf sizes and priors.
  q2nb  QIIME 2 classify-sklearn naive Bayes (q2-feature-classifier _skl.py and
        classifier.py defaults): HashingVectorizer(char_wb, 7-mers, 8192 features,
        alternate_sign=False, l2), MultinomialNB(alpha=0.001, fit_prior=False), the
        posterior summed down the argmax lineage. Masking subtracts the excluded
        references' feature rows from their class counts; emptied classes drop out.
  sintax SINTAX (Edgar 2016; vsearch src/commands/sintax.cpp): unique 8-mers, 100
        bootstraps of 32 draws with replacement (distinct kept), best reference =
        most shared k-mers, ties to the shorter then earlier reference, hierarchical
        majority vote, at least 50 successful bootstraps. Masking removes excluded
        references from every bootstrap's search. Random draws use numpy, not vsearch's
        SplitMix64, so single calls can differ from vsearch while the distribution matches.

Modes: include (no mask), exclude_0.987, exclude_0.995 (mask = excl_<panel>.npz CSR).
Output: out/<method>_<panel>_<mode>.npz with keys, leaf (int32, -1 = no call) and conf
(n x 7 float32, per-rank confidence of the reported lineage).
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import cupy as cp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

NRUN = 100

# --------------------------------------------------------------------------- java.util.Random
_JM, _JA, _JMASK = 0x5DEECE66D, 0xB, (1 << 48) - 1


def java_raw(seed: int, n: int) -> np.ndarray:
    s = (seed ^ _JM) & _JMASK
    out = np.empty(n, dtype=np.int64)
    for i in range(n):
        s = (s * _JM + _JA) & _JMASK
        out[i] = s >> 17
    return out


_RAW = None
_IDX_CACHE: dict = {}


def java_next_ints(bound: int, count: int) -> np.ndarray:
    """First `count` values of new Random(1).nextInt(bound) (Java 8+ algorithm)."""
    global _RAW
    key = (bound, count)
    if key in _IDX_CACHE:
        return _IDX_CACHE[key]
    if _RAW is None or _RAW.size < count + 2000:
        _RAW = java_raw(1, max(count + 2000, 40000))
    raw = _RAW
    m = bound - 1
    if bound & m == 0:
        out = (bound * raw[:count]) >> 31
    else:
        vals = raw % bound
        rej = (raw - vals + m) > 2**31 - 1
        if not rej[: count].any() and count <= raw.size:
            out = vals[:count]
        else:
            out = np.empty(count, dtype=np.int64)
            k = 0
            for i in range(count):
                while rej[k]:
                    k += 1
                out[i] = vals[k]
                k += 1
    _IDX_CACHE[key] = out
    return out


# --------------------------------------------------------------------------- GPU CSR gather helper
class RefCSR:
    def __init__(self, indptr, words, leaf_of_ref):
        self.indptr = cp.asarray(indptr)
        self.words = cp.asarray(words.astype(np.int32))
        self.leaf = cp.asarray(leaf_of_ref)

    def gather(self, refs_gpu):
        """(word, leaf) pairs of the given references' unique words."""
        st = self.indptr[refs_gpu]
        ln = self.indptr[refs_gpu + 1] - st
        tot = int(ln.sum())
        if tot == 0:
            return cp.zeros(0, cp.int32), cp.zeros(0, cp.int32)
        cs = cp.cumsum(ln) - ln
        pos = cp.repeat(st - cs, ln.astype(cp.int64)) + cp.arange(tot, dtype=cp.int64)
        return self.words[pos], cp.repeat(self.leaf[refs_gpu], ln.astype(cp.int64))


# --------------------------------------------------------------------------- RDP
class RDP:
    def __init__(self, refs: BC.Refs, indptr, words):
        L = refs.L
        self.L = L
        self.anc = cp.asarray(refs.anc)
        self.csr = RefCSR(indptr, words, refs.leaf_of_ref)
        C32 = cp.zeros(65536 * L, dtype=cp.int32)
        chunk = 60_000_000
        leaf_rep = np.repeat(refs.leaf_of_ref, np.diff(indptr))
        for s in range(0, words.size, chunk):
            w = cp.asarray(words[s: s + chunk].astype(np.int64))
            lf = cp.asarray(leaf_rep[s: s + chunk].astype(np.int64))
            cp.add.at(C32, w * L + lf, 1)
            del w, lf
        assert int(C32.max()) < 65535
        self.C = C32.astype(cp.uint16).reshape(65536, L)
        del C32
        cp.get_default_memory_pool().free_all_blocks()
        self.nw = cp.asarray(np.bincount(words.astype(np.int64), minlength=65536).astype(np.float64))
        self.M = cp.asarray(np.bincount(refs.leaf_of_ref, minlength=L).astype(np.float64))
        self.N = float(refs.n)

    def classify(self, seq: str, excl=None):
        pos = BC.words8(seq)
        G = pos.size
        if len(seq) < 50 or G < 50 - 8:
            return -1, np.zeros(7, np.float32)
        U, inv, cnt = np.unique(pos, return_inverse=True, return_counts=True)
        Ug = cp.asarray(U)
        Cq = self.C[Ug].astype(cp.float64)                  # |U| x L
        nw = self.nw[Ug]
        N = self.N
        M = self.M
        if excl is not None and excl.size:
            eg = cp.asarray(excl)
            w, lf = self.csr.gather(eg)
            lut = cp.full(65536, -1, dtype=cp.int32)
            lut[Ug] = cp.arange(U.size, dtype=cp.int32)
            ui = lut[w]
            keep = ui >= 0
            ui, lf = ui[keep], lf[keep]
            D = cp.zeros(U.size * self.L, dtype=cp.float64)
            cp.add.at(D, ui.astype(cp.int64) * self.L + lf, 1.0)
            Cq -= D.reshape(U.size, self.L)
            nw = nw - cp.bincount(ui, minlength=U.size).astype(cp.float64)
            M = M - cp.bincount(self.csr.leaf[eg], minlength=self.L).astype(cp.float64)
            N = N - excl.size
        Pw = ((nw + 0.5) / (N + 1.0)).astype(cp.float32)          # float32, as TreeFactory
        Mf = M.astype(cp.float32)
        logM = cp.log(Mf + 1.0).astype(cp.float32)
        nz = Cq > 0
        T = cp.where(nz,
                     cp.log((Cq.astype(cp.float32) + Pw[:, None]) / (Mf[None, :] + 1.0)),
                     cp.log(Pw)[:, None] - logM[None, :]).astype(cp.float32)
        T[:, M <= 0] = cp.float32(-1e30)   # finite: 0 * -inf would be NaN in the GEMM
        full = cp.asarray(cnt.astype(np.float32)) @ T
        det = int(cp.argmax(full))
        S = max(G // 8, 5)
        idx = java_next_ints(G, NRUN * S).reshape(NRUN, S)
        flat = (np.arange(NRUN)[:, None] * U.size + inv[idx]).ravel()
        B = cp.asarray(np.bincount(flat, minlength=NRUN * U.size).reshape(NRUN, U.size).astype(np.float32))
        Sc = B @ T
        best = cp.argmax(Sc, axis=1)
        # RDP Classifier.java: a bootstrap run whose top score is shared by several leaves picks one of
        # them at random (randomSelectGenera, unseeded there; seeded per sequence here)
        tie = Sc == Sc.max(axis=1, keepdims=True)
        k = tie.sum(axis=1)
        if bool((k > 1).any()):
            rng = np.random.default_rng(BC.seed_of(seq))
            r = cp.asarray(rng.integers(0, 1 << 30, NRUN)) % k
            pick = cp.argmax(cp.cumsum(tie, axis=1) > r[:, None], axis=1)
            best = cp.where(k > 1, pick, best)
        conf = (self.anc[:, best] == self.anc[:, det][:, None]).mean(axis=1)
        return det, cp.asnumpy(conf).astype(np.float32)


# --------------------------------------------------------------------------- QIIME 2 naive Bayes
class Q2NB:
    ALPHA = 0.001

    def __init__(self, refs: BC.Refs, xref_path, region=False):
        """region=True: xref_path holds one amplicon region's features (q2 extract-reads output), with an
        empty row for every reference the primers did not amplify; those references and any leaf left
        without a reference are absent from the model, as in a classifier trained on the extracted reads."""
        from sklearn.feature_extraction.text import HashingVectorizer
        import scipy.sparse as sp
        self.hv = HashingVectorizer(analyzer="char_wb", n_features=8192, ngram_range=(7, 7),
                                    alternate_sign=False)
        if os.path.exists(xref_path):
            X = sp.load_npz(xref_path).tocsr()
        else:
            X = self.hv.transform(refs.seqs()).tocsr()
            sp.save_npz(xref_path, X)
        self.X = X                                               # CPU CSR, n x 8192, l2 rows
        L = refs.L
        self.L = L
        F = cp.zeros(L * 8192, dtype=cp.float64)
        rows = np.repeat(np.arange(X.shape[0], dtype=np.int64), np.diff(X.indptr))
        leaf = refs.leaf_of_ref.astype(np.int64)
        chunk = 50_000_000
        for s in range(0, X.nnz, chunk):
            k = cp.asarray(leaf[rows[s: s + chunk]] * 8192 + X.indices[s: s + chunk])
            cp.add.at(F, k, cp.asarray(X.data[s: s + chunk]))
            del k
        self.F = F.reshape(L, 8192)
        self.present = (np.diff(X.indptr) > 0) if region else np.ones(X.shape[0], bool)
        self.count = cp.asarray(np.bincount(refs.leaf_of_ref[self.present], minlength=L))
        self.dead = self.count <= 0                              # leaves without a training reference
        self.any_dead = bool(self.dead.any())
        self.flp = cp.log(self.F + self.ALPHA) - cp.log((self.F + self.ALPHA).sum(axis=1, keepdims=True))
        self.anc = cp.asarray(refs.anc)
        self.leaf_np = refs.leaf_of_ref

    def features(self, seqs):
        return cp.asarray(self.hv.transform(seqs).toarray())

    def _post(self, jll):
        jll = jll - jll.max()
        p = cp.exp(jll)
        p /= p.sum()
        c = int(cp.argmax(p))
        conf = cp.stack([p[self.anc[r] == self.anc[r, c]].sum() for r in range(7)])
        return c, cp.asnumpy(conf).astype(np.float32)

    def classify_batch(self, xq):
        """Unmasked: xq (B x 8192) -> list of (leaf, conf)."""
        J = xq @ self.flp.T
        if self.any_dead:
            J[:, self.dead] = -cp.inf
        return [self._post(J[i]) for i in range(J.shape[0])]

    def classify_masked(self, x, excl):
        jll = self.flp @ x
        if self.any_dead:
            jll[self.dead] = -cp.inf
        if excl is not None and excl.size:
            excl = excl[self.present[excl]]
        if excl is not None and excl.size:
            lf = self.leaf_np[excl]
            A, ai = np.unique(lf, return_inverse=True)
            sub = self.X[excl].tocoo()
            D = cp.zeros(A.size * 8192, dtype=cp.float64)
            cp.add.at(D, cp.asarray(ai[sub.row].astype(np.int64) * 8192 + sub.col), cp.asarray(sub.data))
            Ag = cp.asarray(A)
            FA = cp.maximum(self.F[Ag] - D.reshape(A.size, 8192), 0.0)
            cnt = self.count[Ag] - cp.asarray(np.bincount(ai, minlength=A.size))
            fl = cp.log(FA + self.ALPHA) - cp.log((FA + self.ALPHA).sum(axis=1, keepdims=True))
            jA = fl @ x
            jA[cnt <= 0] = -cp.inf
            jll[Ag] = jA
        return self._post(jll)


# --------------------------------------------------------------------------- SINTAX
_SINTAX_SRC = r"""
extern "C" __global__
void sintax_best(const unsigned int* __restrict__ B, const long long W,
                 const int* __restrict__ samp, const unsigned int* __restrict__ excl,
                 const int has_excl, const unsigned short* __restrict__ lens,
                 const long long nref, unsigned long long* __restrict__ best)
{
    long long wi = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    long long qb = blockIdx.y;
    long long q = qb / 100;
    unsigned long long key = 0ULL;
    if (wi < W) {
        unsigned int p0 = 0, p1 = 0, p2 = 0, p3 = 0, p4 = 0, p5 = 0;
        const int* s = samp + qb * 32;
        for (int j = 0; j < 32; j++) {
            int k = s[j];
            if (k < 0) break;
            unsigned int c = B[(long long)k * W + wi], t;
            t = p0 & c; p0 ^= c; c = t;
            t = p1 & c; p1 ^= c; c = t;
            t = p2 & c; p2 ^= c; c = t;
            t = p3 & c; p3 ^= c; c = t;
            t = p4 & c; p4 ^= c; c = t;
            p5 ^= c;
        }
        unsigned int valid = 0xFFFFFFFFu;
        if (has_excl) valid &= ~excl[q * W + wi];
        for (int b = 0; b < 32; b++) {
            long long r = wi * 32 + b;
            if (r >= nref) break;
            if (!((valid >> b) & 1u)) continue;
            unsigned int cnt = ((p0 >> b) & 1u) | (((p1 >> b) & 1u) << 1) | (((p2 >> b) & 1u) << 2)
                             | (((p3 >> b) & 1u) << 3) | (((p4 >> b) & 1u) << 4) | (((p5 >> b) & 1u) << 5);
            if (cnt == 0) continue;
            unsigned long long k2 = ((unsigned long long)cnt << 40)
                                  | ((unsigned long long)(65535u - lens[r]) << 20)
                                  | (unsigned long long)(1048575LL - r);
            if (k2 > key) key = k2;
        }
    }
    for (int off = 16; off > 0; off >>= 1) {
        unsigned long long o = __shfl_down_sync(0xffffffffu, key, off);
        if (o > key) key = o;
    }
    if ((threadIdx.x & 31) == 0 && key) atomicMax(&best[qb], key);
}
"""


class SINTAX:
    def __init__(self, refs: BC.Refs, indptr, words):
        self.n = refs.n
        self.W = (refs.n + 31) // 32
        Bm = cp.zeros(65536 * self.W, dtype=cp.uint32)
        rid = np.repeat(np.arange(refs.n, dtype=np.int64), np.diff(indptr))
        chunk = 60_000_000
        for s in range(0, words.size, chunk):
            w = cp.asarray(words[s: s + chunk].astype(np.int64))
            r = cp.asarray(rid[s: s + chunk])
            cp.add.at(Bm, w * self.W + (r >> 5), (cp.uint32(1) << (r & 31).astype(cp.uint32)))
            del w, r
        self.B = Bm
        self.lens = cp.asarray(np.minimum(refs.length, 65535).astype(np.uint16))
        self.kern = cp.RawKernel(_SINTAX_SRC, "sintax_best")
        self.anc = refs.anc
        self.leaf = refs.leaf_of_ref

    def _samples(self, seq, seed):
        K = np.unique(BC.words8(seq))
        if K.size < 32:
            return None
        rng = np.random.default_rng(seed)
        out = np.full((NRUN, 32), -1, dtype=np.int32)
        draws = rng.integers(0, K.size, size=(NRUN, 32))
        for i in range(NRUN):
            u = list(dict.fromkeys(draws[i].tolist()))
            out[i, : len(u)] = K[u]
        return out

    def run(self, seqs, seeds, excls=None):
        """Batch of <= 600 queries. excls: list of int arrays or None."""
        nq = len(seqs)
        samp = np.full((nq, NRUN, 32), -1, dtype=np.int32)
        ok = np.zeros(nq, bool)
        for i, (s, sd) in enumerate(zip(seqs, seeds)):
            sm = self._samples(s, sd)
            if sm is not None:
                samp[i] = sm
                ok[i] = True
        has = excls is not None
        if has:
            mask = cp.zeros(nq * self.W, dtype=cp.uint32)
            for i, e in enumerate(excls):
                if e is not None and e.size:
                    eg = cp.asarray(e.astype(np.int64))
                    cp.add.at(mask, i * self.W + (eg >> 5), (cp.uint32(1) << (eg & 31).astype(cp.uint32)))
        else:
            mask = cp.zeros(1, dtype=cp.uint32)
        best = cp.zeros(nq * NRUN, dtype=cp.uint64)
        sg = cp.asarray(samp.reshape(-1))
        threads = 256
        grid = ((self.W + threads - 1) // threads, nq * NRUN)
        self.kern(grid, (threads,), (self.B, cp.int64(self.W), sg, mask, cp.int32(1 if has else 0),
                                     self.lens, cp.int64(self.n), best))
        best = cp.asnumpy(best).reshape(nq, NRUN)
        out = []
        for i in range(nq):
            if not ok[i]:
                out.append((-1, np.zeros(7, np.float32)))
                continue
            b = best[i]
            b = b[b > 0]
            r = 1048575 - (b & 0xFFFFF).astype(np.int64)
            out.append(self._vote(self.leaf[r]))
        return out

    def _vote(self, leaves):
        n = leaves.size
        if n < (NRUN + 1) // 2:
            return -1, np.zeros(7, np.float32)
        inc = np.ones(n, bool)
        conf = np.zeros(7, np.float32)
        chosen = None
        for r in range(7):
            ids = self.anc[r, leaves]
            cand = np.where(inc)[0]
            vals, first, counts = np.unique(ids[cand], return_index=True, return_counts=True)
            m = counts.max()
            pick = vals[counts == m][np.argmin(first[counts == m])]
            inc &= ids == pick
            conf[r] = m / n
        chosen = leaves[np.where(inc)[0][0]]
        return int(chosen), conf


# --------------------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", required=True, choices=["rdp", "q2nb", "sintax", "q2nb_region"])
    ap.add_argument("--region-dir", default=None,
                    help="q2nb_region: dir of ref_hash7_<region>.npz (FullLength16S uses inputs/ref_hash7.npz)")
    ap.add_argument("--panel", required=True)
    ap.add_argument("--modes", default="include,exclude_0.987,exclude_0.995")
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--excl", default=None, help="excl_<panel>.npz")
    ap.add_argument("--out", required=True)
    ap.add_argument("--limit", type=int, default=0, help="first N keys only (tests)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    refs = BC.Refs(a.inputs)
    Q = BC.Queries(a.inputs, a.panel)
    keys = Q.key[: a.limit or None]
    seqs = Q.seq[: a.limit or None]
    md5s = Q.seq_md5[: a.limit or None]
    cache = os.path.join(a.inputs, "ref_words8.npz")
    if a.method in ("rdp", "sintax"):
        indptr, words = BC.ref_word_csr(refs, cache)
    ex = np.load(a.excl) if a.excl else None
    if ex is not None:
        assert list(ex["keys"][: len(keys)]) == keys, "exclusion keys out of order"
    method = "q2nb" if a.method == "q2nb_region" else a.method

    def run_mode(M, mode, sub, leaf, conf):
        """classify the keys in sub (indices) into leaf/conf for one mode"""
        t1 = time.time()
        if mode == "include":
            uniq = {}
            for i in sub:
                uniq.setdefault(md5s[i], []).append(i)
            items = list(uniq.items())
            if method == "q2nb":
                for s in range(0, len(items), 512):
                    part = items[s: s + 512]
                    X = M.features([seqs[ix[0]] for _, ix in part])
                    for (m, ix), (lf, cf) in zip(part, M.classify_batch(X)):
                        leaf[ix], conf[ix] = lf, cf
            elif method == "sintax":
                for s in range(0, len(items), 500):
                    part = items[s: s + 500]
                    res = M.run([seqs[ix[0]] for _, ix in part], [BC.seed_of(m) for m, _ in part])
                    for (m, ix), (lf, cf) in zip(part, res):
                        leaf[ix], conf[ix] = lf, cf
            else:
                for j, (m, ix) in enumerate(items):
                    lf, cf = M.classify(seqs[ix[0]])
                    leaf[ix], conf[ix] = lf, cf
                    if j % 5000 == 0:
                        print(f"  {mode} {j}/{len(items)} {time.time() - t1:.0f}s", flush=True)
        else:
            tau = mode.split("_")[1]
            ip, rr = ex[f"indptr_{tau}"], ex[f"refs_{tau}"]
            E = lambda i: rr[ip[i]: ip[i + 1]]  # noqa: E731
            if method == "sintax":
                for s in range(0, len(sub), 300):
                    ids = sub[s: s + 300]
                    res = M.run([seqs[i] for i in ids], [BC.seed_of(md5s[i]) for i in ids], [E(i) for i in ids])
                    for i, (lf, cf) in zip(ids, res):
                        leaf[i], conf[i] = lf, cf
                    if s % 6000 == 0:
                        print(f"  {mode} {s}/{len(sub)} {time.time() - t1:.0f}s", flush=True)
            else:
                for j, i in enumerate(sub):
                    if method == "q2nb":
                        x = M.features([seqs[i]])[0]
                        lf, cf = M.classify_masked(x, E(i))
                    else:
                        lf, cf = M.classify(seqs[i], E(i))
                    leaf[i], conf[i] = lf, cf
                    if j % 5000 == 0:
                        print(f"  {mode} {j}/{len(sub)} {time.time() - t1:.0f}s", flush=True)
        return time.time() - t1

    modes = [m for m in a.modes.split(",")
             if not os.path.exists(os.path.join(a.out, f"{a.method}_{a.panel}_{m}.npz"))]
    for m in set(a.modes.split(",")) - set(modes):
        print("skip", m, flush=True)
    res = {m: (np.full(len(keys), -1, np.int32), np.zeros((len(keys), 7), np.float32)) for m in modes}
    if a.method == "q2nb_region":
        # one classifier per amplicon region, trained on q2 extract-reads output; each key goes to its region's
        regs = sorted(set(Q.region[: len(keys)]))
        for R in regs:
            sub = [i for i in range(len(keys)) if Q.region[i] == R]
            path = (os.path.join(a.inputs, "ref_hash7.npz") if R == "FullLength16S"
                    else os.path.join(a.region_dir, f"ref_hash7_{R}.npz"))
            t0 = time.time()
            M = Q2NB(refs, path, region=R != "FullLength16S")
            print(f"[q2nb_region] {R}: {int(M.present.sum())} references, {int((~M.dead).sum())} leaves, "
                  f"{len(sub)} keys; model ready in {time.time() - t0:.0f}s", flush=True)
            for m in modes:
                dt = run_mode(M, m, sub, *res[m])
                print(f"[q2nb_region] {R} {m} done in {dt:.0f}s", flush=True)
            del M
            cp.get_default_memory_pool().free_all_blocks()
    else:
        if method == "rdp":
            M = RDP(refs, indptr, words)
        elif method == "q2nb":
            M = Q2NB(refs, os.path.join(a.inputs, "ref_hash7.npz"))
        else:
            M = SINTAX(refs, indptr, words)
        print(f"[{a.method}] model ready in {time.time() - t0:.0f}s; L={refs.L}", flush=True)
        for m in modes:
            dt = run_mode(M, m, list(range(len(keys))), *res[m])
            print(f"[{a.method}] {m} done in {dt:.0f}s", flush=True)
    for m in modes:
        outp = os.path.join(a.out, f"{a.method}_{a.panel}_{m}.npz")
        np.savez_compressed(outp, keys=np.array(keys), leaf=res[m][0], conf=res[m][1])
        print(f"[{a.method}] wrote {outp}", flush=True)


if __name__ == "__main__":
    main()
