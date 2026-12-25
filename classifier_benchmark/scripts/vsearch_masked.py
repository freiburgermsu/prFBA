#!/usr/bin/env python
"""vsearch_masked.py: the masked QIIME 2 VSEARCH consensus (and top hit), emulated per key, for the modes
include_emulated, exclude_0.987 and exclude_0.995.

Definition (the same as the deep-search design it replaces): for each key and mode, the hit list is the
10 most identical references outside E(key, tau) with vsearch identity (iddef 2) >= 0.8 and query
coverage >= 0.8 (q2 classify-consensus-vsearch defaults, --strand plus); the consensus is q2's
_lca_consensus at min_consensus 0.51 and the top hit is the first of the list. include_emulated uses
E = {} and measures this emulation against the real include search (the first 10 accepts in vsearch's
k-mer order). The *_noN variants drop references with an N run >= 20 before taking the 10.

How it is computed (deep searches with maxaccepts 10 + |E| ran ~965 hits/s on FM: 144 M hits, ~41 h):
 1 candidates: every hit >= 95.5% from the exclusion search (excl/cand_R2048.tsv, printed identity).
 2 per key and mode, the top K references outside E by printed identity (ties included) are re-aligned
   with vsearch against a database of just those references (--id 0.8 --query_cov 0.8 --maxaccepts 0
   --maxrejects 0), giving the exact identity and the coverage filter; K = 40, then 400 for keys that
   still have fewer than 10 passing hits and more candidates.
 3 keys still short of 10 passing hits (few references >= 95.5% outside E) get a fallback for the rest.
   --fallback gpu (default): the 64 + x references outside the sequence's candidate list sharing the most
   unique 8-mers with it (x = E references the candidates do not hold; cap 2048), ranked on the GPU
   (sparse reference x 8-mer matrix times the query's 8-mer vector), re-aligned exactly as in step 2.
   --fallback vsearch: a vsearch search for the
   rest: vsearch --id 0.8 --maxid 0.955 --query_cov 0.8 --maxaccepts M (references above 95.5% are
   rejected without counting; the candidates already hold them), M = 32 + the largest number of E
   references the candidates do not hold (they may be accepted below 95.5% and are then dropped),
   capped at 1024.
 4 hit list = passing hits outside E, sorted by exact identity, first 10.
Usage: vsearch_masked.py --inputs inputs --excl-dir inputs --cand excl/cand_R2048.tsv
                         --work out_vsearch_work/masked --out out_vsearch --threads 12
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402
from build_exclusion import read_candidates  # noqa: E402
from vsearch_consensus import consensus_nodes  # noqa: E402

VSEARCH = os.path.expanduser("~/opt/vsearch-2.33.0/vsearch-2.33.0-linux-x86_64/bin/vsearch")
TAUS = ["0.987", "0.995"]
MODES = ["include_emulated"] + [f"exclude_{t}" for t in TAUS]
FIELDS = "query+target+id+ids+alnlen+qlo+qhi+tlo+thi+ql+tl"


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def exact_from(f):
    """vsearch userout fields (strings) after query+target+id -> exact iddef-2 identity"""
    ids, alnlen, qlo, qhi, tlo, thi, ql, tl = map(int, f)
    return ids / (alnlen - ((qlo - 1) + (ql - qhi) + (tlo - 1) + (tl - thi)))


def realign(want, uq_seqs, ref_seqs, threads, tmpdir):
    """want: u -> int array of refs. Per-query mini database; returns u -> {ref: exact identity} for the
    pairs passing --id 0.8 --query_cov 0.8."""
    out = {}
    ulist = sorted(want)

    def one(u):
        rs = want[u]
        qf, rf, of = (os.path.join(tmpdir, f"{x}{u}") for x in ("q", "r", "o"))
        with open(qf, "w") as fh:
            fh.write(f">q\n{uq_seqs[u]}\n")
        with open(rf, "w") as fh:
            for r in rs:
                fh.write(f">{r}\n{ref_seqs[r]}\n")
        subprocess.run([VSEARCH, "--usearch_global", qf, "--db", rf, "--id", "0.8", "--query_cov", "0.8",
                        "--iddef", "2", "--maxaccepts", "0", "--maxrejects", "0", "--strand", "plus",
                        "--threads", "1", "--userout", of, "--userfields", FIELDS, "--quiet"], check=True)
        res = {}
        with open(of) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                res[int(f[1])] = exact_from(f[3:])
        for x in (qf, rf, of):
            os.remove(x)
        return u, res

    with ThreadPoolExecutor(threads) as ex:
        for j, (u, res) in enumerate(ex.map(one, ulist), 1):
            out[u] = res
            if j % 10000 == 0:
                log(f"  re-aligned {j:,}/{len(ulist):,} sequences")
    return out


def gpu_rank(depth, ri, uptr, uq_seqs, words_cache, nref, mem_gb, B=64):
    """depth: u -> N. For each sequence u, the N references outside its candidate list (every hit
    >= 95.5%: re-aligned already or excluded) sharing the most unique 8-mers with it (vsearch's own
    candidate order, without its dust masking), ranked on the GPU: counts = R (refs x 8-mer presence) @ Q."""
    import cupy as cp
    import cupyx.scipy.sparse as cs
    cp.get_default_memory_pool().set_limit(size=int(mem_gb * 2 ** 30))
    z = np.load(words_cache)
    indptr, words = z["indptr"], z["words"]
    R = cs.csr_matrix((cp.ones(len(words), cp.float32), cp.asarray(words.astype(np.int32)),
                       cp.asarray(indptr.astype(np.int32))), shape=(nref, 65536))
    del words
    us = sorted(depth, key=lambda u: depth[u])
    want = {}
    t0 = time.time()
    for s0 in range(0, len(us), B):
        chunk = us[s0: s0 + B]
        Q = np.zeros((65536, len(chunk)), np.float32)
        rows, cols = [], []
        for j, u in enumerate(chunk):
            Q[np.unique(BC.words8(uq_seqs[u])), j] = 1.0
            c = ri[uptr[u]: uptr[u + 1]]
            rows.append(c)
            cols.append(np.full(len(c), j, np.int32))
        C = (R @ cp.asarray(Q)).T.copy()            # (chunk, nref)
        C[cp.asarray(np.concatenate(cols)), cp.asarray(np.concatenate(rows))] = -1.0
        nmax = max(depth[u] for u in chunk)
        top = cp.argsort(-C, axis=1)[:, :nmax].get()
        for j, u in enumerate(chunk):
            want[u] = np.sort(top[j, : depth[u]]).astype(np.int32)
        del C
        if (s0 // B) % 200 == 0:
            log(f"  GPU ranking {s0 + len(chunk):,}/{len(us):,} sequences ({time.time() - t0:.0f}s)")
    log(f"  GPU ranking done in {time.time() - t0:.0f}s")
    return want


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--excl-dir", required=True)
    ap.add_argument("--cand", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--panels", default="original,kmeans,random")
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--limit", type=int, default=0, help="first N keys per panel only (tests)")
    ap.add_argument("--fallback", choices=["gpu", "vsearch"], default="gpu")
    ap.add_argument("--gpu-mem-gb", type=float, default=6.0, help="cupy memory pool cap (shared card)")
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    refs = BC.Refs(a.inputs)
    NREF = refs.n
    ref_ids, ref_seqs = BC.read_fasta(os.path.join(a.inputs, "refs.fasta"))
    nref = np.array([max((len(x) for x in re.findall("N{20,}", s.upper())), default=0) >= 20 for s in ref_seqs])
    uq_ids, uq_seqs = BC.read_fasta(os.path.join(a.inputs, "unique_queries.fasta"))
    uq_index = pd.Index(uq_ids)
    paths = [refs.leaf_path[l] for l in refs.leaf_of_ref]
    node_of = [dict() for _ in range(7)]
    for lf, p in enumerate(refs.leaf_path):
        for r in range(7):
            node_of[r][p[: r + 1]] = int(refs.anc[r, lf])

    # ---- 1 candidates, sorted by query then printed identity (descending)
    cache = os.path.join(a.work, "cand_all.npz")
    if os.path.exists(cache):
        z = np.load(cache)
        qi, ri, pid = z["qi"], z["ri"], z["pid"]
    else:
        qi, ri, pid, _ = read_candidates(a.cand, uq_index, pd.Index(refs.md5), min_pct=0.0)
        o = np.lexsort((-pid, qi))
        qi, ri, pid = qi[o], ri[o], pid[o]
        np.savez(cache, qi=qi, ri=ri, pid=pid)
    uptr = np.searchsorted(qi, np.arange(len(uq_ids) + 1)).astype(np.int64)
    del qi
    log(f"candidates: {len(ri):,} hits over {np.count_nonzero(np.diff(uptr)):,} sequences")

    panels = a.panels.split(",")
    PQ = {p: BC.Queries(a.inputs, p) for p in panels}
    EX = {}
    for p in panels:
        z = np.load(os.path.join(a.excl_dir, f"excl_{p}.npz"))
        assert list(z["keys"]) == PQ[p].key
        EX[p] = {t: (z[f"indptr_{t}"], z[f"refs_{t}"]) for t in TAUS}
    KEYS = [(p, i, uq_index.get_loc(m)) for p in panels for i, m in enumerate(PQ[p].seq_md5)
            if not a.limit or i < a.limit]
    mask = np.zeros(NREF, bool)
    empty = np.zeros(0, np.int32)

    def E_of(p, i, mode):
        if mode == "include_emulated":
            return empty
        ip, rr = EX[p][mode.split("_")[1]]
        return rr[ip[i]: ip[i + 1]]

    def outside(u, E):
        """candidate refs and printed ids of sequence u outside E (descending printed identity)"""
        cr, cp = ri[uptr[u]: uptr[u + 1]], pid[uptr[u]: uptr[u + 1]]
        if len(E):
            mask[E] = True
            keep = ~mask[cr]
            mask[E] = False
            cr, cp = cr[keep], cp[keep]
        return cr, cp

    def select(cr, cp, K):
        if len(cr) <= K:
            return cr
        return cr[cp >= cp[K - 1]]

    # ---- 2 re-alignment of the top candidates, two rounds
    ok = {}            # u -> (refs sorted, exact identity) passing id 0.8 and coverage 0.8
    done = {}          # u -> refs already re-aligned (sorted)
    okmask = np.zeros(NREF, bool)
    dmask = np.zeros(NREF, bool)
    status = {}

    def passing_of(u, cr):
        """candidates of u (in cr order) that passed the re-alignment, with their exact identity"""
        okr = ok.get(u)
        if okr is None or not len(okr[0]):
            return empty, np.zeros(0)
        okmask[okr[0]] = True
        pr = cr[okmask[cr]]
        okmask[okr[0]] = False
        return pr, okr[1][np.searchsorted(okr[0], pr)]

    def evaluate(K):
        """K=40: collect the first selection. K=400: key-modes short of 10 passing hits with candidates
        not yet re-aligned collect a deeper selection, the others are marked ok or fallback. K=None:
        final marking."""
        want = {}
        n_short = n_ext = 0
        for p, i, u in KEYS:
            for mode in MODES:
                cr, cp = outside(u, E_of(p, i, mode))
                if K == 40:
                    sel = select(cr, cp, 40)
                else:
                    pr, _ = passing_of(u, cr)
                    if int((~nref[pr]).sum()) >= 10:
                        status[(p, i, mode)] = "ok"
                        continue
                    dn = done.get(u, empty)
                    dmask[dn] = True
                    truncated = bool((~dmask[cr]).any())
                    dmask[dn] = False
                    if K is None or not truncated:
                        status[(p, i, mode)] = "fallback"
                        n_short += 1
                        continue
                    sel = select(cr, cp, K)
                    n_ext += 1
                if len(sel):
                    want.setdefault(u, []).append(sel)
        return want, n_short, n_ext

    for rnd, K in ((1, 40), (2, 400)):
        status.clear()
        want, n_short, n_ext = evaluate(K)
        want2 = {}
        for u, parts in want.items():
            v = np.unique(np.concatenate(parts)).astype(np.int32)
            dn = done.get(u)
            if dn is not None:
                v = v[~np.isin(v, dn)]
            if len(v):
                want2[u] = v
        log(f"round {rnd} (K={K}): re-align {sum(len(v) for v in want2.values()):,} pairs over {len(want2):,} "
            f"sequences" + (f"; {n_ext:,} key-modes extended, {n_short:,} need the fallback" if rnd > 1 else ""))
        with tempfile.TemporaryDirectory(dir=a.work) as td:
            res = realign(want2, uq_seqs, ref_seqs, a.threads, td)
        for u, d in res.items():
            r_new = np.array(list(d.keys()), np.int32)
            e_new = np.array(list(d.values()), np.float64)
            if u in ok:
                r_new = np.concatenate([ok[u][0], r_new])
                e_new = np.concatenate([ok[u][1], e_new])
            o = np.argsort(r_new)
            ok[u] = (r_new[o], e_new[o])
            dn = done.get(u)
            done[u] = np.sort(want2[u] if dn is None else np.concatenate([dn, want2[u]]))
    status.clear()
    _, n_short, _ = evaluate(None)
    log(f"after re-alignment: {n_short:,} key-modes short of 10 passing hits -> fallback search")

    # ---- 3 fallback search below 95.5% for the sequences of short key-modes
    fb_need = {}
    for (p, i, mode), st in status.items():
        if st != "fallback":
            continue
        u = uq_index.get_loc(PQ[p].seq_md5[i])
        E = E_of(p, i, mode)
        if len(E):
            cr = ri[uptr[u]: uptr[u + 1]]
            mask[cr] = True
            extra = int((~mask[E]).sum())
            mask[cr] = False
        else:
            extra = 0
        fb_need[u] = max(fb_need.get(u, 0), extra)
    fb = {}
    if a.fallback == "gpu":
        depth = {u: min(64 + x, 2048) for u, x in fb_need.items()}
        log(f"fallback (GPU 8-mer ranking + exact re-alignment): {len(depth):,} sequences, "
            f"{sum(depth.values()):,} pairs")
        want = gpu_rank(depth, ri, uptr, uq_seqs, os.path.join(a.inputs, "ref_words8.npz"), NREF, a.gpu_mem_gb)
        with tempfile.TemporaryDirectory(dir=a.work) as td:
            fb = {u: d for u, d in realign(want, uq_seqs, ref_seqs, a.threads, td).items() if d}
    else:
        buckets = {}
        rpos = {m: i for i, m in enumerate(ref_ids)}
        for u, x in fb_need.items():
            M = min(32 + x, 1024)   # cap: E references the candidates miss are mostly above 95.5% (rejected)
            b = 32
            while b < M:
                b *= 2
            buckets.setdefault(b, []).append(u)
        for b in sorted(buckets):
            us = buckets[b]
            fa, of = os.path.join(a.work, f"fallback_{b}.fasta"), os.path.join(a.work, f"fallback_{b}.tsv")
            if not os.path.exists(of):
                with open(fa, "w") as fh:
                    for u in us:
                        fh.write(f">{u}\n{uq_seqs[u]}\n")
                log(f"fallback search maxaccepts {b}: {len(us):,} sequences")
                subprocess.run([VSEARCH, "--usearch_global", fa, "--db", os.path.join(a.inputs, "refs.fasta"),
                                "--id", "0.8", "--maxid", "0.955", "--query_cov", "0.8", "--iddef", "2",
                                "--maxaccepts", str(b), "--maxrejects", "0", "--strand", "plus",
                                "--threads", str(a.threads), "--userout", of + ".part", "--userfields", FIELDS,
                                "--quiet"], check=True)
                os.rename(of + ".part", of)
            with open(of) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    fb.setdefault(int(f[0]), {})[rpos[f[1]]] = exact_from(f[3:])
    fb = {u: (np.array(list(d.keys()), np.int32), np.array(list(d.values()), np.float64)) for u, d in fb.items()}
    log(f"fallback hits for {len(fb):,} of {len(fb_need):,} sequences")

    # ---- 4 hit lists, consensus and top hit
    for p in panels:
        Q = PQ[p]
        for mode in MODES:
            res = {k: (np.full((Q.n, 7), -1, np.int32), np.zeros((Q.n, 7), np.float32))
                   for k in ("consensus", "tophit", "consensus_noN", "tophit_noN")}
            for i, m in enumerate(Q.seq_md5):
                if a.limit and i >= a.limit:
                    break
                u = uq_index.get_loc(m)
                E = E_of(p, i, mode)
                cr, _ = outside(u, E)
                pr, pe = passing_of(u, cr)
                if status.get((p, i, mode)) == "fallback" and u in fb:
                    fr, fe = fb[u]
                    if len(E):
                        mask[E] = True
                    keep = ~mask[fr] & ~np.isin(fr, pr)
                    if len(E):
                        mask[E] = False
                    pr, pe = np.concatenate([pr, fr[keep]]), np.concatenate([pe, fe[keep]])
                order = pr[np.argsort(-pe, kind="stable")].tolist()
                for suf, hh in (("", order), ("_noN", [r for r in order if not nref[r]])):
                    hh = hh[:10]
                    nd, cf = consensus_nodes([paths[r] for r in hh], node_of)
                    res["consensus" + suf][0][i], res["consensus" + suf][1][i] = nd, cf
                    if hh:
                        res["tophit" + suf][0][i] = refs.anc[:, refs.leaf_of_ref[hh[0]]]
                        res["tophit" + suf][1][i] = 1.0
            for k, (nd, cf) in res.items():
                np.savez_compressed(os.path.join(a.out, f"vsearch_{k}_{p}_{mode}.npz"), keys=np.array(Q.key),
                                    node=nd, conf=cf)
                log(f"{k} {p} {mode}: called per rank {(nd >= 0).sum(0).tolist()} of {Q.n}")
    n_fb = sum(1 for s in status.values() if s == "fallback")
    log(f"done: {len(status):,} key-modes, {n_fb:,} used the fallback search")


if __name__ == "__main__":
    main()
