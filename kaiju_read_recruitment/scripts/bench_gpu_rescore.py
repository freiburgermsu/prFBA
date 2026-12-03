#!/usr/bin/env python3
"""Can gpusw (GPU Smith-Waterman, one pair per CUDA thread, full DP, score only) do the
read-vs-genome scoring step of mag_read_lca.py?

Takes the first N reads of a classify run that have alignments, cuts each candidate genome
window out of the DB (the minimap2 alignment span plus the read's unaligned overhangs plus a
pad), orients the read, and scores every (read, window) pair on the GPU with a minimap2
map-ont-like affine scheme (match 2, mismatch -4, gap open -6, extend -2; minimap2's second,
long-gap piece has no gpusw equivalent). Reports GCUPS at read scale and whether the best
genome / tie set per read agree with minimap2's AS.

usage: bench_gpu_rescore.py --db DB --run PREFIX --reads R.fastq --n 2000 --out JSON
"""
import argparse, gzip, json, os, sys, time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
import gpusw  # noqa: E402

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--pad", type=int, default=50)
    ap.add_argument("--max-len", type=int, default=0, help="skip reads longer than this (0 = keep all)")
    ap.add_argument("--kernel", choices=["thread", "warp"], default="thread",
                    help="gpusw one-pair-per-thread kernel, or gpusw.warp (one pair per warp)")
    ap.add_argument("--K", type=int, default=8, help="warp kernel: query columns per lane")
    ap.add_argument("--band-min", type=int, default=0, help="warp kernel: band half-width floor (0 = full DP)")
    ap.add_argument("--band-frac", type=float, default=0.05, help="warp kernel: band half-width as a fraction of read length")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    # candidates: best alignment per (read, genome) from the slim PAF
    cand, order = defaultdict(dict), []
    with gzip.open(a.run + ".paf.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            r = f[0]
            if r not in cand:
                if len(order) >= a.n:
                    break
                if a.max_len and int(f[1]) > a.max_len:
                    continue
                order.append(r)
            g = f[5].split("::", 1)[0]
            AS = int(next(t[5:] for t in f[12:] if t.startswith("AS:i:")))
            prev = cand[r].get(g)
            if prev is None or AS > prev[0]:
                cand[r][g] = (AS, int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]))
    cand = {r: cand[r] for r in order}
    need_t = {h[5] for c in cand.values() for h in c.values()}
    need_r = set(cand)
    # sequences
    t0 = time.time()
    tseq, name, buf = {}, None, []
    with open(os.path.join(a.db, "db.fna")) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in need_t:
                    tseq[name] = "".join(buf)
                name, buf = line[1:].strip(), []
            elif name in need_t:
                buf.append(line.strip())
        if name in need_t:
            tseq[name] = "".join(buf)
    rseq = {}
    with open(a.reads) as fh:
        while len(rseq) < len(need_r):
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip(); fh.readline(); fh.readline()
            rid = h[1:].split()[0]
            if rid in need_r:
                rseq[rid] = s
    load_s = time.time() - t0
    # pairs
    Q, R, meta, DG = [], [], [], []
    for r, c in cand.items():
        s = rseq[r]
        for g, (AS, qlen, qs, qe, strand, tname, ts, te) in c.items():
            T = tseq[tname]
            if strand == "+":
                lo, hi, q = ts - qs - a.pad, te + (qlen - qe) + a.pad, s
            else:
                lo, hi, q = ts - (qlen - qe) - a.pad, te + qs + a.pad, s.translate(COMP)[::-1]
            Q.append(q)
            R.append(T[max(lo, 0):min(hi, len(T))])
            # expected row of read column j: j + (alignment-implied read start in the window)
            DG.append((ts - qs if strand == "+" else ts - (qlen - qe)) - max(lo, 0))
            meta.append((r, g, AS))
    cells = sum(len(q) * len(t) for q, t in zip(Q, R))
    sch = gpusw.Scheme(mode="local", match=2, mismatch=-4, gap_open=-6, gap_extend=-2)
    ident = None
    if a.kernel == "warp":
        from gpusw import warp
        warp.score_pairs(Q[:50], R[:50], sch, K=a.K)                          # JIT warm-up
        t0 = time.time()
        bands = None
        if a.band_min:
            bands = np.maximum(a.band_min, (a.band_frac * np.array([len(x) for x in Q])).astype(int))
        o = warp.score_pairs(Q, R, sch, K=a.K, diag=DG if bands is not None else None, band=bands)
        sc, ident = o["score"], o["identity"]
    else:
        gpusw.align_pairs(Q[:50], R[:50], scheme=sch, return_ids=False)      # JIT warm-up
        t0 = time.time()
        sc = gpusw.align_pairs(Q, R, scheme=sch, return_ids=False)
        sc = np.asarray(getattr(sc, "scores", sc)).ravel()
    gpu_s = time.time() - t0
    # agreement with minimap2 AS
    per = defaultdict(list)
    for (r, g, AS), s in zip(meta, sc):
        per[r].append((g, AS, int(s)))
    # identity of the GPU's best pair per read vs minimap2's (1 - de) for that read/genome
    id_err = []
    if ident is not None:
        mm_id = {}
        with gzip.open(a.run + ".paf.gz", "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] in cand:
                    g = f[5].split("::", 1)[0]
                    AS = int(next(t[5:] for t in f[12:] if t.startswith("AS:i:")))
                    de = float(next(t[5:] for t in f[12:] if t.startswith("de:f:")))
                    if AS == cand[f[0]][g][0]:
                        mm_id[(f[0], g)] = 1 - de
        for (r, g, AS), v in zip(meta, ident):
            if (r, g) in mm_id:
                id_err.append(v - mm_id[(r, g)])
    same_best = same_ties = multi = 0
    for r, hs in per.items():
        bm = max(h[1] for h in hs); bg = max(h[2] for h in hs)
        tm = {h[0] for h in hs if h[1] == bm}; tg = {h[0] for h in hs if h[2] == bg}
        same_best += bool(tm & tg)
        same_ties += tm == tg
        multi += len(hs) > 1
    lens = np.array([len(q) for q in Q])
    res = dict(reads=len(per), pairs=len(Q), reads_with_multiple_candidates=multi,
               read_len_median=int(np.median(lens)), read_len_max=int(lens.max()),
               cells=cells, load_seconds=round(load_s, 1), gpu_seconds=round(gpu_s, 2),
               gcups=round(cells / gpu_s / 1e9, 1),
               best_genome_agrees=round(same_best / len(per), 4),
               tie_set_identical=round(same_ties / len(per), 4),
               kernel=a.kernel, K=a.K if a.kernel == "warp" else None,
               band=None if not (a.kernel == "warp" and a.band_min) else dict(min=a.band_min, frac=a.band_frac),
               cells_computed=int(o["cells"]) if a.kernel == "warp" else cells,
               identity_minus_minimap2=None if not id_err else dict(
                   median=round(float(np.median(id_err)), 4),
                   abs_within_0_005=round(float(np.mean(np.abs(id_err) <= 0.005)), 4),
                   abs_within_0_01=round(float(np.mean(np.abs(id_err) <= 0.01)), 4)),
               gpu=gpusw.gpu_info() if hasattr(gpusw, "gpu_info") else None)
    json.dump(res, open(a.out, "w"), indent=1, default=str)
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
