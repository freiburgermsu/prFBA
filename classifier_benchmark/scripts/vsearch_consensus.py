#!/usr/bin/env python
"""vsearch_consensus.py: QIIME 2 classify-consensus-vsearch (defaults) and VSEARCH top hit,
on the shared reference, in include mode and in the masked exclude_<tau> modes.

QIIME 2 defaults (q2-feature-classifier _vsearch.py / _consensus_assignment.py):
  vsearch --usearch_global --id 0.8 --query_cov 0.8 --strand both --maxaccepts 10
          --maxrejects 0 (all) --output_no_hits   (iddef 2, wordlength 8: vsearch defaults)
  consensus: cumulative-rank labels; threshold = ceil(n * 0.51); walking from the deepest
  rank up, the first rank whose most common label has count >= threshold is the call,
  score = count / n; a single hit is taken whole (score 1); no hit -> Unassigned.

Masking.  vsearch accepts candidates in k-mer order and prints the accepted hits sorted by
identity.  On a database without E(key) it would accept the first 10 non-excluded candidates.
Here the search accepts 10 + |E| candidates (enough to keep 10 after dropping E) and the 10
most identical non-excluded hits are kept.  This differs from a rebuilt database only in
which 10 hits survive when more than 10 qualify; the size of that effect is measured in
include mode by the "emulated include" (same procedure with E empty: the 10 most identical
of the deep search) against the exact include run.

Subcommands
  plan  --inputs --excl-dir --work      per distinct sequence, the depth M = 10 + max |E_0.987|
                                        over its keys; writes work/bucket_<M>.fasta
  call  --inputs --excl-dir --work --out
        include  : work/include.tsv (exact q2 run, maxaccepts 10)
        exclude  : work/deep_<M>.tsv  (all buckets)
        writes out/vsearch_consensus_<panel>_<mode>.npz and out/vsearch_tophit_<panel>_<mode>.npz
        (keys, node[n,7] = node id per rank or -1, conf[n,7]) plus the emulated include, and
        *_noN variants without references holding an N run >= 20 (vsearch scores N as a match).

Strand.  QIIME 2's default is --strand both; here --strand plus.  Queries and references are in
rRNA orientation (orientation_check.py finds no reverse-complemented reference), and on this
reference the minus strand only adds references with long N runs, which vsearch scores as
identical to anything (40-query test: all 241 minus-strand hits, 25 consensus calls changed,
40x the run time).
"""
from __future__ import annotations

import argparse
import glob
import os
import sys
from collections import Counter
from math import ceil

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

BUCKETS = [16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144]
TAUS = ["0.987", "0.995"]
MINC = 0.51


def consensus_nodes(paths, node_of, minc=MINC):
    """-> node ids per rank (-1 beyond the consensus depth) and per-rank conf (the score)."""
    node = np.full(7, -1, np.int32)
    conf = np.zeros(7, np.float32)
    n = len(paths)
    if n == 0:
        return node, conf
    if n == 1:
        p, sc = paths[0], 1.0
        depth = 7
    else:
        thr = ceil(n * minc)
        depth, sc, p = 0, 0.0, None
        for r in range(6, -1, -1):
            lab, cnt = Counter(q[: r + 1] for q in paths).most_common(1)[0]
            if cnt >= thr:
                depth, sc, p = r + 1, round(cnt / n, 3), lab
                break
    for r in range(depth):
        node[r] = node_of[r][p[: r + 1]]
        conf[r] = sc
    return node, conf


def load_hits(path, ref_index):
    """userout query+target+id -> dict md5 -> int32 ref indices in output (identity) order."""
    d = pd.read_csv(path, sep="\t", header=None, names=["q", "t", "id"], dtype={"q": str, "t": str})
    d = d[d["t"] != "*"]
    ri = ref_index.get_indexer(d["t"])
    assert (ri >= 0).all()
    d = d.assign(ri=ri.astype(np.int32))
    # vsearch prints hits of a query together, best first; keep that order
    return {q: g["ri"].to_numpy() for q, g in d.groupby("q", sort=False)}


def plan(a):
    uq_ids, uq_seqs = BC.read_fasta(os.path.join(a.inputs, "unique_queries.fasta"))
    need = {}
    for p in a.panels.split(","):
        Q = BC.Queries(a.inputs, p)
        ex = np.load(os.path.join(a.excl_dir, f"excl_{p}.npz"))
        assert list(ex["keys"]) == Q.key
        n = np.diff(ex["indptr_0.987"])
        for m, k in zip(Q.seq_md5, n):
            need[m] = max(need.get(m, 0), int(k))
    os.makedirs(a.work, exist_ok=True)
    fhs = {}
    counts = Counter()
    for m, s in zip(uq_ids, uq_seqs):
        M = 10 + need.get(m, 0)
        b = next(x for x in BUCKETS if x >= M)
        if b not in fhs:
            fhs[b] = open(os.path.join(a.work, f"bucket_{b}.fasta"), "w")
        fhs[b].write(f">{m}\n{s}\n")
        counts[b] += 1
    for fh in fhs.values():
        fh.close()
    for b in sorted(counts):
        print(f"bucket {b:>6}: {counts[b]:,} sequences")


def stream_hits(paths, ref_pos):
    """Deep search output, one query block at a time: yield (md5, int32 ref indices in output order).
    vsearch writes all hits of a query together, best first; '*' marks a query without hits."""
    for path in paths:
        cur, buf = None, []
        with open(path) as fh:
            for line in fh:
                q, t, _ = line.split("\t", 2)
                if q != cur:
                    if cur is not None:
                        yield cur, np.array(buf, np.int32)
                    cur, buf = q, []
                if t != "*":
                    buf.append(ref_pos[t])
        if cur is not None:
            yield cur, np.array(buf, np.int32)


def call(a):
    refs = BC.Refs(a.inputs)
    ref_index = pd.Index(refs.md5)
    ref_pos = {m: i for i, m in enumerate(refs.md5)}
    paths = [refs.leaf_path[l] for l in refs.leaf_of_ref]
    node_of = [dict() for _ in range(7)]
    for lf, p in enumerate(refs.leaf_path):
        for r in range(7):
            node_of[r][p[: r + 1]] = int(refs.anc[r, lf])
    # references with a run of >= 20 N: vsearch counts N as matching any base, so a query aligned
    # onto the run scores ~100% (these are the only minus-strand "hits" under --strand both);
    # the *_noN variants drop them from the hit lists (sensitivity analysis)
    import re
    _, rseqs = BC.read_fasta(os.path.join(a.inputs, "refs.fasta"))
    nref = np.array([max((len(x) for x in re.findall("N{20,}", s.upper())), default=0) >= 20 for s in rseqs])
    del rseqs
    print(f"references with an N run >= 20: {int(nref.sum()):,}", flush=True)
    inc = load_hits(os.path.join(a.work, "include.tsv"), ref_index)
    deep_files = sorted(glob.glob(os.path.join(a.work, "deep_*.tsv")))
    panels = a.panels.split(",")
    PQ = {p: BC.Queries(a.inputs, p) for p in panels}
    EX = {p: np.load(os.path.join(a.excl_dir, f"excl_{p}.npz")) for p in panels} if deep_files else {}
    for p in EX:
        assert list(EX[p]["keys"]) == PQ[p].key
    EXP = {(p, t): (EX[p][f"indptr_{t}"], EX[p][f"refs_{t}"]) for p in EX for t in TAUS}
    modes = ["include"] + (["include_emulated"] + [f"exclude_{t}" for t in TAUS] if deep_files else [])
    res = {(p, mode, k): (np.full((PQ[p].n, 7), -1, np.int32), np.zeros((PQ[p].n, 7), np.float32))
           for p in panels for mode in modes for k in ("consensus", "tophit", "consensus_noN", "tophit_noN")}

    def put(p, mode, i, hits):
        for suf, hh in (("", hits), ("_noN", hits[~nref[hits]] if len(hits) else hits)):
            hh = hh[:10]
            hp = [paths[r] for r in hh]
            nd, cf = consensus_nodes(hp, node_of)
            res[(p, mode, "consensus" + suf)][0][i], res[(p, mode, "consensus" + suf)][1][i] = nd, cf
            if len(hp):
                lf = refs.leaf_of_ref[hh[0]]
                res[(p, mode, "tophit" + suf)][0][i] = refs.anc[:, lf]
                res[(p, mode, "tophit" + suf)][1][i] = 1.0

    empty = np.zeros(0, np.int32)
    uses = {}
    for p in panels:
        for i, m in enumerate(PQ[p].seq_md5):
            uses.setdefault(m, []).append((p, i))
            put(p, "include", i, inc.get(m, empty))
    print(f"include hits for {len(inc):,} sequences", flush=True)
    seen = 0
    for m, hits in stream_hits(deep_files, ref_pos):
        seen += 1
        for p, i in uses.get(m, []):
            put(p, "include_emulated", i, hits)
            for t in TAUS:
                ip, rr = EXP[(p, t)]
                E = rr[ip[i]: ip[i + 1]]
                put(p, f"exclude_{t}", i, hits[~np.isin(hits, E)] if len(E) else hits)
        if seen % 20000 == 0:
            print(f"  deep blocks read: {seen:,}", flush=True)
    if deep_files:
        print(f"deep hits for {seen:,} of {len(uses):,} sequences", flush=True)
    os.makedirs(a.out, exist_ok=True)
    for (p, mode, k), (nd, cf) in res.items():
        outp = os.path.join(a.out, f"vsearch_{k}_{p}_{mode}.npz")
        np.savez_compressed(outp, keys=np.array(PQ[p].key), node=nd, conf=cf)
        print(f"{k} {p} {mode}: called per rank {(nd >= 0).sum(0).tolist()} of {PQ[p].n}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["plan", "call"])
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--excl-dir", default=None)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--panels", default="original,kmeans,random")
    a = ap.parse_args()
    a.excl_dir = a.excl_dir or a.inputs
    plan(a) if a.cmd == "plan" else call(a)


if __name__ == "__main__":
    main()
