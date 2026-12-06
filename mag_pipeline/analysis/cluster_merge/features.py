#!/usr/bin/env python3
"""Reference-free features of every step-8 fragment of a cluster_sim design (PLAN.md): sampled canonical
21-mer occurrences (FracMinHash 1/8) for k-mer coverage, and canonical tetranucleotide counts.
Reads only the design's pool sequences (queries_reads.fa.gz, queries_contigs.fa), never its truth.
Exploratory, 2026-12-06.

  python features.py <design dir> <out.npz>
"""
import gzip
import sys
import time

import numpy as np

K = 21
SAMPLE_SHIFT = 61          # keep a k-mer when its 64-bit hash >> 61 == 0: 1/8
LUT = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT[ch] = i
    LUT[ord(chr(ch).lower())] = i


def canon4_table():
    t = np.zeros(256, dtype=np.int16)
    seen = {}
    for code in range(256):
        b = [(code >> (2 * (3 - j))) & 3 for j in range(4)]
        rc = sum((3 - b[3 - j]) << (2 * (3 - j)) for j in range(4))
        c = min(code, rc)
        if c not in seen:
            seen[c] = len(seen)
        t[code] = seen[c]
    assert len(seen) == 136
    return t


C4 = canon4_table()


def windows(codes, valid_cum, k):
    """forward and reverse-complement codes of every k-window (uint64), and whether it is valid."""
    n = len(codes) - k + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, np.uint64), np.zeros(0, bool)
    a = np.where(codes > 3, 0, codes).astype(np.uint64)
    fwd = np.zeros(n, np.uint64)
    rc = np.zeros(n, np.uint64)
    two = np.uint64(2)
    three = np.uint64(3)
    for m in range(k):
        fwd = (fwd << two) | a[m:m + n]
    for m in range(k - 1, -1, -1):
        rc = (rc << two) | (three - a[m:m + n])
    ok = (valid_cum[k:k + n] - valid_cum[:n]) == 0
    return fwd, rc, ok


def hash64(x):
    x = x * np.uint64(0x9E3779B97F4A7C15)
    x ^= x >> np.uint64(31)
    x = x * np.uint64(0xBF58476D1CE4E5B9)
    x ^= x >> np.uint64(29)
    return x


def process(seqs, row0):
    """seqs: list of bytes (one per fragment; the two mates joined by 'N'). Returns sampled 21-mer
    (codes, rows) and the (len(seqs), 136) tetranucleotide counts."""
    lens = np.fromiter((len(s) + 1 for s in seqs), dtype=np.int64, count=len(seqs))
    buf = np.frombuffer(b"N".join(seqs) + b"N", dtype=np.uint8)
    codes = LUT[buf]
    rowpos = np.repeat(np.arange(len(seqs), dtype=np.int64), lens)
    bad = (codes > 3).astype(np.int64)
    cum = np.concatenate([[0], np.cumsum(bad)])
    f, r, ok = windows(codes, cum, K)
    can = np.minimum(f, r)
    keep = ok & ((hash64(can) >> np.uint64(SAMPLE_SHIFT)) == 0)
    occ_code = can[keep]
    occ_row = (rowpos[:len(ok)][keep] + row0).astype(np.int64)
    f4, _, ok4 = windows(codes, cum, 4)
    idx = rowpos[:len(ok4)][ok4] * 136 + C4[f4[ok4].astype(np.int64)]
    tnf = np.bincount(idx, minlength=len(seqs) * 136).reshape(len(seqs), 136)
    return occ_code, occ_row, tnf


def main(W, out):
    t0 = time.time()
    wk = W + "/run/clusters/work"
    pool = np.load(wk + "/pool.npz")
    cn = pool["contig_names"]
    clen = pool["contig_len"]
    ro = pool["read_ordinal"]
    nC, nR = len(cn), len(ro)
    # contigs: queries_contigs.fa names c<i> = pool row i
    cseq = [None] * nC
    name, parts = None, []
    with open(wk + "/queries_contigs.fa", "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    cseq[name] = b"".join(parts)
                name, parts = int(line[2:].split()[0]), []
            else:
                parts.append(line.strip())
    if name is not None:
        cseq[name] = b"".join(parts)
    assert all(s is not None for s in cseq)
    assert np.array_equal(np.array([len(s) for s in cseq]), clen), "contig lengths differ from pool.npz"
    # reads: r<j>/1, /2 with j = position in pool.npz read_ordinal (cluster.py writes them so;
    # read_ordinal is sorted) -> pool row nC + j
    assert np.all(np.diff(ro) > 0)
    m1 = [None] * nR
    m2 = [None] * nR
    with gzip.open(wk + "/queries_reads.fa.gz", "rb") as fh:
        it = iter(fh)
        for h in it:
            s = next(it).strip()
            o, mate = h[2:].strip().split(b"/")
            j = int(o)
            if mate == b"1":
                m1[j] = s
            else:
                m2[j] = s
    assert all(x is not None for x in m1) and all(x is not None for x in m2)
    print(f"parsed {nC} contigs, {nR} pairs in {time.time() - t0:.0f} s", flush=True)
    oc, orow, tnf_parts = [], [], []
    c_code, c_row, c_tnf = process(cseq, 0)
    CH = 100_000
    for s in range(0, nR, CH):
        seqs = [m1[j] + b"N" + m2[j] for j in range(s, min(nR, s + CH))]
        a, b, t = process(seqs, nC + s)
        oc.append(a)
        orow.append(b)
        tnf_parts.append(t.astype(np.uint16))
    r_code = np.concatenate(oc)
    r_row = np.concatenate(orow)
    np.savez(out, nC=nC, nR=nR, c_code=c_code, c_row=c_row.astype(np.int32), c_tnf=c_tnf.astype(np.uint32),
             r_code=r_code, r_row=r_row.astype(np.int32), r_tnf=np.concatenate(tnf_parts))
    print(f"done in {time.time() - t0:.0f} s: {len(r_code)} sampled read k-mer occurrences, "
          f"{len(c_code)} contig", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
