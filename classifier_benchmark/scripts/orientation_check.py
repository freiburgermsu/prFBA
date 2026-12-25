#!/usr/bin/env python
"""orientation_check.py: which references are stored reverse-complemented?

8-mer frequencies over all references (most are in rRNA orientation) score each reference's own
8-mers against those of its reverse complement; a reference whose reverse complement looks more
like the bulk is called reversed.  Writes inputs/ref_orientation.tsv (idx, md5, fwd, rev, reversed).
Usage: orientation_check.py INPUTS
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

inputs = sys.argv[1]
refs = BC.Refs(inputs)
indptr, words = BC.ref_word_csr(refs, os.path.join(inputs, "ref_words8.npz"))
w = words.astype(np.int64)
cnt = np.bincount(w, minlength=65536).astype(np.float64)
lc = np.log1p(cnt)
# reverse complement of an 8-mer in base-4 (A0 C1 G2 T3): complement = 3 - b, order reversed
rc = np.zeros(65536, np.int64)
for x in range(65536):
    y, v = 0, x
    for _ in range(8):
        y = y * 4 + (3 - (v & 3))
        v >>= 2
    rc[x] = y
n = np.diff(indptr)
ok = n > 0
starts = indptr[:-1][ok]
fwd = np.zeros(refs.n)
rev = np.zeros(refs.n)
fwd[ok] = np.add.reduceat(lc[w], starts) / n[ok]
rev[ok] = np.add.reduceat(lc[rc[w]], starts) / n[ok]
reversed_ = rev > fwd
with open(os.path.join(inputs, "ref_orientation.tsv"), "w") as fh:
    fh.write("idx\tmd5\tfwd\trev\treversed\n")
    for i in range(refs.n):
        fh.write(f"{i}\t{refs.md5[i]}\t{fwd[i]:.3f}\t{rev[i]:.3f}\t{int(reversed_[i])}\n")
d = fwd - rev
print(f"references called reversed: {reversed_.sum():,} of {refs.n:,} ({100 * reversed_.mean():.2f}%)")
print("margin fwd-rev quantiles (all):", np.percentile(d, [0.1, 1, 5, 50]).round(2).tolist())
print("margin among reversed:", np.percentile(d[reversed_], [1, 50, 99]).round(2).tolist() if reversed_.any() else "-")
print("ambiguous |fwd-rev| < 0.2:", int((np.abs(d) < 0.2).sum()))
