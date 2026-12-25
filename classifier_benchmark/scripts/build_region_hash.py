#!/usr/bin/env python
"""build_region_hash.py: q2 extract-reads output (one FASTA per amplicon region) -> the q2 NB port's
feature matrices, one per region: inputs/region_hash/ref_hash7_<region>.npz, CSR n_ref x 8192 with the
q2 default HashingVectorizer features of each extracted read in its reference's row, and an empty row for
every reference the primers did not amplify. Also writes region_hash/summary.tsv (references, leaves,
genera and species kept per region).
Usage: build_region_hash.py --inputs inputs --regions TF_COPY/out/q2/regions --out inputs/region_hash
       [--only REGION]    one region (for running regions in parallel); its summary row goes to
                          summary_<REGION>.tsv, and a run without --only skips finished regions and
                          writes summary.tsv from all rows
"""
import argparse
import glob
import os
import sys

import numpy as np
import scipy.sparse as sp
from sklearn.feature_extraction.text import HashingVectorizer

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--inputs", required=True)
ap.add_argument("--regions", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--only", default=None)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
refs = BC.Refs(a.inputs)
hv = HashingVectorizer(analyzer="char_wb", n_features=8192, ngram_range=(7, 7), alternate_sign=False)
HDR = "region\treferences\tleaves\tgenera\tspecies\tmedian_len"
rows = [HDR]
for f in sorted(glob.glob(os.path.join(a.regions, "*.fasta"))):
    R = os.path.basename(f)[:-6]
    if a.only and R != a.only:
        continue
    sfile = os.path.join(a.out, f"summary_{R}.tsv")
    if not a.only and os.path.exists(sfile):
        rows.append(open(sfile).read().splitlines()[1])
        continue
    ids, seqs = BC.read_fasta(f)
    idx = np.array([refs.md5_index[i] for i in ids], dtype=np.int64)
    assert np.unique(idx).size == idx.size, R
    Xr = hv.transform(seqs).tocsr()
    order = np.argsort(idx)
    Xr, idx = Xr[order], idx[order]
    counts = np.zeros(refs.n, np.int64)
    counts[idx] = np.diff(Xr.indptr)
    indptr = np.concatenate([[0], np.cumsum(counts)])
    X = sp.csr_matrix((Xr.data, Xr.indices, indptr), shape=(refs.n, 8192))
    sp.save_npz(os.path.join(a.out, f"ref_hash7_{R}.npz"), X)
    lv = np.unique(refs.leaf_of_ref[idx])
    gen = {refs.leaf_path[l][:6] for l in lv}
    rows.append(f"{R}\t{idx.size}\t{lv.size}\t{len(gen)}\t{lv.size}\t{int(np.median([len(s) for s in seqs]))}")
    with open(sfile, "w") as fh:
        fh.write(HDR + "\n" + rows[-1] + "\n")
    print(rows[-1], flush=True)
if a.only:
    sys.exit(0)
rows.append(f"all_references\t{refs.n}\t{refs.L}\t{len({p[:6] for p in refs.leaf_path})}\t{refs.L}\t"
            f"{int(np.median(refs.length))}")
with open(os.path.join(a.out, "summary.tsv"), "w") as fh:
    fh.write("\n".join(rows) + "\n")
print(rows[-1])
