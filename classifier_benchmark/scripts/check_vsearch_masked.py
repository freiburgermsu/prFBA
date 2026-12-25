#!/usr/bin/env python
"""check_vsearch_masked.py: the candidate-based masked VSEARCH emulation (vsearch_masked.py) against the
original deep-search design on keys where the latter is cheap (|E_0.987| <= 100).

Deep design: vsearch --id 0.8 --query_cov 0.8 --strand plus --maxaccepts M --maxrejects 0 with M the
smallest of 16..128 >= 10 + max |E| over the keys of the sequence; drop E, keep the first 10 hits in
vsearch's output order. Prints, per mode, the share of keys with the same consensus and top-hit node
per rank.
Usage: check_vsearch_masked.py INPUTS EXCL_DIR MASKED_OUT PANEL LIMIT NSAMPLE WORKDIR
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402
from vsearch_consensus import consensus_nodes  # noqa: E402

VSEARCH = os.path.expanduser("~/opt/vsearch-2.33.0/vsearch-2.33.0-linux-x86_64/bin/vsearch")
inputs, exdir, mout, panel, limit, nsample, work = sys.argv[1:8]
limit, nsample = int(limit), int(nsample)
os.makedirs(work, exist_ok=True)
refs = BC.Refs(inputs)
paths = [refs.leaf_path[l] for l in refs.leaf_of_ref]
node_of = [dict() for _ in range(7)]
for lf, p in enumerate(refs.leaf_path):
    for r in range(7):
        node_of[r][p[: r + 1]] = int(refs.anc[r, lf])
Q = BC.Queries(inputs, panel)
ex = np.load(os.path.join(exdir, f"excl_{panel}.npz"))
ip = {t: ex[f"indptr_{t}"] for t in ("0.987", "0.995")}
rr = {t: ex[f"refs_{t}"] for t in ("0.987", "0.995")}
ne = np.diff(ip["0.987"])[:limit]
cand = np.nonzero((ne > 0) & (ne <= 100))[0]
pick = np.sort(np.random.default_rng(3).choice(cand, size=min(nsample, len(cand)), replace=False))
need = {}
for i in pick:
    need[Q.seq_md5[i]] = max(need.get(Q.seq_md5[i], 0), 10 + int(ne[i]))
seqs = dict(zip(Q.seq_md5, Q.seq))
hits = {}
for b in (16, 32, 64, 128):
    ms = [m for m, M in need.items() if M <= b and (b == 16 or M > b // 2)]
    if not ms:
        continue
    fa, of = os.path.join(work, f"q_{b}.fasta"), os.path.join(work, f"o_{b}.tsv")
    with open(fa, "w") as fh:
        for m in ms:
            fh.write(f">{m}\n{seqs[m]}\n")
    subprocess.run([VSEARCH, "--usearch_global", fa, "--db", os.path.join(inputs, "refs.fasta"), "--id", "0.8",
                    "--query_cov", "0.8", "--strand", "plus", "--maxaccepts", str(b), "--maxrejects", "0",
                    "--threads", "8", "--userout", of, "--userfields", "query+target+id", "--quiet"], check=True)
    d = pd.read_csv(of, sep="\t", header=None, names=["q", "t", "id"])
    ri = pd.Index(refs.md5).get_indexer(d.t)
    for q, g in pd.DataFrame({"q": d.q, "r": ri}).groupby("q", sort=False):
        hits[q] = g.r.to_numpy()
for mode in ("exclude_0.987", "exclude_0.995", "include_emulated"):
    new_c = np.load(os.path.join(mout, f"vsearch_consensus_{panel}_{mode}.npz"))["node"]
    new_t = np.load(os.path.join(mout, f"vsearch_tophit_{panel}_{mode}.npz"))["node"]
    same_c, same_t = [], []
    for i in pick:
        h = hits.get(Q.seq_md5[i], np.zeros(0, np.int64))
        if mode != "include_emulated":
            t = mode.split("_")[1]
            E = rr[t][ip[t][i]: ip[t][i + 1]]
            h = h[~np.isin(h, E)]
        h = h[:10]
        nd, _ = consensus_nodes([paths[r] for r in h], node_of)
        td = refs.anc[:, refs.leaf_of_ref[h[0]]] if len(h) else np.full(7, -1)
        same_c.append(nd == new_c[i])
        same_t.append(td == new_t[i])
    print(f"{mode}: {len(pick)} keys; same consensus node per rank "
          f"{np.round(100 * np.mean(same_c, 0), 1).tolist()}; same top hit "
          f"{np.round(100 * np.mean(same_t, 0), 1).tolist()}", flush=True)
