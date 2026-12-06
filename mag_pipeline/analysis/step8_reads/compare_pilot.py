"""Compare step 8's pool built from the sparse pair (scratch run) with the pilot's own pool."""
import gzip
import hashlib
import json
import sys

import numpy as np


def gz_sha(p):
    h = hashlib.sha256()
    with gzip.open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


pil, scr, out = sys.argv[1:4]
a = np.load(f"{pil}/clusters/work/pool.npz")
b = np.load(f"{scr}/clusters/work/pool.npz")
arrays = {k: bool(np.array_equal(a[k], b[k])) for k in a.files}
q_a, q_b = gz_sha(f"{pil}/clusters/work/queries_reads.fa.gz"), gz_sha(f"{scr}/clusters/work/queries_reads.fa.gz")
c_a, c_b = sha(f"{pil}/clusters/work/queries_contigs.fa"), sha(f"{scr}/clusters/work/queries_contigs.fa")
man = json.load(open(f"{scr}/step8_reads/sparse/sparse.manifest.json"))
pa, pb = json.load(open(f"{pil}/clusters/work/pool.json")), json.load(open(f"{scr}/clusters/work/pool.json"))
res = dict(pool_npz_arrays_equal=arrays, n_read_pairs=[int(len(a["read_ordinal"])), int(len(b["read_ordinal"]))],
           queries_reads_text_sha256=dict(pilot=q_a, sparse=q_b, manifest=man["queries_sha256"]),
           queries_contigs_sha256=dict(pilot=c_a, sparse=c_b),
           pool_counts_equal={k: pa.get(k) == pb.get(k) for k in ("n_contigs", "contig_bp", "n_read_pairs")},
           reads_bp=[pa["reads"]["bp"], pb["reads"]["bp"]],
           params_differ={k: [pa["params"].get(k), pb["params"].get(k)] for k in pa["params"]
                          if pa["params"].get(k) != pb["params"].get(k) and k != "inputs"},
           sparse_bytes=man["sparse"], raw_bytes=[man["reads1_stamp"]["size"], man["reads2_stamp"]["size"]])
res["PASS"] = all(arrays.values()) and q_a == q_b == man["queries_sha256"] and c_a == c_b \
    and all(res["pool_counts_equal"].values()) and res["reads_bp"][0] == res["reads_bp"][1]
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
