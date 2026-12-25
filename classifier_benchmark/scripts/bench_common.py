"""bench_common.py: shared loaders for the 16S classifier benchmark (runs on any host).

Labels: every reference carries the 7-rank NCBI lineage of its representative genome
(ref_meta.tsv, built by prep_inputs.py with prFBA's own lineage_for). A rank NCBI leaves
empty gets a placeholder name "unclassified_<r>__<nearest named ancestor>", so every
reference sits on a full 7-level path (RDP and SINTAX need one). Placeholders are scored
as no-calls (``is_placeholder``).

Leaves = distinct 7-rank paths (species level), sorted by their QIIME-style label
"k__..;p__..;...;s__..", so leaf ids are shared by every classifier.
"""
from __future__ import annotations

import hashlib
import os

import numpy as np

RANKS = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
CODES = ["k", "p", "c", "o", "f", "g", "s"]
PH = "unclassified_"


def is_placeholder(name) -> bool:
    return (not name) or str(name).startswith(PH)


def read_fasta(path):
    ids, seqs, cur, buf = [], [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur is not None:
                    seqs.append("".join(buf))
                cur = line[1:].split()[0]
                ids.append(cur)
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs.append("".join(buf))
    return ids, seqs


def read_tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh]
    return hdr, rows


def full_path(names):
    """7 names (possibly empty) -> 7 names with placeholders."""
    out, anc = [], "root"
    for code, n in zip(CODES, names):
        if n:
            out.append(n)
            anc = n
        else:
            out.append(f"{PH}{code}__{anc}")
    return tuple(out)


def label_of(path):
    return ";".join(f"{c}__{n}" for c, n in zip(CODES, path))


class Refs:
    """Reference set: sequences, labels, leaf ids."""

    def __init__(self, inputs):
        self.inputs = inputs
        hdr, rows = read_tsv(os.path.join(inputs, "ref_meta.tsv"))
        ix = {h: i for i, h in enumerate(hdr)}
        self.md5 = [r[ix["md5"]] for r in rows]
        self.genome = [r[ix["genome_id"]] for r in rows]
        self.taxon = np.array([int(r[ix["taxon_id"]]) if r[ix["taxon_id"]] else -1 for r in rows], dtype=np.int64)
        self.length = np.array([int(r[ix["len"]]) for r in rows], dtype=np.int32)
        paths = [full_path([r[ix[k]] for k in RANKS]) for r in rows]
        labels = [label_of(p) for p in paths]
        uniq = sorted(set(labels))
        lid = {l: i for i, l in enumerate(uniq)}
        self.leaf_labels = uniq
        self.leaf_of_ref = np.array([lid[l] for l in labels], dtype=np.int32)
        self.leaf_path = [None] * len(uniq)
        for p, l in zip(paths, labels):
            self.leaf_path[lid[l]] = p
        self.n = len(rows)
        self.L = len(uniq)
        # ancestor ids per rank: anc[r][leaf] = id of the leaf's ancestor node at rank r
        self.anc = np.zeros((7, self.L), dtype=np.int32)
        for r in range(7):
            ids = {}
            for i, p in enumerate(self.leaf_path):
                self.anc[r, i] = ids.setdefault(p[: r + 1], len(ids))
        self.md5_index = {m: i for i, m in enumerate(self.md5)}

    def seqs(self):
        ids, seqs = read_fasta(os.path.join(self.inputs, "refs.fasta"))
        assert ids == self.md5, "refs.fasta order differs from ref_meta.tsv"
        return seqs


_LUT = np.full(256, -1, dtype=np.int64)
for _c, _v in zip(b"ACGT", range(4)):
    _LUT[_c] = _v


def words8(seq: str) -> np.ndarray:
    """All valid overlapping 8-mers (ACGT only), in sequence order, as ints 0..65535."""
    a = _LUT[np.frombuffer(seq.upper().encode("ascii", "replace"), dtype=np.uint8)]
    n = a.shape[0] - 7
    if n <= 0:
        return np.zeros(0, dtype=np.int32)
    win = np.lib.stride_tricks.sliding_window_view(a, 8)
    ok = (win >= 0).all(axis=1)
    w = (win * (4 ** np.arange(7, -1, -1))).sum(axis=1)
    return w[ok].astype(np.int32)


def ref_word_csr(refs: Refs, cache: str):
    """CSR (indptr, words) of each reference's UNIQUE 8-mers; cached as npz."""
    if os.path.exists(cache):
        z = np.load(cache)
        return z["indptr"], z["words"]
    seqs = refs.seqs()
    parts, indptr = [], [0]
    for s in seqs:
        u = np.unique(words8(s)).astype(np.uint16)
        parts.append(u)
        indptr.append(indptr[-1] + u.size)
    words = np.concatenate(parts)
    indptr = np.array(indptr, dtype=np.int64)
    np.savez(cache, indptr=indptr, words=words)
    return indptr, words


class Queries:
    def __init__(self, inputs, panel):
        hdr, rows = read_tsv(os.path.join(inputs, f"queries_{panel}.tsv"))
        ix = {h: i for i, h in enumerate(hdr)}
        self.key = [r[ix["key"]] for r in rows]
        self.src_genome = [r[ix["src_genome_id"]] for r in rows]
        self.src_taxon = np.array([int(r[ix["src_taxon_id"]]) if r[ix["src_taxon_id"]] else -1 for r in rows])
        self.region = [r[ix["region"]] for r in rows]
        self.seq_md5 = [r[ix["seq_md5"]] for r in rows]
        self.truth = [[r[ix[k]] for k in RANKS] for r in rows]
        ids, seqs = read_fasta(os.path.join(inputs, f"queries_{panel}.fasta"))
        s = dict(zip(ids, seqs))
        self.seq = [s[k] for k in self.key]
        self.n = len(rows)


def load_exclusion(path):
    """npz with keys, and per tau: indptr_<tau>, refs_<tau> (CSR over keys)."""
    z = np.load(path, allow_pickle=False)
    return z


def seed_of(text: str) -> int:
    return int(hashlib.md5(text.encode()).hexdigest()[:8], 16)
