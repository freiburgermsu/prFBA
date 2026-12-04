"""Deterministic simulators of cluster_sim (README section 1): Illumina-like read pairs and
sub-floor fragments cut from held-out panel genomes. numpy only; every random draw comes from a
numpy Generator seeded by CRC32 of a string key, so the same key gives the same output.
"""
from __future__ import annotations

import gzip
import math
import zlib

import numpy as np

from mag_pipeline import fragsearch as F

READ_LEN = 150
INSERT_MEAN = 300
INSERT_SD = 30
INSERT_MIN = 160
SUB_RATE = 0.005
FRAG_MIN, FRAG_MAX = 300, 2000

_COMP = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
_BASES = np.frombuffer(b"ACGTN", dtype=np.uint8)


def seed_of(*parts):
    """CRC32 of '|'-joined parts: the seed of a numpy default_rng."""
    return zlib.crc32("|".join(map(str, parts)).encode())


def rng_for(*parts):
    return np.random.default_rng(seed_of(*parts))


def revcomp(seq):
    """Reverse complement of a str or bytes sequence (same type back)."""
    if isinstance(seq, str):
        return seq.encode().translate(_COMP)[::-1].decode()
    return seq.translate(_COMP)[::-1]


def substitute(reads, rng, rate=SUB_RATE):
    """reads: (n, L) uint8 ASCII array, modified in place: each A/C/G/T base becomes one of the
    three other bases with probability `rate` (N stays N). Returns the number of substitutions."""
    if rate <= 0 or reads.size == 0:
        return 0
    hit = rng.random(reads.shape) < rate
    code = _CODE[reads]
    hit &= code < 4
    shift = rng.integers(1, 4, size=reads.shape, dtype=np.uint8)
    new = (code + shift) % 4
    reads[hit] = _BASES[new[hit]]
    return int(hit.sum())


def simulate_pairs(contigs, n_pairs, rng, *, read_len=READ_LEN, insert_mean=INSERT_MEAN,
                   insert_sd=INSERT_SD, insert_min=INSERT_MIN, sub_rate=SUB_RATE):
    """n_pairs read pairs from one genome's contigs [(name, seq)].

    A contig is drawn with probability proportional to its start positions for the mean insert
    (len - insert_mean + 1; every contig when none is long enough), the insert ~ N(mean, sd)
    clipped to [insert_min, contig length], the start uniform over the contig, the strand fair;
    mate 1 = the first read_len bp of the fragment, mate 2 = the reverse complement of its last
    read_len bp (both shorter when the fragment is). Substitution errors at sub_rate per base.
    Returns (r1, r2, truth) with r1/r2 lists of bytes and truth a dict of numpy arrays
    (contig index, start, insert, strand)."""
    lens = np.array([len(s) for _, s in contigs], dtype=np.int64)
    if n_pairs <= 0 or len(lens) == 0:
        z = np.zeros(0, dtype=np.int64)
        return [], [], dict(contig=z, start=z, insert=z, strand=z.astype(bool), n_sub=0)
    w = np.clip(lens - insert_mean + 1, 0, None).astype(np.float64)
    if w.sum() == 0:
        w = lens.astype(np.float64)
    ci = rng.choice(len(lens), size=n_pairs, p=w / w.sum())
    ins = np.clip(np.rint(rng.normal(insert_mean, insert_sd, n_pairs)), insert_min, None)
    ins = np.minimum(ins.astype(np.int64), lens[ci])
    start = (rng.random(n_pairs) * (lens[ci] - ins + 1)).astype(np.int64)
    strand = rng.random(n_pairs) < 0.5
    seqs = [s.encode() if isinstance(s, str) else s for _, s in contigs]
    m1 = np.full((n_pairs, read_len), ord("N"), dtype=np.uint8)
    m2 = np.full((n_pairs, read_len), ord("N"), dtype=np.uint8)
    rl = np.minimum(ins, read_len)
    for i in range(n_pairs):
        frag = seqs[ci[i]][start[i]:start[i] + ins[i]]
        if strand[i]:
            frag = revcomp(frag)
        r = rl[i]
        m1[i, :r] = np.frombuffer(frag[:r], dtype=np.uint8)
        m2[i, :r] = np.frombuffer(revcomp(frag[-r:]), dtype=np.uint8)
    n_sub = substitute(m1, rng, sub_rate) + substitute(m2, rng, sub_rate)
    r1 = [m1[i, :rl[i]].tobytes() for i in range(n_pairs)]
    r2 = [m2[i, :rl[i]].tobytes() for i in range(n_pairs)]
    return r1, r2, dict(contig=ci, start=start, insert=ins, strand=strand, n_sub=n_sub)


def fragment_lengths(n, rng, lo=FRAG_MIN, hi=FRAG_MAX):
    """n lengths, log-uniform in [lo, hi] (integers)."""
    return np.rint(np.exp(rng.uniform(math.log(lo), math.log(hi), n))).astype(np.int64)


def simulate_fragments(genome_fasta, contigs, n, seed_key, rng):
    """n single windows (fragsearch.sample_windows, one call per window with its own seed key)
    of log-uniform length in [300, 2000] bp, each on a random strand. Returns a list of dicts
    {contig, start, end, L, strand, seq}; a window whose length no contig reaches is skipped."""
    out = []
    for i, L in enumerate(fragment_lengths(n, rng)):
        ws = F.sample_windows(genome_fasta, int(L), 1, f"{seed_key}|{i}", contigs=contigs)
        if not ws["windows"]:
            continue
        w = ws["windows"][0]
        minus = bool(rng.random() < 0.5)
        out.append(dict(contig=w["contig"], start=w["start"], end=w["end"], L=int(L),
                        strand="-" if minus else "+",
                        seq=revcomp(w["seq"]) if minus else w["seq"]))
    return out


def write_fastq_pairs(path1, path2, r1, r2, names, qual_char=b"I"):
    """Two gzipped FASTQs; record k is '@<names[k]>/1' and '@<names[k]>/2'."""
    with gzip.open(path1, "wb", compresslevel=3) as f1, gzip.open(path2, "wb", compresslevel=3) as f2:
        for name, a, b in zip(names, r1, r2):
            f1.write(b"@" + name.encode() + b"/1\n" + a + b"\n+\n" + qual_char * len(a) + b"\n")
            f2.write(b"@" + name.encode() + b"/2\n" + b + b"\n+\n" + qual_char * len(b) + b"\n")
