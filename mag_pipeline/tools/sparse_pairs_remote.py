"""Step 8's read pairs on the host that holds the raw reads (2026-12-05: the 18 salterns R1/SF2
samples keep their raw reads on poplar). Standalone: the standard library and numpy only (isal if
present), so it runs on the reads host without the mag_pipeline package.

  python sparse_pairs_remote.py --job <step8_reads/job copy> --out <dir> [--reads1 R1 --reads2 R2]

Step 8 (cluster.py, never edited) reads its sampled read pairs from reads1/reads2 by raw pair
ordinal. This script writes a position-preserving sparse copy of the pair: the same number of
records, each sampled pair's records verbatim, and every other record a 1-base stub
('@s', 'N', '+', 'I'). cluster.extract_pairs on the sparse pair therefore writes the same query
FASTA as on the raw pair, and the sparse pair gzips to a few hundred MB instead of the raw ~6 GB.

What it does, refusing (exit 2) before any work when a check fails:
1. job.json's ordinals (ordinals.npy: sorted, unique, int64) must hash to its ordinals_sha256 and
   number its n_sampled.
2. Stream the raw pair once. Every pair's mate names must agree (first token, '/1' '/2' removed):
   cluster.extract_pairs checks only some pairs, and on a sparse stub the check proves nothing,
   so it is done here on the raw reads. The raw pair count must equal job.json's raw_pairs when
   the job knows it, and every ordinal must lie below it.
3. Write <out>/sparse_{1,2}.fq.gz and <out>/sparse.manifest.json: the job's keys, the raw reads'
   stamps, the raw pair count, the sampled pairs written, and queries_sha256, the sha256 of the
   text cluster.extract_pairs writes for these pairs ('>r<j>/1', seq1, '>r<j>/2', seq2), which
   `cluster-reads-check --after-pool` compares with step 8's own queries_reads.fa.gz.
"""
import argparse
import datetime
import gzip
import hashlib
import json
import os
import socket
import sys
import time

import numpy as np

STUB = b"@s\nN\n+\nI\n"
STUB_PAIR_LEN = 2          # len(mate1) + len(mate2) of a stub pair as cluster.extract_pairs counts it
MANIFEST = "sparse.manifest.json"


def now():
    return datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def stamp(path):
    st = os.stat(path)
    return {"path": os.path.abspath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def _gz():
    """(module, write level): isal's igzip at its default level when present, else gzip at 6."""
    try:
        from isal import igzip as gz
        return gz, 2
    except ImportError:
        return gzip, 6


def mate_base(header):
    """cluster._mate_base on bytes: the first token of the header, '/1' or '/2' removed."""
    h = header.rstrip(b"\r\n")
    parts = (h[1:] if h.startswith(b"@") else h).split(None, 1)
    name = parts[0] if parts else b""
    return name[:-2] if name.endswith((b"/1", b"/2")) else name


def ordinals_sha256(ordinals):
    return hashlib.sha256(np.ascontiguousarray(ordinals, dtype="<i8").tobytes()).hexdigest()


def load_job(job_dir):
    """(job, ordinals, problems)."""
    job = json.load(open(os.path.join(job_dir, "job.json")))
    ords = np.load(os.path.join(job_dir, job["ordinals_file"]))
    probs = []
    if ords.dtype != np.int64:
        probs.append(f"ordinals dtype {ords.dtype}, not int64")
    if ordinals_sha256(ords) != job["ordinals_sha256"]:
        probs.append("ordinals.npy does not hash to job.json's ordinals_sha256")
    if len(ords) != job["n_sampled"]:
        probs.append(f"{len(ords)} ordinals, job.json has n_sampled {job['n_sampled']}")
    if len(ords) > 1 and not np.all(ords[1:] > ords[:-1]):
        probs.append("ordinals are not sorted and unique")
    if len(ords) and ords[0] < 0:
        probs.append("negative ordinal")
    return job, ords, probs


def write_sparse(reads1, reads2, ordinals, out1, out2):
    """Stream the raw pair, write the sparse pair. Returns (raw pairs, pairs written,
    queries_sha256, mate-name mismatches (first 5) and their count)."""
    gz, level = _gz()
    want = np.asarray(ordinals, dtype=np.int64)
    nw = len(want)
    q = hashlib.sha256()
    t1, t2 = out1 + f".tmp.{os.getpid()}", out2 + f".tmp.{os.getpid()}"
    i = j = n_bad = 0
    bad = []
    nxt = int(want[0]) if nw else -1
    try:
        with gz.open(reads1, "rb") as f1, gz.open(reads2, "rb") as f2, \
                gz.open(t1, "wb", compresslevel=level) as o1, gz.open(t2, "wb", compresslevel=level) as o2:
            while True:
                h1 = f1.readline()
                if not h1:
                    if f2.readline():
                        raise RuntimeError(f"{reads2} has more records than {reads1}")
                    break
                s1, p1, q1 = f1.readline(), f1.readline(), f1.readline()
                h2 = f2.readline()
                if not h2:
                    raise RuntimeError(f"{reads2} has fewer records than {reads1} (pair {i})")
                s2, p2, q2 = f2.readline(), f2.readline(), f2.readline()
                if mate_base(h1) != mate_base(h2):
                    n_bad += 1
                    if len(bad) < 5:
                        bad.append([i, h1.strip().decode(errors="replace"),
                                    h2.strip().decode(errors="replace")])
                if i == nxt:
                    o1.write(h1 + s1 + p1 + q1)
                    o2.write(h2 + s2 + p2 + q2)
                    q.update(b">r%d/1\n%s\n>r%d/2\n%s\n" % (j, s1.rstrip(b"\n"), j, s2.rstrip(b"\n")))
                    j += 1
                    nxt = int(want[j]) if j < nw else -1
                else:
                    o1.write(STUB)
                    o2.write(STUB)
                i += 1
        if j != nw:
            raise RuntimeError(f"{nw - j} ordinals (from {int(want[j])}) lie beyond the {i} raw pairs")
        os.replace(t1, out1)
        os.replace(t2, out2)
    finally:
        for t in (t1, t2):
            if os.path.exists(t):
                os.remove(t)
    return i, j, q.hexdigest(), bad, n_bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--job", required=True, help="a copy of <run>/step8_reads/job")
    ap.add_argument("--out", required=True)
    ap.add_argument("--reads1", help="raw mate-1 FASTQ (default: job.json reads1)")
    ap.add_argument("--reads2")
    a = ap.parse_args(argv)
    job, ords, probs = load_job(a.job)
    r1, r2 = a.reads1 or job["reads1"], a.reads2 or job["reads2"]
    for r in (r1, r2):
        if not r or not os.path.exists(r):
            probs.append(f"raw reads {r} missing")
    if probs:
        print("REFUSED: " + "; ".join(probs), file=sys.stderr)
        return 2
    os.makedirs(a.out, exist_ok=True)
    o1, o2 = (os.path.join(a.out, f"sparse_{k}.fq.gz") for k in (1, 2))
    t0 = time.time()
    raw, n, qsha, bad, n_bad = write_sparse(r1, r2, ords, o1, o2)
    probs = []
    if n_bad:
        probs.append(f"{n_bad} pairs with differing mate names, e.g. {bad}")
    if job.get("raw_pairs") is not None and raw != job["raw_pairs"]:
        probs.append(f"{raw} raw pairs, job.json has {job['raw_pairs']}")
    if probs:
        for f in (o1, o2):
            os.remove(f)
        print("REFUSED: " + "; ".join(probs), file=sys.stderr)
        return 2
    man = {k: job.get(k) for k in ("sample", "ordinals_sha256", "n_sampled", "read_assignments_sha256",
                                   "max_read_pairs", "seed", "raw_pairs")}
    man.update(raw_pairs_seen=raw, pairs_written=n, queries_sha256=qsha, mate_names_checked="every pair",
               stub=STUB.decode(), stub_pair_len=STUB_PAIR_LEN, host=socket.gethostname(), created=now(),
               reads1_stamp=stamp(r1), reads2_stamp=stamp(r2),
               sparse={os.path.basename(f): os.path.getsize(f) for f in (o1, o2)},
               seconds=round(time.time() - t0, 1))
    with open(os.path.join(a.out, MANIFEST), "w") as fh:
        json.dump(man, fh, indent=1)
    print(f"{job.get('sample')}: {raw:,} raw pairs, {n:,} sampled pairs written -> {o1}, {o2}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
