"""Step 8's read pairs from the host that holds the raw reads (asked 2026-12-05: "for the 18
samples, why can't they be run on whatever machine already has the reads?").

The 18 salterns R1/SF2 samples keep their raw reads on poplar (about 105 GB). Step 8 (cluster.py,
never edited) reads raw reads only to pull its sampled read pairs: cluster.build_pool takes the
pairs of recruit/read_assignments.parquet that are not credited (cluster.read_pool_ordinals),
draws --max-read-pairs of them with a seeded generator, and cluster.extract_pairs streams
reads1/reads2 and keeps those pairs by raw pair ordinal. Everything else in step 8 (REFDB,
minimap2, skani, the genomes) stays on FM. So only the sampled pairs need to leave the reads
host, in a form cluster.py reads unchanged through its --reads1/--reads2:

1. FM, `cluster-reads-job --run-dir RD --max-read-pairs N`: computes the pairs step 8
   will sample, by the same calls and the same seeded draw as cluster.build_pool, and writes
   RD/step8_reads/job/{job.json, ordinals.npy} (ordinals sha256, read table sha256, raw pair
   count from recruit/summary.json, reads1/reads2 from run.json).
2. Copy the job directory to the reads host and run tools/sparse_pairs_remote.py there (standard
   library and numpy only). It writes a position-preserving sparse copy of the raw pair: the
   same number of records, each sampled pair verbatim, every other record a 1-base stub. It
   checks every pair's mate names on the raw reads and records queries_sha256, the sha256 of
   the text cluster.extract_pairs writes for the sampled pairs.
3. Copy step8_reads/sparse/ back (a few hundred MB) and run `cluster-reads-check --run-dir RD`:
   the manifest must match the job, the read table must be unchanged since the job, and the
   sparse files must be the ones the manifest describes.
4. `cluster --run-dir RD --reads1 RD/step8_reads/sparse/sparse_1.fq.gz --reads2 ..._2.fq.gz
   --max-read-pairs N --stop-after pool`, then `cluster-reads-check --run-dir RD --after-pool`:
   step 8's own pool must hold exactly the job's ordinals, no stub-length pair, and a
   queries_reads.fa.gz whose text hashes to the manifest's queries_sha256 (what extract_pairs
   gives on the raw reads). Then run cluster again with the same arguments: it reuses the pool
   stage (same parameters) and continues.

If the draw here ever differed from cluster's own, extract_pairs would write stub sequences
without an error; step 4's check is what catches that. The pilot check (R2A_B_H2O.v2, raw reads
on FM) is analysis/step8_reads/RESULT.md.
"""
import argparse
import gzip
import hashlib
import os

import numpy as np

from mag_pipeline import cluster as K
from mag_pipeline import common as C

STAGE = "cluster-reads"
STEP8_DIR = "step8_reads"
JOB_DIR = os.path.join(STEP8_DIR, "job")
SPARSE_DIR = os.path.join(STEP8_DIR, "sparse")
JOB = "job.json"
ORDINALS = "ordinals.npy"
MANIFEST = "sparse.manifest.json"
SPARSE = ("sparse_1.fq.gz", "sparse_2.fq.gz")
STUB_PAIR_LEN = 2          # tools/sparse_pairs_remote.py: a stub pair is 'N' + 'N'
MANIFEST_KEYS = ("ordinals_sha256", "n_sampled", "read_assignments_sha256", "max_read_pairs",
                 "seed", "raw_pairs")


def ordinals_sha256(ordinals):
    return hashlib.sha256(np.ascontiguousarray(ordinals, dtype="<i8").tobytes()).hexdigest()


def pool_draw(run_dir, max_read_pairs, seed=K.SEED):
    """(ordinals, pool size before the cap): the read pairs cluster.build_pool samples, by its
    own read_pool_ordinals and the same seeded draw, made unique and sorted as
    cluster.extract_pairs does."""
    ra = os.path.join(run_dir, "recruit", "read_assignments.parquet")
    pool_ord, _, _, _ = K.read_pool_ordinals(ra)
    n_all = len(pool_ord)
    if max_read_pairs and n_all > max_read_pairs:
        rng = np.random.default_rng(seed)
        pool_ord = np.sort(rng.choice(pool_ord, size=int(max_read_pairs), replace=False))
    return np.unique(np.asarray(pool_ord, dtype=np.int64)), n_all


def raw_pairs(run_dir):
    """The raw pair count step 6 recorded (recruit/summary.json reads.pool.pairs), or None."""
    p = os.path.join(run_dir, "recruit", "summary.json")
    if not os.path.isfile(p):
        return None
    pool = (C.read_json(p).get("reads") or {}).get("pool") or {}
    return int(pool["pairs"]) if pool.get("pairs") is not None else None


def export_job(run_dir, *, max_read_pairs, seed=K.SEED, out_dir=None):
    run_dir = os.path.abspath(run_dir)
    out_dir = out_dir or os.path.join(run_dir, JOB_DIR)
    if int(seed) != K.SEED:
        raise ValueError(f"cluster's command line has no seed: its pool draw uses cluster.SEED "
                         f"({K.SEED}), so the job must too")
    if not max_read_pairs:
        raise ValueError("--max-read-pairs is required: without a cap the sparse copy holds "
                         "nearly every raw pair, so copy the raw reads instead")
    run = C.read_json(os.path.join(run_dir, "run.json"))
    inputs = run.get("inputs") or {}
    ra = os.path.join(run_dir, "recruit", "read_assignments.parquet")
    ords, n_all = pool_draw(run_dir, max_read_pairs, seed)
    job = dict(sample=run.get("sample") or inputs.get("sample"), run_dir=run_dir, created=C.now_ct(),
               read_assignments_sha256=C.sha256_file(ra), max_read_pairs=int(max_read_pairs),
               seed=int(seed), n_pool_before_cap=int(n_all), n_sampled=int(len(ords)),
               ordinals_file=ORDINALS, ordinals_sha256=ordinals_sha256(ords),
               raw_pairs=raw_pairs(run_dir), reads1=inputs.get("reads1"), reads2=inputs.get("reads2"),
               cluster_py_sha256=K.code_sha256(),
               cluster_args=["--max-read-pairs", str(int(max_read_pairs))])
    os.makedirs(out_dir, exist_ok=True)
    with C.atomic_open(os.path.join(out_dir, ORDINALS), "wb") as fh:
        np.save(fh, ords)
    C.write_json(os.path.join(out_dir, JOB), job)
    C.log(f"{job['sample']}: {len(ords):,} of {n_all:,} pool pairs -> {out_dir}", STAGE)
    return job


def _gz_text_sha256(path):
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def check(run_dir, *, job_dir=None, sparse_dir=None, after_pool=False, work=None):
    """Problems (list of str) of a sparse copy against its job and the run; with after_pool,
    also of step 8's pool stage built from it. Writes step8_reads/check[_after_pool].json."""
    run_dir = os.path.abspath(run_dir)
    job_dir = job_dir or os.path.join(run_dir, JOB_DIR)
    sparse_dir = sparse_dir or os.path.join(run_dir, SPARSE_DIR)
    probs = []
    job = C.read_json(os.path.join(job_dir, JOB))
    ords = np.load(os.path.join(job_dir, job["ordinals_file"]))
    if ordinals_sha256(ords) != job["ordinals_sha256"]:
        probs.append("ordinals.npy does not hash to job.json's ordinals_sha256")
    man_path = os.path.join(sparse_dir, MANIFEST)
    man = C.read_json(man_path) if os.path.isfile(man_path) else None
    if man is None:
        probs.append(f"{man_path} missing")
    else:
        for k in MANIFEST_KEYS:
            if man.get(k) != job.get(k):
                probs.append(f"manifest {k} {man.get(k)!r} != job.json's {job.get(k)!r}")
        if man.get("pairs_written") != job["n_sampled"]:
            probs.append(f"manifest pairs_written {man.get('pairs_written')} != {job['n_sampled']}")
        if job.get("raw_pairs") is not None and man.get("raw_pairs_seen") != job["raw_pairs"]:
            probs.append(f"manifest raw_pairs_seen {man.get('raw_pairs_seen')} != {job['raw_pairs']}")
        if man.get("mate_names_checked") != "every pair":
            probs.append("the reads host did not check every pair's mate names")
        if man.get("stub_pair_len") != STUB_PAIR_LEN:
            probs.append(f"manifest stub_pair_len {man.get('stub_pair_len')} != {STUB_PAIR_LEN}")
        for f in SPARSE:
            p = os.path.join(sparse_dir, f)
            if not os.path.isfile(p):
                probs.append(f"{p} missing")
            elif os.path.getsize(p) != (man.get("sparse") or {}).get(f):
                probs.append(f"{p}: {os.path.getsize(p)} bytes, the manifest has "
                             f"{(man.get('sparse') or {}).get(f)}")
    ra = os.path.join(run_dir, "recruit", "read_assignments.parquet")
    if C.sha256_file(ra) != job["read_assignments_sha256"]:
        probs.append("recruit/read_assignments.parquet changed since the job was written: "
                     "write a new job")
    out = dict(run_dir=run_dir, checked=C.now_ct(), after_pool=after_pool, job=job_dir,
               sparse=sparse_dir, ok=None)
    if after_pool and not probs:
        work = work or os.path.join(run_dir, "clusters", "work")
        pool = C.read_json(os.path.join(work, "pool.json"))
        p = pool.get("params") or {}
        for k in ("max_read_pairs", "seed"):
            if p.get(k) != job[k]:
                probs.append(f"pool.json params {k} {p.get(k)!r} != job.json's {job[k]!r}")
        for k, f in zip(("reads1", "reads2"), SPARSE):
            want = os.path.abspath(os.path.join(sparse_dir, f))
            if not p.get(k) or os.path.abspath(p[k]) != want:
                probs.append(f"pool.json params {k} {p.get(k)!r} is not {want}")
        z = np.load(os.path.join(work, "pool.npz"))
        ro, rl = z["read_ordinal"], z["read_len"]
        if len(ro) != len(ords) or not np.array_equal(ro, ords):
            probs.append(f"pool.npz holds {len(ro):,} read ordinals, not the job's {len(ords):,}"
                         if len(ro) != len(ords) else "pool.npz read ordinals differ from the job's")
        n_stub = int((rl == STUB_PAIR_LEN).sum())
        if n_stub:
            probs.append(f"{n_stub:,} pool pairs have the stub length {STUB_PAIR_LEN}")
        qsha = _gz_text_sha256(os.path.join(work, "queries_reads.fa.gz"))
        if man and qsha != man.get("queries_sha256"):
            probs.append("queries_reads.fa.gz differs from what extract_pairs gives on the raw reads "
                         "(manifest queries_sha256)")
        out.update(pool_n_read_pairs=int(len(ro)), queries_sha256=qsha, n_stub=n_stub)
    out.update(ok=not probs, problems=probs)
    os.makedirs(os.path.join(run_dir, STEP8_DIR), exist_ok=True)
    C.write_json(os.path.join(run_dir, STEP8_DIR,
                              "check_after_pool.json" if after_pool else "check.json"), out)
    return probs


def add_cli(sub):
    j = sub.add_parser("cluster-reads-job",
                       help="write the job for step 8's read pairs on the reads host (2026-12-05)")
    j.add_argument("--run-dir", required=True)
    j.add_argument("--max-read-pairs", type=int, required=True,
                   help="the same value cluster gets (--max-read-pairs)")
    j.add_argument("--out-dir")
    j.set_defaults(fn=lambda a: export_job(a.run_dir, max_read_pairs=a.max_read_pairs,
                                           out_dir=a.out_dir))
    c = sub.add_parser("cluster-reads-check",
                       help="check a reads host's sparse pair (and, --after-pool, step 8's pool)")
    c.add_argument("--run-dir", required=True)
    c.add_argument("--job-dir")
    c.add_argument("--sparse-dir")
    c.add_argument("--after-pool", action="store_true")
    c.set_defaults(fn=_check_cli)


def _check_cli(a):
    probs = check(a.run_dir, job_dir=a.job_dir, sparse_dir=a.sparse_dir, after_pool=a.after_pool)
    if probs:
        for p in probs:
            C.log(f"REFUSED: {p}", STAGE)
        raise SystemExit(4)
    C.log("sparse pair OK" + (" and step 8's pool matches it" if a.after_pool else ""), STAGE)
