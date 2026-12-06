"""Step 8's read pairs from the reads host (2026-12-05). The reference is cluster.py itself,
unchanged: cluster.build_pool on the sparse pair must give the same pool and the same query text
as on the raw pair, and cluster_reads.pool_draw must be the pairs build_pool samples."""
import gzip
import json
import os
import sys

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "tools")))
from mag_pipeline import cluster as K  # noqa: E402
from mag_pipeline import cluster_reads as CR  # noqa: E402
import sparse_pairs_remote as SP  # noqa: E402

N = 400
STATUSES = ["UNCLASSIFIED", "RECRUITED", "LOW_IDENTITY", "CLUSTER_CREDIT", "DECOY"]


def _fastq(path, names, seqs):
    with gzip.open(path, "wt") as fh:
        for n, s in zip(names, seqs):
            fh.write(f"@{n}\n{s}\n+\n{'F' * len(s)}\n")


@pytest.fixture
def run(tmp_path):
    rng = np.random.default_rng(7)
    rd = tmp_path / "run"
    (rd / "recruit").mkdir(parents=True)
    r1, r2 = str(tmp_path / "map_1.fq.gz"), str(tmp_path / "map_2.fq.gz")
    seq = lambda: "".join(rng.choice(list("ACGT"), size=int(rng.integers(40, 80))))  # noqa: E731
    _fastq(r1, [f"x{i} 1:N:0" for i in range(N)], [seq() for _ in range(N)])
    _fastq(r2, [f"x{i} 2:N:0" for i in range(N)], [seq() for _ in range(N)])
    ords = np.sort(rng.choice(N, size=300, replace=False)).astype(np.int64)      # the unbinned pairs
    st = [STATUSES[int(k)] for k in rng.integers(0, len(STATUSES), size=len(ords))]
    pq.write_table(pa.table({"read_ordinal": pa.array(ords, pa.int64()), "status": pa.array(st)}),
                   str(rd / "recruit" / "read_assignments.parquet"), row_group_size=64)
    (rd / "recruit" / "contig_assignments.tsv").write_text("contig\tstatus\n")
    json.dump({"reads": {"pool": {"pairs": N}}}, open(rd / "recruit" / "summary.json", "w"))
    json.dump({"sample": "S1", "inputs": {"sample": "S1", "reads1": r1, "reads2": r2}},
              open(rd / "run.json", "w"))
    return str(rd), r1, r2


def _pool(run_dir, work, **kw):
    os.makedirs(work, exist_ok=True)
    K.build_pool(run_dir, work, require_step7=False, max_read_pairs=50, **kw)
    z = np.load(os.path.join(work, "pool.npz"))
    return z["read_ordinal"], z["read_len"], gzip.open(os.path.join(work, "queries_reads.fa.gz"), "rb").read()


def _remote(run_dir):
    job = CR.export_job(run_dir, max_read_pairs=50)
    out = os.path.join(run_dir, CR.SPARSE_DIR)
    assert SP.main(["--job", os.path.join(run_dir, CR.JOB_DIR), "--out", out]) == 0
    return job, out


def test_pool_draw_is_build_pools_sample(run, tmp_path):
    rd, _, _ = run
    ro, _, _ = _pool(rd, str(tmp_path / "w_raw"))
    ords, n_all = CR.pool_draw(rd, 50)
    assert n_all > 50 and np.array_equal(ords, ro) and len(ro) == 50


def test_sparse_pair_gives_build_pool_the_same_queries(run, tmp_path):
    rd, _, _ = run
    ro, rl, text = _pool(rd, str(tmp_path / "w_raw"))
    job, out = _remote(rd)
    s1, s2 = (os.path.join(out, f) for f in CR.SPARSE)
    work = os.path.join(rd, "clusters", "work")
    ro2, rl2, text2 = _pool(rd, work, reads1=s1, reads2=s2)
    assert np.array_equal(ro, ro2) and np.array_equal(rl, rl2) and text == text2
    man = json.load(open(os.path.join(out, CR.MANIFEST)))
    assert man["raw_pairs_seen"] == N and man["pairs_written"] == 50
    import hashlib
    assert man["queries_sha256"] == hashlib.sha256(text).hexdigest()
    with gzip.open(s1, "rt") as fh:
        assert sum(1 for _ in fh) == 4 * N                  # every raw position kept
    assert CR.check(rd) == []
    # the after-pool check reads cluster's stage record; write what cluster.run would
    json.dump({"params": {"max_read_pairs": 50, "seed": K.SEED, "reads1": s1, "reads2": s2}},
              open(os.path.join(work, "pool.json"), "w"))
    assert CR.check(rd, after_pool=True) == []


def test_after_pool_check_catches_a_different_draw(run, tmp_path):
    rd, _, _ = run
    _, out = _remote(rd)
    s1, s2 = (os.path.join(out, f) for f in CR.SPARSE)
    work = os.path.join(rd, "clusters", "work")
    os.makedirs(work)
    K.build_pool(rd, work, require_step7=False, max_read_pairs=50, seed=K.SEED + 1, reads1=s1, reads2=s2)
    json.dump({"params": {"max_read_pairs": 50, "seed": K.SEED, "reads1": s1, "reads2": s2}},
              open(os.path.join(work, "pool.json"), "w"))
    probs = CR.check(rd, after_pool=True)
    assert any("stub length" in p for p in probs) and any("ordinals differ" in p for p in probs)


def test_check_refuses_a_changed_read_table_or_manifest(run):
    rd, _, _ = run
    _, out = _remote(rd)
    man_p = os.path.join(out, CR.MANIFEST)
    man = json.load(open(man_p))
    json.dump(dict(man, max_read_pairs=51), open(man_p, "w"))
    assert any("max_read_pairs" in p for p in CR.check(rd))
    json.dump(man, open(man_p, "w"))
    ra = os.path.join(rd, "recruit", "read_assignments.parquet")
    t = pq.read_table(ra)
    pq.write_table(t.slice(1), ra)
    assert any("changed since the job" in p for p in CR.check(rd))


def test_remote_refuses_bad_ordinals_mates_or_counts(run, tmp_path):
    rd, r1, r2 = run
    CR.export_job(rd, max_read_pairs=50)
    jd = os.path.join(rd, CR.JOB_DIR)
    job = json.load(open(os.path.join(jd, "job.json")))
    out = str(tmp_path / "o")
    json.dump(dict(job, ordinals_sha256="x" * 64), open(os.path.join(jd, "job.json"), "w"))
    assert SP.main(["--job", jd, "--out", out]) == 2
    json.dump(dict(job, raw_pairs=N + 1), open(os.path.join(jd, "job.json"), "w"))
    assert SP.main(["--job", jd, "--out", out]) == 2
    json.dump(job, open(os.path.join(jd, "job.json"), "w"))
    bad2 = str(tmp_path / "bad_2.fq.gz")
    with gzip.open(r2, "rt") as f, gzip.open(bad2, "wt") as g:
        lines = f.read().splitlines(True)
        lines[4 * 123] = "@y123 2:N:0\n"                        # one pair's mate names differ
        g.writelines(lines)
    assert SP.main(["--job", jd, "--out", out, "--reads2", bad2]) == 2
    assert not os.path.exists(os.path.join(out, "sparse_1.fq.gz"))


def test_mate_base_matches_cluster():
    for h in ("@a/1", "@a/2 x", "@a 1:N:0", "a", "@abc/3"):
        assert SP.mate_base(h.encode() + b"\n").decode() == K._mate_base(h)


def test_export_refuses_no_cap_or_another_seed(run):
    rd, _, _ = run
    with pytest.raises(ValueError):
        CR.export_job(rd, max_read_pairs=None)
    with pytest.raises(ValueError):
        CR.export_job(rd, max_read_pairs=50, seed=K.SEED + 1)
