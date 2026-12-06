"""Run a step-6 read job on the host that holds the raw reads (decision 2, 2026-12-05: the 18 salterns R1/SF2
samples, reads on poplar, GPU backend). Standalone: the standard library and numpy only (isal if present), so it
runs in the reads host's mag_read_lca environment without the mag_pipeline package.

  python reads_job_remote.py --job <recruit/reads/job copy> --db <recruit/db copy, *.mmi may be left out>
      --out <dir> --code <dir holding mag_read_lca.py> --minimap2 <path> [--backend gpu|cpu] [--threads 2]
      [--reads1 R1 --reads2 R2] [--keep-fastq]

What it does, refusing (exit 2) before any work when a check fails:
1. job.json's packed pool mask (unbinned.mask.npy) must hash to job.json's mask_sha256 and hold its popcount;
   mag_read_lca.py must hash to job.json's mag_read_lca_sha256; db/build_key.json must carry job.json's db_key.
2. Extract the selected pairs from the raw reads exactly as recruit.extract_pairs does (raw pair order, the raw
   pair ordinal as the read id of both mates) to <out>/unbinned_{1,2}.fq.gz; the count must equal the popcount.
3. Classify them with job.json's classify arguments (recruit.classify_cmd's, the backend replaced by --backend).
4. Write <out>/<prefix>.manifest.json: the job's keys, the pairs written, the backend, the host, the raw read
   stamps, the gpusw sources' sha256 (GPU backend), the command and the timings.
FM then imports <out>/<prefix>.{reads.tsv.gz,summary.json,manifest.json} with `recruit-import-reads`, which checks
them against the run again.
"""
import argparse
import datetime
import glob
import gzip
import hashlib
import json
import os
import socket
import subprocess
import sys
import time

import numpy as np


def now():
    return datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def stamp(path):
    st = os.stat(path)
    return {"path": os.path.abspath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def _open_gz(path, mode):
    try:
        from isal import igzip as gz
    except ImportError:
        gz = gzip
    return gz.open(path, mode)


def extract_pairs(reads1, reads2, mask, out1, out2):
    """recruit.extract_pairs (whole pool): the pairs selected by mask, raw pair order, read id = raw ordinal."""
    t1, t2 = out1 + f".tmp.{os.getpid()}", out2 + f".tmp.{os.getpid()}"
    n = i = 0
    try:
        with _open_gz(reads1, "rb") as f1, _open_gz(reads2, "rb") as f2, \
                _open_gz(t1, "wb") as o1, _open_gz(t2, "wb") as o2:
            while True:
                h1 = f1.readline()
                if not h1:
                    break
                s1, _, q1 = f1.readline(), f1.readline(), f1.readline()
                h2 = f2.readline()
                s2, _, q2 = f2.readline(), f2.readline(), f2.readline()
                if not h2:
                    raise RuntimeError(f"{reads2} ends before {reads1} (pair {i})")
                if i < mask.size and mask[i]:
                    tag = b"@%d\n" % i
                    o1.write(tag + s1 + b"+\n" + q1)
                    o2.write(tag + s2 + b"+\n" + q2)
                    n += 1
                i += 1
        if i != mask.size:
            raise RuntimeError(f"{reads1}: {i} pairs, the mask covers {mask.size}")
        os.replace(t1, out1)
        os.replace(t2, out2)
    finally:
        for t in (t1, t2):
            if os.path.exists(t):
                os.remove(t)
    return n


def checks(job, job_dir, db, code):
    """(mask, problems)."""
    probs = []
    packed = np.load(os.path.join(job_dir, job["mask_file"]))
    if hashlib.sha256(packed.tobytes()).hexdigest() != job["mask_sha256"]:
        probs.append("the packed mask does not hash to job.json's mask_sha256")
    mask = np.unpackbits(packed)[:job["pairs"]].astype(bool)
    if int(mask.sum()) != job["unbinned_pairs"]:
        probs.append(f"mask popcount {int(mask.sum())} != job.json's {job['unbinned_pairs']}")
    lca = os.path.join(code, "mag_read_lca.py")
    if sha256_file(lca) != job["mag_read_lca_sha256"]:
        probs.append(f"{lca} does not hash to job.json's mag_read_lca_sha256")
    bk = os.path.join(db, "build_key.json")
    if not os.path.exists(bk) or json.load(open(bk)).get("hash") != job["db_key"]:
        probs.append(f"{bk} does not carry job.json's db_key {job['db_key'][:12]}")
    return mask, probs


def classify_argv(job, db, r1, r2, out_prefix, backend, threads):
    a = [x.format(DB=db, R1=r1, R2=r2, OUT=out_prefix, THREADS=threads) for x in job["classify_args"]]
    i = a.index("--backend")
    a[i + 1] = backend
    return a


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--job", required=True)
    ap.add_argument("--db", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--code", required=True)
    ap.add_argument("--minimap2", required=True)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--backend", choices=("gpu", "cpu"), default="gpu")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--reads1")
    ap.add_argument("--reads2")
    ap.add_argument("--keep-fastq", action="store_true")
    a = ap.parse_args(argv)
    job = json.load(open(os.path.join(a.job, "job.json")))
    mask, probs = checks(job, a.job, a.db, a.code)
    r1, r2 = a.reads1 or job["reads1"], a.reads2 or job["reads2"]
    for r in (r1, r2):
        if not os.path.exists(r):
            probs.append(f"raw reads {r} missing")
    if probs:
        print("REFUSED: " + "; ".join(probs), file=sys.stderr)
        return 2
    os.makedirs(a.out, exist_ok=True)
    prefix = os.path.join(a.out, job["out_prefix"])
    q1, q2 = (os.path.join(a.out, f"unbinned_{i}.fq.gz") for i in (1, 2))
    t0 = time.time()
    n = extract_pairs(r1, r2, mask, q1, q2)
    if n != job["unbinned_pairs"]:
        print(f"REFUSED: extracted {n} pairs, job.json has {job['unbinned_pairs']}", file=sys.stderr)
        return 2
    t1 = time.time()
    cmd = [a.python, os.path.join(a.code, "mag_read_lca.py"), "--minimap2", a.minimap2] + \
        classify_argv(job, a.db, q1, q2, prefix, a.backend, a.threads)
    env = dict(os.environ, PYTHONPATH=a.code, OMP_NUM_THREADS=str(a.threads))
    with open(prefix + ".classify.log", "w") as log:
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env).returncode
    if rc:
        print(f"classify failed ({rc}); see {prefix}.classify.log", file=sys.stderr)
        return rc
    gpusw = {}
    if a.backend == "gpu":
        src = subprocess.run([a.python, "-c", "import gpusw, os; print(os.path.dirname(gpusw.__file__))"],
                             capture_output=True, text=True, env=env).stdout.strip()
        gpusw = {os.path.basename(f): sha256_file(f) for f in sorted(glob.glob(os.path.join(src, "*.py")))}
    man = {k: job[k] for k in ("sample", "db_key", "mask_sha256", "unbinned_pairs", "preset",
                               "mag_read_lca_sha256")}
    man.update(pairs_written=n, backend=a.backend, host=socket.gethostname(), created=now(),
               reads1_stamp=stamp(r1), reads2_stamp=stamp(r2), gpusw_sha256=gpusw, cmd=cmd,
               cuda_visible_devices=os.environ.get("CUDA_VISIBLE_DEVICES"),
               timings=dict(extract_s=round(t1 - t0, 1), classify_s=round(time.time() - t1, 1)))
    json.dump(man, open(prefix + ".manifest.json", "w"), indent=1)
    if not a.keep_fastq:
        for f in (q1, q2):
            os.remove(f)
    print(f"{job['sample']}: {n:,} pairs classified ({a.backend}) -> {prefix}.*")
    return 0


if __name__ == "__main__":
    sys.exit(main())
