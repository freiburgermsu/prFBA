"""Extract the clearinghouse's novel_all_representatives (78,132 genomes) from their KBDL archives on poplar, one
gzip FASTA per genome, so sylph can sketch them into one database (Andrew 2026-12-15: "yes, build the sylph").

The genomes are the members of the 1,480 GenomeArchive objects named spire_novel_* (1,438), mgnify_novel_src_*
(26), novel_all_atbbvbrc_src_* (15) and rep_mgnify_extra (1, 209 MGnify representatives) (archives.tsv of the 12-06 full-clearinghouse search). Each archive is read
as a stream (tarfile 'r|*'); every FASTA member (.fa/.fna/.fasta, optionally .gz) is written to
<out>/fasta/<archive>/<member base>.fa.gz (gzip level 1). Read-only on KBDL. Standard library only.
Resumable: an archive with <out>/done/<object_id>.json is skipped. Touch <out>/PAUSE to stop taking archives.

  python extract_novel_reps.py --archives archives.tsv --out DIR [--workers 16]
then: python extract_novel_reps.py --verify --names novel_reps_names.txt --out DIR  (writes genomes.list)
"""
import argparse
import gzip
import json
import os
import re
import shutil
import socket
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

# rep_mgnify_extra (one archive) holds the 209 MGnify representatives that are in no mgnify_novel_src_* archive
PREFIX = re.compile(r"^(spire_novel_|mgnify_novel_src_|novel_all_atbbvbrc_src_|rep_mgnify_extra$)")
FASTA = re.compile(r"\.(fa|fna|fasta)(\.gz)?$")


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S %Z")


def one(objects_dir, out, oid, name):
    t0 = time.time()
    dest = os.path.join(out, "fasta", name)
    tmp = dest + ".partial"
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    n, nbytes, skipped = 0, 0, []
    with tarfile.open(os.path.join(objects_dir, oid), mode="r|*") as tf:
        for m in tf:
            if not m.isfile():
                continue
            b = os.path.basename(m.name)
            if not FASTA.search(b):
                skipped.append(b)
                continue
            src = tf.extractfile(m)
            if b.endswith(".gz"):
                src = gzip.GzipFile(fileobj=src)
            gid = FASTA.sub("", b)
            with gzip.open(os.path.join(tmp, gid + ".fa.gz"), "wb", compresslevel=1) as fh:
                while True:
                    chunk = src.read(1 << 22)
                    if not chunk:
                        break
                    nbytes += len(chunk)
                    fh.write(chunk)
            n += 1
    shutil.rmtree(dest, ignore_errors=True)
    os.rename(tmp, dest)
    rec = dict(object_id=oid, name=name, genomes=n, bytes=nbytes, skipped=skipped[:20], n_skipped=len(skipped),
               seconds=round(time.time() - t0, 1), host=socket.gethostname(), finished=now())
    with open(os.path.join(out, "done", oid + ".json"), "w") as fh:
        json.dump(rec, fh)
    return rec


def verify(a):
    names = {x.strip() for x in open(a.names) if x.strip()}
    got = {}
    for arch in sorted(os.listdir(os.path.join(a.out, "fasta"))):
        if arch.endswith(".partial"):
            continue
        for f in os.listdir(os.path.join(a.out, "fasta", arch)):
            got.setdefault(f[:-len(".fa.gz")], []).append(os.path.join(a.out, "fasta", arch, f))
    dup = {k: v for k, v in got.items() if len(v) > 1}
    missing, extra = sorted(names - set(got)), sorted(set(got) - names)
    with open(os.path.join(a.out, "genomes.list"), "w") as fh:
        for k in sorted(set(got) & names):
            fh.write(got[k][0] + "\n")
    rep = dict(expected=len(names), extracted=len(got), in_list=len(set(got) & names), missing=len(missing),
               extra=len(extra), duplicated=len(dup), missing_examples=missing[:20], extra_examples=extra[:20],
               created=now())
    json.dump(rep, open(os.path.join(a.out, "verify.json"), "w"), indent=1)
    print(json.dumps(rep, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--archives")
    ap.add_argument("--objects-dir", default="/scratch1/chenry/kbdl/objects")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--names")
    a = ap.parse_args()
    if a.verify:
        return verify(a)
    for d in ("fasta", "done"):
        os.makedirs(os.path.join(a.out, d), exist_ok=True)
    todo = []
    with open(a.archives) as fh:
        next(fh)
        for line in fh:
            oid, name = line.rstrip("\n").split("\t")[:2]
            if PREFIX.match(name) and not os.path.exists(os.path.join(a.out, "done", oid + ".json")):
                todo.append((oid, name))
    if a.limit:
        todo = todo[:a.limit]
    print(f"[{now()}] START pid {os.getpid()} on {socket.gethostname()}: {len(todo)} archives pending, "
          f"{a.workers} workers", flush=True)
    done_n = 0
    with ProcessPoolExecutor(a.workers) as ex:
        futs, it = {}, iter(todo)

        def submit():
            if os.path.exists(os.path.join(a.out, "PAUSE")):
                return False
            nxt = next(it, None)
            if nxt is None:
                return False
            futs[ex.submit(one, a.objects_dir, a.out, *nxt)] = nxt
            return True
        for _ in range(a.workers):
            if not submit():
                break
        while futs:
            for f in as_completed(list(futs)):
                oid, name = futs.pop(f)
                try:
                    r = f.result()
                    done_n += 1
                    print(f"[{now()}] {name}: {r['genomes']} genomes, {r['bytes'] / 1e6:.0f} MB, "
                          f"{r['seconds']} s ({done_n}/{len(todo)})", flush=True)
                except Exception as e:  # noqa: BLE001
                    print(f"[{now()}] {name}: FAILED {e!r}", flush=True)
                submit()
                break
    print(f"[{now()}] END {done_n} of {len(todo)} archives", flush=True)


if __name__ == "__main__":
    sys.exit(main())
