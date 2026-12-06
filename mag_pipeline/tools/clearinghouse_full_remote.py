"""Every clearinghouse genome against the salterns MAGs, on the host that holds KBDL's genome
archives (poplar). Standalone: the standard library and skani; run it with a venv python.

Andrew, 2026-12-06: "i mean hit against the 5.7M clearinghouse, not just GTDB and the novel
database". No skani database covers all of it, so the search is turned around: the MAGs form a
small skani database (`skani sketch`), and every genome of every GenomeArchive is a query against
it. skani gives identical ANI and aligned fractions in both directions (analysis/novel_mags/
RESULT.md: 155 of 155 pairs equal), so the MAG's aligned fraction is the hit's Align_fraction_ref.

  python clearinghouse_full_remote.py --archives archives.tsv --mag-db <skani sketch dir> \
      --objects-dir /scratch1/chenry/kbdl/objects --out <dir> [--workers 16 --threads 2]

archives.tsv: object_id, name (KBDL GenomeArchive objects; content-addressed files in --objects-dir).
Each archive is read as a stream (Python tarfile 'r|*': plain, gzip, bzip2 or xz tar), so a worker
never holds more than about --chunk-bytes of unpacked genomes in its RAM directory (--shm-root).
An object that is not a tar archive but a single (gzip) FASTA is searched as one genome and
recorded as kind 'bare_fasta'. Members are written under neutral names (<n>.fa[.gz]); their
archive names are used only as text. Per batch of --chunk files or --chunk-bytes bytes:
  skani search -d <mag db> --ql <batch> -o <tsv> -t T -n 100000 --min-af 0 --no-marker-index
A failed batch is retried file by file; files skani still refuses are listed in the done record.
Output per archive: <out>/hits/<object_id>.tsv (skani's rows, Query_file rewritten to
'<archive name>/<member>'), <out>/keep/<object_id>/ (gzip copies of the members that gave at
least one row, so later bins can be searched against them without another pass), and
<out>/done/<object_id>.json (kind, genomes, bytes, hit rows, kept, refused, seconds). An archive
that fails, or yields no FASTA member, goes to <out>/failed/<object_id>.txt and is retried on the
next start. Resumable (done records are skipped). Touch <out>/PAUSE to stop taking archives
(running ones finish), <out>/STOP likewise. Events: <out>/events.log.
"""
import argparse
import concurrent.futures as cf
import datetime
import gzip
import json
import os
import shutil
import socket
import subprocess
import sys
import tarfile
import time

FASTA_EXT = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")


def now():
    return datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def event(out, msg):
    with open(os.path.join(out, "events.log"), "a") as fh:
        fh.write(f"[{now()}] {msg}\n")


def skani(a, files, tsv):
    lst = tsv + ".list"
    with open(lst, "w") as fh:
        fh.write("".join(f + "\n" for f in files))
    r = subprocess.run([a.skani, "search", "-d", a.mag_db, "--ql", lst, "-o", tsv, "-t", str(a.threads),
                        "-n", "100000", "--min-af", "0", "--no-marker-index"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    os.remove(lst)
    return r.returncode, r.stderr[-400:]


def read_rows(tsv):
    if not os.path.exists(tsv):
        return None, []
    with open(tsv) as fh:
        header = fh.readline()
        rows = fh.readlines()
    os.remove(tsv)
    return header, rows


class Batch:
    """Members written under neutral names in tmp; searched and removed per batch."""

    def __init__(self, a, oid, name, tmp):
        self.a, self.oid, self.name, self.tmp = a, oid, name, tmp
        self.files, self.member, self.bytes = [], {}, 0
        self.header, self.rows, self.refused, self.kept = None, [], [], 0
        self.n_genomes = self.n_bytes = 0
        self.keep_dir = os.path.join(a.out, "keep", oid)

    def add(self, fileobj, member_name):
        ext = ".gz" if member_name.endswith(".gz") else ""
        dest = os.path.join(self.tmp, f"{self.n_genomes:07d}.fa{ext}")
        with open(dest, "wb") as fo:
            shutil.copyfileobj(fileobj, fo, 1 << 20)
        size = os.path.getsize(dest)
        self.files.append(dest)
        self.member[dest] = member_name
        self.bytes += size
        self.n_genomes += 1
        self.n_bytes += size
        if len(self.files) >= self.a.chunk or self.bytes >= self.a.chunk_bytes:
            self.flush()

    def _collect(self, rr):
        hit_files = set()
        for line in rr:
            c = line.rstrip("\n").split("\t")
            hit_files.add(c[1])
            c[1] = f"{self.name}/{self.member[c[1]]}"           # Query_file: <archive>/<member>
            self.rows.append("\t".join(c) + "\n")
        for f in hit_files:                                      # keep genomes that gave a row
            os.makedirs(self.keep_dir, exist_ok=True)
            base = self.member[f].replace("/", "__")                # full member path: no collisions
            dst = os.path.join(self.keep_dir, base if base.endswith(".gz") else base + ".gz")
            if f.endswith(".gz"):
                shutil.copyfile(f, dst)
            else:
                with open(f, "rb") as fi, gzip.open(dst, "wb", compresslevel=6) as fo:
                    shutil.copyfileobj(fi, fo, 1 << 20)
            self.kept += 1

    def flush(self):
        if not self.files:
            return
        tsv = os.path.join(self.tmp, "_hits.tsv")
        rc, err = skani(self.a, self.files, tsv)
        if rc == 0:
            h, rr = read_rows(tsv)
            self.header = self.header or h
            self._collect(rr)
        else:                                                    # one bad file fails the call
            for f in self.files:
                rc1, err1 = skani(self.a, [f], tsv)
                if rc1 != 0:
                    self.refused.append([self.member[f], err1[-200:]])
                    continue
                h, rr = read_rows(tsv)
                self.header = self.header or h
                self._collect(rr)
        for f in self.files:
            os.remove(f)
        self.files, self.member, self.bytes = [], {}, 0


def first_bytes(path, n=4096):
    with open(path, "rb") as fh:
        head = fh.read(n)
    if head[:2] == b"\x1f\x8b":
        with gzip.open(path, "rb") as fh:
            return fh.read(n), True
    return head, False


def one(a, oid, name):
    t0 = time.time()
    tmp = os.path.join(a.shm_root, oid)
    shutil.rmtree(tmp, ignore_errors=True)
    shutil.rmtree(os.path.join(a.out, "keep", oid), ignore_errors=True)
    os.makedirs(tmp)
    try:
        src = os.path.join(a.objects_dir, oid)
        b = Batch(a, oid, name, tmp)
        kind = "tar"
        try:
            with tarfile.open(src, mode="r|*") as tf:
                for m in tf:
                    if m.isfile() and m.name.endswith(FASTA_EXT):
                        fo = tf.extractfile(m)
                        b.add(fo, m.name.lstrip("./") or m.name)
        except tarfile.ReadError:
            if b.n_genomes:
                raise
            head, gz = first_bytes(src)
            if not head.lstrip().startswith(b">"):
                raise RuntimeError("neither a tar archive nor a FASTA file")
            kind = "bare_fasta"
            member = name if name.endswith(FASTA_EXT) else name + (".fa.gz" if gz else ".fa")
            if gz and not member.endswith(".gz"):
                member += ".gz"
            with open(src, "rb") as fo:
                b.add(fo, member)
        b.flush()
        if b.n_genomes == 0:
            raise RuntimeError("no FASTA member")
        hp = os.path.join(a.out, "hits", f"{oid}.tsv")
        with open(hp + ".tmp", "w") as fh:
            fh.write((b.header or "") + "".join(b.rows))
        os.replace(hp + ".tmp", hp)
        rec = dict(object_id=oid, name=name, kind=kind, genomes=b.n_genomes, bytes=b.n_bytes,
                   hit_rows=len(b.rows), kept=b.kept, refused=b.refused,
                   seconds=round(time.time() - t0, 1), host=socket.gethostname(), finished=now())
        dp = os.path.join(a.out, "done", f"{oid}.json")
        with open(dp + ".tmp", "w") as fh:
            json.dump(rec, fh)
        os.replace(dp + ".tmp", dp)
        fp = os.path.join(a.out, "failed", f"{oid}.txt")
        if os.path.exists(fp):
            os.remove(fp)
        return rec
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--archives", required=True)
    ap.add_argument("--mag-db", required=True)
    ap.add_argument("--objects-dir", default="/scratch1/chenry/kbdl/objects")
    ap.add_argument("--out", required=True)
    ap.add_argument("--skani", default="/scratch1/afreiburger/clearinghouse_capture/bin/skani")
    ap.add_argument("--shm-root", default="/dev/shm/afreiburger_chfull")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--chunk", type=int, default=500, help="files per skani call (default 500)")
    ap.add_argument("--chunk-bytes", type=int, default=2 << 30,
                    help="unpacked bytes per skani call and worker (default 2 GiB)")
    ap.add_argument("--limit", type=int, help="first N pending archives only (tests)")
    a = ap.parse_args(argv)
    a.out = os.path.abspath(a.out)
    # an empty or missing database makes skani return no rows and exit 0: every archive would be
    # recorded as done with 0 hits (seen in the FM test, 2026-12-06)
    sk = os.path.join(a.mag_db, "sketches.db")
    if not os.path.exists(sk) or os.path.getsize(sk) == 0:
        sys.exit(f"--mag-db {a.mag_db}: sketches.db missing or empty")
    for d in ("hits", "done", "failed", "keep"):
        os.makedirs(os.path.join(a.out, d), exist_ok=True)
    os.makedirs(a.shm_root, exist_ok=True)
    todo = []
    with open(a.archives) as fh:
        for line in fh:
            if not line.strip() or line.startswith("object_id"):
                continue
            oid, name = line.rstrip("\n").split("\t")[:2]
            if not os.path.exists(os.path.join(a.out, "done", f"{oid}.json")):
                todo.append((oid, name))
    if a.limit:
        todo = todo[:a.limit]
    event(a.out, f"START pid {os.getpid()} on {socket.gethostname()}: {len(todo)} archives pending, "
                 f"{a.workers} workers x {a.threads} threads, chunk {a.chunk} files / {a.chunk_bytes} B, "
                 f"mag db {a.mag_db}")
    n_ok = n_fail = 0
    # processes, not threads: tarfile streaming is Python code under one GIL, and 16 threads of it
    # held one core on poplar (2026-12-06 12:44 PM CST: the driver at 97% CPU, skani mostly idle)
    with cf.ProcessPoolExecutor(a.workers) as ex:
        pending, it = set(), iter(todo)

        def submit():
            if os.path.exists(os.path.join(a.out, "PAUSE")) or os.path.exists(os.path.join(a.out, "STOP")):
                return False
            nxt = next(it, None)
            if nxt is None:
                return False
            f = ex.submit(one, a, *nxt)
            f.key = nxt
            pending.add(f)
            return True

        for _ in range(a.workers):
            if not submit():
                break
        while pending:
            done, _ = cf.wait(pending, return_when=cf.FIRST_COMPLETED)
            for f in done:
                pending.discard(f)
                oid, name = f.key
                try:
                    rec = f.result()
                    n_ok += 1
                    if n_ok % 200 == 0:
                        event(a.out, f"{n_ok} done, {n_fail} failed (last {name}: {rec['genomes']} genomes, "
                                     f"{rec['hit_rows']} hit rows, {rec['seconds']} s)")
                except Exception as exc:  # noqa: BLE001
                    n_fail += 1
                    with open(os.path.join(a.out, "failed", f"{oid}.txt"), "w") as fh:
                        fh.write(f"{name}\t{type(exc).__name__}: {exc}\n")
                    event(a.out, f"FAILED {name} ({oid}): {type(exc).__name__}: {str(exc)[:300]}")
                submit()
    event(a.out, f"END: {n_ok} done, {n_fail} failed this start")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
