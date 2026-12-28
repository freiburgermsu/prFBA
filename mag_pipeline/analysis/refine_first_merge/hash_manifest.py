"""sha256 manifest of every file of a run, following its symlinked folders (refine-first gate records, 2026-12-28).

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/hash_manifest.py RUN_DIR OUT.tsv.gz

Written before the gate sample's test runs were deleted, so that a future reader can still check any file of
production (or of a rerun) against what those runs held. One row per file: path relative to RUN_DIR, size in bytes,
sha256, and for gzip files also the sha256 of the decompressed content (gzip headers carry times and names, so two
equal tables can differ as .gz). A symlink to a file is hashed as its target and its target is recorded; a symlinked
folder is walked (each real folder once). Reads only.
"""
import gzip
import hashlib
import os
import sys


def sha(path, gz=False):
    h = hashlib.sha256()
    op = gzip.open if gz else open
    with op(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def walk(root):
    seen = set()
    stack = [""]
    while stack:
        rel = stack.pop()
        d = os.path.join(root, rel)
        real = os.path.realpath(d)
        if real in seen:
            continue
        seen.add(real)
        for name in sorted(os.listdir(d)):
            r = os.path.join(rel, name)
            p = os.path.join(root, r)
            if os.path.isdir(p):
                stack.append(r)
            elif os.path.isfile(p):
                yield r, p
            else:
                yield r, None          # dangling link


def main():
    run, out = sys.argv[1], sys.argv[2]
    if not os.path.isdir(run):   # the gate runs were deleted on 2026-12-28: never overwrite their manifests
        sys.exit(f"hash_manifest: {run} is not a folder; {out} left as it is")
    n = 0
    tmp = out + ".tmp"
    with gzip.open(tmp, "wt") as fh:
        fh.write("path\tsize\tsha256\tsha256_decompressed\tlink_target\n")
        for rel, p in walk(run):
            if p is None:
                fh.write(f"{rel}\t\t\t\tdangling:{os.readlink(os.path.join(run, rel))}\n")
                continue
            link = os.readlink(p) if os.path.islink(p) else ""
            dec = ""
            if p.endswith(".gz"):
                try:
                    dec = sha(p, gz=True)
                except OSError:
                    dec = "not-gzip"
            fh.write(f"{rel}\t{os.path.getsize(p)}\t{sha(p)}\t{dec}\t{link}\n")
            n += 1
    os.replace(tmp, out)
    print(f"{run}: {n} files -> {out}")


if __name__ == "__main__":
    main()
