"""Tree hash of a folder (criterion C5 of PLAN.md): one line per file, sorted: relative path, size, sha256; a symlink
is recorded by its target, never followed. Usage: tree_hash.py DIR OUT.tsv.gz"""
import gzip
import hashlib
import os
import sys

root, out = os.path.abspath(sys.argv[1]), sys.argv[2]
rows = []
for dp, dns, fns in os.walk(root):
    dns.sort()
    for n in sorted(dns + fns):
        p = os.path.join(dp, n)
        rel = os.path.relpath(p, root)
        if os.path.islink(p):
            rows.append((rel, "link", os.readlink(p)))
        elif os.path.isfile(p):
            h = hashlib.sha256()
            with open(p, "rb") as fh:
                for b in iter(lambda: fh.read(1 << 20), b""):
                    h.update(b)
            rows.append((rel, str(os.path.getsize(p)), h.hexdigest()))
rows.sort()
with gzip.open(out, "wt") as fh:
    fh.write("path\tsize\tsha256\n" + "".join("\t".join(r) + "\n" for r in rows))
print(f"{len(rows)} entries -> {out}")
