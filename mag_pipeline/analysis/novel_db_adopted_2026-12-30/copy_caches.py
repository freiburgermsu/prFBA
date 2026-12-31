"""Q1 rebuild (PLAN.md, Search, item 1): the 425 queries already searched on 12-08 keep their cache files.

For each carried sha256 (in the new final/queries.tsv and in runs/novel_mag_db/final/queries.tsv), every
cache file runs/novel_mag_db/search_cache/<db>/<sha>.tsv that exists is copied, byte for byte, to the new
folder's search_cache/<db>/. The search is keyed by the FASTA's sha256, so an identical FASTA gives identical
rows. A file already present in the new folder must be byte-equal (else stop). Writes
runs/novel_mag_db_adopted/carried_caches.tsv (db, sha256, src_sha256) and carried_caches.json (counts).
The old folder is only read.

  ~/Documents/py_venv/bin/python analysis/novel_db_adopted_2026-12-30/copy_caches.py
"""
import filecmp
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import common as C  # noqa: E402

OLD = os.path.join(C.PKG, "runs", "novel_mag_db")
NEW = os.path.join(C.PKG, "runs", "novel_mag_db_adopted")
CACHES = ("gtdb_r232", "novel_reps", "clearinghouse_all", "clearinghouse_keep")


def main():
    new = {r["sha256"] for r in C.read_tsv(os.path.join(NEW, "final", "queries.tsv"))}
    old = {r["sha256"] for r in C.read_tsv(os.path.join(OLD, "final", "queries.tsv"))}
    carried = sorted(new & old)
    if len(carried) != 425:
        sys.exit(f"{len(carried)} carried queries, the plan's C0 says 425: stop")
    rows, counts = [], {}
    for db in CACHES:
        dst_dir = os.path.join(NEW, "search_cache", db)
        os.makedirs(dst_dir, exist_ok=True)
        n = 0
        for s in carried:
            src = os.path.join(OLD, "search_cache", db, f"{s}.tsv")
            if not os.path.exists(src):
                continue
            dst = os.path.join(dst_dir, f"{s}.tsv")
            if os.path.exists(dst):
                if not filecmp.cmp(src, dst, shallow=False):
                    sys.exit(f"{dst} exists and differs from {src}")
            else:
                shutil.copyfile(src, dst + ".tmp")
                os.replace(dst + ".tmp", dst)
            if not filecmp.cmp(src, dst, shallow=False):
                sys.exit(f"copy of {src} differs")
            rows.append({"db": db, "sha256": s, "src_sha256": C.sha256_file(src)})
            n += 1
        counts[db] = n
    C.write_tsv(os.path.join(NEW, "carried_caches.tsv"), rows, ("db", "sha256", "src_sha256"))
    rec = dict(carried=len(carried), files=counts, source=os.path.join(OLD, "search_cache"), created=C.now_ct())
    C.write_json(os.path.join(NEW, "carried_caches.json"), rec)
    print(rec)


if __name__ == "__main__":
    main()
