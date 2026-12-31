"""Q1 rebuild: the 12-08 lookup tables the new folder starts from, copied byte for byte.

  refs_archive.tsv   genome id -> KBDL archive of the 12-06 full search (search-keep checks every kept-genome
                     id against it: K0); the new full search's ids are added to it when they are ingested
  refs_excluded.tsv  Amendment 2 item 2 (bare-FASTA objects > 15 Mbp: reported, not counted; K1)
  provenance.tsv     the provenance lookups already made, so only new hit genomes are looked up (PLAN.md)

A file already present must be byte-equal. Writes runs/novel_mag_db_adopted/copied_records.json (sha256 of
each). The old folder is only read.

  ~/Documents/py_venv/bin/python analysis/novel_db_adopted_2026-12-30/copy_records.py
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
FILES = ("refs_archive.tsv", "refs_excluded.tsv", "provenance.tsv")


def main():
    rec = {}
    for f in FILES:
        src, dst = os.path.join(OLD, f), os.path.join(NEW, f)
        if os.path.exists(dst):
            if not filecmp.cmp(src, dst, shallow=False):
                sys.exit(f"{dst} exists and differs from {src}")
        else:
            shutil.copyfile(src, dst + ".tmp")
            os.replace(dst + ".tmp", dst)
        rec[f] = dict(sha256=C.sha256_file(dst), rows=sum(1 for _ in C.read_tsv(dst)))
    rec["created"] = C.now_ct()
    C.write_json(os.path.join(NEW, "copied_records.json"), rec)
    print(rec)


if __name__ == "__main__":
    main()
