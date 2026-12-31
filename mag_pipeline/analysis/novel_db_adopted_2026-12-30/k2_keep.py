"""Q1 rebuild, check K2 (PLAN.md, C6): search-keep was run for all 553 queries, so the 425 carried ones were
searched again against the same 60,154 kept genomes. Their new rows are compared with the 12-08 rows set aside
before the run (runs/novel_mag_db_adopted/carried_keep_12-08/, byte copies of the old cache):
  byte_equal       the file is identical
  rows_equal       the same rows in another order
  qualifying_equal the same qualifying hits (ANI >= 83, MAG aligned fraction >= 15; Ref_file, ANI, AF)
K2 passes if every carried query's qualifying hits reappear (qualifying_equal for all 425). Then, as the plan
declares, the carried files stay as they were on 12-08: any file not byte-equal is put back from the copy, and
listed. Writes runs/novel_mag_db_adopted/k2_keep.json and k2_keep.tsv.

  ~/Documents/py_venv/bin/python analysis/novel_db_adopted_2026-12-30/k2_keep.py
"""
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import novel_db as N  # noqa: E402

NEW = os.path.join(C.PKG, "runs", "novel_mag_db_adopted")


def qual(rows):
    return sorted((r["Ref_file"], r["ANI"], r["Align_fraction_query"]) for r in rows
                  if float(r["ANI"]) >= N.ANI_MIN and float(r["Align_fraction_query"]) >= N.AF_MIN)


def main():
    old_dir = os.path.join(NEW, "carried_keep_12-08")
    new_dir = os.path.join(NEW, "search_cache", N.KEEP_CACHE)
    out, restored = [], []
    for f in sorted(os.listdir(old_dir)):
        o, n = os.path.join(old_dir, f), os.path.join(new_dir, f)
        with open(o, "rb") as a, open(n, "rb") as b:
            be = a.read() == b.read()
        ro, rn = list(C.read_tsv(o)), list(C.read_tsv(n))
        key = lambda r: tuple(sorted(r.items()))  # noqa: E731
        re_ = sorted(map(key, ro)) == sorted(map(key, rn))
        qe = qual(ro) == qual(rn)
        out.append(dict(sha256=f[:-4], byte_equal=int(be), rows_equal=int(re_), qualifying_equal=int(qe),
                        rows_old=len(ro), rows_new=len(rn), qualifying_old=len(qual(ro)),
                        qualifying_new=len(qual(rn))))
        if not be:
            restored.append(f[:-4])
    k2 = all(r["qualifying_equal"] for r in out)
    for s in restored:
        shutil.copyfile(os.path.join(old_dir, f"{s}.tsv"), os.path.join(new_dir, f"{s}.tsv.tmp"))
        os.replace(os.path.join(new_dir, f"{s}.tsv.tmp"), os.path.join(new_dir, f"{s}.tsv"))
    C.write_tsv(os.path.join(NEW, "k2_keep.tsv"), out, tuple(out[0]))
    rec = dict(carried=len(out), byte_equal=sum(r["byte_equal"] for r in out),
               rows_equal=sum(r["rows_equal"] for r in out), qualifying_equal=sum(r["qualifying_equal"] for r in out),
               k2="PASS" if k2 else "FAIL", restored_from_12_08=restored, created=C.now_ct())
    C.write_json(os.path.join(NEW, "k2_keep.json"), rec)
    print({k: v for k, v in rec.items() if k != "restored_from_12_08"}, "restored:", len(restored))


if __name__ == "__main__":
    main()
