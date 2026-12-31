"""Stage the full clearinghouse search of the Q1 rebuild (PLAN.md, Search, item 3).

The queries with residual > 0 bp (residual.tsv) form a new MAG database, made only of them, as the
plan declares. This writes, under runs/novel_mag_db_adopted/clearinghouse_full/:
  magdb_residual.list           the FASTA paths, one per line, in sha256 order (skani's input list)
  magdb_residual.manifest.tsv   ref_file, sample, mag, sha256, bp, residual_bp (the 12-06 manifest's
                                columns, so novel_db.ingest_full reads it unchanged)
  magdb_residual/               the skani sketch database (skani sketch -l <list>)
  stage.json                    counts, the skani version and the sketch's file sizes
Each FASTA's sha256 is checked against queries.tsv before it is listed; any mismatch stops here.
Reads only the adopted runs; writes only under the new folder.

  ~/Documents/py_venv/bin/python analysis/novel_db_adopted_2026-12-30/stage_full.py [--threads 4]
"""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import common as C  # noqa: E402

OUT = os.path.join(C.PKG, "runs", "novel_mag_db_adopted")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    q = {r["sha256"]: r for r in C.read_tsv(os.path.join(OUT, "final", "queries.tsv"))}
    res = [r for r in C.read_tsv(os.path.join(HERE, "residual.tsv")) if int(r["residual_bp"]) > 0]
    d = os.path.join(OUT, "clearinghouse_full")
    sk = os.path.join(d, "magdb_residual")
    if os.path.exists(sk):
        sys.exit(f"{sk} exists: not overwritten")
    rows = []
    for r in sorted(res, key=lambda r: r["sha256"]):
        qr = q[r["sha256"]]
        got = C.sha256_file(qr["fasta"])
        if got != r["sha256"]:
            sys.exit(f"sha256 mismatch for {qr['fasta']}: {got} != {r['sha256']}")
        rows.append({"ref_file": qr["fasta"], "sample": qr["sample"], "mag": qr["mag"], "sha256": r["sha256"],
                     "bp": qr["bp"], "residual_bp": r["residual_bp"]})
    if len({r["sha256"] for r in rows}) != len(rows):
        sys.exit("duplicate sha256 among the residual queries")
    os.makedirs(d, exist_ok=True)
    lst = os.path.join(d, "magdb_residual.list")
    with open(lst, "w") as fh:
        fh.write("".join(r["ref_file"] + "\n" for r in rows))
    C.write_tsv(os.path.join(d, "magdb_residual.manifest.tsv"), rows,
                ("ref_file", "sample", "mag", "sha256", "bp", "residual_bp"))
    ver = subprocess.run([C.SKANI, "--version"], capture_output=True, text=True).stdout.strip()
    subprocess.run([C.SKANI, "sketch", "-l", lst, "-o", sk, "-t", str(a.threads)], check=True,
                   stdout=subprocess.DEVNULL)
    files = {f: os.path.getsize(os.path.join(sk, f)) for f in sorted(os.listdir(sk))}
    rec = dict(queries=len(rows), residual_bp=sum(int(r["residual_bp"]) for r in rows),
               bp=sum(int(r["bp"]) for r in rows), skani=ver, skani_path=C.SKANI, sketch_files=len(files),
               sketch_bytes=sum(files.values()), created=C.now_ct())
    C.write_json(os.path.join(d, "stage.json"), rec)
    print(rec)


if __name__ == "__main__":
    main()
