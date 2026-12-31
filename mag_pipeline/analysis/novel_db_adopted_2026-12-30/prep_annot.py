"""Q1 rebuild: gene calls and the function-name table, before classification (PLAN.md, Annotation).

1. The 12-08/12-24 name table is copied byte for byte: rast_functions.tsv, rast_functions_stage.tsv,
   rast_service.json. The carried members' proteins are all in it, so their names stay as they are (C2).
2. annot/<sha>/ of every carried query that has one (genes.faa, genes.gff, prodigal.log) is copied byte for
   byte, so the carried genomes keep their exact gene calls (C2).
3. Prodigal (the pipeline's own call, novel_db._prodigal: 2.6.3, -p meta -g 11) on each of the 128 new queries,
   whatever its class: annotate later takes the C and B-self ones, and an extra call costs seconds.
4. Proteins of the new queries missing from the table -> runs/novel_mag_db_adopted/rast_need/proteins.tsv
   (protein_md5, protein_sha256, length, n_genomes): the input of the local RASTtk run on poplar. No sequence
   leaves FM here.
Writes runs/novel_mag_db_adopted/prep_annot.json. The old folder is only read.

  ~/Documents/py_venv/bin/python analysis/novel_db_adopted_2026-12-30/prep_annot.py [--threads 8]
"""
import argparse
import collections
import concurrent.futures as cf
import filecmp
import hashlib
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import novel_db as N  # noqa: E402

OLD = os.path.join(C.PKG, "runs", "novel_mag_db")
NEW = os.path.join(C.PKG, "runs", "novel_mag_db_adopted")
TABLE = ("rast_functions.tsv", "rast_functions_stage.tsv", "rast_service.json")


def copy_equal(src, dst):
    if os.path.exists(dst):
        if not filecmp.cmp(src, dst, shallow=False):
            sys.exit(f"{dst} exists and differs from {src}")
        return
    shutil.copyfile(src, dst + ".tmp")
    os.replace(dst + ".tmp", dst)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    new = {r["sha256"] for r in C.read_tsv(os.path.join(NEW, "final", "queries.tsv"))}
    old = {r["sha256"] for r in C.read_tsv(os.path.join(OLD, "final", "queries.tsv"))}
    carried, fresh = sorted(new & old), sorted(new - old)
    rec = {"table": {}}
    for f in TABLE:
        copy_equal(os.path.join(OLD, f), os.path.join(NEW, f))
        rec["table"][f] = C.sha256_file(os.path.join(NEW, f))
    n_annot = 0
    for s in carried:
        src = os.path.join(OLD, "annot", s)
        if not os.path.isdir(src):
            continue
        dst = os.path.join(NEW, "annot", s)
        os.makedirs(dst, exist_ok=True)
        for f in sorted(os.listdir(src)):
            copy_equal(os.path.join(src, f), os.path.join(dst, f))
        n_annot += 1
    rec["carried_annot_copied"] = n_annot
    qdir = os.path.join(NEW, "query_fasta")
    with cf.ThreadPoolExecutor(a.threads) as ex:
        list(ex.map(lambda s: N._prodigal(os.path.join(qdir, f"{s}.fa"), os.path.join(NEW, "annot", s)), fresh))
    rec["new_prodigal"] = len(fresh)
    cache = N.read_rast_cache(os.path.join(NEW, "rast_functions.tsv"))
    need, ngen = {}, collections.Counter()
    n_prot = 0
    for s in fresh:
        seen = set()
        for _, seq in N.proteins(os.path.join(NEW, "annot", s, "genes.faa")):
            n_prot += 1
            h = N.md5(seq)
            if h in cache:
                continue
            need[h] = seq
            if h not in seen:
                ngen[h] += 1
                seen.add(h)
    d = os.path.join(NEW, "rast_need")
    os.makedirs(d, exist_ok=True)
    C.write_tsv(os.path.join(d, "proteins.tsv"),
                ({"protein_md5": h, "protein_sha256": hashlib.sha256(seq.encode()).hexdigest(), "length": len(seq),
                  "n_genomes": ngen[h]} for h, seq in sorted(need.items())),
                ("protein_md5", "protein_sha256", "length", "n_genomes"))
    rec.update(new_genes=n_prot, new_distinct_missing=len(need), table_rows=len(cache), created=C.now_ct())
    C.write_json(os.path.join(NEW, "prep_annot.json"), rec)
    print(rec)


if __name__ == "__main__":
    main()
