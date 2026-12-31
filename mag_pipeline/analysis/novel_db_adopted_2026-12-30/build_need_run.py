"""Q1 rebuild: the input of the local RASTtk run for the new queries' proteins that the name table lacks.

The same form as the 335 MAGs' run of 2026-12-24 (~/prfba_funcvote/mag335_local/build_input.py): one pseudo-genome
'pool' that holds each distinct protein once, ids = protein SHA-256 (upper case, no trailing '*'), packed by the
driver's own pack.py (~/prfba_funcvote/scale_plan/run) in SHA-256 order, so no genome, sample or neighborhood can be
read from the packs. Only rast_need/in/packs* may leave FM (to poplar, for the offline container); the sequences
stay unlabeled. Reads rast_need/proteins.tsv (prep_annot.py) and the new queries' genes.faa; every protein of the
list must be found, and every id is checked against its md5.

  ~/Documents/py_venv/bin/python analysis/novel_db_adopted_2026-12-30/build_need_run.py
"""
import hashlib
import os
import subprocess
import sys

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import novel_db as N  # noqa: E402

NEW = os.path.join(C.PKG, "runs", "novel_mag_db_adopted")
OLD = os.path.join(C.PKG, "runs", "novel_mag_db")
DRV = os.path.expanduser("~/prfba_funcvote/scale_plan/run")
NPROC = 4


def main():
    need = {r["protein_sha256"]: r["protein_md5"] for r in C.read_tsv(os.path.join(NEW, "rast_need", "proteins.tsv"))}
    new = {r["sha256"] for r in C.read_tsv(os.path.join(NEW, "final", "queries.tsv"))}
    old = {r["sha256"] for r in C.read_tsv(os.path.join(OLD, "final", "queries.tsv"))}
    seq = {}
    for s in sorted(new - old):
        for _, aa in N.proteins(os.path.join(NEW, "annot", s, "genes.faa")):
            aa = aa.strip().upper()
            h = hashlib.sha256(aa.encode("ascii")).hexdigest()
            if h in need and h not in seq:
                if hashlib.md5(aa.encode()).hexdigest() != need[h]:
                    sys.exit(f"md5 of {h} does not match proteins.tsv")
                seq[h] = aa
    if set(seq) != set(need):
        sys.exit(f"{len(set(need) - set(seq))} listed proteins not found in the new genes.faa files")
    r = os.path.join(NEW, "rast_need", "in")
    if os.path.exists(os.path.join(r, "packs.tsv")):
        sys.exit(f"{r}/packs.tsv exists: not rebuilt")
    for d in ("prot", "cds", "gen"):
        os.makedirs(os.path.join(r, d), exist_ok=True)
    ids = sorted(seq)
    raw = [bytes.fromhex(h) for h in ids]
    n = len(ids)
    pq.write_table(pa.table({"sha256": pa.array(raw, pa.binary(32)), "seq": pa.array([seq[h] for h in ids])}),
                   os.path.join(r, "prot", "pool.parquet"), compression="zstd", use_dictionary=False)
    pq.write_table(pa.table({"genome_id": pa.array(["pool"] * n), "sha256": pa.array(raw, pa.binary(32))}),
                   os.path.join(r, "cds", "pool.parquet"), compression="zstd", use_dictionary=["genome_id"])
    row = dict(genome_id="pool", source="pool", code=11, calls="present")
    pd.DataFrame([dict(row, n_cds=n, error="")]).to_csv(os.path.join(r, "gen", "pool.tsv"), sep="\t", index=False)
    pd.DataFrame([dict(row, archive_oid="pool")]).to_parquet(os.path.join(r, "jobs.parquet"), index=False)
    with open(os.path.join(r, "jobs.parquet.count"), "w") as fh:
        fh.write("1")
    print(f"proteins {n}, residues {sum(map(len, seq.values()))}", flush=True)
    rc = subprocess.run([sys.executable, "-B", os.path.join(DRV, "pack.py"), r, str(NPROC)]).returncode
    C.write_json(os.path.join(NEW, "rast_need", "build_need_run.json"),
                 dict(proteins=n, residues=sum(map(len, seq.values())), pack_rc=rc, driver=DRV, created=C.now_ct()))
    sys.exit(rc)


if __name__ == "__main__":
    main()
