"""Q1 rebuild: add the local RASTtk names of the new queries' proteins to the new folder's name table.

Reads rast_need/out/functions.parquet (collect_packs.py of the offline run on poplar: sha256 as 32 raw bytes,
function, stage) and rast_need/proteins.tsv (protein_md5 <-> protein_sha256). Every listed protein must have a
result and none may already be in the table. The copied rows (the 916,596 of 12-24) are kept as they are: after
writing, each is compared with the copy's value, function and stage. New rows get source 'local RASTtk
2026-12-30'. Both tables stay sorted by md5. rast_service.json records the addition; its 12-24 fields are kept.
Writes only in runs/novel_mag_db_adopted.

  ~/Documents/py_venv/bin/python analysis/novel_db_adopted_2026-12-30/add_names.py
"""
import collections
import json
import os
import sys

import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import common as C  # noqa: E402

NEW = os.path.join(C.PKG, "runs", "novel_mag_db_adopted")
OLD = os.path.join(C.PKG, "runs", "novel_mag_db")
SOURCE = "local RASTtk 2026-12-30"


def main():
    fn_p, st_p, sv_p = (os.path.join(NEW, f) for f in ("rast_functions.tsv", "rast_functions_stage.tsv",
                                                        "rast_service.json"))
    for f in ("rast_functions.tsv", "rast_functions_stage.tsv"):
        if C.sha256_file(os.path.join(NEW, f)) != C.sha256_file(os.path.join(OLD, f)):
            sys.exit(f"{f} is no longer the 12-24 copy: not added twice")
    fn = {r["protein_md5"]: r["function"] for r in C.read_tsv(fn_p)}
    st = {r["protein_md5"]: (r["stage"], r["source"]) for r in C.read_tsv(st_p)}
    if set(fn) != set(st):
        sys.exit("the name table and its stage table hold different keys")
    t = pq.read_table(os.path.join(NEW, "rast_need", "out", "functions.parquet"))
    res = {b.hex(): (f or "", s or "") for b, f, s in zip(t["sha256"].to_pylist(), t["function"].to_pylist(),
                                                          t["stage"].to_pylist())}
    m5 = {r["protein_md5"]: r["protein_sha256"] for r in C.read_tsv(os.path.join(NEW, "rast_need", "proteins.tsv"))}
    nores = [m for m, s in m5.items() if s not in res]
    dup = [m for m in m5 if m in fn]
    if nores or dup or len(res) != len(m5):
        sys.exit(f"results missing {len(nores)}, already in the table {len(dup)}, results {len(res)} for {len(m5)}")
    old_fn, old_st = dict(fn), dict(st)
    cnt = collections.Counter()
    for m, s in m5.items():
        f, stage = res[s]
        if "\t" in f or "\n" in f:
            sys.exit(f"a tab or newline in the name of {m}")
        fn[m], st[m] = f, (stage, SOURCE)
        cnt["named" if f and f.strip().lower() not in ("hypothetical protein",) else "hypothetical" if f else "blank"] += 1
        cnt["stage " + (stage or "none")] += 1
    keys = sorted(fn)
    C.write_tsv(fn_p, ({"protein_md5": m, "function": fn[m]} for m in keys), ("protein_md5", "function"))
    C.write_tsv(st_p, ({"protein_md5": m, "stage": st[m][0], "source": st[m][1]} for m in keys),
                ("protein_md5", "stage", "source"))
    back_fn = {r["protein_md5"]: r["function"] for r in C.read_tsv(fn_p)}
    back_st = {r["protein_md5"]: (r["stage"], r["source"]) for r in C.read_tsv(st_p)}
    bad = [m for m in old_fn if back_fn.get(m) != old_fn[m] or back_st.get(m) != old_st[m]]
    if bad or len(back_fn) != len(old_fn) + len(m5):
        sys.exit(f"{len(bad)} copied rows changed, or the row count is wrong")
    sv = json.load(open(sv_p))
    sv.setdefault("additions", []).append(dict(
        source=SOURCE, method="the same offline container and steps (kmer_v2, then kmer_v1 on blanks)",
        run="poplar /scratch1/afreiburger/rasttk_local/q1_novel_2026-12-30 (rasttk_local/run driver)",
        proteins=len(m5), why="proteins of the new queries of the Q1 rebuild (analysis/novel_db_adopted_2026-12-30)",
        updated=C.now_ct()))
    sv["n_proteins"] = len(keys)
    C.write_json(sv_p, sv)
    rec = dict(added=len(m5), rows=len(keys), counts=dict(cnt), functions_sha256=C.sha256_file(fn_p),
               stage_sha256=C.sha256_file(st_p), created=C.now_ct())
    C.write_json(os.path.join(NEW, "rast_need", "add_names.json"), rec)
    print(rec)


if __name__ == "__main__":
    main()
