"""Freeze the parity reference for the greedy stage: hash taxfold's R2_C_D2 chain outputs and its code.

Read-only. It records sha256, size and mtime_ns of every file the parity check compares, so a later rerun of the
chain, or an edit to the taxfold worktree, cannot silently change what the port is compared with.

    ~/Documents/py_venv/bin/python mag_pipeline/analysis/greedy_stage/freeze_reference.py [SAMPLE]
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROD = "/mnt/hot/prfba_taxfold_runs/_cpg_prod"
POOL = "/mnt/hot/prfba_taxfold_runs/_cpg_pool"
TAXFOLD = "/home/freiburger/Documents/prFBA-taxfold"
CODE = ("cpg_algos.py", "cpg_assign.py", "cpg_hits.py", "cpg_prod.py", "cpg_pool.py", "taxfold.py", "cluster.py",
        "common.py", "fragsearch.py")


def stamp(path: str) -> dict:
    st = os.stat(path)
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return {"sha256": h.hexdigest(), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def main(sample: str = "R2_C_D2") -> None:
    prod = os.path.join(PROD, sample)
    shadow = os.path.join(POOL, sample, "shadow")
    files = {}
    for name in ("mag_targets.fa", "mag_targets.json", "mags_contigs.paf.gz", "mags_contigs.paf.gz.log",
                 "mags_reads.paf.gz", "mags_reads.paf.gz.log", "hits.npz", "chain.log", "run_chain.sh"):
        files[f"prod/{name}"] = stamp(os.path.join(prod, name))
    build = os.path.join(prod, "build", "amend1_G1m_all")
    for name in sorted(os.listdir(build)):
        files[f"prod/build/amend1_G1m_all/{name}"] = stamp(os.path.join(build, name))
    for rel in ("clusters/clusters.tsv", "clusters/fragment_clusters.parquet", "clusters/greedy_map.tsv",
                "clusters/summary.json", "clusters/synth/manifest.json", "pool/manifest.json",
                "pool/cluster_qc.tsv", "pool/qc/DONE.json", "clearinghouse/export.json",
                "clearinghouse/summary.json"):
        p = os.path.join(shadow, rel)
        if os.path.exists(p):
            files[f"shadow/{rel}"] = stamp(p)
    code = {}
    for name in CODE:
        p = os.path.join(TAXFOLD, "mag_pipeline", name)
        if os.path.exists(p):
            code[name] = stamp(p)
    head = subprocess.run(["git", "-C", TAXFOLD, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    status = subprocess.run(["git", "-C", TAXFOLD, "status", "--porcelain", "--", "mag_pipeline"],
                            capture_output=True, text=True).stdout.splitlines()
    with open(os.path.join(shadow, "clusters", "summary.json")) as fh:
        recorded = json.load(fh).get("code", {})
    out = {
        "sample": sample,
        "frozen": time.strftime("%Y-%m-%d %I:%M %p %Z"),
        "files": files,
        "taxfold_worktree": {"head": head, "status": [s for s in status if s.endswith(".py")], "code": code},
        "shadow_recorded_code": recorded,
    }
    dest = os.path.join(HERE, f"reference_{sample}.json")
    with open(dest + ".tmp", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
        fh.write("\n")
    os.replace(dest + ".tmp", dest)
    print(dest)


if __name__ == "__main__":
    main(*sys.argv[1:])
