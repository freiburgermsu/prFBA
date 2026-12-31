"""run_arm.py ARM OUT_ROOT [INPUT]: one arm of PLAN.md. Checks the input hash (daf2c650e7601cc7, as on 12-30), runs the
pipeline's own qc.run_gunc (8 threads) into OUT_ROOT/ARM, then writes OUT_ROOT/ARM.json with hashes.py's fields and the
recipe record. Run from the prFBA repo root (FM) or the mirrored one (FF, inside ff_bwrap.sh), with the py_venv."""
import glob
import hashlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..", "..")))
from mag_pipeline import common as C, qc as Q  # noqa: E402

INPUT = "/mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/cluster_bins"
WANT = "daf2c650e7601cc7"


def main():
    arm, root = sys.argv[1:3]
    inp = sys.argv[3] if len(sys.argv) > 3 else INPUT
    files = sorted(f for f in os.listdir(inp) if f.endswith(".fa"))
    h = hashlib.sha256()
    for f in files:
        with open(os.path.join(inp, f), "rb") as fh:
            h.update(fh.read())
    got = h.hexdigest()[:16]
    if got != WANT or len(files) != 594:
        sys.exit(f"input is {len(files)} files {got}, want 594 {WANT}: not run")
    out = os.path.join(root, arm)
    if os.path.exists(out):
        sys.exit(f"{out} exists")
    t0 = C.now_ct()
    os.nice(10)
    Q.run_gunc(inp, out, threads=8)
    res = {"arm": arm, "input": inp, "input_hash": got, "start": t0, "end": C.now_ct(),
           "recipe": json.load(open(os.path.join(out, Q.GUNC_RECIPE_FILE))),
           "gene_counts": json.load(open(os.path.join(out, "gene_calls", "gene_counts.json"))), "files": {}}
    for pat in ("gene_calls/*.faa", "diamond_output/*", "gunc_output/*", "GUNC.progenomes_2.1.maxCSS_level.tsv"):
        for p in sorted(glob.glob(os.path.join(out, pat))):
            res["files"][os.path.relpath(p, out)] = hashlib.sha256(open(p, "rb").read()).hexdigest()
    res["maxcss"] = open(os.path.join(out, "GUNC.progenomes_2.1.maxCSS_level.tsv")).read().splitlines()
    json.dump(res, open(os.path.join(root, f"{arm}.json"), "w"))
    print(f"{arm}: {len(res['files'])} files, recipe {res['recipe']['recipe']}")


if __name__ == "__main__":
    main()
