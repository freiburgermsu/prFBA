"""run_one.py CODE INPUT OUT [STAMP]: one rescore job (PLAN.md) on the machine it runs on.
I1 (when STAMP is given): INPUT holds exactly the stamp's MAG files with the stamp's sha256 values, else exit 3 before
any run. Then qc.run_checkm2(INPUT, OUT, threads=8) from the frozen code CODE (its prFBA folder), and OUT/job.json with
the protein-file hashes (I2 is judged on FM against the stored run's), the DIAMOND output's sha256 and the times."""
import glob
import hashlib
import json
import os
import sys
import time

code, inp, out = sys.argv[1:4]
stamp = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] else None
sys.path.insert(0, code)
from mag_pipeline import qc as Q  # noqa: E402

assert Q.__file__.startswith(code), f"imported {Q.__file__}, not the copy under {code}"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


job = {"input": inp, "out": out, "started": time.strftime("%Y-%m-%d %H:%M:%S %Z")}
if stamp:
    st = json.load(open(stamp))
    have = {os.path.basename(f): sha(f) for f in glob.glob(os.path.join(inp, "*.fa"))}
    want = st.get("files") or {}
    job["I1"] = {"pass": have == want and sorted(m + ".fa" for m in st.get("mags") or []) == sorted(have),
                 "n_files": len(have), "n_stamp": len(want),
                 "differing": sorted(f for f in set(have) | set(want) if have.get(f) != want.get(f))[:20]}
    if not job["I1"]["pass"]:
        os.makedirs(out, exist_ok=True)
        json.dump(job, open(os.path.join(out, "job.json"), "w"), indent=1)
        sys.exit(3)
rep = Q.run_checkm2(inp, out, threads=8)
pf = os.path.join(out, "out", "protein_files")
job["protein_sha256"] = {os.path.basename(f): sha(f) for f in sorted(glob.glob(os.path.join(pf, "*")))}
dia = glob.glob(os.path.join(out, "out", "diamond_output", "*"))
job["diamond_sha256"] = {os.path.basename(f): sha(f) for f in sorted(dia)}
job["report_sha256"] = sha(rep)
job["ended"] = time.strftime("%Y-%m-%d %H:%M:%S %Z")
json.dump(job, open(os.path.join(out, "job.json"), "w"), indent=1)
print(rep)
