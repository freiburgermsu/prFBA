"""fmx.py: the added check of FMX.md. FF made 217 of the 283 rescored reports; this reruns each of them on FM with the
same frozen code, input folder and stamp (run_one.py), and compares FM's report and DIAMOND output with FF's, byte for
byte.

  fmx.py run [--slots N]   run the queue on FM (the 45 outputs with changed rows first), then exit when it is empty
  fmx.py judge             write fmx.json and print the verdict (PASS: every report byte-equal)

Work folder: W/fmx/<id>/ (W = the rescore's work folder); a job is done when done.json exists. STOP file in W/fmx: no
new job starts."""
import argparse
import csv
import glob
import json
import os
import subprocess
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
W = "/mnt/hot/magp_checkm2_rescore_2026-12-30"
X = os.path.join(W, "fmx")
CODE = os.path.abspath(os.path.join(HERE, "..", "..", "runs", "code_snapshots", "rescore_2026-12-30", "prFBA"))
PY = "/home/freiburger/Documents/py_venv/bin/python"
KEEP_FREE_GB, JOB_GB = 20, 16
LOCK = threading.Lock()


def log(msg):
    line = f"[fmx {time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {msg}"
    print(line, flush=True)
    with LOCK, open(os.path.join(X, "fmx.log"), "a") as fh:
        fh.write(line + "\n")


def ff_jobs():
    """The jobs FF ran, the ones with changed rows first, then the queue's own order (largest input first)."""
    jobs = list(csv.DictReader(open(os.path.join(HERE, "jobs.tsv")), delimiter="\t"))
    changed = set(json.load(open(os.path.join(HERE, "rescored.json")))["changes"]["per_output"])
    ff = [j for j in jobs if json.load(open(os.path.join(W, "jobs", j["id"], "done.json")))["host"].startswith("ff")]
    return sorted(ff, key=lambda j: j["id"] not in changed)


def avail_gb():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) / 1048576
    return 0


def claim(jobs, slot):
    with LOCK:
        if os.path.exists(os.path.join(X, "STOP")):
            return None
        for j in jobs:
            d = os.path.join(X, j["id"])
            os.makedirs(d, exist_ok=True)
            try:
                fd = os.open(os.path.join(d, "claim"), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
            except FileExistsError:
                continue
            with os.fdopen(fd, "w") as fh:
                fh.write(f"fm{slot} {time.strftime('%Y-%m-%d %H:%M:%S %Z')}\n")
            return j
    return None


def worker(jobs, slot):
    while True:
        j = claim(jobs, slot)
        if j is None:
            return
        d = os.path.join(X, j["id"])
        while avail_gb() < KEEP_FREE_GB + JOB_GB:
            time.sleep(30)
        log(f"fm{slot} start {j['id']} ({j['n_input']} inputs)")
        t0 = time.time()
        with open(os.path.join(d, "run.log"), "w") as lh:
            rc = subprocess.run(["nice", "-n", "10", PY, "-I", os.path.join(HERE, "run_one.py"), CODE, j["input"],
                                 os.path.join(d, "out"), j["stamp"]], stdout=lh, stderr=subprocess.STDOUT).returncode
        res = compare(j["id"])
        res.update(rc=rc, ended=time.strftime("%Y-%m-%d %H:%M:%S %Z"))
        json.dump(res, open(os.path.join(d, "done.json"), "w"), indent=1)
        # the protein files and DIAMOND output are judged through job.json's hashes; their bytes are not kept
        subprocess.run(["rm", "-rf", os.path.join(d, "out", "out", "protein_files"),
                        os.path.join(d, "out", "out", "diamond_output")])
        log(f"fm{slot} end {j['id']}: rc={rc} report_equal={res['report_equal']} diamond_equal={res['diamond_equal']} "
            f"proteins_equal={res['proteins_equal']} ({(time.time() - t0) / 60:.1f} min)")


def compare(jid):
    ff = json.load(open(os.path.join(W, "jobs", jid, "out", "job.json")))
    p = os.path.join(X, jid, "out", "job.json")
    fm = json.load(open(p)) if os.path.isfile(p) else {}
    return {"id": jid, "report_equal": fm.get("report_sha256") is not None and fm.get("report_sha256") == ff.get("report_sha256"),
            "diamond_equal": bool(fm.get("diamond_sha256")) and fm.get("diamond_sha256") == ff.get("diamond_sha256"),
            "proteins_equal": bool(fm.get("protein_sha256")) and fm.get("protein_sha256") == ff.get("protein_sha256"),
            "I1": (fm.get("I1") or {}).get("pass", "no stamp"),
            "ff_report_sha256": ff.get("report_sha256"), "fm_report_sha256": fm.get("report_sha256")}


def cmd_run(a):
    os.makedirs(X, exist_ok=True)
    jobs = ff_jobs()
    log(f"run: {len(jobs)} jobs, {a.slots} FM slots of 8 threads; code {CODE}")
    ts = [threading.Thread(target=worker, args=(jobs, i)) for i in range(a.slots)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    log(f"run end: {len(glob.glob(os.path.join(X, '*', 'done.json')))} of {len(jobs)} done")


def cmd_judge():
    jobs = ff_jobs()
    rows = [json.load(open(p)) for p in (os.path.join(X, j["id"], "done.json") for j in jobs) if os.path.isfile(p)]
    bad = [r["id"] for r in rows if not (r["rc"] == 0 and r["report_equal"] and r["proteins_equal"]
                                         and r["I1"] in (True, "no stamp"))]
    res = {"jobs": len(jobs), "done": len(rows), "report_equal": sum(r["report_equal"] for r in rows),
           "diamond_equal": sum(r["diamond_equal"] for r in rows), "proteins_equal": sum(r["proteins_equal"] for r in rows),
           "not_equal": bad, "verdict": "PASS" if len(rows) == len(jobs) and not bad else ("FAIL" if bad else "INCOMPLETE")}
    json.dump(res, open(os.path.join(HERE, "fmx.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--slots", type=int, default=6)
    sub.add_parser("judge")
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_judge()
