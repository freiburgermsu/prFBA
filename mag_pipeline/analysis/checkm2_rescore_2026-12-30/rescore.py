"""rescore.py: the FM-side dispatcher of PLAN.md. All claims and results stay on FM.

  rescore.py jobs                  write jobs.tsv from inventory.json (one job per stored output, largest input first)
  rescore.py run [--fm N] [--ff N] run the queue: N FM slots and N FF slots (FF slots only once ffp/PASS exists),
                                   then exit when no job is left. A job is done when W/jobs/<id>/done.json exists.

FM jobs run run_one.py from the frozen snapshot on the stored input folder. FF jobs copy the input (and stamp) to
FF's mirror, run run_one.py inside ~/fm_mirror/ff_bwrap.sh, and pull back the report, recipe record, job.json and log.
I2 (protein files byte-equal to the stored run's) is judged here. STOP file in W: no new job starts."""
import argparse
import csv
import glob
import hashlib
import json
import os
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
W = "/mnt/hot/magp_checkm2_rescore_2026-12-30"
WFF = "magp_checkm2_rescore_2026-12-30"            # FF: ~/fm_mirror/home/<WFF> = /home/freiburger/<WFF> in ff_bwrap.sh
CODE = os.path.abspath(os.path.join(HERE, "..", "..", "runs", "code_snapshots", "rescore_2026-12-30", "prFBA"))
PY = "/home/freiburger/Documents/py_venv/bin/python"
KEEP_FREE_GB, JOB_GB = 20, 16
LOCK = threading.Lock()
REVERSE = False


def log(msg):
    line = f"[rescore {time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {msg}"
    print(line, flush=True)
    with LOCK, open(os.path.join(W, "rescore.log"), "a") as fh:
        fh.write(line + "\n")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def cmd_jobs():
    inv = json.load(open(os.path.join(HERE, "inventory.json")))["rows"]
    rows = []
    for r in inv:
        jid = f"{r['sample']}__{r['stage']}"
        stamp = os.path.join(r["dir"], "qc_input_stamp.json")
        rows.append({"id": jid, "sample": r["sample"], "stage": r["stage"], "source": r["source"],
                     "stored": r["dir"], "input": r["input_dir"], "n_input": r["input_fastas"],
                     "stamp": stamp if os.path.isfile(stamp) else ""})
    rows.sort(key=lambda x: (-int(x["n_input"]), x["id"]))
    os.makedirs(W, exist_ok=True)
    with open(os.path.join(HERE, "jobs.tsv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} jobs -> jobs.tsv")


def avail_gb():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) / 1048576
    return 0


def claim(jobs, host):
    """The next unclaimed job, claimed by creating W/jobs/<id>/claim with O_EXCL (atomic across dispatcher processes).
    With REVERSE set (a second dispatcher for FF's slots) the queue is taken from its end, smallest jobs first."""
    with LOCK:
        if os.path.exists(os.path.join(W, "STOP")):
            return None
        for j in (reversed(jobs) if REVERSE else jobs):
            d = os.path.join(W, "jobs", j["id"])
            if os.path.exists(os.path.join(d, "claim")):
                continue
            os.makedirs(d, exist_ok=True)
            try:
                fd = os.open(os.path.join(d, "claim"), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
            except FileExistsError:
                continue
            with os.fdopen(fd, "w") as fh:
                fh.write(f"{host} {time.strftime('%Y-%m-%d %H:%M:%S %Z')}\n")
            return j
    return None


def judge(j, d, rc):
    """done.json: rc, I1 (from job.json), I2 (protein files equal to the stored run's)."""
    jp = os.path.join(d, "out", "job.json")
    job = json.load(open(jp)) if os.path.isfile(jp) else {}
    stored_pf = os.path.join(j["stored"], "out", "protein_files")
    stored = {os.path.basename(f): sha(f) for f in sorted(glob.glob(os.path.join(stored_pf, "*")))}
    got = job.get("protein_sha256")
    i2 = None if got is None else (got == stored)
    res = {"id": j["id"], "rc": rc, "I1": job.get("I1", {}).get("pass") if j["stamp"] else "no stamp",
           "I2": i2, "n_protein_files": len(stored),
           "I2_differing": None if got is None else sorted(f for f in set(got) | set(stored)
                                                            if got.get(f) != stored.get(f))[:20],
           "host": open(os.path.join(d, "claim")).read().split()[0], "ended": time.strftime("%Y-%m-%d %H:%M:%S %Z")}
    json.dump(res, open(os.path.join(d, "done.json"), "w"), indent=1)
    return res


def run_fm(j):
    d = os.path.join(W, "jobs", j["id"])
    while avail_gb() < KEEP_FREE_GB + JOB_GB:
        time.sleep(30)
    with open(os.path.join(d, "run.log"), "w") as lh:
        rc = subprocess.run(["nice", "-n", "10", PY, "-I", os.path.join(HERE, "run_one.py"), CODE, j["input"],
                             os.path.join(d, "out"), j["stamp"]], stdout=lh, stderr=subprocess.STDOUT).returncode
    return rc


def ssh(cmd, **kw):
    return subprocess.run(["ssh", "FF", cmd], **kw)


def run_ff(j):
    d = os.path.join(W, "jobs", j["id"])
    rd = f"/home/freiburger/{WFF}/jobs/{j['id']}"                      # inside ff_bwrap.sh
    hd = f"fm_mirror/home/{WFF}/jobs/{j['id']}"                         # on FF, relative to ~
    ssh(f"rm -rf ~/{hd} && mkdir -p ~/{hd}/input", check=True)
    subprocess.run(["rsync", "-a", j["input"] + "/", f"FF:{hd}/input/"], check=True)
    st = ""
    if j["stamp"]:
        subprocess.run(["rsync", "-a", j["stamp"], f"FF:{hd}/qc_input_stamp.json"], check=True)
        st = f"{rd}/qc_input_stamp.json"
    with open(os.path.join(d, "run.log"), "w") as lh:
        rc = ssh(f"nice -n 10 ~/fm_mirror/ff_bwrap.sh {PY} -I /home/freiburger/{WFF}/code_run_one.py "
                 f"/home/freiburger/{WFF}/code/prFBA {rd}/input {rd}/out {st}",
                 stdout=lh, stderr=subprocess.STDOUT).returncode
    os.makedirs(os.path.join(d, "out", "out"), exist_ok=True)
    for f in ("job.json", "checkm2_recipe.json", "checkm2.log", "out/quality_report.tsv"):
        subprocess.run(["rsync", "-a", f"FF:{hd}/out/{f}", os.path.join(d, "out", f)],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    ssh(f"rm -rf ~/{hd}/input ~/{hd}/out/out/protein_files ~/{hd}/out/out/diamond_output")
    return rc


def worker(jobs, host, n):
    while True:
        if host == "ff" and not os.path.exists(os.path.join(W, "ffp", "PASS")):
            return
        j = claim(jobs, f"{host}{n}")
        if j is None:
            return
        log(f"{host}{n} start {j['id']} ({j['n_input']} inputs)")
        t0 = time.time()
        try:
            rc = run_fm(j) if host == "fm" else run_ff(j)
        except Exception as exc:                       # noqa: BLE001 - recorded, the queue goes on
            rc = f"error: {exc!r}"
        res = judge(j, os.path.join(W, "jobs", j["id"]), rc)
        log(f"{host}{n} end {j['id']}: rc={rc} I1={res['I1']} I2={res['I2']} ({(time.time() - t0) / 60:.1f} min)")


def cmd_run(a):
    jobs = list(csv.DictReader(open(os.path.join(HERE, "jobs.tsv")), delimiter="\t"))
    if a.ff:
        ssh(f"mkdir -p ~/fm_mirror/home/{WFF}/code/prFBA/mag_pipeline", check=True)   # rsync makes only the last folder
        subprocess.run(["rsync", "-a", "--delete", "--include=/*.py", "--include=/tools/", "--include=/tools/***",
                        "--exclude=*", CODE + "/mag_pipeline/", f"FF:fm_mirror/home/{WFF}/code/prFBA/mag_pipeline/"],
                       check=True)
        subprocess.run(["rsync", "-a", os.path.join(HERE, "run_one.py"), f"FF:fm_mirror/home/{WFF}/code_run_one.py"], check=True)
    log(f"run: {len(jobs)} jobs, FM slots {a.fm}, FF slots {a.ff}; code {CODE}")
    ts = [threading.Thread(target=worker, args=(jobs, "fm", i)) for i in range(a.fm)]
    ts += [threading.Thread(target=worker, args=(jobs, "ff", i)) for i in range(a.ff)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    done = len(glob.glob(os.path.join(W, "jobs", "*", "done.json")))
    log(f"run end: {done} of {len(jobs)} jobs done")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("jobs")
    r = sub.add_parser("run")
    r.add_argument("--fm", type=int, default=5)
    r.add_argument("--ff", type=int, default=0)
    r.add_argument("--reverse", action="store_true", help="take the queue from its end (a second dispatcher)")
    a = ap.parse_args()
    REVERSE = getattr(a, "reverse", False)
    cmd_jobs() if a.cmd == "jobs" else cmd_run(a)
