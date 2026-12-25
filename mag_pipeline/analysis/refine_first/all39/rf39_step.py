#!/usr/bin/env python
"""One step of one sample, run by rf39_queue.py as the unit explab2-rf39-<S>-<step>.  usage: rf39_step.py S copy|prep|mb|mx|cc|sc|rf

  copy  scripts/poplar_copy.sh: the binner tables and DAS Tool files of a sample binned on poplar, read-only over the existing ControlMaster
        (md5 at both ends); one sample at a time. Exit 75 (try later) when there is no ControlMaster; shim/ssh refuses any other way to connect.
  prep  scripts/prep_fresh.py, then gate 1: DAS Tool on production's three sets must give production's contig2bin; the pools A and N, which no
        binner here uses, are dropped afterwards (sets/A.fa stays).
  mb mx cc  scripts/run_binner_fresh.sh: MetaBAT2 1.5 kb, MaxBin2 1 kb, CONCOCT 1 kb on pool Q, 4 threads, seed 1; waits for room first. No bin at all is
        a failure (the script does not see a failed conversion of the binner's table).
  sc    rf39_stage.py --only-scores: CheckM2 on all candidate bins, GUNC's hit cache; 8 threads, which it uses.
  rf    rf39_stage.py: self check, F1_das, evaluation, cleaning; two refinement runs of 2 threads (a run uses 1 to 2 threads most of the time).
After an sc or rf that did not end well the DIAMOND hit caches lose their last sequence, whose rows may have been cut off (mend).
R/state/<S>.<step>.json records every attempt (start, end, rc)."""
import fcntl, os, re, shutil, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rf39_lib as L
from rf39_lib import M, R, SCRIPTS, status

S, STEP = sys.argv[1:]; L.guard(S); P = f"{M}/{S}"; LATER = 75


def sh(*c, **k):
    return subprocess.call(list(c), stdin=subprocess.DEVNULL, **k)


def copy():
    d = dict(l.split() for l in open(f"{M}/poplar_ok.txt") if l.strip())[S]
    env = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "WAYLAND_DISPLAY", "SSH_ASKPASS")}; env.update(SSH_ASKPASS_REQUIRE="never", PATH=f"{L.HERE}/shim:{env['PATH']}")
    with open(f"{R}/poplar.lock", "w") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        if sh("ssh", "-O", "check", "poplar", env=env, stderr=subprocess.DEVNULL): return LATER, "no ControlMaster for poplar"
        rc = sh("bash", f"{SCRIPTS}/poplar_copy.sh", S, d, env=env)
    if rc: return rc, "copy failed"
    open(f"{P}/poplar_copy/OK", "w").write(L.now() + "\n"); return 0, d


def prep():
    for x in ("sets", "mb", "mx", "cc", "c2b", "das", "frozen", "logs", "eval", "bins", "checkm2", "gunc"): shutil.rmtree(f"{P}/{x}", ignore_errors=True)
    t = time.time(); os.makedirs(P, exist_ok=True); rc = sh("/usr/bin/time", "-f", "prep maxrss_kb=%M wall_s=%e", L.PY, "-I", f"{SCRIPTS}/prep_fresh.py", S, env=dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2"))
    if rc: return rc, "preparation failed"
    status(S, "gate1", "running")
    if sh("bash", f"{SCRIPTS}/das_fresh.sh", S, "B_D5", "mb2500_prod,mx1000_prod,cc2500_prod", "0.5") or sh(L.PY, "-I", f"{SCRIPTS}/das_validate_fresh.py", S):
        status(S, "gate1", "failed", "DAS Tool on production's sets differs from production's contig2bin"); return 4, "gate 1 failed"
    status(S, "gate1", "done", "production's contig2bin reproduced")
    for x in ("mb/A.depth.txt", "mb/N.depth.txt", "cc/A.split.fa", "cc/A.cov.tsv", "cc/N.split.fa", "cc/N.cov.tsv", "sets/N.fa"): os.remove(f"{P}/{x}")
    for x in ("mx/A", "mx/N"): shutil.rmtree(f"{P}/{x}")
    return 0, f"{(time.time() - t) / 60:.1f} min"


def binner():
    L.gate(); m = L.BINNERS[STEP]; f = f"{P}/logs/{STEP}_Q.time"; status(S, STEP, "running")
    rc = sh("/usr/bin/time", "-o", f, "-f", "maxrss_kb=%M wall_s=%e user_s=%U sys_s=%S", "bash", f"{SCRIPTS}/run_binner_fresh.sh", S, STEP, "Q", str(m), "4", "1")
    t = dict(re.findall(r"(\w+)=([\d.]+)", open(f).read())); c = f"{P}/c2b/{STEP}{m}_Q.tsv"; n = len({l.split()[1] for l in open(c)}) if os.path.exists(c) else 0
    if rc == 0 and not n: rc = 6; os.path.exists(c) and os.remove(c)
    return rc, f"{float(t.get('wall_s', 0)) / 60:.1f} min, {n} bins"


def mend():
    """Drop the last sequence of each hit cache: an interrupted append can end in half a line or in half of a sequence's hits. It is searched again when needed."""
    for t in ("checkm2", "gunc"):
        f = f"{L.OUT}/{S}/score/{t}/dmnd_cache.tsv"
        if not os.path.exists(f) or not os.path.getsize(f): continue
        with open(f, "rb") as fh:
            fh.seek(max(0, os.path.getsize(f) - (1 << 20))); b = fh.read(); i = len(b); k = b.rstrip(b"\n").rsplit(b"\n", 1)[-1].split(b"\t")[0]; w = 0
        for l in reversed(b.splitlines(True)):                       # whole trailing lines of the same sequence, and a cut-off last line with the line before it
            if l.split(b"\t")[0] != k and not (w == 1 and not b.endswith(b"\n")): break
            k = l.split(b"\t")[0]; i -= len(l); w += 1
        os.truncate(f, os.path.getsize(f) - (len(b) - i)); L.say(f"{t} hit cache: last {w} lines dropped after an interrupted run")


def sc():
    return sh(L.PY, "-u", f"{L.HERE}/rf39_stage.py", S, "--only-scores"), ""      # writes the status of its stages itself


def rf():
    return sh(L.PY, "-u", f"{L.HERE}/rf39_stage.py", S, "--threads", "2"), ""


a = L.attempts(S, STEP)
if STEP in ("sc", "rf") and any(x.get("rc") != 0 for k in ("sc", "rf") for x in L.attempts(S, k)[-1:]): mend()
a.append(dict(start=L.now(), t0=time.time(), invocation=os.environ.get("INVOCATION_ID"))); L.save_attempts(S, STEP, a); L.say(S, STEP, "start")
if STEP not in ("sc", "rf"): status(S, STEP, "waiting for room" if STEP in L.BINNERS else "running")
try: rc, note = {"copy": copy, "prep": prep, "sc": sc, "rf": rf}.get(STEP, binner)()
except L.Stopped: rc, note = LATER, "stopped before it started"
except Exception as e: rc, note = 1, f"{type(e).__name__}: {e}"
if rc == 0 and not L.done(S, STEP): rc, note = 5, "finished without its output"
a[-1].update(end=L.now(), wall_s=round(time.time() - a[-1]["t0"]), rc=rc, note=note); L.save_attempts(S, STEP, a); L.say(S, STEP, f"end rc={rc}", note)
if STEP not in ("sc", "rf"): status(S, STEP, "done" if rc == 0 else "later" if rc == LATER else "failed", note)
sys.exit(rc)
