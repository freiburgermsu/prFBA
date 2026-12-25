"""Shared parts of the 29-sample run of arm F1 (refine first, then DAS Tool, today's kept MAGs frozen): paths, the sample list, live limits,
the room gate, the status table. The pilot's code (../pilot, ../scripts) is used unchanged; what differs is in rf39_stage.py's docstring.

Folders: R = ~/magp_refine_first/all39. R/code: frozen copy of this folder, pilot/ and scripts/ that the units run from. R/out/<S>: the pilot's
stage folder of a sample (RF_OUT). R/logs, R/state (attempts per step), R/STATUS.tsv, R/limits.json (live limits), R/STOP.
Prepared inputs and second-round bins go to ~/magp_refine_first/multi/<S>, as for the five fresh pilot samples."""
import fcntl, glob, json, os, time

HOME = os.path.expanduser("~")
BASE = f"{HOME}/magp_refine_first"
R, M, PILOT = f"{BASE}/all39", f"{BASE}/multi", f"{BASE}/pilot"
OUT = f"{R}/out"
RUNS = f"{HOME}/Documents/prFBA/mag_pipeline/runs/salterns_all"
ROLL = f"{HOME}/Documents/salterns_rollout_local/rollout"
PY = f"{HOME}/Documents/py_venv/bin/python"
HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS, PILOT_CODE = f"{HERE}/../scripts", f"{HERE}/../pilot"
TEN = {"R2_C_D2", "R2A_B_H2O", "R2_restored_H2O", "R1_A_D1", "SF2_A_H2O", "R1_C_H2O", "R2_B_D1", "R2A_A_D2", "R2_restored_C_black", "SF2_C_H2O"}
FIRST = "R2A_B_D1"                                     # small and on FM: shows early whether the chain works; then the largest first
BINNERS = {"mb": 1500, "mx": 1000, "cc": 1000}         # second round on pool Q, seed 1, 4 threads (as in the pilot)
STEPS = ["copy", "prep", "gate1", "mb", "mx", "cc", "scores", "self", "F1", "eval", "clean"]      # rows of STATUS.tsv
LIMITS = dict(threads=24, max_rf=3, max_rf_after_binning=4, in_flight=7, busy_max=40, nice_max=10, step_free_gb=60, keep_free_gb=20, disk_start_gb=120, disk_budget_gb=200)


def limits():
    try: return {**LIMITS, **json.load(open(f"{R}/limits.json"))}
    except (FileNotFoundError, ValueError): return dict(LIMITS)


def now():
    return time.strftime("%F %T %Z")


def say(*a):
    print(now(), *a, flush=True)


def asm(s):
    d = ROLL if on_fm(s) else ROLL + "_poplar"
    return os.path.getsize(f"{d}/{s}/asm/contigs.fa")


def on_fm(s):
    return os.path.isdir(f"{ROLL}/{s}/concoct")


def samples():
    """The samples with a production run and no pilot folder: FIRST, then by assembly size, largest first."""
    a = {os.path.basename(d)[:-len(".combined_031")] for d in glob.glob(f"{RUNS}/*.combined_031") if os.path.isdir(d)}
    assert TEN < a and len(a) == 39, sorted(a)
    return sorted(a - TEN, key=lambda s: (s != FIRST, -asm(s), s))


def guard(s):
    """Refuse to touch a pilot sample or an unknown one."""
    if s in TEN or s not in samples() or os.path.exists(f"{PILOT}/{s}"): raise SystemExit(f"{s} is not one of the 29 samples")


# ------------------------------------------------------------------------------------------------- room
def free_gb():
    return next(int(l.split()[1]) for l in open("/proc/meminfo") if l.startswith("MemAvailable")) / 2**20


def disk_free_gb(p=BASE):
    v = os.statvfs(p); return v.f_bavail * v.f_frsize / 2**30


def _cpu(nice_max):
    d = {}
    for p in os.listdir("/proc"):
        if p.isdigit():
            try: f = open(f"/proc/{p}/stat").read().rsplit(")", 1)[1].split()
            except OSError: continue
            if int(f[16]) <= nice_max: d[p, f[19]] = int(f[11]) + int(f[12])
    return d


def busy(nice_max=10, seconds=4):
    """Threads used by all processes at nice <= nice_max: their CPU time over the last `seconds` (ours, at nice 10, included)."""
    a, t = _cpu(nice_max), time.time(); time.sleep(seconds); b = _cpu(nice_max)
    return sum(v - a.get(k, 0) for k, v in b.items() if k in a or v < 100 * seconds * 64) / os.sysconf("SC_CLK_TCK") / (time.time() - t)


class Stopped(Exception):
    """R/STOP was written while a step waited for room."""


def gate():
    """Wait for room before a heavy step: fewer than busy_max threads used at nice <= nice_max and step_free_gb available. One step passes at a
    time and the next one measures 8 s later, when the first shows in the numbers. Raises Stopped when R/STOP is written meanwhile."""
    said = None; os.makedirs(R, exist_ok=True)
    while True:
        if os.path.exists(f"{R}/STOP"): raise Stopped
        with open(f"{R}/gate.lock", "w") as fh:
            fcntl.flock(fh, fcntl.LOCK_EX); l = limits(); b, m = busy(l["nice_max"]), free_gb()
            if b < l["busy_max"] and m >= l["step_free_gb"]:
                if said: say(f"room after {(time.time() - said) / 60:.0f} min: {b:.0f} threads at nice <= {l['nice_max']}, {m:.0f} GB available")
                time.sleep(8); return
        if not said: say(f"waiting for room: {b:.0f} threads at nice <= {l['nice_max']} (limit {l['busy_max']}), {m:.0f} GB available (needs {l['step_free_gb']})"); said = time.time()
        time.sleep(15)


# ------------------------------------------------------------------------------------------------- status
def status(s, step, state, detail=""):
    """Set one row of STATUS.tsv (sample, step, state, time, detail): the latest state of each step."""
    os.makedirs(f"{R}/state", exist_ok=True); f = f"{R}/STATUS.tsv"
    with open(f"{R}/state/status.lock", "w") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX); rows = read_status(); rows[s, step] = (state, now(), str(detail).replace("\t", " ").replace("\n", " "))
        with open(f + ".part", "w") as o:
            o.write("sample\tstep\tstate\ttime\tdetail\n"); o.writelines("\t".join((*k, *v)) + "\n" for k, v in rows.items())
        os.replace(f + ".part", f)


def read_status():
    f = f"{R}/STATUS.tsv"
    if not os.path.exists(f): return {}
    return {tuple(x[:2]): tuple((x + [""])[2:5]) for x in (l.rstrip("\n").split("\t") for l in open(f)) if x[0] != "sample"}


def attempts(s, step):
    try: return json.load(open(f"{R}/state/{s}.{step}.json"))
    except (FileNotFoundError, ValueError): return []


def save_attempts(s, step, a):
    f = f"{R}/state/{s}.{step}.json"; os.makedirs(f"{R}/state", exist_ok=True)
    with open(f + ".part", "w") as fh: json.dump(a, fh, indent=1)
    os.replace(f + ".part", f)


# ------------------------------------------------------------------------------------------------- finished work, read from the files themselves
def done(s, step):
    P = f"{M}/{s}"
    if step == "copy": return on_fm(s) or os.path.exists(f"{P}/poplar_copy/OK") or done(s, "prep")
    if step == "prep":
        try: return os.path.exists(f"{P}/prep_info.json") and json.load(open(f"{P}/eval/das_validation.json"))["identical"] is True
        except (FileNotFoundError, ValueError): return False
    if step in BINNERS: return os.path.exists(f"{P}/c2b/{step}{BINNERS[step]}_Q.tsv")
    if step == "sc": return os.path.exists(f"{OUT}/{s}/score/filled.json")
    if step == "rf": return os.path.exists(f"{OUT}/{s}/CLEANED") and os.path.exists(f"{OUT}/{s}/eval/summary.json")
    raise KeyError(step)
