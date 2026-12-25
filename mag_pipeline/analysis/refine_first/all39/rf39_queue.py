#!/usr/bin/env python
"""Queue of the 29-sample run of arm F1. Starts one systemd --user unit per step (explab2-rf39-<S>-<step>, nice 10, MemoryMax) and exits when every
sample is finished or has failed.

usage: rf39_queue.py run            (as the unit explab2-rf39-queue: see rf39.sh)
       rf39_queue.py status         one line per sample, the running units, the estimate
       rf39_queue.py plan           the samples in order, without starting anything

Rules, all live in R/limits.json (defaults in rf39_lib.LIMITS):
  threads  the running units together use at most this many: copy 1, prep 2, a binner 4, scoring 8, the F1 stage 4 (two refinement runs of 2).
  memory   a unit starts only if every running unit could still grow to its MemoryMax and keep_free_gb would remain; heavy steps also pass rf39_lib.gate.
  disk     no new sample while less than disk_start_gb is free or this run holds more than disk_budget_gb; at most in_flight samples between prep and clean.
  poplar   the copies go first and do not count as samples in flight (about 0.5 GB each), so that the run soon no longer needs the connection.
  time     a unit may run for SPEC's hours, waiting for room included (a hung step must not hold its threads for ever).
Order: a sample's F1 stage first (max_rf at a time, max_rf_after_binning once no binning is left), then its scoring, then CONCOCT, MaxBin2, MetaBAT2, then new samples.
A step that fails twice is given up (the sample stays incomplete, the others go on). A unit that ends without having recorded a result (memory limit, time
limit, killed, or dead before it began) is recorded here as a failure with rc 137 (settle); one interrupted by `rf39.sh kill`, by a reboot or while no queue
was running does not count and is started again. Delete R/state/<S>.<step>.json to have a failed step tried again. R/STOP: nothing new starts, steps still waiting for room end, running binners and refinement runs finish, then the queue exits."""
import glob, os, shutil, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rf39_lib as L
from rf39_lib import M, OUT, R, done

UNIT = "explab2-rf39-"
SPEC = {"copy": (1, 2, 1), "prep": (2, 6, 2), "mb": (4, 6, 36), "mx": (4, 6, 36), "cc": (4, 6, 36), "sc": (8, 24, 36), "rf": (4, 40, 36)}          # threads, MemoryMax in GB, hours a unit may run
ROWS = {"prep": ("prep", "gate1"), "sc": ("scores",), "rf": ("self", "F1", "eval", "clean")}                              # STATUS.tsv rows of a step, where not its own name
MAX_TRIES = {"copy": 200}                                                                                                # attempts of any outcome (else 12); a copy without a connection comes back every 15 minutes
MIN = {"mb": .05, "mx": .115, "cc": .37, "sc": .155, "rf": .38}                                                          # rough minutes per Mb of assembly, for the estimate; replaced by the run's own as it goes


def sweep():
    """Temporary folders t/c<pid>, t/g<pid> of scoring runs that were killed."""
    for d in glob.glob(f"{L.BASE}/t/[cg][0-9]*"):
        if not os.path.exists(f"/proc/{os.path.basename(d)[1:]}"): shutil.rmtree(d, ignore_errors=True)


def units():
    """{(sample, step): anonymous memory in GB} of the running step units."""
    out = {}
    for l in subprocess.run(["systemctl", "--user", "list-units", UNIT + "*", "--state=active,activating,deactivating", "--plain", "--no-legend", "--no-pager"], capture_output=True, text=True, check=True).stdout.splitlines():      # an error ends the queue (restarted after a minute): an empty answer would read as "all ended"
        u = l.split()[0].removesuffix(".service"); s, _, st = u[len(UNIT):].rpartition("-")
        if st not in SPEC: continue
        g = subprocess.run(["systemctl", "--user", "show", u, "-p", "ControlGroup", "--value"], capture_output=True, text=True).stdout.strip()
        try: out[s, st] = next(int(x.split()[1]) for x in open(f"/sys/fs/cgroup{g}/memory.stat") if x.startswith("anon ")) / 2**30
        except (OSError, StopIteration): out[s, st] = 0.0
    return out


def failed(s, st):
    a = L.attempts(s, st); return sum(1 for x in a if x.get("rc") not in (None, 0, 75)) >= 2 or len(a) >= MAX_TRIES.get(st, 12)


def later(s, st):
    """A copy that found no connection is tried again after 15 minutes."""
    a = L.attempts(s, st); return bool(a) and a[-1].get("rc") == 75 and time.time() - a[-1]["t0"] < 900 and st == "copy"


def settle(gone, begun):
    """Units that were running at the last look and are gone: an attempt without a result was ended from outside. Record it as a failure."""
    for s, st in gone:
        a = L.attempts(s, st); fresh = a and a[-1]["t0"] >= begun.get((s, st), 0) - 5
        if fresh and "rc" in a[-1]: continue
        t0 = a[-1]["t0"] if fresh else begun.get((s, st), time.time()); note = f"unit ended without a result (memory limit, time limit or killed; journalctl --user -u {UNIT}{s}-{st})" if fresh else "unit ended before the step began; see its log"
        if not fresh: a.append(dict(start=time.strftime("%F %T %Z", time.localtime(t0)), t0=t0))
        a[-1].update(end=L.now(), wall_s=round(time.time() - t0), rc=137, note=note); L.save_attempts(s, st, a); L.say("FAILED", s, st, note); T = L.read_status()
        rows = [k for k in ROWS.get(st, (st,)) if T.get((s, k), ("",))[0] in ("running", "waiting for room")] or [ROWS.get(st, (st,))[0]]
        for k in rows: L.status(s, k, "failed", note)


def state(s):
    """'done', 'failed: <step>' or the steps that can run now."""
    if done(s, "rf"): return "done"
    n = [st for st in ("copy", "prep") if not done(s, st)][:1] or [b for b in ("cc", "mx", "mb") if not done(s, b)] or [k for k in ("sc", "rf") if not done(s, k)][:1]
    bad = [st for st in n if failed(s, st)]
    return "failed: " + ",".join(bad) if bad and len(bad) == len(n) else [st for st in n if st not in bad]


def used_gb(S):
    p = [q for q in [OUT] + [f"{M}/{s}" for s in S] if os.path.exists(q)]
    return int(subprocess.run(["du", "-scB1M", *p], capture_output=True, text=True).stdout.split("\n")[-2].split()[0]) / 1024 if p else 0.0


def start(s, st):
    t, g, h = SPEC[st]; u = f"{UNIT}{s}-{st}"
    c = ["systemd-run", "--user", "--collect", "--quiet", f"--unit={u}", f"--description=refine-first F1, 29 samples: {s} {st}", "-p", "Nice=10", "-p", f"MemoryMax={g}G", "-p", "MemorySwapMax=4G", "-p", f"RuntimeMaxSec={h}h", "-p", "LimitNOFILE=65536", "-p", "TimeoutStopSec=60", "--working-directory", R,
         "bash", "-c", f"exec {L.PY} -u {L.HERE}/rf39_step.py {s} {st} >> {R}/logs/{s}.{st}.log 2>&1"]
    rc = subprocess.call(c); L.say("start" if rc == 0 else f"START FAILED ({rc})", s, st, f"| {L.free_gb():.0f} GB RAM, {L.disk_free_gb():.0f} GB disk free")
    return rc == 0


def run():
    S = L.samples(); assert len(S) == 29; du, t_du, told, was, begun = 0.0, 0.0, None, set(), {}; os.makedirs(f"{R}/logs", exist_ok=True); L.say("queue started:", " ".join(S)); sweep()
    while True:
        l, on, stop = L.limits(), units(), os.path.exists(f"{R}/STOP")
        if not stop: settle(sorted(was - set(on)), begun)
        was, st = set(on), {s: state(s) for s in S}
        open_ = [s for s in S if st[s] != "done" and not str(st[s]).startswith("failed")]
        if not on and (stop or not open_): break
        if time.time() - t_du > 600: du, t_du = used_gb(S), time.time()
        free = l["threads"] - sum(SPEC[k][0] for _, k in on); caps = sum(SPEC[k][1] for _, k in on); room = L.free_gb() + sum(on.values()) - l["keep_free_gb"] - caps
        flight = [s for s in open_ if done(s, "prep") or (s, "prep") in on]
        binning = any(isinstance(st[s], list) and st[s][0] not in ("sc", "rf") for s in open_); rfs = sum(k == "rf" for _, k in on); cap_rf = l["max_rf"] if binning else l["max_rf_after_binning"]
        jobs = [(s, "copy") for s in open_ if "copy" in st[s]] + [(s, k) for k in ("rf", "sc") for s in open_ if st[s] == [k]] + [(s, k) for s in open_ for k in ("cc", "mx", "mb") if k in st[s]] + [(s, "prep") for s in open_ if "prep" in st[s]]; why = None
        for s, k in [] if stop else jobs:
            t, g, _ = SPEC[k]
            if (s, k) in on or later(s, k) or (k == "rf" and rfs >= cap_rf) or (k in ("copy", "prep") and any(z == k for _, z in on)): continue
            if k in ("copy", "prep") and s not in flight:
                if k == "prep" and len(flight) >= l["in_flight"]: continue
                if L.disk_free_gb() < l["disk_start_gb"] or du > l["disk_budget_gb"] - 15: why = f"no new sample: {L.disk_free_gb():.0f} GB free on disk, this run holds {du:.0f} GB"; continue
            if t > free:
                if k in ("rf", "sc"): break              # hold the free threads for it
                continue
            if g > room: why = f"{s} {k} waits: its {g} GB cap does not fit ({room:.0f} GB left beside the running units' caps)"; continue
            if L.done(s, k): continue
            begun[s, k] = time.time()
            if start(s, k): on[s, k] = 0.0; was.add((s, k)); free -= t; room -= g; rfs += k == "rf"; flight += [s] if k == "prep" and s not in flight else []
        if why and why.split(":")[0] != told: L.say(why); told = why.split(":")[0]
        time.sleep(20)
    d = [s for s in S if st[s] == "done"]; L.say("QUEUE", "STOPPED" if stop and open_ else "DONE", f"{len(d)} of {len(S)} samples finished;", "failed:", {s: v for s, v in st.items() if str(v).startswith("failed")} or "none", "; open:", " ".join(open_) or "none")


def estimate(S, on):
    """Hours left: the open work in thread-hours over the thread limit, not less than the F1 stages in max_rf lanes; minutes per Mb from finished steps."""
    l = L.limits(); mb = {s: L.asm(s) / 1e6 for s in S}; r = dict(MIN); n = {}
    for k in MIN:
        w = [(x["wall_s"] / 60, mb[s]) for s in S for x in L.attempts(s, k)[-1:] if x.get("rc") == 0 and len(L.attempts(s, k)) == 1]; n[k] = len(w)
        if len(w) >= 3: r[k] = sum(a for a, _ in w) / sum(b for _, b in w)
    left = {k: sum(r[k] * mb[s] for s in S if not done(s, k)) / 60 for k in MIN}
    for (s, k) in on:
        if k in left and L.attempts(s, k): left[k] = max(0, left[k] - min(r[k] * mb[s] / 60, (time.time() - L.attempts(s, k)[-1]["t0"]) / 3600))
    th = sum(left[k] * SPEC[k][0] for k in MIN) / l["threads"]; return max(th, left["rf"] / l["max_rf_after_binning"]) , r, n


def show():
    S, T, on = L.samples(), L.read_status(), units(); print(f"{L.now()} | {R}"); print(f"{'sample':20}{'MB':>5} " + " ".join(f"{k:>6}" for k in L.STEPS))
    c = {"done": "ok", "running": "RUN", "waiting for room": "wait", "failed": "FAIL"}
    for s in S:
        w = {k: T.get((s, k), ("", "", "")) for k in L.STEPS}
        if L.on_fm(s): w["copy"] = ("-", "", "")
        print(f"{s:20}{L.asm(s) / 1e6:5.0f} " + " ".join(f"{c.get(w[k][0], w[k][0])[:6]:>6}" for k in L.STEPS) + "  " + " | ".join(w[k][2] for k in ("self", "F1") if w[k][2] and w[k][0] == "done"))
    print("running units:", ", ".join(f"{s} {k} ({g:.0f} GB)" for (s, k), g in sorted(on.items())) or "none"); q = subprocess.run(["systemctl", "--user", "is-active", UNIT + "queue"], capture_output=True, text=True).stdout.strip()
    h, r, n = estimate(S, on); print(f"queue: {q}{' (STOP file present)' if os.path.exists(R + '/STOP') else ''} | finished {sum(done(s, 'rf') for s in S)} of {len(S)} | disk: {used_gb(S):.0f} GB used by this run, {L.disk_free_gb():.0f} GB free | {L.free_gb():.0f} GB RAM available, {L.busy():.0f} threads at nice <= 10")
    print(f"estimate: {h:.0f} h of work left if room is always there -> {time.strftime('%a %b %d %-I %p %Z', time.localtime(time.time() + 3600 * h))}; minutes per Mb {({k: round(v, 3) for k, v in r.items()})} from finished steps {n}")


if __name__ == "__main__":
    w = sys.argv[1:] or ["status"]
    if w[0] == "run": run()
    elif w[0] == "status": show()
    elif w[0] == "plan":
        for s in L.samples(): print(s, "FM" if L.on_fm(s) else "poplar", f"{L.asm(s) / 1e6:.0f} MB", state(s))
    else: sys.exit(__doc__)
