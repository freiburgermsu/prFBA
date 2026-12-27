#!/usr/bin/env python
"""Runs on FM (light). Collects the arm models that TF builds from the start of units_strings.json's list into FM's
models_split, where FM builds the same list from its end, and stops both once every unit has a sound record.
Restarts a host's unit if it ended with work left (at most 3 times each, except when STOP_split is present).
Never uses poplar (Andrew, 2026-12-22). Log: data/panel10k_fix/arms_watch.log"""
import json
import os
import subprocess
import time

F = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "panel10k_fix")
O = os.path.join(F, "models_split")
TG = "tf_runs/gemflux_p10k/Documents/prFBA/gem_flux_validation"
TU, FU = "gemflux-p10karms-tf", "gemflux-p10karms-fm"
TF_START = (f"systemctl --user reset-failed {TU} 2>/dev/null; systemd-run --user --unit={TU} --nice=10 -E UNITS=units_strings.json "
            "-E WORKERS=$([ $(date +%s) -lt $(date -d '2026-12-29 17:45' +%s) ] && nproc --all || echo $(( $(nproc --all) * 9 / 10 ))) "
            f"bash $HOME/{TG}/scripts/p10k_tf_rebuild.sh arms 0-9/10")
FM_START = ["bash", os.path.join(os.path.dirname(F), "..", "scripts", "p10k_fm_arms.sh")]
seen, starts, t0 = {}, {"TF": 0, "FM": 0}, None


def log(*a):
    with open(os.path.join(F, "arms_watch.log"), "a") as fh:
        print(time.strftime("%F %T %Z"), *a, file=fh)


def sh(cmd, timeout=1800):
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        return r.returncode, r.stdout.strip()
    except subprocess.TimeoutExpired:
        return 124, ""


def state(host, unit):
    """'up', 'down', or None when the host gives no answer (never read as down)"""
    s = sh((["ssh", "-o", "BatchMode=yes", "TF"] if host == "TF" else []) + ["systemctl", "--user", "is-active", unit], 60)[1]
    return "up" if s in ("active", "activating") else "down" if s in ("inactive", "failed") else None


def sound(u):
    p = os.path.join(O, f"{u}.json")
    try:
        m = os.stat(p).st_mtime
        if seen.get(u, (0, 0))[0] != m:
            seen[u] = (m, json.load(open(p)).get("status") == "ok" and os.path.exists(p + ".gz"))
        return seen[u][1]
    except (OSError, ValueError):
        return False


units = [u for u, x in json.load(open(os.path.join(F, "units_strings.json"))).items() if not x["truth_of"]]
log("start:", len(units), "arm models")
last = None
while True:
    rc = sh(["rsync", "-a", "--exclude", "*.tmp", f"TF:{TG}/data/panel10k_fix/models_split/", O + "/"])[0]
    n, s = sum(map(sound, units)), {"TF": state("TF", TU), "FM": state("FM", FU)}
    now = time.time()
    rate = (n - last[1]) / (now - last[0]) * 3600 if last else 0
    log(f"{n} of {len(units)}; TF {s['TF']}, FM {s['FM']}; copy rc {rc}; {rate:.0f}/h"
        + (f", about {(len(units) - n) / rate:.0f} h left" if rate > 1 else ""))
    last = (now, n)
    if n == len(units):
        sh(["ssh", "TF", f"systemctl --user stop {TU}"]), sh(["systemctl", "--user", "stop", FU])
        log("DONE: every arm model has a sound record; both units stopped")
        break
    if not os.path.exists(os.path.join(F, "STOP_split")) and rc == 0:
        for h in ("TF", "FM"):
            if s[h] == "down" and starts[h] < 3:
                starts[h] += 1
                if h == "TF":            # so that TF skips what FM has built
                    sh(["rsync", "-a", "--include=*.json", "--exclude=*", O + "/", f"TF:{TG}/data/panel10k_fix/models_split/"])
                r = sh(["ssh", "TF", TF_START], 120) if h == "TF" else sh(FM_START, 120)
                log(f"started {h} (start {starts[h]}), rc {r[0]}")
        if s == {"TF": "down", "FM": "down"} and min(starts.values()) >= 3:
            log("STOP: both hosts ended three times with", len(units) - n, "units left")
            raise SystemExit(1)
    time.sleep(900)
