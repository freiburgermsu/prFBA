#!/usr/bin/env python
"""Runs on FM (light): the panel rebuild with an edited template set, truth models first, then the arm models.
  python p10k_watch.py SET [mm]     SET is a set of p10k_templates.py; models go to data/panel10k_fix/models_split_tpl-SET
                                    mm: the arms of data/panel10k_mm (repaired genus and family masks, p10k_remask.sh);
                                    gtdb: those of data/panel10k_gtdb (GTDB names as well)
Each phase: FF (until 2026-12-26: TF), FM and poplar build one list, each in its own order (p10k_rebuild.host_order). Records from FF and poplar are
mirrored to FM and linked into the model folder unless FM already has a sound one; the list of finished units goes back to
every host, which skips them. A host that ends early is started again (at most 3 times). A phase is complete when every unit
has a sound record, or when all hosts have ended and the few units left (at most 10) all have an error record; they are listed. Between the phases the arm list is written from the string vote
(p10k_units_strings.py), which leaves out organisms without a usable truth model.
Poplar is a shared server: at most 160 running threads of ours there (thread_cap). STOP_split in data/panel10k_fix, on every host, pauses the run.
Log: data/panel10k_fix/watch_tpl-SET.log"""
import json
import os
import subprocess
import sys
import time

SET, SFX = sys.argv[1], ("_" + sys.argv[2] if len(sys.argv) > 2 else "")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = os.path.join(ROOT, "data", "panel10k_fix")
O = os.path.join(F, f"models_split_tpl-{SET}")
TG = "runs/gemflux_p10k/Documents/prFBA/gem_flux_validation"
HOSTS_LOCAL = os.path.join(ROOT, "hosts.local.json")       # not in the repository: {"poplar_root": ..., "poplar_python": ...}
_L = json.load(open(HOSTS_LOCAL)) if os.path.exists(HOSTS_LOCAL) else {}
PR, PRPY = _L.get("poplar_root", "/set/poplar_root"), _L.get("poplar_python", "/set/poplar_python")
REMOTE = {"FF": TG, "poplar": f"{PR}/Documents/prFBA/gem_flux_validation"}
MIR = {h: os.path.join(F, f"from_{h}_tpl-{SET}") for h in REMOTE}
HOSTS = ("FF", "FM", "poplar")
PY = os.path.expanduser("~/Documents/py_venv/bin/python")
UNIT = {"FF": f"gemflux-p10k-{SET}-ff", "FM": f"gemflux-p10k-{SET}-fm"}
ARMS, VOTES = f"units_strings_tpl-{SET}{SFX}.json", f"vote_strings{SFX}"


def log(*a):
    with open(os.path.join(F, f"watch_tpl-{SET}.log"), "a") as fh:
        print(time.strftime("%F %T %Z"), *a, file=fh)


def sh(cmd, timeout=1800):
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, stdin=subprocess.DEVNULL)
        return r.returncode, (r.stdout + r.stderr).strip()
    except subprocess.TimeoutExpired:
        return 124, "timeout"


def state(host):
    """'up', 'down', or None when the host gives no answer (never read as down)"""
    if host == "poplar":                # no systemd for users there: its launcher holds a lock while it runs
        s = sh(["ssh", "-o", "BatchMode=yes", "poplar", f"flock -n {PR}/run.lock true && echo down || echo up"], 60)[1]
        return s if s in ("up", "down") else None
    pre = ["ssh", "-o", "BatchMode=yes", "FF"] if host == "FF" else []
    s = sh(pre + ["systemctl", "--user", "is-active", UNIT[host]], 60)[1]
    return "up" if s in ("active", "activating") else "down" if s in ("inactive", "failed") else None


def start(host, phase, units):
    if host == "FF":
        return sh(["ssh", "-o", "BatchMode=yes", "FF", f"systemctl --user reset-failed {UNIT['FF']} 2>/dev/null; systemd-run --user --unit={UNIT['FF']} "
                   f"--nice=10 bash $HOME/{TG}/scripts/p10k_host.sh FF {phase} {SET} {units} 32 10"], 120)
    if host == "poplar":
        return sh(["ssh", "-o", "BatchMode=yes", "poplar", f"cd {PR}; P10K_ROOT={PR} P10K_PYTHON={PRPY} setsid nohup nice -n 19 bash {REMOTE['poplar']}/scripts/p10k_host.sh "
                   f"poplar {phase} {SET} {units} 155 400 > start.out 2>&1 < /dev/null & sleep 2; echo started"], 120)
    sh(["systemctl", "--user", "reset-failed", UNIT["FM"]])
    return sh(["systemd-run", "--user", f"--unit={UNIT['FM']}", "--nice=15", "bash", os.path.join(ROOT, "scripts", "p10k_host.sh"),
               "FM", phase, SET, units, "36", "30"], 120)


def record(folder, u, cache):
    """'ok' (with its saved model), 'error', or None; read again only when the file changed"""
    p = os.path.join(folder, f"{u}.json")
    try:
        m = os.stat(p).st_mtime_ns
        if cache.get(u, (0, 0))[0] != m:
            ok = json.load(open(p)).get("status") == "ok"
            if ok and not os.path.exists(p + ".gz"):
                return None
            cache[u] = (m, "ok" if ok else "error")
        return cache[u][1]
    except (OSError, ValueError):
        return None


def collect(units, here, there):
    rc = {h: sh(["rsync", "-a", "--exclude", "*.tmp", f"{h}:{REMOTE[h]}/data/panel10k_fix/{os.path.basename(O)}/", MIR[h] + "/"])[0] for h in REMOTE}
    st = {}
    for u in units:
        a = record(O, u, here)
        for h in REMOTE:
            if a == "ok":
                break
            b = record(MIR[h], u, there[h])
            if b == "ok" or (b == "error" and a is None):
                for e in ([".json.gz", ".json"] if b == "ok" else [".json"]):
                    tmp = os.path.join(O, f"{u}{e}.link")
                    if os.path.exists(tmp):
                        os.remove(tmp)
                    os.link(os.path.join(MIR[h], u + e), tmp)
                    os.replace(tmp, os.path.join(O, u + e))
                a = record(O, u, here)
        st[u] = a
    done = os.path.join(F, f"done_tpl-{SET}.txt")
    with open(done + ".tmp", "w") as fh:
        fh.write("\n".join(u for u in units if st[u] == "ok") + "\n")
    os.replace(done + ".tmp", done)
    for h in REMOTE:
        sh(["rsync", "-a", done, f"{h}:{REMOTE[h]}/data/panel10k_fix/"], 300)
    return rc, st


def phase(name, units_json):
    U = json.load(open(os.path.join(F, units_json)))
    units = [u for u, x in U.items() if bool(x["truth_of"]) == (name == "truth")]
    log(f"phase {name}: {len(units)} models, {units_json}")
    here, there, starts, last = {}, {h: {} for h in REMOTE}, dict.fromkeys(HOSTS, 0), None
    while True:
        rc, st = collect(units, here, there)
        s = {h: state(h) for h in HOSTS}
        n, now = sum(v == "ok" for v in st.values()), time.time()
        rate = (n - last[1]) / (now - last[0]) * 3600 if last else 0
        log(f"{name} {n} of {len(units)}; {s}; copy rc {rc}; {rate:.0f}/h"
            + (f", about {(len(units) - n) / rate:.0f} h left" if rate > 1 else ""))
        last = (now, n)
        left = [u for u in units if st[u] != "ok"]
        ended = set(s.values()) == {"down"} and not any(rc.values())
        if not left or (ended and min(starts.values()) >= 1 and len(left) <= 10 and all(st[u] == "error" for u in left)):
            sh(["ssh", "-o", "BatchMode=yes", "FF", f"systemctl --user stop {UNIT['FF']}"]), sh(["systemctl", "--user", "stop", UNIT["FM"]])
            log(f"DONE {name}: {n} sound; without a sound record: {left}")
            while state("poplar") == "up":      # it leaves by itself: every unit is on the finished list
                time.sleep(60)
            return
        if not os.path.exists(os.path.join(F, "STOP_split")):
            for h in HOSTS:
                if s[h] == "down" and starts[h] < 3 and not rc.get(h) and (h != "poplar" or os.path.exists(os.path.join(F, f"poplar_ok_tpl-{SET}"))):
                    starts[h] += 1
                    r = start(h, name, units_json)
                    log(f"started {h} (start {starts[h]}), rc {r[0]} {r[1][-160:]}")
            if ended and min(starts.values()) >= 3:
                log(f"STOP: all hosts ended three times with {len(left)} units left, e.g. {left[:5]}")
                raise SystemExit(1)
        time.sleep(600)


def main():
    for d in (O, *MIR.values()):
        os.makedirs(d, exist_ok=True)
    for h in REMOTE:
        r = sh(["ssh", "-o", "BatchMode=yes", h, f"mkdir -p {REMOTE[h]}/data/panel10k_fix/{os.path.basename(O)}"])
        assert r[0] == 0, r
    if not SFX:                         # another masking changes the arms only
        phase("truth", "units_rebuild.json")
    if not os.path.exists(os.path.join(F, ARMS)):
        env = dict(os.environ, PYTHONPATH=os.path.expanduser("~/Documents/ModelSEEDpy-p10kfix"), OMP_NUM_THREADS="1",
                   **({"P10K_OUT": os.path.join(ROOT, "data", "panel10k" + SFX)} if SFX else {}))
        r = subprocess.run([PY, "-W", "ignore", os.path.join(ROOT, "scripts", "p10k_units_strings.py"), os.path.join(F, VOTES), ARMS, O],
                           capture_output=True, text=True, env=env)
        log("arm list:", r.returncode, r.stdout.strip().replace("\n", " | ")[-900:], r.stderr[-400:])
        assert r.returncode == 0
    for h in REMOTE:
        r = sh(["rsync", "-a", os.path.join(ROOT, "scripts"), f"{h}:{REMOTE[h]}/"], 600)
        assert r[0] == 0, r
        r = sh(["rsync", "-a", os.path.join(F, VOTES), os.path.join(F, ARMS), f"{h}:{REMOTE[h]}/data/panel10k_fix/"], 3600)
        assert r[0] == 0, r
    phase("arms", ARMS)
    log("ALL DONE")


if __name__ == "__main__":
    main()
