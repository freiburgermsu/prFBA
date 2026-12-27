#!/usr/bin/env python
"""Panel-10k arms phase: FM helps TF finish its shards (PANEL10K_DESIGN.md, Compute).

TF builds shards 1/3 and 2/3 in ascending unit order (p10k_build.py sorts its todo list). This
helper builds the same units on FM from the other end (each shard's list reversed, the two shards
interleaved), with p10k_build.build_unit unchanged, so FM and TF meet in the middle. TF reproduces
FM's models bit-exactly (20/20 test units, 2026-12-20), so which host built a unit does not matter.

  build   (default) a pool of --workers; before building, a worker skips a unit that already has a
          record (TF records are synced here by 'watch') or that another helper process claimed
          (claims/<uid>, O_EXCL), and waits while MemAvailable < --mem-floor-gb (FM's 20 GB floor
          plus headroom; no cgroup cap, Andrew 2026-12-21). Several build processes can share the
          claims directory.
  watch   every --every s: rsync TF's record files (*.json, not the .json.gz models; the chain
          copies those at its end) into FM's models dir; when every unit of a TF shard has a
          record on FM, stop that shard's TF unit (its in-flight units are then duplicates), and
          when both are covered, stop the helper build units. The chain (chain_arms.sh) then
          sees TF's units inactive, copies TF's models over and scores; p10k_score.py stops if any
          unit still lacks a record.
  plan    print the counts only.
Run under the pins (PYTHONPATH=<ModelSEEDpy-c2e31a0>).
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p10k_build as B  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "data", "panel10k")
MODELS = os.path.join(OUT, "models")
CLAIMS = os.path.join(OUT, "assist_claims")
TFR = "tf_runs/gemflux_p10k/Documents/prFBA/gem_flux_validation/data/panel10k"
TF_SHARDS = (1, 2)
HELPER_UNITS = ("gemflux-p10k-assist-a", "gemflux-p10k-assist-b")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def shard_units(units):
    """Arms units of each TF shard, ascending (TF's order), as p10k_build.main selects them."""
    ok = B.scoreable_truths(units, MODELS)
    arms = [k for k, u in units.items() if not u["truth_of"] and any(g in ok for g, _a in u["cells"])]
    out = {s: [] for s in TF_SHARDS}
    for k in arms:
        s = int(hashlib.sha256(k.encode()).hexdigest(), 16) % 3
        if s in out:
            out[s].append(k)
    return {s: sorted(v) for s, v in out.items()}


def mem_available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    return 0.0


def assist_unit(job):
    uid, u, out, floor = job
    if B.done(out, uid) or os.path.exists(os.path.join(out, f"{uid}.json")):
        return uid, "skip_done", 0, ""
    try:
        os.close(os.open(os.path.join(CLAIMS, uid), os.O_CREAT | os.O_EXCL | os.O_WRONLY))
    except FileExistsError:
        return uid, "skip_claimed", 0, ""
    while mem_available_gb() < floor:
        time.sleep(30)
    if os.path.exists(os.path.join(out, f"{uid}.json")):   # arrived from TF while waiting
        return uid, "skip_done", 0, ""
    return B.build_unit((uid, u, out))


def build(args):
    B.G.check_pins()
    os.makedirs(CLAIMS, exist_ok=True)
    units = json.load(open(os.path.join(OUT, "units_vote.json")))
    sh = shard_units(units)
    rev = {s: [k for k in reversed(v) if not os.path.exists(os.path.join(MODELS, f"{k}.json"))]
           for s, v in sh.items()}
    todo = []
    for i in range(max(len(v) for v in rev.values())):
        for s in TF_SHARDS:
            if i < len(rev[s]):
                todo.append(rev[s][i])
    log(f"assist: {len(todo)} units without a record ({', '.join(f's{s} {len(rev[s])}' for s in TF_SHARDS)}), "
        f"{args.workers} workers, memory floor {args.mem_floor_gb} GB")
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    t0, k, nb, nerr, nskip = time.time(), 0, 0, 0, 0
    with ctx.Pool(args.workers, maxtasksperchild=args.maxtasks) as pool:
        for uid, st, tt, err in pool.imap(assist_unit, [(x, units[x], MODELS, args.mem_floor_gb) for x in todo]):
            k += 1
            if st.startswith("skip"):
                nskip += 1
            else:
                nb += 1
                nerr += st != "ok"
            if (nb and nb % 50 == 0 and not st.startswith("skip")) or (st not in ("ok",) and not st.startswith("skip")) \
                    or k == len(todo):
                el = time.time() - t0
                log(f"{k}/{len(todo)} built={nb} skipped={nskip} {uid} {st} {tt}s errors={nerr} "
                    f"rate={nb / max(el, 1) * 3600:.0f}/h", err[:200])


def tf(cmd):
    return subprocess.run(["ssh", "-o", "ConnectTimeout=20", "TF", cmd], capture_output=True, text=True,
                          timeout=600)


def watch(args):
    units = json.load(open(os.path.join(OUT, "units_vote.json")))
    sh = shard_units(units)
    stopped = set()
    while True:
        r = subprocess.run(["rsync", "-a", "--include=*.json", "--exclude=*", f"TF:{TFR}/models/", f"{MODELS}/"],
                           capture_output=True, text=True, timeout=1800)
        if r.returncode:
            log("rsync TF->FM records failed:", r.stderr.strip()[:300])
            time.sleep(args.every)
            continue
        msg = []
        for s in TF_SHARDS:
            miss = [k for k in sh[s] if not os.path.exists(os.path.join(MODELS, f"{k}.json"))]
            msg.append(f"s{s} missing {len(miss)}/{len(sh[s])}")
            if not miss and s not in stopped:
                st = tf(f"systemctl --user is-active gemflux-p10k-arms-s{s}").stdout.strip()
                if st in ("active", "activating"):
                    rr = tf(f"systemctl --user stop gemflux-p10k-arms-s{s}")
                    log(f"shard {s} covered on FM: stopped TF gemflux-p10k-arms-s{s} rc={rr.returncode}")
                else:
                    log(f"shard {s} covered on FM; TF unit already {st or 'unknown'}")
                stopped.add(s)
        log(", ".join(msg))
        if len(stopped) == len(TF_SHARDS):
            for u in HELPER_UNITS:
                subprocess.run(["systemctl", "--user", "stop", u], capture_output=True)
            log("both TF shards covered; helper units stopped; the chain takes over")
            return
        time.sleep(args.every)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", nargs="?", default="build", choices=("build", "watch", "plan"))
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--maxtasks", type=int, default=10)
    ap.add_argument("--mem-floor-gb", type=float, default=30.0)
    ap.add_argument("--every", type=int, default=180)
    a = ap.parse_args()
    if a.mode == "build":
        build(a)
    elif a.mode == "watch":
        watch(a)
    else:
        units = json.load(open(os.path.join(OUT, "units_vote.json")))
        sh = shard_units(units)
        for s, v in sh.items():
            have = sum(os.path.exists(os.path.join(MODELS, f"{k}.json")) for k in v)
            print(f"shard {s}: {len(v)} units, {have} with a record on FM")


if __name__ == "__main__":
    main()
