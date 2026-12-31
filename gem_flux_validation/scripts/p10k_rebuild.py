#!/usr/bin/env python
"""Panel-10k rebuild with the repaired gapfiller (PANEL10K_DESIGN.md, "Rebuild").

Every unit of data/panel10k/units_vote.json (53,237: truth models and arm models, the arms of
formerly gated organisms included) is built again by p10k_build.build_unit, unchanged, under
ModelSEEDpy ~/Documents/ModelSEEDpy-p10kfix = the panel's pin c2e31a0 plus
  1  the expansion test is never offered the test objective, biomass or a drain (= fork 311f720)
  2  run_test_conditions checks the solve after blocking a direction
  3  a 1e-6 tolerance on maximum-threshold tests
The ModelSEED database is the panel's, and so are the templates (21a8084) unless P10K_TEMPLATES names a set of
p10k_templates.py (Andrew, 2026-12-23: use the edited templates); --out must then end in that name.
Output: data/panel10k_fix/models; the first run in data/panel10k/models is not touched.

Order: organisms in a seeded random order, each with its truth model first, so what is finished at
any moment is a random sample of the panel and can be scored.
Live controls in data/panel10k_fix/: `workers_max` (read every few seconds), `STOP` (finish the
running chunks and exit), `thread_cap` (optional: a new child starts only while all running threads
of this user, any job, stay under it; poplar's shared allowance). A new child also needs
MemAvailable above --mem-floor GB.
`done_tpl-<set>.txt` (written by p10k_watch.py): units that any host has finished; they are skipped.
units_rebuild.json (mode `units`) is units_vote.json with each truth genome's function set written
to a file, in the order the genome gives it, so a host without the genome cache can build it.
  units     write units_rebuild.json and truth_sets/ (FM, needs the genome cache)
  run       build everything that has no ok record
  validate  build --units (ids, one per line) into --out and compare with --ref
Resumable. Run with PYTHONPATH=~/Documents/ModelSEEDpy-p10kfix."""
import argparse
import hashlib
import json
import multiprocessing as mp
import os
import random
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gf_core as G  # noqa: E402

G.PINS["modelseedpy"] = os.path.join(G.DOCS, "ModelSEEDpy-p10kfix")
G.ATP_MEDIAS = os.path.join(G.PINS["modelseedpy"], "modelseedpy", "data", "atp_medias.tsv")     # the same file in both pins
TSET = os.environ.get("P10K_TEMPLATES")
if TSET:
    G.PINS["templates"] = os.path.join(G.DOCS, f"ModelSEEDTemplates-panel-{TSET}", "templates", "v7.0") + "/"
    G.PINS["templates_commit"] = f"panel-{TSET}"
import p10k_build as B  # noqa: E402

RUN = os.path.join(os.path.dirname(HERE), "data", "panel10k_fix")
CHUNK, SEED = 6, 20261222
_gapfill = G.gapfill


def gapfill_logged(base, tmpl_key, tests, gf_ms):
    """G.gapfill, plus what the screen blocked and what run_test_conditions did."""
    from modelseedpy import MSGapfill
    from modelseedpy.core.msmodelutl import MSModelUtil
    screens, held = [], {}
    orig, oinit = MSModelUtil.reaction_expansion_test, MSGapfill.__init__

    def expansion(self, rl, cl, *a, **k):
        res = orig(self, rl, cl, *a, **k)
        screens.append({"offered": len(rl), "after_solution": any(c.get("change") for c in cl),
                        "blocked": None if res is None else len(res),
                        "atpm_blocked": any(x[0].id.startswith("ATPM") for x in res or [])})
        return res

    def init(self, *a, **k):
        oinit(self, *a, **k)
        held["gf"] = self
    MSModelUtil.reaction_expansion_test, MSGapfill.__init__ = expansion, init
    try:
        mdl, gfb = _gapfill(base, tmpl_key, tests, gf_ms)
    finally:
        MSModelUtil.reaction_expansion_test, MSGapfill.__init__ = orig, oinit
    gfb["screens"] = screens
    gfb["resolve_log"] = getattr(held["gf"].gfpkgmgr.getpkg("GapfillingPkg"), "resolve_log", None)
    return mdl, gfb


G.gapfill = gapfill_logged

# P10K_SPLIT=1: a RAST string that names several functions of one protein ("A / B", "A @ B", "A; B") is kept
# whole and each of its parts is added (ModelSEEDpy's own split_role; its model builder matches whole strings
# only, which leaves about 100 gene-backed reactions per model out). Truth and arms alike. Give it its own --out.
SPLIT = os.environ.get("P10K_SPLIT") == "1"
_SEP = re.compile(r"\s*;\s+|\s+[@/]\s+")


def with_parts(w):
    out = dict(w)
    for f, p in w.items():
        for part in _SEP.split(f):
            if part and part != f:
                out[part] = max(p, out.get(part, 0.0))
    return out


if SPLIT:
    import run_models as RM
    _build = RM.build_model
    RM.build_model = lambda w, *a, **k: _build(with_parts(w), *a, **k)


def child(jobs):
    os.environ["OMP_NUM_THREADS"] = "1"
    for j in jobs:
        B.build_unit(j)


def mem_gb():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable"):
            return int(line.split()[1]) / 1048576


def knob(name, default):
    """A live control; a split run reads workers_max_split, and STOP_split (pump)."""
    try:
        return max(0, int(open(os.path.join(RUN, name + ("_split" if SPLIT and name == "workers_max" else ""))).read().split()[0]))
    except (OSError, ValueError, IndexError):
        return default


def my_threads(seen=[]):  # noqa: B006
    """This user's running threads, the median of the last three samples."""
    out = subprocess.run(["ps", "-u", str(os.getuid()), "-L", "-o", "stat="], capture_output=True, text=True).stdout
    seen.append(sum(x.startswith("R") for x in out.split()))
    del seen[:-3]
    return sorted(seen)[len(seen) // 2]


def room(cap):
    return cap is None or my_threads() < cap


def ordered(units):
    by_org = {}
    for uid, u in units.items():
        for g, arm in u["cells"]:
            by_org.setdefault(g, []).append((arm != "truth", arm, uid))
    orgs = sorted(by_org)
    random.Random(SEED).shuffle(orgs)
    seen = dict.fromkeys(uid for g in orgs for *_, uid in sorted(by_org[g]))
    assert len(seen) == len(units), (len(seen), len(units))
    return list(seen)


def host_order(todo, who):
    """Three hosts on one list: TF from its start, poplar from K upwards and then down from K, FM from the end and then down from 0.8 K."""
    k = int(0.25 * len(todo))
    if who == "poplar":
        return todo[k:] + todo[:k][::-1]
    if who == "FM":
        j = int(0.8 * k)
        return todo[k:][::-1] + todo[:j][::-1] + todo[j:k]
    return todo


def pump(todo, units, out, workers, mem_floor, chunk=CHUNK):
    ctx, live, tries = mp.get_context("spawn"), {}, {}
    queue, t0, total, last = list(todo), time.time(), len(todo), 0.0
    listed, stamp = os.path.join(RUN, f"done_tpl-{TSET}.txt"), None
    n_done = lambda: total - len(queue) - sum(len(v) for v in live.values())  # noqa: E731
    while queue or live:
        for p in [p for p in live if not p.is_alive()]:
            jobs = live.pop(p)
            p.join()
            for u in jobs:                      # no ok record: once more, at the end
                if not B.done(out, u):
                    tries[u] = tries.get(u, 0) + 1
                    print(time.strftime("%H:%M:%S"), "NOT OK", u, "try", tries[u], "exit", p.exitcode, flush=True)
                    if tries[u] < 2:
                        queue.append(u)
        if TSET and os.path.exists(listed) and os.stat(listed).st_mtime_ns != stamp:
            stamp = os.stat(listed).st_mtime_ns
            elsewhere = set(open(listed).read().split())
            queue = [u for u in queue if u not in elsewhere]
        stop = os.path.exists(os.path.join(RUN, "STOP_split" if SPLIT else "STOP"))
        if stop and not live:
            print("STOP: exiting with", len(queue), "units left", flush=True)
            return
        if queue and not stop and len(live) < knob("workers_max", workers) \
                and mem_gb() > mem_floor and room(knob("thread_cap", None)):
            jobs, queue = queue[:chunk], queue[chunk:]
            p = ctx.Process(target=child, args=([(u, units[u], out) for u in jobs],))
            p.start()
            live[p] = jobs
            time.sleep(0.5)
            continue
        if time.time() - last > 600:
            last, k = time.time(), n_done()
            rate = k / (last - t0) * 3600
            print(time.strftime("%m-%d %H:%M:%S"), f"{k}/{total} done, {len(live)} workers, {rate:.0f}/h, "
                  f"mem {mem_gb():.0f} GB, eta {len(queue) / rate:.1f} h" if k else f"0/{total}, {len(live)} workers", flush=True)
        time.sleep(3)
    print("DONE", total, "units; not ok:", sorted(u for u in tries if not B.done(out, u)), flush=True)


def _truth_set(job):
    import gzip
    uid, u = job
    w = G.kn_weights(u["reps"], {g: G.function_set(G.source_genome(g)) for g in u["reps"]})
    # a few truth sets equal some arm's union of two genomes, so weights can be below 1; the model
    # depends on the set of functions only (p10k_build.build_unit: "weights are feature probabilities")
    assert G.fn_digest(set(w)) == u["digest"], uid
    assert not any("\n" in f or not f for f in w), uid
    rel = os.path.join("..", "panel10k_fix", "truth_sets", f"{uid}.txt.gz")
    with gzip.open(os.path.join(B.OUT, rel), "wt") as fh:
        fh.write("\n".join(w))
    return uid, rel


def write_units(path):
    units = json.load(open(os.path.join(B.OUT, "units_vote.json")))
    os.makedirs(os.path.join(RUN, "truth_sets"), exist_ok=True)
    jobs = [(k, u) for k, u in units.items() if not u.get("fnset")]
    with mp.get_context("spawn").Pool(12) as pool:
        for k, (uid, rel) in enumerate(pool.imap_unordered(_truth_set, jobs, chunksize=20), 1):
            units[uid]["fnset"] = rel
    with open(path + ".tmp", "w") as fh:
        json.dump(units, fh)
    os.replace(path + ".tmp", path)
    print(len(units), "units;", len(jobs), "truth sets written")


def compare(ids, out, ref):
    same, diff, t_new, t_ref = 0, [], [], []
    for u in ids:
        a, b = (json.load(open(os.path.join(d, f"{u}.json"))) for d in (out, ref))
        if a["status"] != "ok" or b["status"] != "ok":
            diff.append((u, "status", a.get("error"), b.get("error")))
            continue
        x, y = a["record"], b["record"]
        bad = [k for k in ("final", "sanity_gate", "growth", "biolog", "gs_atp", "core_atp") if x[k] != y[k]]
        bad += [f"gapfill.{k}" for k in ("new_rxn", "reversed_applied", "sinks") if x["gapfill"][k] != y["gapfill"][k]]
        bad += [f"pfba.{m}" for m in ("glucose", "complete") if x["pfba"].get(m) != y["pfba"].get(m)]
        t_new.append(x["t"]["gapfill"])
        t_ref.append(y["t"]["gapfill"])
        same += not bad
        if bad:
            diff.append((u, bad, x["growth"], y["growth"]))
    import statistics as st
    print(f"identical {same}/{len(ids)}; gapfill median {st.median(t_new):.0f} s here, {st.median(t_ref):.0f} s in the reference")
    for d in diff:
        print("DIFF", *d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("run", "validate", "units"))
    ap.add_argument("--workers", type=int, default=20)
    ap.add_argument("--mem-floor", type=float, default=30)
    ap.add_argument("--units")
    ap.add_argument("--out", default=os.path.join(RUN, "models"))
    ap.add_argument("--ref")
    ap.add_argument("--shard", default="0-9/10", help="this host's share, by a hash of the unit id: 0-6/10 is seven tenths")
    ap.add_argument("--phase", choices=("all", "truth", "arms"), default="all",
                    help="truth: the 9,996 units that are some organism's own genome; arms: the others")
    ap.add_argument("--unitsjson", default="units_rebuild.json", help="the unit list, in data/panel10k_fix")
    ap.add_argument("--reverse", action="store_true", help="from the end of the list, to meet another host working from its start")
    ap.add_argument("--host", choices=("FF", "TF", "FM", "poplar"), help="this host's order on the shared list (host_order)")
    a = ap.parse_args()
    G.check_pins()
    git = lambda *c: subprocess.check_output(["git", "-C", G.PINS["modelseedpy"], *c], text=True).strip()  # noqa: E731
    head, dirty = git("rev-parse", "HEAD"), git("status", "--porcelain", "--untracked-files=no")
    if dirty:
        raise SystemExit(f"{G.PINS['modelseedpy']} has uncommitted changes:\n{dirty}")
    if SPLIT != ("split" in os.path.basename(os.path.normpath(a.out))):
        raise SystemExit("P10K_SPLIT=1 needs an --out whose name contains 'split', and only then")
    if (TSET or "") != (re.findall(r"_tpl-(\w+)$", os.path.normpath(a.out)) or [""])[0]:
        raise SystemExit("P10K_TEMPLATES=<set> needs an --out that ends in _tpl-<set>, and only then")
    os.makedirs(a.out, exist_ok=True)
    ported = os.path.join(RUN, "units_rebuild.json")
    if a.mode == "units":
        return write_units(ported)
    units = json.load(open(os.path.join(RUN, a.unitsjson)))
    if a.mode == "validate":
        ids = open(a.units).read().split()
        todo = [u for u in ids if not B.done(a.out, u)]
    else:
        lo, hi, n = (int(x) for x in re.fullmatch(r"(\d+)-(\d+)/(\d+)", a.shard).groups())
        assert 0 <= lo <= hi < n, a.shard
        share = lambda u: lo <= int(hashlib.sha256(u.encode()).hexdigest(), 16) % n <= hi  # noqa: E731
        kind = lambda u: a.phase == "all" or bool(units[u]["truth_of"]) == (a.phase == "truth")  # noqa: E731
        todo = [u for u in ordered(units) if share(u) and kind(u) and not B.done(a.out, u)]
        todo = todo[::-1] if a.reverse else host_order(todo, a.host)
        assert len(set(todo)) == len(todo)
        with open(os.path.join(RUN, "manifest.jsonl"), "a") as fh:
            fh.write(json.dumps({"start": time.strftime("%F %T %Z"), "modelseedpy": head, "templates": G.PINS["templates"],
                                 "msd": G.PINS["msd_commit"], "units": len(units), "todo": len(todo), "order_seed": SEED,
                                 "split": SPLIT, "out": a.out, "unitsjson": a.unitsjson, "shard": a.shard, "phase": a.phase}) + "\n")
    print(time.strftime("%F %T %Z"), a.mode, len(todo), "units to build, ModelSEEDpy", head[:7], "templates", G.PINS["templates"], flush=True)
    pump(todo, units, a.out, a.workers, a.mem_floor, 1 if a.mode == "validate" else CHUNK)
    if a.mode == "validate" and a.ref:
        compare(ids, a.out, a.ref)


if __name__ == "__main__":
    main()
