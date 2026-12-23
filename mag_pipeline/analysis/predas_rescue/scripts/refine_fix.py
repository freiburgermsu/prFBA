#!/usr/bin/env python
"""Near-miss refinement again, with production's evidence. The first run (refine_near.py, 2026-12-21/22) had three faults:
  1. own_library reached run.json as a path (the init CLI makes every --input absolute), so no contig had coverage evidence;
  2. bins of different binners shared contigs within one run, and GUNC's contig clades are looked up by contig id, so the last bin's were used for all;
  3. build_synthetic_genomes.py and pfunc_estimator.py were newer than production's (links in prod_gate_2026-12-04).
Here: runs.init_run() with own_library = sample, one run per sample and binner (disjoint bins), the pinned snapshot, and the sample's
keep_final MAGs added as context (names ctx.*), so the competitor panel also holds the references of the MAGs already kept. Context bins are never counted.
usage: refine_fix.py control S [S ...]        production's own iter0 bins -> fix/control/<S>, compared with production's final/
       refine_fix.py run [--src refine_in] [--lane i/n] [--threads 8] [--no-context]   -> fix/<src>/<S>.<binner>/
       refine_fix.py collect [--src refine_in]     -> fix/<src>_summary.tsv (near misses only)"""
import argparse, glob, hashlib, json, os, subprocess, sys, time
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from versions import O, RUNS, read_fa
SNAP = "/home/freiburger/magp_refine_first/code_snapshot_pinned/prFBA"; PY = "/home/freiburger/Documents/py_venv/bin/python"; F = f"{O}/fix"
PIN = {"build_synthetic_genomes.py": "4324ff411d20", "pfunc_estimator.py": "87d9bcdc56f3"}
ENV = dict(os.environ, MAGP_CACHE=f"{O}/cache", MAGP_CHECKM2_ENV=f"{O}/env_checkm2", MAGP_GUNC_ENV=f"{O}/env_gunc", MAGP_GENE_SEQS_STORE="", GIT_OPTIONAL_LOCKS="0",
           PYTHONDONTWRITEBYTECODE="1", MAGP_GTDB_SKANI_DB="/home/freiburger/Documents/prFBA/skani_db/skani_gtdb_r226-v0.3")
INIT = "import json,sys; from mag_pipeline import runs; a=json.load(open(sys.argv[1])); runs.init_run(a['run_dir'], a['inputs'])"


def put(d, name, seqs):
    os.makedirs(d, exist_ok=True)
    with open(f"{d}/{name}.fa", "w") as fh:
        for c, q in seqs.items(): fh.write(f">{c}\n{q}\n")


def bare(p): return {k.split("|", 1)[-1]: v for k, v in read_fa(p).items()}


def check(rd, s):
    """Stop on any of the faults above."""
    j = json.load(open(f"{rd}/run.json")); assert j["inputs"]["own_library"] == s, j["inputs"]["own_library"]
    h = {os.path.basename(k): v["sha256"] for k, v in json.load(open(f"{rd}/refine_state.json"))["code"]["files"].items()}
    for f, x in PIN.items(): assert h[f].startswith(x), (f, h[f])
    for p in glob.glob(f"{rd}/iter*/audit/contig_evidence.tsv"):
        e = pd.read_csv(p, sep="\t", low_memory=False); c = e.contig.str.split("|").str[-1]
        assert e.cov_own.notna().all(), f"{p}: {int(e.cov_own.isna().sum())} contigs without coverage"; assert not c.duplicated().any(), f"{p}: shared contigs"


def refine(rd, s, src, lg, th):
    if not os.path.exists(f"{rd}/run.json"):
        inp = dict(json.load(open(f"{RUNS}/{s}.combined_031/run.json"))["inputs"]); inp["bins_src"] = src; inp.pop("contig2bin", None); inp.pop("baseline_qc_dir", None); inp.pop("baseline_bins_tsv", None)
        os.makedirs(os.path.dirname(rd), exist_ok=True); json.dump(dict(run_dir=rd, inputs=inp), open(f"{rd}.init.json", "w"))
        if subprocess.call([PY, "-c", INIT, f"{rd}.init.json"], cwd=SNAP, env=ENV, stdout=lg, stderr=lg): return 1
    return subprocess.call([PY, "-m", "mag_pipeline", "refine", "--run-dir", rd, "--rule", "combined", "--threads", str(th), "--param", "delta_matches=0.2", "--param", "noown_median_slack=0.05"], cwd=SNAP, env=ENV, stdout=lg, stderr=lg)


def wait_mem(gb=40):
    while int([l for l in open("/proc/meminfo") if l.startswith("MemAvailable")][0].split()[1]) / 2**20 < gb: time.sleep(60)


def control(a):
    bad = 0
    for s in a.samples:
        P = f"{RUNS}/{s}.combined_031"; src, rd = f"{F}/control_in/{s}", f"{F}/control/{s}"
        for p in glob.glob(f"{P}/iter0/bins/*.fa"): put(src, os.path.basename(p)[:-3].split("__", 1)[1], bare(p))
        os.makedirs(f"{F}/logs", exist_ok=True); t = time.time(); wait_mem()
        with open(f"{F}/logs/control_{s}.log", "a") as lg: rc = 0 if os.path.exists(f"{rd}/final/refine_summary.tsv") else refine(rd, s, src, lg, a.threads)
        if rc: print(s, "CONTROL FAILED TO RUN rc", rc, flush=True); bad += 1; continue
        check(rd, s); x, y = (pd.read_csv(f"{d}/final/refine_summary.tsv", sep="\t").set_index("mag").sort_index() for d in (P, rd)); assert list(x.index) == list(y.index)
        cols = ["status", "iterations", "n_contigs_final", "bp_final", "n_removed", "ref_final", "checkm2_completeness_final", "checkm2_contamination_final", "gunc_pass_final", "keep_final"]
        diff = {c: [m for m in x.index if str(x[c][m]) != str(y[c][m])] for c in cols}
        mem = lambda d: {m: frozenset(bare(f"{d}/final/bins/{m}.fa")) for m in x.index}
        A, B = mem(P), mem(rd); cd = {m: (len(A[m] - B[m]), len(B[m] - A[m])) for m in A if A[m] != B[m]}; diff = {c: v for c, v in diff.items() if v}
        bad += bool(cd or diff); print(time.strftime("%T"), s, f"{time.time() - t:.0f}s", "MAGs", len(x), "contig-set differences", cd or "none", "| field differences", diff or "none", flush=True)
    print("CONTROL", "PASS" if not bad else f"DIFFERS in {bad} sample(s)", time.strftime("%F %T %Z"), flush=True)


def run(a):
    i, n = map(int, a.lane.split("/")); jobs = []
    for s in sorted(os.listdir(f"{O}/{a.src}")):
        by = {}
        for p in sorted(glob.glob(f"{O}/{a.src}/{s}/*.fa")): by.setdefault(os.path.basename(p)[:-3].replace("+", "_").replace(".", "-") if a.per_bin else os.path.basename(p).split(".")[0], []).append(p)
        jobs += [(s, b, v) for b, v in sorted(by.items())]
    for s, b, v in jobs[i::n]:
        tag = f"{s}.{b}"; rd, src = f"{F}/{a.src}/{tag}", f"{F}/{a.src}_in/{tag}"
        if os.path.exists(f"{rd}/final/refine_summary.tsv"): continue
        if not os.path.exists(f"{rd}/run.json"):
            seen = {}
            for p in v:
                q = read_fa(p); assert not set(q) & set(seen), (tag, "shared contigs"); seen.update(dict.fromkeys(q)); put(src, os.path.basename(p)[:-3], q)
            if not a.no_context:
                P = f"{RUNS}/{s}.combined_031/final"; k = pd.read_csv(f"{P}/refine_summary.tsv", sep="\t")
                for m in k[k.keep_final.astype(float) == 1].mag:
                    q = bare(f"{P}/bins/{m}.fa"); assert not set(q) & set(seen), (tag, m, "context shares contigs"); seen.update(dict.fromkeys(q)); put(src, "ctx." + m.split("__", 1)[1], q)
        os.makedirs(f"{F}/logs", exist_ok=True); wait_mem(); t = time.time()
        with open(f"{F}/logs/{a.src}_{tag}.log", "a") as lg: rc = refine(rd, s, src, lg, a.threads)
        if rc == 0: check(rd, s)
        print(time.strftime("%T"), tag, "near misses", len(v), "rc", rc, f"{time.time() - t:.0f}s", flush=True)
    print(f"FIX {a.src} LANE {a.lane} DONE", time.strftime("%F %T %Z"), flush=True)


def collect(a):
    L = []
    for p in sorted(glob.glob(f"{F}/{a.src}/*/final/refine_summary.tsv")):
        tag = p.split("/")[-3]; s, b = tag.rsplit(".", 1); check(os.path.dirname(os.path.dirname(p)), s); d = pd.read_csv(p, sep="\t"); d["sample"], d["binner"], d["bins_dir"] = s, b, os.path.dirname(p) + "/bins"; L.append(d[~d.mag.str.contains("__ctx.", regex=False)])
    d = pd.concat(L); d.to_csv(f"{F}/{a.src}_summary.tsv", sep="\t", index=False); n = sum(len(glob.glob(f"{O}/{a.src}/{s}/*.fa")) for s in os.listdir(f"{O}/{a.src}")); print("near misses", len(d), "of", n, "| keep", int((d.keep_final.astype(float) == 1).sum())); print(d[d.keep_final.astype(float) == 1][["mag", "checkm2_completeness_final", "checkm2_contamination_final"]].to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(); q = p.add_subparsers(dest="what", required=True)
    c = q.add_parser("control"); c.add_argument("samples", nargs="+"); c.add_argument("--threads", type=int, default=8)
    r = q.add_parser("run"); r.add_argument("--src", default="refine_in"); r.add_argument("--lane", default="0/1"); r.add_argument("--threads", type=int, default=8); r.add_argument("--no-context", action="store_true"); r.add_argument("--per-bin", action="store_true", help="one run per bin (merged bins overlap)")
    k = q.add_parser("collect"); k.add_argument("--src", default="refine_in")
    a = p.parse_args(); globals()[a.what](a)
