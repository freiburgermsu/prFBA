#!/usr/bin/env python
"""Part 2: production's refinement loop on the near misses, one run per sample, in this test's own folder.
usage: refine_near.py plan [--min-comp 50 --max-cont 50]   -> refine_in/<S>/<bin>.fa, refine_plan.tsv
       refine_near.py run --threads 8                       -> refine/<S>/final/refine_summary.tsv"""
import argparse, json, os, subprocess, sys, time
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from versions import O, S, RUNS, read_fa
# Production's code. prod_gate_2026-12-04 links build_synthetic_genomes.py and pfunc_estimator.py to the live tree, which changed on 2026-12-20,
# so the first run (2026-12-21/22) built step 1 with the newer files. The pinned copy has production's: all 21 hashed files equal the 39 run records.
SNAP = os.environ.get("PREDAS_SNAP", "/home/freiburger/magp_refine_first/code_snapshot_pinned/prFBA"); PY = "/home/freiburger/Documents/py_venv/bin/python"


def scores():
    i = pd.read_csv(f"{S}/bins/index.tsv", sep="\t", dtype={"hash": str}); q = pd.read_csv(f"{S}/checkm2/all.tsv", sep="\t", dtype={"Name": str}).drop_duplicates("Name", keep="last").set_index("Name")
    g = pd.read_csv(f"{S}/gunc/all.tsv", sep="\t", dtype={"genome": str}).drop_duplicates("genome", keep="last").set_index("genome")
    i["comp"], i["cont"] = i.hash.map(q.Completeness), i.hash.map(q.Contamination); i["css"] = i.hash.map(g["clade_separation_score"])
    i["gunc"] = i.hash.map(g["pass.GUNC"]).map(lambda v: None if pd.isna(v) else str(v).lower() in ("true", "1", "1.0")); i["Q"] = i.comp - 5 * i.cont
    i["keep"] = (i.comp >= 50) & (i.cont < 10) & (i.gunc == True); return i


def band(r):
    if r.keep: return "0 passes"
    if r.comp < 40: return "8 comp < 40"
    if r.comp < 50: return "7 comp 40-50, cont < 10" if r.cont < 10 else "6 comp 40-50, cont >= 10"
    return "1 GUNC only" if r.cont < 10 else "2 cont 10-20" if r.cont < 20 else "3 cont 20-30" if r.cont < 30 else "4 cont 30-50" if r.cont < 50 else "5 cont >= 50"


def plan(a):
    d = scores(); d["band"] = d.apply(band, axis=1); x = d[d.version.isin(a.versions.split(","))]; e = x[x.band.str[0].isin(list("1234"))]
    for r in e.itertuples():
        p = f"{O}/{a.src}/{r.sample}/{r.mag.split('__', 1)[1]}.fa"; os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as fh:
            for c, q in read_fa(f"{S}/bins/fa/{r.hash}.fa").items(): fh.write(f">{c.split('|', 1)[1]}\n{q}\n")
    e.to_csv(f"{O}/{a.src}_plan.tsv", sep="\t", index=False); print(x.band.value_counts().sort_index().to_string()); print("to refine", len(e), e.groupby("sample").size().to_dict())


def run(a):
    env = dict(os.environ, MAGP_CACHE=f"{O}/cache", MAGP_CHECKM2_ENV=f"{O}/env_checkm2", MAGP_GUNC_ENV=f"{O}/env_gunc", MAGP_GENE_SEQS_STORE="", GIT_OPTIONAL_LOCKS="0",
               MAGP_GTDB_SKANI_DB="/home/freiburger/Documents/prFBA/skani_db/skani_gtdb_r226-v0.3")
    for s in sorted(os.listdir(f"{O}/{a.src}")):
        rd, lg = f"{O}/{a.out}/{s}", f"{O}/logs/{a.out}_{s}.log"
        if os.path.exists(f"{rd}/final/refine_summary.tsv"): continue
        while int([l for l in open("/proc/meminfo") if l.startswith("MemAvailable")][0].split()[1]) / 2**20 < 40: time.sleep(60)
        t = time.time()
        with open(lg, "a") as fh:
            if not os.path.exists(f"{rd}/run.json"):
                inp = json.load(open(f"{RUNS}/{s}/run.json"))["inputs"]; cmd = [PY, "-m", "mag_pipeline", "init", "--run-dir", rd, "--sample", s, "--bins-src", f"{O}/{a.src}/{s}"]
                for k in ("assembly", "depth_dir", "depth_table", "own_library"): cmd += ["--input", f"{k}={inp[k]}"]
                rc = subprocess.call(cmd, cwd=SNAP, env=env, stdout=fh, stderr=fh)
                if rc: print(time.strftime("%T"), s, "INIT FAILED", rc, flush=True); continue
            rc = subprocess.call([PY, "-m", "mag_pipeline", "refine", "--run-dir", rd, "--rule", "combined", "--threads", str(a.threads), "--param", "delta_matches=0.2", "--param", "noown_median_slack=0.05"], cwd=SNAP, env=env, stdout=fh, stderr=fh)
        print(time.strftime("%T"), s, "rc", rc, f"{time.time() - t:.0f}s", flush=True)
    print("REFINE DONE", time.strftime("%F %T %Z"), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("what", choices=("plan", "run")); p.add_argument("--versions", default="exclusive"); p.add_argument("--src", default="refine_in"); p.add_argument("--out", default="refine"); p.add_argument("--threads", type=int, default=8)
    a = p.parse_args(); {"plan": plan, "run": run}[a.what](a)
