#!/usr/bin/env python
"""Build the greedy-vs-fold arms' models (README.md; plan: plan_greedyfold.py), exactly as
gem_flux_validation/scripts/run_lowc.py builds the low-completeness arms: run_models.build_model (draft -> ATP
correction -> gapfill on glucose -> gates and readouts), pFBA on every medium where this model OR the truth model
grows, FVA on glucose. The truth model is not rebuilt: its growth set comes from the main run's record.

Differences from run_lowc.py, and why:
- Arms are found among the plan's g_*/f_* arms (not mag_*).
- Genome dicts: the shared bvbrc_cache is READ only; a genome it lacks is read from the plan's private cache
  (/mnt/warm/greedy_vs_fold/genome_cache), never fetched into the shared one.
- Memory gate: a worker starts an organism only while MemAvailable >= GATE_GB (default 80), so FM's step-7/8 lane,
  which waits for 67 GB, keeps priority.
- Identity control: for --identity organisms, the main run's null_family model is rebuilt here and must equal the
  main record (identity_control.compare), its pFBA max difference reported.
Output: OUT/rows/<gid>.json, OUT/models/<template>_<digest>.json.gz. Resumable.
"""
import argparse
import gzip
import hashlib
import json
import os
import sys
import time
import traceback

GF = "/home/freiburger/Documents/prFBA/gem_flux_validation"
sys.path.insert(0, os.path.join(GF, "scripts"))
import gf_core as G  # noqa: E402

OUT = "/mnt/warm/greedy_vs_fold"
PRIVATE_CACHE = os.path.join(OUT, "genome_cache")


def mem_available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    return 0.0


def source_genome(gid):
    import build_synthetic_genomes as BSG
    for d in (G.GENOME_CACHE, PRIVATE_CACHE):
        p = os.path.join(d, f"{gid}.json")
        if os.path.exists(p):
            return BSG.load_source_genome(p)
    raise FileNotFoundError(f"{gid}: in neither genome cache (the plan fetches every picked genome)")


def run_org(job):
    while mem_available_gb() < job["gate_gb"]:
        time.sleep(60)
    G.worker_init()
    import cobra
    import run_models as RM
    import run_lowc as RL
    import identity_control as IC
    out_dir, gid, o, main_row = job["out"], job["gid"], job["org"], job["main_row"]
    t0 = time.time()
    tk = o["template"]
    res = {"genome_id": gid, "template": tk, "stratum": o["stratum"], "models": {}, "identity": {},
           "status": "ok", "mem_available_gb_at_start": round(mem_available_gb(), 1)}
    try:
        truth = main_row["models"][o["arms"]["truth"]["fn_digest"]]
        truth_grow = RM.growing_media(truth)
        tab = RM.media_table()
        todo = [(d, False) for d in o["to_build"]]
        if job.get("identity_digest"):
            todo.append((job["identity_digest"], True))
        for dig, is_identity in todo:
            arm = job["identity_arm"] if is_identity else next(
                a for k, a in o["arms"].items() if k[:2] in ("g_", "f_") and a.get("fn_digest") == dig)
            fsets = {g: G.function_set(source_genome(g)) for g in arm["reps"]}
            w = RM.arm_weights(job["plan_dir"], arm, arm["reps"], fsets)
            t = time.time()
            mdl, _fp, rec = RM.build_model(w, tk, G.safe_id(tk, dig), "glucose")
            grow = RM.growing_media(rec)
            tf = time.time()
            rec["pfba"] = RM.flux_block(mdl, sorted(grow | truth_grow), tab)
            rec["t"]["pfba"] = round(time.time() - tf, 2)
            tf = time.time()
            rec["fva_glucose"] = G.fva_ranges(mdl, tab["glucose"], [r.id for r in mdl.reactions
                                                                    if r.id[:3] == "rxn"], frac=RM.FVA_FRAC)
            rec["t"]["fva"] = round(time.time() - tf, 2)
            rec["t"]["model_total"] = round(time.time() - t, 2)
            if is_identity:
                stored = main_row["models"][dig]
                d = IC.compare(stored, rec)
                fd, media_xor = RL.flux_diff(stored.get("pfba") or {}, rec["pfba"])
                res["identity"] = {"digest": dig, "identical": not d, "diffs": d,
                                   "pfba_max_abs_diff": fd, "pfba_media_differ": media_xor}
                continue
            rec["identity"] = {"arms": sorted(k for k, a in o["arms"].items() if a.get("fn_digest") == dig),
                               "n_functions": arm.get("n_functions")}
            path = os.path.join(out_dir, "models", f"{tk}_{dig}.json.gz")
            if not os.path.exists(path):
                with gzip.open(path + ".tmp", "wt") as fh:
                    json.dump(cobra.io.model_to_dict(mdl), fh)
                os.replace(path + ".tmp", path)
            res["models"][dig] = rec
    except Exception as exc:  # noqa: BLE001
        res["status"] = "error"
        res["error"] = f"{type(exc).__name__}: {exc}"
        res["traceback"] = traceback.format_exc()[-3000:]
    res["t_total"] = round(time.time() - t0, 2)
    import resource
    res["maxrss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    tmp = os.path.join(out_dir, "rows", f"{gid}.json.tmp")
    with open(tmp, "w") as fh:
        json.dump(res, fh)
    os.replace(tmp, os.path.join(out_dir, "rows", f"{gid}.json"))
    return gid, res["status"], res["t_total"], len(res["models"]), res.get("error", ""), res["identity"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", default=os.path.join(OUT, "plan.json"))
    ap.add_argument("--main", default=os.path.join(GF, "data/main"))
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--identity", type=int, default=6)
    ap.add_argument("--gate-gb", type=float, default=80.0)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    G.check_pins()
    import run_lowc as RL
    plan = json.load(open(args.plan))
    main_plan = json.load(open(os.path.join(args.main, "plan.json")))
    plan_dir = os.path.dirname(os.path.abspath(args.plan))
    os.makedirs(os.path.join(args.out, "rows"), exist_ok=True)
    os.makedirs(os.path.join(args.out, "models"), exist_ok=True)
    orgs = plan["organisms"]
    rows = {g: json.load(open(os.path.join(args.main, "rows", f"{g}.json"))) for g in orgs}
    ok = {g for g in orgs if RL.scoreable_truth(rows[g], orgs[g])}
    ident = sorted((g for g in ok if orgs[g]["to_build"] and main_plan["organisms"][g]["arms"]["null_family"]
                    .get("fn_digest")),
                   key=lambda g: hashlib.sha256(f"greedyfold-identity|{g}".encode()).hexdigest())
    ident = set(ident[:args.identity])
    gids = sorted(g for g in ok if orgs[g]["to_build"])
    skipped = sorted(g for g in orgs if orgs[g]["to_build"] and g not in ok)
    print(f"scoreable truth {len(ok)}/{len(orgs)}; {len(skipped)} organisms with models to build skipped for an "
          f"unscoreable truth ({sum(len(orgs[g]['to_build']) for g in skipped)} models)", flush=True)
    if args.only:
        gids = [g for g in gids if g in set(args.only)]

    def done(g):
        try:
            return json.load(open(os.path.join(args.out, "rows", f"{g}.json"))).get("status") == "ok"
        except Exception:  # noqa: BLE001
            return False
    gids = [g for g in gids if not done(g)]
    if args.limit:
        gids = gids[:args.limit]
    print(f"{len(gids)} organisms to run ({sum(len(orgs[g]['to_build']) for g in gids)} new models, "
          f"{len(ident & set(gids))} identity rebuilds), {args.workers} workers, gate {args.gate_gb} GB", flush=True)
    jobs = []
    for g in gids:
        j = {"plan_dir": plan_dir, "out": args.out, "gid": g, "org": orgs[g], "main_row": rows[g],
             "gate_gb": args.gate_gb}
        if g in ident:
            j["identity_arm"] = main_plan["organisms"][g]["arms"]["null_family"]
            j["identity_digest"] = j["identity_arm"]["fn_digest"]
        jobs.append(j)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    n = 0
    with ctx.Pool(args.workers, maxtasksperchild=1) as pool:
        for gid, st, tt, nm, err, idn in pool.imap_unordered(run_org, jobs):
            n += 1
            print(time.strftime("%H:%M:%S"), f"{n}/{len(jobs)}", gid, st, tt, f"models={nm}",
                  (f"identity={'identical' if idn.get('identical') else idn.get('diffs')} "
                   f"pfba_max_abs_diff={idn.get('pfba_max_abs_diff')}" if idn else ""), err, flush=True)


if __name__ == "__main__":
    main()
