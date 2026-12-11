#!/usr/bin/env python
"""Build the low-completeness extension's models (Amendment 4, DESIGN.md; plan: plan_lowc.py).

For every organism of data/lowc/plan.json whose main-run truth model is scoreable (status ok and
passes the gates; an organism with a gated truth is unscoreable whatever its arms give), build each
distinct function set the plan lists in to_build (the MAG arms' sets not already built in the main
run) with run_models.build_model, exactly as the main run does: draft -> ATP correction -> gapfill
on glucose -> gates and readouts, pFBA on every medium where this model OR the truth model grows,
FVA on glucose. The truth model is not rebuilt: its growth set comes from the main run's record (the
build is deterministic; identity control 40/40), which is the set the main run used.
prFBA objective readouts (run_models' per-arm prfba) are not computed: Amendment 4 scores the
model readouts only.

Identity control: for --identity organisms (sha256 rank, scoreable truth), the main run's MAG c100
model is rebuilt here too and must reproduce the main record (identity_control.compare: reaction
sets, gapfill, sinks, reversals, ATP vectors, Biolog growth, glucose growth); its pFBA fluxes are
compared as well and reported (max absolute difference).
Output: <out>/rows/<gid>.json, <out>/models/<template>_<digest>.json.gz. Resumable.
"""
import argparse
import gzip
import hashlib
import json
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gf_core as G  # noqa: E402


def scoreable_truth(row, o):
    import score as S
    if not row or row.get("status") != "ok":
        return False
    return S.model_gates(row["models"][o["arms"]["truth"]["fn_digest"]])[0]


def flux_diff(a, b):
    """max |difference| over media and reactions of two pfba blocks (absent = 0), media sets."""
    mx = 0.0
    for m in set(a) | set(b):
        for part in ("internal", "exchange"):
            x, y = (a.get(m) or {}).get(part) or {}, (b.get(m) or {}).get(part) or {}
            for k in set(x) | set(y):
                mx = max(mx, abs(x.get(k, 0.0) - y.get(k, 0.0)))
    return mx, sorted(set(a) ^ set(b))


def run_org(job):
    G.worker_init()
    import cobra
    import run_models as RM
    import identity_control as IC
    out_dir, gid, o, main_row = job["out"], job["gid"], job["org"], job["main_row"]
    t0 = time.time()
    tk = o["template"]
    res = {"genome_id": gid, "template": tk, "stratum": o["stratum"], "models": {},
           "identity": {}, "status": "ok"}
    try:
        truth = main_row["models"][o["arms"]["truth"]["fn_digest"]]
        truth_grow = RM.growing_media(truth)
        tab = RM.media_table()
        todo = [(d, False) for d in o["to_build"]]
        if job.get("identity_digest"):
            todo.append((job["identity_digest"], True))
        for dig, is_identity in todo:
            arm = next(a for k, a in o["arms"].items() if k.startswith("mag_") and a.get("fn_digest") == dig) \
                if not is_identity else job["identity_arm"]
            fsets = {g: G.function_set(G.source_genome(g)) for g in arm["reps"]}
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
                fd, media_xor = flux_diff(stored.get("pfba") or {}, rec["pfba"])
                res["identity"] = {"digest": dig, "identical": not d, "diffs": d,
                                   "pfba_max_abs_diff": fd, "pfba_media_differ": media_xor}
                continue
            rec["identity"] = {"first_arm": next(k for k, a in o["arms"].items()
                                                 if a.get("fn_digest") == dig),
                               "n_functions": arm.get("n_functions")}
            path = os.path.join(out_dir, "models", f"{tk}_{dig}.json.gz")
            if not os.path.exists(path):
                with gzip.open(f"{path}.{os.getpid()}.tmp", "wt") as fh:
                    json.dump(cobra.io.model_to_dict(mdl), fh)
                os.replace(f"{path}.{os.getpid()}.tmp", path)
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
    ap.add_argument("--plan", default=os.path.join(G.REPO, "gem_flux_validation/data/lowc/plan.json"))
    ap.add_argument("--main", default=os.path.join(G.REPO, "gem_flux_validation/data/main"))
    ap.add_argument("--out", default=os.path.join(G.REPO, "gem_flux_validation/data/lowc"))
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--identity", type=int, default=10)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    G.check_pins()
    plan = json.load(open(args.plan))
    main_plan = json.load(open(os.path.join(args.main, "plan.json")))
    plan_dir = os.path.dirname(os.path.abspath(args.plan))
    os.makedirs(os.path.join(args.out, "rows"), exist_ok=True)
    os.makedirs(os.path.join(args.out, "models"), exist_ok=True)
    orgs = plan["organisms"]
    rows = {g: json.load(open(os.path.join(args.main, "rows", f"{g}.json"))) for g in orgs}
    ok = {g for g in orgs if scoreable_truth(rows[g], orgs[g])}
    ident = sorted((g for g in ok if orgs[g]["arms"]["mag_fixed_c100_x0"].get("fn_digest")),
                   key=lambda g: hashlib.sha256(f"gemflux-lowc-identity|{g}".encode()).hexdigest())
    ident = set(ident[:args.identity])
    gids = sorted(g for g in ok if orgs[g]["to_build"] or g in ident)
    skipped = sorted(g for g in orgs if orgs[g]["to_build"] and g not in ok)
    print(f"scoreable truth {len(ok)}/{len(orgs)}; {len(skipped)} organisms with models to build are "
          f"skipped for an unscoreable truth ({sum(len(orgs[g]['to_build']) for g in skipped)} models)",
          flush=True)
    if args.only:
        gids = [g for g in gids if g in set(args.only)]

    def done(g):
        p = os.path.join(args.out, "rows", f"{g}.json")
        try:
            return json.load(open(p)).get("status") == "ok"
        except Exception:
            return False
    gids = [g for g in gids if not done(g)]
    if args.limit:
        gids = gids[:args.limit]
    n_models = sum(len(orgs[g]["to_build"]) for g in gids)
    print(f"{len(gids)} organisms to run ({n_models} new models, {len(ident & set(gids))} identity "
          f"rebuilds), {args.workers} workers", flush=True)
    jobs = []
    for g in gids:
        j = {"plan_dir": plan_dir, "out": args.out, "gid": g, "org": orgs[g], "main_row": rows[g]}
        if g in ident:
            j["identity_digest"] = orgs[g]["arms"]["mag_fixed_c100_x0"]["fn_digest"]
            j["identity_arm"] = main_plan["organisms"][g]["arms"]["mag_c100_excl"]
            assert j["identity_arm"]["fn_digest"] == j["identity_digest"]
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
