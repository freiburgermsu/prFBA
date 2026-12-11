#!/usr/bin/env python
"""Main run: for every organism of the frozen plan (plan.py), build one GEM per distinct
function set among its arms (truth, 16S and MAG probabilistic genomes, nulls) by the
procedure in gf_core, and record the media-panel readouts each arm is scored on.

One job = one organism (its truth model is built first, so the probabilistic models can be
solved on every medium where EITHER model grows). Workers are spawned processes recycled after
every job (Gurobi environments do not survive fork; long-lived workers grow to ~6 GB).
Output: <out>/rows/<genome_id>.json (atomic), models in <out>/models/<template>_<digest>.json.gz.
Resumable: an organism with a rows file is skipped.

Per distinct model (gapfill medium = KBase Carbon-D-Glucose; see DESIGN.md for why):
  draft           reaction set, gene-associated reaction set, counts
  core_atp        54-medium core ATP vector of the draft (MSATPCorrection.evaluate_growth_media)
  atp_correction  selected media, ATP gapfill size
  gapfill         new reactions, reversals applied, error
  gates           sanity_gate (water+protons -> no biomass, no ATP), yield_check
  gs_atp          genome-scale ATP yield on the 54 ATP media (ATPM objective, after gapfill)
  growth          bio1 on glucose, complete, and the 329 Biolog media (C/N/P/S)
  pfba            pFBA fluxes on glucose, complete and every Biolog medium where it grows
  fva_glucose     FVA ranges of all rxn reactions on glucose at 95% of optimal growth
Per arm (weights matter only here): prFBA (tuned objective, ex_weight 1, linear cost,
missing probability 0, bio1 floor 95%) on glucose with (a) the shipped weights and (b) the
two-tier weights (every gene-backed reaction p = 1).
"""
import argparse
import gzip
import json
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gf_core as G  # noqa: E402

FVA_FRAC = 0.95
EX_WEIGHT = 1.0


def atomic_json(obj, path):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh)
    os.replace(tmp, path)


def arm_weights(plan_dir, arm, reps, fsets):
    w = G.kn_weights(reps, fsets)
    if arm.get("weights") == "e3" and arm.get("weights_file"):
        q = json.load(open(os.path.join(plan_dir, arm["weights_file"])))
        for fn, v in q.items():
            if fn in w:
                w[fn] = float(v)
    return w


def rxn_probs(model, feat_probs):
    """Production rule: reaction p = max over its genes' feature probability; gene-less
    (template, gapfilled) reactions p = 0 (prfba_objective missing_probability 0.0)."""
    out = {}
    for r in model.reactions:
        if r.id[:3] != "rxn":
            continue
        out[r.id] = (max(feat_probs.get(g.id, 0.0) for g in r.genes) if r.genes else 0.0)
    return out


def prfba_fluxes(model, env_cpds, probs):
    import objective_tuning as OT
    M = model.copy()
    M.objective = "bio1"
    env = {c: -lb for c, (lb, ub) in env_cpds.items() if lb < 0}
    try:
        sol, _u, _coef, maxbio = OT.prfba_tuned_copy(M, env, OT.cost_map(probs, "lin"), EX_WEIGHT)
    except Exception as exc:  # noqa: BLE001
        return {"status": f"error:{type(exc).__name__}:{str(exc)[:100]}"}
    if sol.status != "optimal":
        return {"status": sol.status, "maxbio": G.jsafe(maxbio)}
    fl = {r: round(float(x), 6) for r, x in sol.fluxes.items() if abs(x) > 1e-7}
    return {"status": "optimal", "maxbio": G.jsafe(float(maxbio)),
            "growth": round(float(fl.get("bio1", 0.0)), 6),
            "internal": {r: v for r, v in fl.items() if r[:3] == "rxn"},
            "exchange": {r[3:]: v for r, v in fl.items() if r.startswith("EX_")}}


def build_model(fn_weights, tk, mid, gf_name, extra_media_fn=None):
    """One distinct model: draft -> ATP correction -> gapfill -> readouts."""
    pa = G._W["pa"]
    rec = {"t": {}}
    t = time.time()
    base, feat_probs = G.build_draft(fn_weights, tk, mid)
    core, gpr = G.rxn_sets(base)
    rec["draft"] = {"n_rxn": len(base.reactions), "n_metabolic": len(core),
                    "n_gene_rxn": len(gpr), "n_genes": len(base.genes),
                    "rxns": sorted(core), "gene_rxns": sorted(gpr)}
    rec["t"]["draft"] = round(time.time() - t, 2)
    t = time.time()
    core_vec, selected, tests, n_atp_gf = G.atp_correct(base, tk)
    rec["core_atp"] = {k: round(v, 6) for k, v in core_vec.items()}
    rec["atp_correction"] = {"selected_media": selected, "n_atp_gapfill": n_atp_gf}
    rec["t"]["atp_correct"] = round(time.time() - t, 2)
    gf_ms, gf_cpds = G.gapfill_medium(gf_name)
    t = time.time()
    mdl, gfb = G.gapfill(base, tk, tests, gf_ms)
    rec["gapfill"] = gfb
    rec["t"]["gapfill"] = round(time.time() - t, 2)
    t = time.time()
    rec["sanity_gate"] = pa.sanity_gate(mdl)
    yc = pa.yield_check(mdl, gf_cpds)
    rec["yield_check"] = {k: G.jsafe(v) for k, v in yc.items()}
    _, comp = pa.complete_media()
    glc = G._W["glucose"][0]
    rec["growth"] = {"glucose": round(G.growth_on(mdl, glc), 6),
                     "complete": round(G.growth_on(mdl, comp), 6)}
    rec["biolog"] = G.biolog_vectors(mdl)
    rec["gs_atp"] = G.genome_scale_atp(mdl)
    rec["t"]["phenotypes"] = round(time.time() - t, 2)
    fcore, fgpr = G.rxn_sets(mdl)
    rec["final"] = {"n_rxn": len(mdl.reactions), "rxns": sorted(fcore)}
    return mdl, feat_probs, rec


def media_table():
    pa = G._W["pa"]
    _, comp = pa.complete_media()
    tab = {"glucose": G._W["glucose"][0], "complete": comp}
    for pre, media in G._W["biolog"].items():
        for k, v in media.items():
            tab[k] = v
    return tab


def flux_block(mdl, media_names, tab):
    out = {}
    for m in media_names:
        g, fl, ex = G.pfba_fluxes(mdl, tab[m])
        if g > 0:
            out[m] = {"growth": round(g, 6), "internal": {r: v for r, v in fl.items()
                                                          if r[:3] == "rxn"},
                      "exchange": ex}
    return out


def growing_media(rec):
    out = set()
    if rec["growth"]["glucose"] > 0:
        out.add("glucose")
    if rec["growth"]["complete"] > 0:
        out.add("complete")
    for pre, vec in rec["biolog"].items():
        out |= {k for k, v in vec.items() if v > 0}
    return out


def run_org(job):
    G.worker_init()
    import cobra
    plan_dir, out_dir, gid, o = job["plan_dir"], job["out"], job["gid"], job["org"]
    t0 = time.time()
    tk = o["template"]
    res = {"genome_id": gid, "template": tk, "stratum": o["stratum"], "models": {}, "arms": {},
           "status": "ok"}
    try:
        reps_all = sorted({x for a in o["arms"].values() for x in a["reps"]})
        fsets = {g: G.function_set(G.source_genome(g)) for g in reps_all}
        tab = media_table()
        # model order: truth first
        order = ["truth"] + [a for a in o["arms"] if a != "truth"]
        built = {}
        truth_grow = set()
        for arm in order:
            a = o["arms"][arm]
            if not a["reps"]:
                res["arms"][arm] = {"status": "no_reps", "reason": a.get("reason")}
                continue
            dig = a["fn_digest"]
            w = arm_weights(plan_dir, a, a["reps"], fsets)
            if dig not in built:
                mid = G.safe_id(tk, dig)
                t = time.time()
                mdl, feat_probs, rec = build_model(w, tk, mid, "glucose")
                grow = growing_media(rec)
                if arm == "truth":
                    truth_grow = grow
                tf = time.time()
                rec["pfba"] = flux_block(mdl, sorted(grow | truth_grow), tab)
                rec["t"]["pfba"] = round(time.time() - tf, 2)
                tf = time.time()
                fv = G.fva_ranges(mdl, tab["glucose"], [r.id for r in mdl.reactions
                                                        if r.id[:3] == "rxn"], frac=FVA_FRAC)
                rec["fva_glucose"] = fv
                rec["t"]["fva"] = round(time.time() - tf, 2)
                rec["t"]["model_total"] = round(time.time() - t, 2)
                rec["identity"] = {"first_arm": arm, "n_functions": a.get("n_functions")}
                path = os.path.join(out_dir, "models", f"{tk}_{dig}.json.gz")
                if not os.path.exists(path):
                    with gzip.open(f"{path}.{os.getpid()}.tmp", "wt") as fh:
                        json.dump(cobra.io.model_to_dict(mdl), fh)
                    os.replace(f"{path}.{os.getpid()}.tmp", path)
                built[dig] = (mdl, feat_probs, rec)
                res["models"][dig] = rec
            mdl, _fp0, _rec = built[dig]
            # feature ids are positional in the sorted function list, so the arm's own
            # weights map onto the shared model's genes by function
            fns = sorted(w)
            base = G.safe_id(G.safe_id(tk, dig))
            feat_p = {f"{base}_{i}": float(w[fn]) for i, fn in enumerate(fns)}
            two_tier = {f"{base}_{i}": 1.0 for i in range(len(fns))}
            ta = time.time()
            arec = {"status": "ok", "model": dig, "n": a["n"], "weights": a.get("weights"),
                    "prfba": {}}
            glc = tab["glucose"]
            if _rec["growth"]["glucose"] > 0:
                arec["prfba"]["shipped"] = prfba_fluxes(mdl, glc, rxn_probs(mdl, feat_p))
                if a["n"] >= 2 or arm == "truth":
                    arec["prfba"]["two_tier"] = prfba_fluxes(mdl, glc, rxn_probs(mdl, two_tier))
            arec["t"] = round(time.time() - ta, 2)
            res["arms"][arm] = arec
    except Exception as exc:  # noqa: BLE001
        res["status"] = "error"
        res["error"] = f"{type(exc).__name__}: {exc}"
        res["traceback"] = traceback.format_exc()[-3000:]
    res["t_total"] = round(time.time() - t0, 2)
    import resource
    res["maxrss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    atomic_json(res, os.path.join(out_dir, "rows", f"{gid}.json"))
    return gid, res["status"], res["t_total"], res.get("error", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    G.check_pins()
    plan = json.load(open(args.plan))
    plan_dir = os.path.dirname(os.path.abspath(args.plan))
    os.makedirs(os.path.join(args.out, "rows"), exist_ok=True)
    os.makedirs(os.path.join(args.out, "models"), exist_ok=True)
    orgs = plan["organisms"]
    gids = sorted(orgs, key=lambda g: (orgs[g]["template"] != "archaea", g))
    if args.only:
        gids = [g for g in gids if g in set(args.only)]
    def done(g):
        path = os.path.join(args.out, "rows", f"{g}.json")
        if not os.path.exists(path):
            return False
        try:
            return json.load(open(path)).get("status") == "ok"
        except Exception:
            return False
    gids = [g for g in gids if not done(g)]
    if args.limit:
        gids = gids[:args.limit]
    print(f"{len(gids)} organisms to run, {args.workers} workers", flush=True)
    jobs = [{"plan_dir": plan_dir, "out": args.out, "gid": g, "org": orgs[g]} for g in gids]
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    n = 0
    # concurrent.futures' max_tasks_per_child hangs on 3.12 once the first workers retire
    # (the pilot stopped after workers x tasks rows); multiprocessing.Pool recycles reliably
    with ctx.Pool(args.workers, maxtasksperchild=1) as pool:
        for gid, st, tt, err in pool.imap_unordered(run_org, jobs):
            n += 1
            print(time.strftime("%H:%M:%S"), f"{n}/{len(jobs)}", gid, st, tt, err, flush=True)


if __name__ == "__main__":
    main()
