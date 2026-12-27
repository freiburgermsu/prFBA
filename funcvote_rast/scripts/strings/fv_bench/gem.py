#!/usr/bin/env python
"""Metabolic models of the PGFam, string and role votes against the organism's own model: the 200
organisms of gem_flux_validation/data/main/plan.json, full-length 16S (fl) and V4 (v4) queries, the
organism itself and its species id excluded, neighbours as consensus/flux_gem.py stage_hoods.

  gem.py prep  [--only GID ...] [--workers 8]      votes and function sets        -> out/gem/plan.json, sets/
  gem.py run   [--setup repaired|historical|p10kfix] [--mode whole split] [--only GID ...] [--workers 12]
                                                   one model per distinct set     -> out/gem/<setup>/units/
  gem.py score [--setup ...] [--mode ...]          score.py's own functions        -> out/gem/<setup>/summary.json, cells_<mode>.csv
Modes  whole  one feature per function string, as the builder gets them today; a multi-function string
              matches no template role, in the truth model as in the arms.
       split  one feature per single function (function_maps.split_role), truth and arms alike.
       The role arm emits single functions in both modes, so its set is the same in both.
Setups repaired    ModelSEEDpy-c2e31a0-gfcand + atp_loops/resolve_patch apply() + apply_tolerance() (arm A8)
       historical  ModelSEEDpy-c2e31a0, whose gapfiller lets some models make ATP from nothing
       p10kfix     ModelSEEDpy-p10kfix: the same three repairs, committed, plus a faster expansion test
A model is run_models.build_model's, plus: pFBA on every medium where it grows, the Gurobi model reset
before each; FVA on glucose; and prFBA on glucose with p = 1 (score.py's two_tier) and with the vote's
own weight shares as p (score.py's 'shipped' slot; not E3, which has no role-keyed run here).
Resumable per model. CPU only: gapfilling and ATP correction have no GPU path."""
import argparse
import csv
import gzip
import json
import os
import random
import sys
import time
import traceback

import common as C
from common import log

GFV = os.path.join(C.REPO, "gem_flux_validation")
PLAN = os.path.join(GFV, "data", "main", "plan.json")
RECORDS = os.path.join(C.CONS, "work", "gemflux_records.json")
OUT = os.path.join(C.OUT, "gem")
REG = {"fl": ("FullLength16S", "s16_fl_excl"), "v4": ("V4", "s16_v4_excl")}
MODES = ("whole", "split")
SETUPS = {"repaired": "ModelSEEDpy-c2e31a0-gfcand", "historical": "ModelSEEDpy-c2e31a0", "p10kfix": "ModelSEEDpy-p10kfix"}
SCORED = [f"{a}_{r}" for r in REG for a in C.ARMS]


def setup(which):
    """The model code under one ModelSEEDpy; call before anything imports modelseedpy. -> gf_core"""
    msp = os.path.join(C.DOCS, SETUPS[which])
    for p in (os.path.join(GFV, "scripts"), msp):
        if p in sys.path:
            sys.path.remove(p)
        sys.path.insert(0, p)
    import gf_core as G
    G.PINS["modelseedpy"] = msp
    G.check_pins()
    if which == "repaired":
        sys.path.append(os.path.join(GFV, "atp_loops"))
        import resolve_patch
        from modelseedpy.fbapkg.gapfillingpkg import GapfillingPkg
        if GapfillingPkg.run_test_conditions is not resolve_patch.run_test_conditions:
            resolve_patch.apply()
            resolve_patch.apply_tolerance()
    return G


# ---------------------------------------------------------------- prep
def prep(a):
    E = C.ec_run()
    sys.path.insert(0, os.path.join(GFV, "scripts"))
    import gf_core as G                                   # fn_digest only; no modelseedpy
    plan = json.load(open(PLAN))["organisms"]
    recs = json.load(open(RECORDS))
    if a.only:
        plan = {g: plan[g] for g in a.only}
    hoods, need = {}, set(plan)
    for gid, o in plan.items():
        for reg, (rname, arm) in REG.items():
            rec = recs[f"{gid}__{rname}"]
            rec["asv_len"] = int(float(rec["asv_len"]))
            reps = [str(r) for r in o["arms"][arm]["reps"]]
            info = {}
            nb = [(str(g), float(w)) for g, w in E.PE.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False, info=info)]
            bad = [g for g, _ in nb if g == gid or g.split(".")[0] == gid.split(".")[0]]
            if bad or not nb:
                raise RuntimeError(f"{gid} {reg}: {len(nb)} neighbours, self or same taxon among them: {bad}")
            hoods[gid, reg] = (nb, reps, bool(info.get("fallback_reps")))
            need |= {g for g, _ in nb} | set(reps)
    D = C.Data(need, a.workers)
    orgs, units = {}, {}
    os.makedirs(os.path.join(OUT, "sets"), exist_ok=True)

    def unit(tk, fns, single):
        """Register one function set (with its p) as a model; -> what an arm needs to find it again.
        The builder matches normalised roles, so sets of single functions are the same model when
        their role keys are: spelling variants must not give two builds (alternate gapfill optima)."""
        by = {(C.F.normalize_role(f) if single else f): (f, float(p)) for f, p in fns.items()}
        if len(by) != len(fns):
            raise RuntimeError("two functions of one set share a role key")
        keys = sorted(by)
        uid = f"{tk}_{'role' if single else 'string'}_{G.fn_digest(keys)}"
        u = units.setdefault(uid, {"template": tk, "functions": [by[k][0] for k in keys], "weights": {}})
        p = [round(by[k][1], 9) for k in keys]
        wid = None                                        # every p = 1: the two-tier solve is the weighted one
        if any(x != 1.0 for x in p):
            wid = G.fn_digest(f"{i}:{x}" for i, x in enumerate(p))
            u["weights"][wid] = p
        return {"unit": uid, "weights": wid, "n_functions": len(keys)}
    for gid, o in plan.items():
        tk = o["template"]
        truth = dict.fromkeys(D.st.to_names("string", D.ids["string"][gid]), 1.0)
        fns = {"truth": truth}
        for reg in REG:
            nb, reps, _ = hoods[gid, reg]
            for arm in C.ARMS:
                fns[f"{arm}_{reg}"] = D.functions(arm, nb, reps)
                if not fns[f"{arm}_{reg}"]:
                    raise RuntimeError(f"{gid} {arm}_{reg}: the vote is empty")
        stored = json.load(open(os.path.join(C.CONS, "work", "flux_gem", "genomes", f"{gid}.json")))
        orgs[gid] = {"template": tk, "modes": {"whole": {k: unit(tk, f, k.startswith("role_")) for k, f in fns.items()},
                                               "split": {k: unit(tk, C.split_functions(f), True) for k, f in fns.items()}},
                     "pgfam_set_equals_2026-12-11": {r: G.fn_digest(fns[f"pgfam_{r}"]) == stored[r]["cons_digest"] for r in REG},
                     "truth_set_equals_main_run": G.fn_digest(truth) == o["arms"]["truth"]["fn_digest"],
                     "n_neighbours": {r: len(hoods[gid, r][0]) for r in REG}, "neighbours_are_the_selected": {r: hoods[gid, r][2] for r in REG}}
    for uid, u in units.items():
        p = os.path.join(OUT, "sets", f"{uid}.json.gz")
        tmp = f"{p}.{os.getpid()}.tmp"                    # two preps may run at once (one per setup)
        with gzip.open(tmp, "wt") as fh:
            json.dump(u, fh)
        os.replace(tmp, p)
    n = sum(len(m) for o in orgs.values() for m in o["modes"].values())
    C.dump({"organisms": orgs, "n_units": len(units), "n_arm_models": n, "store": D.provenance(), "written": time.strftime("%F %T %Z")}, os.path.join(OUT, "plan.json"))
    log(f"{len(orgs)} organisms, {n} arm models, {len(units)} distinct; truth set equals the main run's for "
        f"{sum(o['truth_set_equals_main_run'] for o in orgs.values())}, PGFam-vote set the 2026-12-11 run's for "
        f"{sum(sum(o['pgfam_set_equals_2026-12-11'].values()) for o in orgs.values())} of {2 * len(orgs)}")


# ---------------------------------------------------------------- run
def upath(which, uid):
    return os.path.join(OUT, which, "units", f"{uid}.json.gz")


def load_unit(which, uid):
    """The stored record of a model, or None when it is missing or unreadable."""
    try:
        with gzip.open(upath(which, uid), "rt") as fh:
            return json.load(fh)
    except (OSError, EOFError, ValueError):
        return None


def finished(which, uid, weights):
    """True when a model is built and holds a prFBA solve for every weight set the plan asks of it.
    The unit id covers the functions only: a new prep, or one over more organisms, can add weights."""
    r = load_unit(which, uid) or {}
    return r.get("status") == "ok" and (r["record"]["growth"]["glucose"] <= 0 or weights <= set(r["record"]["prfba"]))


def build(job):
    which, uid = job
    t0 = time.time()
    res = {"unit": uid, "setup": which, "status": "ok"}
    try:
        G = setup(which)
        import run_models as RM
        G.worker_init()
        with gzip.open(os.path.join(OUT, "sets", f"{uid}.json.gz"), "rt") as fh:
            u = json.load(fh)
        fns, tk = u["functions"], u["template"]
        mid = G.safe_id(uid)
        order = sorted(range(len(fns)), key=fns.__getitem__)      # gf_core.msgenome numbers features in this order
        mdl, _, rec = RM.build_model(dict.fromkeys(fns, 1.0), tk, mid, "glucose")
        tab = RM.media_table()
        t = time.time()
        rec["pfba"] = {}
        for m in sorted(RM.growing_media(rec)):
            mdl.solver.problem.reset()
            rec["pfba"].update(RM.flux_block(mdl, [m], tab))
        rec["t"]["pfba"] = round(time.time() - t, 2)
        t = time.time()
        mdl.solver.problem.reset()
        rec["fva_glucose"] = G.fva_ranges(mdl, tab["glucose"], [r.id for r in mdl.reactions if r.id[:3] == "rxn"], frac=RM.FVA_FRAC)
        rec["t"]["fva"] = round(time.time() - t, 2)
        t = time.time()
        rec["prfba"] = {}
        if rec["growth"]["glucose"] > 0:
            for w, p in {"two_tier": [1.0] * len(fns), **u["weights"]}.items():
                fp = {f"{mid}_{i}": p[j] for i, j in enumerate(order)}
                missing = [g.id for g in mdl.genes if g.id not in fp]
                if missing:
                    raise RuntimeError(f"{len(missing)} model genes without a p, e.g. {missing[:3]}")
                rec["prfba"][w] = RM.prfba_fluxes(mdl, tab["glucose"], RM.rxn_probs(mdl, fp))
        rec["t"]["prfba"] = round(time.time() - t, 2)
        res["record"] = rec
    except Exception as exc:  # noqa: BLE001  (kept in the record; run retries it, score counts it)
        res.update(status="error", error=f"{type(exc).__name__}: {exc}", traceback=traceback.format_exc()[-3000:])
    import resource
    res.update(seconds=round(time.time() - t0, 1), maxrss_mb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024))
    p = upath(which, uid)
    with gzip.open(f"{p}.{os.getpid()}.tmp", "wt") as fh:
        json.dump(res, fh)
    os.replace(f"{p}.{os.getpid()}.tmp", p)
    return uid, res["status"], res["seconds"], res["maxrss_mb"], res.get("error", "")


def run(a):
    import multiprocessing as mp
    plan = json.load(open(os.path.join(OUT, "plan.json")))["organisms"]
    os.makedirs(os.path.join(OUT, a.setup, "units"), exist_ok=True)
    gids = sorted(a.only or plan)
    random.Random(C.SEED).shuffle(gids)                   # what is finished at any moment is a random sample
    want = {}
    for g in gids:
        for m in a.mode:
            for k in ["truth"] + SCORED:
                v = plan[g]["modes"][m][k]
                want.setdefault(v["unit"], set()).update({v["weights"]} - {None})
    todo = [u for u, w in want.items() if not finished(a.setup, u, w)]
    log(f"{a.setup}: {len(want)} models wanted, {len(todo)} to build, {a.workers} workers")
    t0, bad, mem = time.time(), 0, 0
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=4) as pool:
        for k, (uid, st, sec, mb, err) in enumerate(pool.imap_unordered(build, [(a.setup, u) for u in todo]), 1):
            bad, mem = bad + (st != "ok"), max(mem, mb)
            log(f"{k}/{len(todo)} {uid} {st} {sec} s, {mb} MB, errors {bad}, eta {(time.time() - t0) / k * (len(todo) - k) / 3600:.1f} h {err[:200]}")
    log(f"done: {len(todo) - bad} built, {bad} errors, peak {mem} MB per worker, {(time.time() - t0) / 60:.0f} min")


# ---------------------------------------------------------------- score
def score(a):
    sys.path.insert(0, os.path.join(GFV, "scripts"))
    import score as SC                                    # the harness's metrics, gates and statistics
    P = json.load(open(os.path.join(OUT, "plan.json")))
    S = {"setup": a.setup, "modelseedpy": SETUPS[a.setup], "store": P["store"], "modes": {}}
    for mode in a.mode:
        cells, status, gates, rss, sec = [], {}, {}, [], []
        for gid, o in P["organisms"].items():
            arms = o["modes"][mode]
            R = {k: load_unit(a.setup, v["unit"]) for k, v in arms.items()}
            rec = {k: r["record"] for k, r in R.items() if r and r["status"] == "ok"}
            stale = [k for k in rec if not finished(a.setup, arms[k]["unit"], {arms[k]["weights"]} - {None})]
            if stale:
                raise RuntimeError(f"{gid} {mode}: {stale} were built before the present plan's weights; run gem.py run again")
            for k, r in R.items():
                g = gates.setdefault(k, {"organisms": 0, "not_built": 0, "build_error": 0, "pass": 0, "gated": {}, "atp_from_nothing": 0, "biomass_from_nothing": 0, "prfba_not_optimal": 0})
                g["organisms"] += 1
                if k not in rec:
                    g["build_error" if r else "not_built"] += 1
                    continue
                rss.append(r["maxrss_mb"])
                sec.append(r["seconds"])
                x = rec[k]
                g["atp_from_nothing"] += x["sanity_gate"]["empty_atp"] >= SC.ATP or x["gs_atp"].get("empty", 0.0) > SC.ATP
                g["biomass_from_nothing"] += x["sanity_gate"]["empty_biomass"] >= SC.ATP
                g["prfba_not_optimal"] += any(v.get("status") != "optimal" for v in x["prfba"].values())      # score_cell leaves both prFBA readouts out
                ok, why = SC.model_gates(x)
                g["pass"] += ok
                if not ok:
                    g["gated"][why] = g["gated"].get(why, 0) + 1
            if "truth" not in rec:
                status[gid] = "truth not built"
                continue
            ok, why = SC.model_gates(rec["truth"])
            status[gid] = "ok" if ok else f"truth gated: {why}"
            if not ok:
                continue
            t_arm = {"prfba": {"two_tier": rec["truth"]["prfba"].get("two_tier", {})}}
            tg = {r.rsplit("_", 1)[0] for r in rec["truth"]["draft"]["gene_rxns"]}
            for k in SCORED:
                c = {"genome_id": gid, "arm": k, "template": o["template"], "n_functions": arms[k]["n_functions"],
                     "same_model_as_truth": arms[k]["unit"] == arms["truth"]["unit"]}
                if k not in rec:
                    cells.append({**c, "status": "not built"})
                    continue
                x = rec[k]
                ok, why = SC.model_gates(x)
                if not ok:
                    cells.append({**c, "status": f"gated: {why}"})
                    continue
                two = x["prfba"].get("two_tier", {})
                own = x["prfba"].get(arms[k]["weights"], {}) if arms[k]["weights"] else two
                new = {r.rsplit("_", 1)[0] for r in x["gapfill"]["new_rxn"]}
                cells.append({**c, "status": "ok", **SC.score_cell(rec["truth"], x, t_arm, {"prfba": {"shipped": own, "two_tier": two}}),
                              "gapfill_truth_share": len(new & tg) / len(new) if new else None})
        keys = list(dict.fromkeys(k for c in cells for k in c))
        path = os.path.join(OUT, a.setup, f"cells_{mode}.csv")
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(cells)
        skip = {"genome_id", "arm", "template", "status", "same_model_as_truth", "biolog_informative", "atp_core_gated", "atp_gs_gated", "biolog_pred_empty"}
        met = [k for k in keys if k not in skip]
        ok = [c for c in cells if c["status"] == "ok"]
        S["modes"][mode] = {
            "organisms": {s: list(status.values()).count(s) for s in sorted(set(status.values()))}, "gates_all_organisms": gates,
            "cells": {k: {s: sum(c["arm"] == k and c["status"] == s for c in cells) for s in sorted({c["status"] for c in cells})} for k in SCORED},
            "metrics": {k: {m: SC.describe([c.get(m) for c in ok if c["arm"] == k]) for m in met} for k in SCORED},
            "paired": {f"{x}_{r}-{y}_{r}": {m: SC.paired(cells, m, f"{x}_{r}", f"{y}_{r}") for m in met} for r in REG for x, y in C.CONTRASTS},
            "same_function_set": {f"{x}_{r}={y}_{r}": sum(o["modes"][mode][f"{x}_{r}"]["unit"] == o["modes"][mode][f"{y}_{r}"]["unit"] for o in P["organisms"].values())
                                  for r in REG for x, y in C.CONTRASTS},
            "seconds_per_model": SC.describe(sec), "maxrss_mb": max(rss, default=None)}
        log(f"{mode}: {S['modes'][mode]['organisms']}; {len(ok)} scored cells -> {path}")
    S["written"] = time.strftime("%F %T %Z")
    C.dump(S, os.path.join(OUT, a.setup, "summary.json"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=("prep", "run", "score"))
    ap.add_argument("--setup", choices=tuple(SETUPS), default="repaired")
    ap.add_argument("--mode", nargs="+", choices=MODES, default=list(MODES))
    ap.add_argument("--only", nargs="+", metavar="GID")
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args()
    {"prep": prep, "run": run, "score": score}[a.stage](a)
