#!/usr/bin/env python
"""Stage A: the ATP-from-nothing loop in every gated panel-10k truth model.

For each saved truth model that fails phenotype_arm.sanity_gate (ATPM from water and protons):
  1. minimal-flux loop: ATPM_c0 fixed at 1 on water + protons, minimise total |flux| (cobra pfba
     on the ATPM objective); every internal reaction with its direction;
  2. origin of each loop reaction: 'new' (added by the glucose gapfill), 'reversed' (opened by it),
     'draft_gene' (draft, with a gene), 'draft_free' (draft, no gene: universal/spontaneous);
  3. single cuts: loop directions whose blocking alone takes ATP on water + protons to 0;
  4. drains: any DM_/SK_ reaction that can import.
Read-only on data/panel10k. Run under the pins:
  PYTHONPATH=~/Documents/ModelSEEDpy-c2e31a0 python loop_census.py --workers 20
Writes data/loop_census.jsonl (one line per model; resumable)."""
import argparse
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
P10K = os.path.join(HERE, "..", "data", "panel10k")
EMPTY = {"cpd00001": (-100.0, 100.0), "cpd00067": (-100.0, 100.0)}


def load(uid):
    import cobra
    with gzip.open(os.path.join(P10K, "models", f"{uid}.json.gz"), "rt") as fh:
        m = cobra.io.model_from_dict(json.load(fh))
    m.solver = "gurobi"
    m.solver.problem.Params.Threads = 1
    m.solver.problem.Params.OutputFlag = 0
    return m


def prep_empty(m, pa):
    from modelseedpy.core.msbuilder import MSBuilder
    pa.ensure_exchanges(m, {"cpd00001", "cpd00067"})
    if "ATPM_c0" not in m.reactions:
        MSBuilder.add_atpm(m)
    m.objective = "ATPM_c0"
    pa.set_media_bounds(m, EMPTY)


def atp(m):
    v = m.slim_optimize()
    return 0.0 if (v is None or v != v) else float(v)


def one(uid):
    import cobra
    import gf_core  # noqa: F401  (path setup)
    import phenotype_arm as pa
    try:
        rec = json.load(open(os.path.join(P10K, "models", f"{uid}.json")))["record"]
        m = load(uid)
        gate = pa.sanity_gate(m)
        prep_empty(m, pa)
        tot = atp(m)
        new = {x + "0" for x in rec["gapfill"]["new_rxn"]}
        rev = set(rec["gapfill"]["reversed_applied"])
        out = {"unit": uid, "template": uid.split("_")[0], "stored_atp": rec["sanity_gate"]["empty_atp"],
               "atp": tot, "bio": gate["empty_biomass"]}
        out["open_drains"] = [r.id for r in m.reactions if r.id[:3] in ("DM_", "SK_") and r.lower_bound < 0]
        with m:
            m.reactions.ATPM_c0.lower_bound = min(1.0, tot * 0.5)
            m.reactions.ATPM_c0.upper_bound = min(1.0, tot * 0.5)
            sol = cobra.flux_analysis.pfba(m, fraction_of_optimum=0.0)
            fl = {r: x for r, x in sol.fluxes.items() if abs(x) > 1e-7}
        loop = []
        for r, x in fl.items():
            if r.startswith("EX_") or r == "ATPM_c0":
                continue
            rx = m.reactions.get_by_id(r)
            org = ("new" if r in new else "reversed" if r in rev else
                   "draft_gene" if rx.genes else "draft_free")
            loop.append([r, ">" if x > 0 else "<", round(x, 5), org])
        out["loop"] = sorted(loop)
        out["exchange"] = {r: round(x, 5) for r, x in fl.items() if r.startswith("EX_")}
        cuts = []
        for r, d, _x, org in loop:
            rx = m.reactions.get_by_id(r)
            b = rx.bounds
            rx.bounds = (b[0], 0.0) if d == ">" else (0.0, b[1])
            if rx.lower_bound > rx.upper_bound:
                rx.bounds = (0.0, 0.0)
            if atp(m) < 1e-6:
                cuts.append([r, d, org])
            rx.bounds = b
        out["single_cuts"] = sorted(cuts)
        return out
    except Exception as exc:  # noqa: BLE001
        import traceback
        return {"unit": uid, "error": f"{type(exc).__name__}: {exc}", "tb": traceback.format_exc()[-1500:]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=20)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--out", default=os.path.join(HERE, "data", "loop_census.jsonl"))
    a = ap.parse_args()
    units = json.load(open(os.path.join(P10K, "units.json")))
    tr = sorted(k for k, u in units.items() if u["truth_of"])
    done = set()
    if os.path.exists(a.out):
        done = {json.loads(l)["unit"] for l in open(a.out)}
    gated = []
    for k in tr:
        r = json.load(open(os.path.join(P10K, "models", f"{k}.json")))["record"]
        if not r["sanity_gate"]["pass"]:
            gated.append(k)
    print(len(tr), "truth,", len(gated), "gated,", len(done), "done", flush=True)
    todo = [k for k in gated if k not in done][:a.limit]
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=40) as pool, open(a.out, "a") as fh:
        for i, r in enumerate(pool.imap_unordered(one, todo), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            if i % 100 == 0 or "error" in r:
                print(i, len(todo), r.get("error", ""), flush=True)


if __name__ == "__main__":
    main()
