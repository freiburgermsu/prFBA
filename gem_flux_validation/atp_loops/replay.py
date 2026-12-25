#!/usr/bin/env python
"""Stage B: instrumented replay of the panel build for one unit.

Rebuilds the draft and the ATP correction exactly as run_models.build_model (gf_core), then runs
gf_core.gapfill with MSModelUtil.reaction_expansion_test wrapped to record every filter call:
what was offered, what was blocked (gapfill candidate / draft reaction / ATPM), and the stale
`test_objective` used by the change tests. Then tests ATP on water + protons at each stage:
  base      ATP-corrected genome-scale draft
  gfmodel   the gapfiller's own model with every unused candidate knocked out (what its final
            test saw)
  final     the delivered model (must equal the stored gate)
  final+blocks  the delivered model with the draft directions the prefilter blocked also blocked
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import gf_core as G  # noqa: E402

P10K = os.path.join(HERE, "..", "data", "panel10k")
_U = {}


def units():
    if not _U:
        _U.update(json.load(open(os.path.join(P10K, "units.json"))))
    return _U


def draft(uid, u):
    fsets = {g: G.function_set(G.source_genome(g)) for g in u["reps"]}
    w = G.kn_weights(u["reps"], fsets)
    assert G.fn_digest(set(w)) == u["digest"], "function set digest drift"
    base, _p = G.build_draft(w, u["template"], G.safe_id(u["template"], u["digest"]))
    return base


def empty_atp(m, pa):
    return pa.sanity_gate(m)["empty_atp"]


def replay(uid):
    G.worker_init()
    pa = G._W["pa"]
    u = units()[uid]
    t0 = time.time()
    base = draft(uid, u)
    _cv, sel, tests, _n = G.atp_correct(base, u["template"])
    out = {"unit": uid, "template": u["template"], "selected_media": sel,
           "tests": [[t["media"].id, t["threshold"]] for t in tests],
           "base_atp": empty_atp(base.copy(), pa)}
    from modelseedpy.core.msmodelutl import MSModelUtil
    from modelseedpy import MSGapfill
    calls, held = [], {}
    orig = MSModelUtil.reaction_expansion_test
    base_ids = {r.id for r in base.reactions}

    def wrapped(self, reaction_list, condition_list, *a, **k):
        n = len(reaction_list)
        atpm_offered = any(x[0].id.startswith("ATPM") for x in reaction_list)
        chg = [bool(c.get("change")) for c in condition_list]
        stale = self.test_objective
        res = orig(self, reaction_list, condition_list, *a, **k)
        calls.append({"n_offered": n, "atpm_offered": atpm_offered, "change": any(chg),
                      "test_objective_before": stale,
                      "blocked": None if res is None else
                      [[x[0].id, x[1], "draft" if x[0].id in base_ids else "candidate",
                        bool(x[0].genes)] for x in res]})
        return res

    orig_init = MSGapfill.__init__

    def init(self, *a, **k):
        orig_init(self, *a, **k)
        held["gf"] = self

    MSModelUtil.reaction_expansion_test, MSGapfill.__init__ = wrapped, init
    try:
        tmpl = u["template"]
        mdl, gfb = G.gapfill(base, tmpl, tests, G.gapfill_medium("glucose")[0])
    finally:
        MSModelUtil.reaction_expansion_test, MSGapfill.__init__ = orig, orig_init
    stored = json.load(open(os.path.join(P10K, "models", f"{uid}.json")))["record"]
    out["same_solution"] = (gfb["new_rxn"] == stored["gapfill"]["new_rxn"]
                            and gfb["reversed_applied"] == stored["gapfill"]["reversed_applied"])
    out["stored_atp"] = stored["sanity_gate"]["empty_atp"]
    out["calls"] = calls
    blocked = [b for c in calls for b in (c["blocked"] or [])]
    out["atpm_blocked"] = any(b[0].startswith("ATPM") for b in blocked)
    pre = [b for c in calls if not c["change"] for b in (c["blocked"] or [])]
    dr = sorted({(b[0], b[1]) for b in pre if b[2] == "draft"})
    out["draft_blocked"] = [list(x) + [bool(base.reactions.get_by_id(x[0]).genes)] for x in dr]
    out["n_candidate_blocked"] = sum(1 for b in pre if b[2] == "candidate")
    # directions still closed in the gapfiller's model that the delivered model leaves open
    gfm = held["gf"].gfmodel
    diff = []
    for r in mdl.reactions:
        if r.id in gfm.reactions and not r.id.startswith(("EX_", "ATPM")):
            g = gfm.reactions.get_by_id(r.id)
            if r.upper_bound > 0 and g.upper_bound <= 0:
                diff.append([r.id, ">", bool(r.genes)])
            if r.lower_bound < 0 and g.lower_bound >= 0:
                diff.append([r.id, "<", bool(r.genes)])
    out["open_in_delivered_only"] = diff
    out["final_atp"] = empty_atp(mdl, pa)
    out["growth"] = G.growth_on(mdl, G._W["glucose"][0])
    with mdl:
        for rid, d, _g in diff:
            r = mdl.reactions.get_by_id(rid)
            if d == ">":
                r.upper_bound = 0
            else:
                r.lower_bound = 0
        out["final_atp_blocks_applied"] = empty_atp(mdl, pa)
        out["growth_blocks_applied"] = G.growth_on(mdl, G._W["glucose"][0])
    out["t"] = round(time.time() - t0, 1)
    return out


def safe(uid):
    try:
        return replay(uid)
    except Exception as exc:  # noqa: BLE001
        import traceback
        return {"unit": uid, "error": f"{type(exc).__name__}: {exc}", "tb": traceback.format_exc()[-2500:]}


if __name__ == "__main__":
    import argparse
    import multiprocessing as mp
    ap = argparse.ArgumentParser()
    ap.add_argument("--units", required=True, help="file, one unit id per line")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()
    G.check_pins()
    done = {json.loads(l)["unit"] for l in open(a.out)} if os.path.exists(a.out) else set()
    todo = [x for x in open(a.units).read().split() if x not in done]
    with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=8) as pool, open(a.out, "a") as fh:
        for i, r in enumerate(pool.imap_unordered(safe, todo), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(i, len(todo), r["unit"], r.get("t"), r.get("error", ""), flush=True)
