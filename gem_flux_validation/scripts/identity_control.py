#!/usr/bin/env python
"""Identity control (DESIGN.md): rebuild the TRUTH model of 20 organisms from scratch, in a
fresh process each (and, as a check on state carried between builds in one worker, the
model the main-run worker built LAST for that organism), and require the main run's record to
be reproduced exactly: draft and final reaction sets, gapfill solution, auto-sinks (by id),
reversals, core and genome-scale ATP vectors, the growth value on each of the 329 Biolog media
and growth on glucose (to 1e-9; values are stored at 6 decimals). The record keeps the
gapfilled reactions' and sinks' ids, not their directions, so directions are checked only
through the growth and ATP values. A failure means degenerate optima or nondeterminism are inside every
comparison. Only organisms whose main-run row is status ok are drawn.

Output: <run>/identity_control.json
"""
import argparse
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gf_core as G  # noqa: E402


def last_built_arm(o):
    """The arm whose model the main-run worker built LAST (run_models order: truth, then the
    plan's arm order; a digest is built at its first arm), i.e. the build most exposed to any
    state left behind by earlier builds in the same process."""
    seen, last = set(), None
    for arm in ["truth"] + [a for a in o["arms"] if a != "truth"]:
        a = o["arms"][arm]
        if a["reps"] and a["fn_digest"] not in seen:
            seen.add(a["fn_digest"])
            last = arm
    return last


def rebuild(job):
    gid, o, arm = job["gid"], job["org"], job["arm"]
    try:
        G.worker_init()
        import run_models as RM
        a = o["arms"][arm]
        fsets = {g: G.function_set(G.source_genome(g)) for g in a["reps"]}
        w = RM.arm_weights(job["plan_dir"], a, a["reps"], fsets)
        mdl, _fp, rec = RM.build_model(w, o["template"],
                                       G.safe_id(o["template"], a["fn_digest"]), "glucose")
        return gid, arm, rec, None
    except Exception as e:  # recorded, so one failure cannot lose the other rebuilds
        return gid, arm, None, f"{type(e).__name__}: {e}"


def compare(a, b):
    diffs = []
    for key in (("draft", "rxns"), ("draft", "gene_rxns"), ("final", "rxns"),
                ("gapfill", "new_rxn"), ("gapfill", "sinks"), ("gapfill", "reversed_applied")):
        if a[key[0]][key[1]] != b[key[0]][key[1]]:
            diffs.append(".".join(key))
    for key in ("core_atp", "gs_atp"):
        if any(abs(a[key].get(k, 0.0) - b[key].get(k, 0.0)) > 1e-9
               for k in set(a[key]) | set(b[key])):
            diffs.append(key)
    for pre in set(a["biolog"]) | set(b["biolog"]):
        va, vb = a["biolog"].get(pre, {}), b["biolog"].get(pre, {})
        if any(abs(va.get(k, 0.0) - vb.get(k, 0.0)) > 1e-9 for k in set(va) | set(vb)):
            diffs.append(f"biolog.{pre}")
    if abs(a["growth"]["glucose"] - b["growth"]["glucose"]) > 1e-9:
        diffs.append("growth.glucose")
    return diffs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args()
    G.check_pins()
    plan = json.load(open(os.path.join(args.run, "plan.json")))
    have = {f[:-5] for f in os.listdir(os.path.join(args.run, "rows"))
            if f.endswith(".json")
            and json.load(open(os.path.join(args.run, "rows", f))).get("status") == "ok"}
    gids = sorted((g for g in plan["organisms"] if g in have),
                  key=lambda g: hashlib.sha256(f"gemflux-identity|{g}".encode()).hexdigest())
    gids = gids[:args.n]
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    plan_dir = os.path.abspath(args.run)
    jobs = []
    for g in gids:
        o = plan["organisms"][g]
        for arm in sorted({"truth", last_built_arm(o)}):
            jobs.append({"gid": g, "org": o, "arm": arm, "plan_dir": plan_dir})
    out = {}
    with ctx.Pool(args.workers, maxtasksperchild=1) as pool:
        for gid, arm, rec, err in pool.imap_unordered(rebuild, jobs):
            if err:
                out[f"{gid}|{arm}"] = {"identical": False, "diffs": [], "error": err}
                print(gid, arm, "ERROR", err, flush=True)
                continue
            row = json.load(open(os.path.join(args.run, "rows", f"{gid}.json")))
            stored = row["models"][plan["organisms"][gid]["arms"][arm]["fn_digest"]]
            d = compare(stored, rec)
            out[f"{gid}|{arm}"] = {"identical": not d, "diffs": d}
            print(gid, arm, "identical" if not d else d, flush=True)
    res = {"n": len(out), "n_identical": sum(1 for v in out.values() if v["identical"]),
           "organisms": out}
    json.dump(res, open(os.path.join(args.run, "identity_control.json"), "w"), indent=1)
    print(f"{res['n_identical']}/{res['n']} identical")


if __name__ == "__main__":
    main()
