#!/usr/bin/env python
"""Panel-10k stage 3 (PANEL10K_DESIGN.md): build every distinct model of units.json.

One record per unit (template, function set; a unit with 'fnset' (units_vote.json, p10k_vote.py)
reads its consensus-vote function set from that file, any other unit is the union of its reps): run_models.build_model unchanged (draft -> ATP
correction -> gapfill on glucose -> gates, Biolog, ATP vectors), then pFBA on glucose and the
complete medium where the model grows, each solve starting from a reset Gurobi model
(solver.problem.reset(): no warm start, so the vertex pFBA returns among its alternate optima does
not depend on what was solved before; PANEL10K_DESIGN.md "pFBA protocol"). FVA and the prFBA
objective readouts are not computed (the summary's readouts do not use them). The cobra model is
stored (models/<unit>.json.gz) so later readouts need no rebuild.
  --phase truth  units that are some organism's truth model
  --phase arms   every other unit used by at least one organism whose truth passes the gates
  --shard i/N    this host's share (sha256 of the unit id), so TF or poplar can take shards
Resumable: a unit whose record exists with status ok is skipped. Run under the pins
(PYTHONPATH=<ModelSEEDpy-c2e31a0>). Output: data/panel10k/models/<unit>.json.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gf_core as G  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "data", "panel10k")
MEDIA = ("glucose", "complete")


def build_unit(job):
    import run_models as RM
    G.worker_init()
    uid, u, out = job
    t0 = time.time()
    res = {"unit": uid, "template": u["template"], "digest": u["digest"], "status": "ok"}
    try:
        if u.get("fnset"):   # a vote (or union-fallback) set from p10k_vote.py: p = 1 (the model
            import gzip      # depends on the function set only; weights are feature probabilities)
            with gzip.open(os.path.join(OUT, u["fnset"]), "rt") as fh:
                w = {f: 1.0 for f in fh.read().split("\n") if f}
            res["content"] = u.get("content")
        else:
            fsets = {g: G.function_set(G.source_genome(g)) for g in u["reps"]}
            w = G.kn_weights(u["reps"], fsets)
        assert G.fn_digest(set(w)) == u["digest"], "function set digest drift"
        mdl, _fp, rec = RM.build_model(w, u["template"], G.safe_id(u["template"], u["digest"]), "glucose")
        tab = RM.media_table()
        grow = RM.growing_media(rec)
        t = time.time()
        rec["pfba"] = {}
        for m in MEDIA:
            if m not in grow:
                continue
            mdl.solver.problem.reset()
            g, fl, ex = G.pfba_fluxes(mdl, tab[m])
            if g > 0:
                rec["pfba"][m] = {"growth": round(g, 6),
                                  "internal": {r: v for r, v in fl.items() if r[:3] == "rxn"},
                                  "exchange": ex}
        rec["pfba_protocol"] = "reset-before-each; media glucose, complete"
        rec["t"]["pfba"] = round(time.time() - t, 2)
        import cobra
        import gzip
        mp_ = os.path.join(out, f"{uid}.json.gz")
        with gzip.open(f"{mp_}.{os.getpid()}.tmp", "wt") as fh:
            json.dump(cobra.io.model_to_dict(mdl), fh)
        os.replace(f"{mp_}.{os.getpid()}.tmp", mp_)
        rec["t"]["model_total"] = round(time.time() - t0, 2)
        res["record"] = rec
    except Exception as exc:  # noqa: BLE001
        res["status"] = "error"
        res["error"] = f"{type(exc).__name__}: {exc}"
        res["traceback"] = traceback.format_exc()[-3000:]
    import resource
    res["maxrss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    res["t_total"] = round(time.time() - t0, 2)
    p = os.path.join(out, f"{uid}.json")
    with open(f"{p}.{os.getpid()}.tmp", "w") as fh:
        json.dump(res, fh)
    os.replace(f"{p}.{os.getpid()}.tmp", p)
    return uid, res["status"], res["t_total"], res.get("error", "")


def done(out, uid):
    try:
        return json.load(open(os.path.join(out, f"{uid}.json"))).get("status") == "ok"
    except Exception:  # noqa: BLE001
        return False


def scoreable_truths(units, out):
    import score as S
    ok = set()
    for uid, u in units.items():
        if not u["truth_of"]:
            continue
        try:
            r = json.load(open(os.path.join(out, f"{uid}.json")))
        except FileNotFoundError:
            continue
        if r.get("status") == "ok" and S.model_gates(r["record"])[0]:
            ok |= set(u["truth_of"])
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=("truth", "arms"), required=True)
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--out", default=os.path.join(OUT, "models"))
    ap.add_argument("--units", default=os.path.join(OUT, "units.json"))
    ap.add_argument("--maxtasks", type=int, default=10, help="models per worker before it is replaced "
                    "(bounds the worker's memory growth; 40 reached ~2.8 GB per worker)")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    G.check_pins()
    os.makedirs(args.out, exist_ok=True)
    units = json.load(open(args.units))
    i, n = (int(x) for x in args.shard.split("/"))
    mine = {k for k in units if int(hashlib.sha256(k.encode()).hexdigest(), 16) % n == i}
    if args.phase == "truth":
        todo = [k for k in units if units[k]["truth_of"]]
    else:
        ok = scoreable_truths(units, args.out)
        n_truth = sum(1 for u in units.values() if u["truth_of"])
        print(f"scoreable truths: {len(ok)} organisms", flush=True)
        todo = [k for k, u in units.items() if not u["truth_of"]
                and any(g in ok for g, _arm in u["cells"])]
        assert n_truth, "no truth units"
    todo = sorted(k for k in todo if k in mine and not done(args.out, k))
    if args.only:
        todo = [k for k in todo if k in set(args.only)]
    if args.limit:
        todo = todo[:args.limit]
    print(f"{args.phase}: {len(todo)} units to build on shard {args.shard}, {args.workers} workers",
          flush=True)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    t0, k, nerr = time.time(), 0, 0
    with ctx.Pool(args.workers, maxtasksperchild=args.maxtasks) as pool:
        for uid, st, tt, err in pool.imap_unordered(build_unit, [(x, units[x], args.out) for x in todo]):
            k += 1
            nerr += st != "ok"
            if k % 50 == 0 or st != "ok" or k == len(todo):
                el = time.time() - t0
                print(time.strftime("%H:%M:%S"), f"{k}/{len(todo)} {uid} {st} {tt}s errors={nerr} "
                      f"eta={el / k * (len(todo) - k) / 3600:.1f}h", err[:200], flush=True)


if __name__ == "__main__":
    main()
