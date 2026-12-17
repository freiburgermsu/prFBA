#!/usr/bin/env python
"""PGFam-set fetching for the vote gene-capture gate (pre-declared fetch rule, see
/mnt/hot/prfba_taxfold_runs/vote_gates/GENECAP_GATE_PREDECLARE.md "PGFam sets and the fetch rule").

  --time   : take the vote neighbours absent from the shared cache (missing_fetchoff.json of the
             fetch-off pass, N distinct), fetch the first 200 in md5(genome id) order with
             prefetch_gene_families.fetch_pgfams (BV-BRC PATRIC annotation only) at 16 threads,
             time it, and write fetch_decision.json: rate, N / rate, and the decision (fetch off
             if N / rate > 2 h). The fetched sets go to the private side file.
  --all    : fetch every remaining absent genome into the side file (only after a 'fetch'
             decision). Failed fetches stay absent (never stored as []).

The side file (OUT/pgfam_side.json, {genome_id: [PGFam ids]}) is private; the shared
bvbrc_cache/genome_gene_families.json is never written.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

WT = "/home/freiburger/Documents/prFBA-vote"
sys.path.insert(0, WT)
import prefetch_gene_families as PF  # noqa: E402

assert os.path.realpath(PF.__file__).startswith(WT + os.sep), PF.__file__
THREADS = 16
N_TIME = 200
BUDGET_S = 2 * 3600


def log(m):
    print("[vote-fetch %s] %s" % (time.strftime("%H:%M:%S"), m), flush=True)


def md5(g):
    return hashlib.md5(str(g).encode()).hexdigest()


def load_side(path):
    return json.load(open(path)) if os.path.exists(path) else {}


def save_side(side, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(side, f)
    os.replace(tmp, path)


def fetch(gids, side, path, save_every=500):
    got, err, errs = 0, 0, {}

    def one(g):
        try:
            return g, PF.fetch_pgfams(g), None
        except Exception as exc:  # noqa: BLE001
            return g, None, "%s: %s" % (type(exc).__name__, str(exc)[:160])
    t0 = time.time()
    with ThreadPoolExecutor(THREADS) as ex:
        for i, (g, fams, e) in enumerate(ex.map(one, gids), 1):
            if fams is None:
                err += 1
                errs[g] = e
            else:
                side[g] = fams
                got += 1
            if i % save_every == 0:
                save_side(side, path)
                el = time.time() - t0
                log("  %d/%d fetched (err %d) %.2f/s, eta %.0f min"
                    % (i, len(gids), err, i / el, (len(gids) - i) / (i / el) / 60))
    save_side(side, path)
    return got, err, errs, time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--time", action="store_true")
    g.add_argument("--all", action="store_true")
    args = ap.parse_args()
    miss = json.load(open(os.path.join(args.out, "missing_fetchoff.json")))
    gids = [x[0] for x in miss["genomes"]]
    N = len(gids)
    side_path = os.path.join(args.out, "pgfam_side.json")
    side = load_side(side_path)
    dec_path = os.path.join(args.out, "fetch_decision.json")
    if args.time:
        order = sorted(gids, key=md5)[:N_TIME]
        todo = [x for x in order if x not in side]
        log("N = %d absent vote neighbours; timing %d fetches at %d threads" % (N, len(todo), THREADS))
        got, err, errs, el = fetch(todo, side, side_path, save_every=50)
        rate = len(todo) / el if el > 0 else float("inf")
        proj = N / rate if rate > 0 else float("inf")
        dec = {"N_absent_vote_neighbours": N, "n_timed": len(todo), "fetched": got, "errors": err,
               "error_examples": dict(list(errs.items())[:10]), "seconds": round(el, 1),
               "rate_genomes_per_s": round(rate, 3), "projected_hours_all": round(proj / 3600, 3),
               "budget_hours": BUDGET_S / 3600, "threads": THREADS,
               "decision": "fetch" if proj <= BUDGET_S else "fetch_off",
               "rule": "fetch off if N / rate > 2 h (pre-declared)",
               "decided": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
        json.dump(dec, open(dec_path, "w"), indent=1)
        log("decision: %s" % json.dumps(dec))
    else:
        dec = json.load(open(dec_path))
        if dec["decision"] != "fetch":
            raise SystemExit("fetch decision is %r; not fetching" % dec["decision"])
        todo = [x for x in gids if x not in side]
        log("fetching %d remaining of %d into %s" % (len(todo), N, side_path))
        got, err, errs, el = fetch(todo, side, side_path)
        dec["all"] = {"remaining": len(todo), "fetched": got, "errors": err,
                      "error_examples": dict(list(errs.items())[:20]), "seconds": round(el, 1),
                      "side_genomes": len(side),
                      "side_empty_sets": sum(1 for v in side.values() if not v),
                      "finished": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
        json.dump(dec, open(dec_path, "w"), indent=1)
        json.dump(errs, open(os.path.join(args.out, "fetch_errors.json"), "w"), indent=1)
        log("done: %s" % json.dumps(dec["all"]))


if __name__ == "__main__":
    main()
