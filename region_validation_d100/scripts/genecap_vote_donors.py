#!/usr/bin/env python
"""Donor subsample of the vote gene-capture gate (pre-declared, see
/mnt/hot/prfba_taxfold_runs/vote_gates/GENECAP_GATE_PREDECLARE.md "Donor subsample").

100 scored amplicons with n = 1 and 100 with n >= 2 (exclude_0.987 reference union cells with
outcome ok or pred_empty; lowest md5(key) per stratum) are re-selected exactly as the gate does
and run through consensus_vote.vote_content with REAL BV-BRC PATRIC genome dicts: reps and
carriers are read from the shared bvbrc_cache/kbase_genome_cache (read-only) or, when absent,
fetched by the port's consensus_vote.atomic_cache_loader (fast builder, PATRIC only) into the
private OUT/genome_dicts/. Reported: n_no_donor, fall-throughs, carriers unavailable, empty-vote
and F2-only cases, and F1 with P = the families with a donor next to the gate's primary
P = the voted families.

The genome dicts' pgfam_id strings are mapped to the store's int ids (the same vocabulary as the
PGFam sets), so the port's functions run unchanged on int-coded families.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import resource
import sys
import time
from collections import Counter, OrderedDict
from concurrent.futures import ThreadPoolExecutor

WT = "/home/freiburger/Documents/prFBA-vote"
WT_SCRIPTS = os.path.join(WT, "region_validation_d100", "scripts")
sys.path.insert(0, WT)
import pfunc_estimator as P  # noqa: E402
import select_references as SR  # noqa: E402
import consensus_vote as CV  # noqa: E402
import build_synthetic_genomes as BSG  # noqa: E402
sys.path.insert(0, WT_SCRIPTS)
import score_genecap as S  # noqa: E402
import pfunc_e3_panel_gate as EG  # noqa: E402
from _common import PATHS  # noqa: E402

import numpy as np  # noqa: E402

for _m in (P, CV, SR, BSG):
    assert os.path.realpath(_m.__file__).startswith(WT + os.sep), _m.__file__
assert S.SR is SR and CV.P is P and BSG.P is P

SHARED_DICTS = "/home/freiburger/Documents/prFBA/bvbrc_cache/kbase_genome_cache"
TAU = 0.987
MODE = "exclude_0.987"
PER_STRATUM = 100
WARM_THREADS = 8
BUDGET_S = 2 * 3600
LRU = 300


def log(m):
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576
    print("[vote-donors %s | maxrss %.1f GB] %s" % (time.strftime("%H:%M:%S"), rss, m), flush=True)


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def pick_keys():
    by = {"n1": [], "n2+": []}
    with open(PATHS.genecap_cells_csv) as fh:
        for r in csv.DictReader(fh):
            if r["self_mode"] != MODE or r["outcome"] not in ("ok", "pred_empty"):
                continue
            n = int(r["n_reps"])
            by["n1" if n == 1 else "n2+"].append(r["ampliconKey"])
    return {st: sorted(v, key=md5) for st, v in by.items()}


class Dicts:
    """gid -> slim int-coded genome dict {'features': [{'pgfam_id', 'functions'}]} or None.
    Shared cache read-only (load_source_genome: PATRIC filter); else the port's atomic loader
    into the private dir (fetch on)."""

    def __init__(self, vocab, private_dir, fetch=True):
        self.vocab = vocab
        self.private = CV.atomic_cache_loader(private_dir, "fast", fetch, BSG.load_source_genome,
                                              BSG.fetch_source_genome, log=log)
        self.private_dir = private_dir
        self.memo = OrderedDict()
        self.src = Counter()

    def shared_has(self, g):
        return os.path.exists(os.path.join(SHARED_DICTS, f"{g}.json"))

    def raw(self, g):
        p = os.path.join(SHARED_DICTS, f"{g}.json")
        if os.path.exists(p):
            try:
                gd = BSG.load_source_genome(p)
                self.src["shared"] += 1
                return gd
            except Exception as exc:  # noqa: BLE001
                log("shared dict %s unreadable (%s); private loader" % (g, type(exc).__name__))
        gd = self.private(g)
        self.src["private" if gd is not None else "unavailable"] += 1
        return gd

    def slim(self, gd):
        out = []
        for ft in gd.get("features", []):
            p = ft.get("pgfam_id")
            if p:
                p = self.vocab.get(p, p)     # unknown strings stay strings (never a store id)
            out.append({"pgfam_id": p, "functions": list(ft.get("functions") or [])})
        return {"id": gd.get("id"), "features": out}

    def __call__(self, g):
        g = str(g)
        if g in self.memo:
            self.memo.move_to_end(g)
            return self.memo[g]
        gd = self.raw(g)
        s = None if gd is None else self.slim(gd)
        self.memo[g] = s
        if len(self.memo) > LRU:
            self.memo.popitem(last=False)
        return s


def f1_of(T, Pset):
    t, p = len(T), len(Pset)
    i = len(T & Pset) if (t and p) else 0
    if not t:
        return float("nan")
    return 2 * i / (t + p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", default="fetchoff")
    ap.add_argument("--side", default=None)
    ap.add_argument("--per-stratum", type=int, default=PER_STRATUM)
    args = ap.parse_args()
    t_start = time.time()
    private_dir = os.path.join(args.out, "genome_dicts")
    os.makedirs(private_dir, exist_ok=True)
    keys = pick_keys()
    chosen = {st: v[:args.per_stratum] for st, v in keys.items()}
    want = {k: st for st, v in chosen.items() for k in v}
    log("subsample: %s" % {st: len(v) for st, v in chosen.items()})

    store = EG.IntStore()
    store.fill(PATHS.pgfam_cache)
    cache_keys = set(store.off)
    vstore, fetched = store, frozenset()
    if args.side:
        sys.path.insert(0, WT_SCRIPTS)
        import genecap_vote_gate as GV
        off, data, _n = GV.load_side(args.side, store.vocab)
        vstore = GV.SideStore(store, off, data)
        fetched = frozenset(off)
    sets = EG.LRUSets(store, maxsize=3000)
    vsets = EG.LRUSets(vstore, maxsize=3000) if vstore is not store else sets
    log("store loaded (%d genomes)" % len(store.off))

    # ---- re-select + vote (no dicts) for the chosen keys
    recs = {}
    for k, hr in EG.stream_items(PATHS.hits_json):
        if k in want:
            recs[k] = hr
            if len(recs) == len(want):
                break
    log("hit records: %d" % len(recs))
    pre = {}
    for k in sorted(recs, key=md5):
        hr = recs[k]
        src, region = S.split_key(k)
        tid = S._src_taxon_id(src)
        excl, _nr = S.exclude_self_record(hr, src, tid, TAU)
        sel = SR.select_representatives(excl, gene_provider=sets, knobs=S._select_knobs())
        cell = S.score_one(k, MODE, sel, src, tid, region, "", sets, cache_keys, available=True)
        nb = CV.vote_neighbours(sel)
        kept, kd = CV.keep_filter(nb, vsets, fetched)
        q, voted = CV.vote(kept, vsets) if kept else ({}, [])
        cs = CV.carriers(kept, vsets, voted) if voted else {}
        reps = S.selected_rep_gids(sel)
        warm = set(reps) | {v[0] for v in cs.values() if v}
        pre[k] = dict(sel=sel, cell=cell, kept=kept, kd=kd, q=q, voted=voted, cs=cs, reps=reps, warm=warm)
    del recs
    if sets.misses:
        log("WARNING provider misses: %d" % len(sets.misses))

    # ---- projection of the dict fetches, md5-ordered cut if > 2 h
    dicts = Dicts(store.vocab, private_dir)
    order = sorted(pre, key=md5)
    need = []
    seen = set()
    for k in order:
        for g in sorted(pre[k]["warm"]):
            if g not in seen:
                seen.add(g)
                need.append((k, g))
    absent = [(k, g) for k, g in need if not dicts.shared_has(g)
              and not os.path.exists(os.path.join(private_dir, f"{g}.json"))]
    log("warm set: %d genomes, %d absent from the shared and private dict caches" % (len(need), len(absent)))
    t0 = time.time()
    sample = [g for _k, g in absent[:24]]
    with ThreadPoolExecutor(WARM_THREADS) as ex:
        list(ex.map(dicts.raw, sample))
    el = time.time() - t0
    rate = len(sample) / el if el > 0 and sample else float("inf")
    proj = (len(absent) / rate) if rate > 0 else 0.0
    cut = None
    if proj > BUDGET_S:
        # keep the md5-ordered prefix of amplicons whose absent warm genomes fit the budget
        cap = int(rate * BUDGET_S)
        cnt, keep_keys = 0, []
        firsts = {}
        for k, g in absent:
            firsts.setdefault(k, []).append(g)
        for k in order:
            c = len(firsts.get(k, []))
            if cnt + c > cap:
                break
            cnt += c
            keep_keys.append(k)
        cut = {"kept_amplicons": len(keep_keys), "of": len(order), "cap_genomes": cap}
        order = keep_keys
        absent = [(k, g) for k, g in absent if k in set(keep_keys)]
    fetch_plan = {"warm_genomes": len(need), "absent": len(absent), "timed": len(sample),
                  "timed_seconds": round(el, 1), "rate_per_s": round(rate, 3),
                  "projected_hours": round(proj / 3600, 3), "cut": cut}
    log("fetch plan: %s" % json.dumps(fetch_plan))
    t0 = time.time()
    rest = [g for _k, g in absent[24:]]
    with ThreadPoolExecutor(WARM_THREADS) as ex:
        for i, _ in enumerate(ex.map(dicts.raw, rest), 1):
            if i % 100 == 0:
                log("  warmed %d/%d (%.0fs)" % (i, len(rest), time.time() - t0))
    fetch_plan["warm_seconds"] = round(time.time() - t0, 1)
    dicts.memo.clear()

    # ---- the port's vote_content with real dicts
    rows = []
    for k in order:
        x = pre[k]
        st = want[k]
        cell = x["cell"]
        src, _r = S.split_key(k)
        T = sets(src)
        row = {"key": k, "stratum": st, "n": cell["n_reps"], "outcome": cell["outcome"],
               "f1_union": cell["f1"], "n_voted": len(x["voted"]), "n_kept": len(x["kept"])}
        try:
            rep_dicts = [dicts(g) for g in x["reps"]]
            if any(d is None for d in rep_dicts):
                row["reps_unavailable"] = sum(1 for d in rep_dicts if d is None)
                rep_dicts = [d for d in rep_dicts if d is not None]
            if not x["kept"]:
                row["status"] = "fallback_d6"
                rows.append(row)
                continue
            res = CV.vote_content(x["sel"], rep_dicts, vsets, dicts, fetched)
            dg = res["diag"]
            if dg["voted_families"].keys() != set(x["voted"]):
                row["voted_mismatch"] = True
            items = CV.vote_items(rep_dicts, res["donor_dicts"], res["donors"], res["weights"])
            donated = set(res["donors"])
            row.update(status="vote" if items else "empty_vote_fallback",
                       n_donor_families=len(donated), n_no_donor=dg["n_no_donor"],
                       n_fallthrough=dg["n_fallthrough"], donor_rank_counts=dg["donor_rank_counts"],
                       n_carriers_unavailable=len(dg["carriers_unavailable"]),
                       n_f2=dg["n_f2"], n_functions=dg["n_functions"],
                       routes=dg["n_functions_by_route"], n_donor_genomes=len(dg["donor_genomes"]),
                       f2_only=bool(items) and not donated,
                       no_donor_q=[round(x["q"][p], 4) for p in dg["no_donor_families"]][:20])
            Pv = set(x["voted"])
            row["f1_vote_voted"] = f1_of(T, Pv) if Pv else 0.0
            row["f1_vote_donated"] = (f1_of(T, donated) if donated else
                                      (0.0 if items else cell["f1"]))
            row["no_donor_in_truth"] = len(set(dg["no_donor_families"]) & T)
        except Exception as exc:  # noqa: BLE001
            row["status"] = "error"
            row["error"] = "%s: %s" % (type(exc).__name__, str(exc)[:300])
        rows.append(row)
        if len(rows) % 20 == 0:
            log("  %d/%d amplicons; dict sources %s" % (len(rows), len(order), dict(dicts.src)))

    def mean(v):
        v = [a for a in v if a is not None and not (isinstance(a, float) and math.isnan(a))]
        return round(float(np.mean(v)), 6) if v else None

    summ = OrderedDict()
    for st in ("all", "n1", "n2+"):
        R = [r for r in rows if st == "all" or r["stratum"] == st]
        V = [r for r in R if r.get("status") in ("vote", "empty_vote_fallback")]
        summ[st] = {
            "n_amplicons": len(R), "status": dict(Counter(r.get("status") for r in R)),
            "voted_families": int(sum(r["n_voted"] for r in V)),
            "donated_families": int(sum(r.get("n_donor_families", 0) for r in V)),
            "no_donor_families": int(sum(r.get("n_no_donor", 0) for r in V)),
            "amplicons_with_no_donor": sum(1 for r in V if r.get("n_no_donor")),
            "no_donor_families_in_truth": int(sum(r.get("no_donor_in_truth", 0) for r in V)),
            "fallthroughs": int(sum(r.get("n_fallthrough", 0) for r in V)),
            "carriers_unavailable": int(sum(r.get("n_carriers_unavailable", 0) for r in V)),
            "f2_only_vote_genomes": sum(1 for r in V if r.get("f2_only")),
            "empty_vote_fallbacks": sum(1 for r in V if r.get("status") == "empty_vote_fallback"),
            "reps_unavailable": int(sum(r.get("reps_unavailable", 0) for r in R)),
            "voted_mismatch": sum(1 for r in R if r.get("voted_mismatch")),
            "mean_f1_union": mean([r["f1_union"] for r in V]),
            "mean_f1_vote_voted": mean([r.get("f1_vote_voted") for r in V]),
            "mean_f1_vote_donated": mean([r.get("f1_vote_donated") for r in V]),
            "mean_delta_donated_minus_voted": mean([r["f1_vote_donated"] - r["f1_vote_voted"] for r in V
                                                    if "f1_vote_donated" in r]),
            "max_abs_delta_donated_minus_voted": (max([abs(r["f1_vote_donated"] - r["f1_vote_voted"])
                                                       for r in V if "f1_vote_donated" in r], default=None)),
        }
    out = {"_meta": {"tag": args.tag, "side": args.side, "per_stratum": args.per_stratum,
                     "selection": "lowest md5(key) per stratum among exclude_0.987 reference cells "
                                  "with outcome ok or pred_empty",
                     "dict_sources": dict(dicts.src), "fetch_plan": fetch_plan,
                     "private_dict_dir": private_dir,
                     "modules": {m.__name__: os.path.realpath(m.__file__) for m in (P, SR, CV, BSG, S, EG)},
                     "elapsed_s": round(time.time() - t_start),
                     "maxrss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2),
                     "finished": time.strftime("%Y-%m-%dT%H:%M:%S%z")},
           "summary": summ, "rows": rows}
    with open(os.path.join(args.out, "donor_subsample_%s.json" % args.tag), "w") as fh:
        json.dump(out, fh, indent=1)
    log("summary: %s" % json.dumps(summ))


if __name__ == "__main__":
    main()
