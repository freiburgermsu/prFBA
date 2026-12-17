#!/usr/bin/env python
"""Gene-capture gate for the consensus vote (pre-declared 2026-12-17 10:40 AM CST in
/mnt/hot/prfba_taxfold_runs/vote_gates/GENECAP_GATE_PREDECLARE.md; read that first).

Per amplicon of region_validation_d100 (67,991), mode exclude_0.987 only, exactly as
pfunc_e3_panel_gate.work: score_genecap.exclude_self_record -> select_references.
select_representatives(filtered, gene_provider=<shared-cache-only sets>, knobs=score_genecap.
_select_knobs()) -> score_genecap.score_one (the union cell). For every answered amplicon the
vote is built with the worktree's consensus_vote: vote_neighbours(sel) -> keep_filter ->
vote; P_vote = the voted families (q >= 0.5 - 1e-12). F1_vote = 2|T & P_vote|/(|T|+|P_vote|),
T = the source's PGFam set (shared cache). d = F1_vote - F1_union per amplicon; amplicon-mean
per stratum (n = 1, n >= 2, overall) with a source-genome cluster bootstrap
(pfunc_e3_panel_gate.boot_weights, B = 2000, seed 1729). PASS iff the lower 95% bound of the
mean of d > -0.005 in all three.

Sets: the selector's provider, the union arm and the truth read the shared PGFam cache only
(streamed into pfunc_e3_panel_gate.IntStore, never written). With --side FILE the vote's keep
filter also reads that private side file (genomes absent from the shared cache, fetched by
genecap_vote_fetch.py).

Outputs (--out DIR): per_amplicon_<tag>.csv.gz, summary_<tag>.json, missing_<tag>.json (vote
neighbours absent from the store, with occurrence counts and summed weight), run_meta_<tag>.json.

Run: ~/Documents/py_venv/bin/python -B genecap_vote_gate.py --out DIR --tag fetchoff
     [--side DIR/pgfam_side.json --tag fetchon] [--workers 6] [--limit N]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import multiprocessing as mp
import os
import resource
import sys
import threading
import time
import traceback
from collections import Counter, OrderedDict

# ---- import order (pre-declared): the worktree's modules first -------------------------
WT = "/home/freiburger/Documents/prFBA-vote"
WT_SCRIPTS = os.path.join(WT, "region_validation_d100", "scripts")
sys.path.insert(0, WT)
import pfunc_estimator as P  # noqa: E402
import select_references as SR  # noqa: E402
import consensus_vote as CV  # noqa: E402
sys.path.insert(0, WT_SCRIPTS)
import score_genecap as S  # noqa: E402   (inserts the live tree path; SR/P already bound)
import pfunc_e3_panel_gate as EG  # noqa: E402   (IntStore, LRUSets, boot_weights, streams)
from _common import PATHS  # noqa: E402

import numpy as np  # noqa: E402

for _m, _want in ((P, WT), (CV, WT), (SR, WT), (S, WT_SCRIPTS), (EG, WT_SCRIPTS)):
    if not os.path.realpath(_m.__file__).startswith(_want + os.sep):
        raise SystemExit(f"module {_m.__name__} imported from {_m.__file__}, not {_want}")
if S.SR is not SR or CV.P is not P or EG.P is not P or EG.SR is not SR:
    raise SystemExit("module identity: score_genecap / consensus_vote / gate bound other copies")

TAU = 0.987
MODE = "exclude_0.987"
THR_D = -0.005
B_BOOT, SEED = 2000, 1729
STRATA = ("overall", "n1", "n2+")
SCORED_OUTCOMES = (S.OUTCOME_OK, S.OUTCOME_PRED_EMPTY)
NB_TOL = 1e-12


def log(m):
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576
    print("[vote-genecap %s | main maxrss %.1f GB] %s" % (time.strftime("%H:%M:%S"), rss, m),
          flush=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# =========================================================================== store views
class SideStore:
    """The shared-cache IntStore plus side-file genomes (vote view only)."""

    def __init__(self, base, side_off, side_data):
        self.base, self.side_off, self.side_data = base, side_off, side_data

    def arr(self, gid):
        a = self.base.arr(gid)
        if a is not None:
            return a
        o = self.side_off.get(str(gid))
        return None if o is None else self.side_data[o[0]:o[1]]

    def __contains__(self, gid):
        return str(gid) in self.base.off or str(gid) in self.side_off


def load_side(path, vocab):
    side = json.load(open(path))
    off, chunks, pos, n_new_vocab = {}, [], 0, 0
    for gid in sorted(side):
        fams = side[gid]
        ids = []
        for f in fams:
            if f not in vocab:
                vocab[f] = len(vocab)
                n_new_vocab += 1
            ids.append(vocab[f])
        a = np.unique(np.asarray(ids, np.int32)) if ids else np.zeros(0, np.int32)
        off[str(gid)] = (pos, pos + len(a))
        pos += len(a)
        chunks.append(a)
    data = np.concatenate(chunks) if chunks else np.zeros(0, np.int32)
    return off, data, n_new_vocab


# =========================================================================== worker
G = {}


def _init_worker():
    G["sets"] = EG.LRUSets(G["store"])
    G["vsets"] = EG.LRUSets(G["vstore"]) if G["vstore"] is not G["store"] else G["sets"]


def _nb_equal(a, b):
    if len(a) != len(b):
        return False
    for (ga, wa), (gb, wb) in zip(a, b):
        if str(ga) != str(gb) or abs(float(wa) - float(wb)) > NB_TOL:
            return False
    return True


def _f1(T, Pset):
    t, p = len(T), len(Pset)
    if not t:
        return float("nan"), float("nan"), float("nan"), 0
    i = len(T & Pset) if p else 0
    rec = i / t
    prec = (i / p) if p else float("nan")
    return 2 * i / (t + p), rec, prec, i


def work(item):
    key, hr = item
    sets, vsets, cache_keys, fetched = G["sets"], G["vsets"], G["cache_keys"], G["fetched"]
    src_gid, region = S.split_key(key)
    src_tid = S._src_taxon_id(src_gid)
    t0 = time.perf_counter()
    excl_rec, n_removed = S.exclude_self_record(hr, src_gid, src_tid, TAU)
    sel = SR.select_representatives(excl_rec, gene_provider=sets, knobs=S._select_knobs())
    cell = S.score_one(key, MODE, sel, src_gid, src_tid, region, "", sets, cache_keys,
                       available=True)
    n_sel = cell["n_selected"]
    row = dict(key=key, src_genome_id=src_gid, region=region, outcome=cell["outcome"],
               tier=sel.get("tier") or "", n=cell["n_reps"], n_selected=n_sel,
               truth_size=cell["truth_size"], union_size=cell["pred_size"],
               tp_union=cell["intersection"], f1_union=cell["f1"], recall_union=cell["recall"],
               prec_union=cell["precision"], n_removed_self=n_removed)
    t1 = time.perf_counter()
    if n_sel == 0:
        # abstained: the vote never runs (selector gate); count what the neighbour builder
        # would have produced on this re-selection (parity is structural)
        try:
            nb = CV.vote_neighbours(sel)
            row["status"] = "abstained"
            row["abstained_nb_len"] = len(nb)
        except Exception as exc:  # noqa: BLE001
            row["status"] = "abstained"
            row["abstained_nb_len"] = -1
            row["error"] = "%s: %s" % (type(exc).__name__, str(exc)[:200])
        row["t_ms"] = round((time.perf_counter() - t0) * 1000, 2)
        out = {"row": row}
        if sets.misses:
            out["provider_misses"] = sorted(sets.misses)
            sets.misses = set()
        return out

    missing = {}
    try:
        info = {}
        nb = CV.vote_neighbours(sel, info=info)
        nb_h = P.neighbours_from_hits(excl_rec, reps=sel["selected"], dedup="species",
                                      reps_first=False)
        row["nb_equal"] = int(_nb_equal(nb, nb_h))
        row["nb_fallback_reps"] = int(bool(info.get("fallback_reps")))
        w_tot = w_mis = w_emp = 0.0
        for g, w in nb:
            w = float(w)
            w_tot += w
            s = vsets.get(g)
            if s is None:
                w_mis += w
                m = missing.setdefault(str(g), [0, 0.0])
                m[0] += 1
                m[1] += w
            elif not len(s):
                w_emp += w
        kept, kd = CV.keep_filter(nb, vsets, fetched)
        row.update(n_raw=kd["n_raw"], n_kept=kd["n_neighbours"], n_missing=kd["n_missing"],
                   n_empty=kd["n_empty"], w_total=w_tot, w_missing=w_mis, w_empty=w_emp,
                   excluded_share=kd["excluded_weight_share"],
                   fetched_share=kd["fetched_weight_share"],
                   id1_kept=int(bool(kd["id1_neighbour_kept"])))
        T = sets(src_gid) if cell["truth_size"] else set()
        if not kept:
            row["status"] = "fallback_d6"
            row.update(f1_vote=cell["f1"], recall_vote=cell["recall"], prec_vote=cell["precision"],
                       f1_vote_sens=cell["f1"], vote_size=cell["pred_size"],
                       tp_vote=cell["intersection"], n_voted=0)
        else:
            q, voted = CV.vote(kept, vsets)
            row["n_families_seen"] = len(q)
            row["n_voted"] = len(voted)
            if not voted:
                row["status"] = "empty_voted"
                # primary: F2-only genome (PGFam set empty) -> F1 0; sensitivity: union
                row.update(f1_vote=0.0 if cell["truth_size"] else float("nan"),
                           recall_vote=0.0 if cell["truth_size"] else float("nan"),
                           prec_vote=float("nan"), f1_vote_sens=cell["f1"], vote_size=0,
                           tp_vote=0)
            else:
                row["status"] = "vote"
                Pv = set(voted)
                f1, rc, pr, i = _f1(T, Pv)
                row.update(f1_vote=f1, recall_vote=rc, prec_vote=pr, f1_vote_sens=f1,
                           vote_size=len(Pv), tp_vote=i)
                # q of the families at the threshold edge (diagnostic)
                row["n_voted_q_lt_0p55"] = sum(1 for p in voted if q[p] < 0.55)
    except Exception as exc:  # noqa: BLE001
        row["status"] = "error"
        row["error"] = "%s: %s" % (type(exc).__name__, str(exc)[:300])
        row["traceback"] = traceback.format_exc()[-1500:]
        row.update(f1_vote=cell["f1"], recall_vote=cell["recall"], prec_vote=cell["precision"],
                   f1_vote_sens=cell["f1"], vote_size=cell["pred_size"],
                   tp_vote=cell["intersection"])
    row["t_select_ms"] = round((t1 - t0) * 1000, 2)
    row["t_ms"] = round((time.perf_counter() - t0) * 1000, 2)
    out = {"row": row, "missing": missing}
    if sets.misses:
        out["provider_misses"] = sorted(sets.misses)
        sets.misses = set()
    return out


# =========================================================================== statistics
def cluster_mean_ci(vals, clusters, B=B_BOOT, seed=SEED):
    """Amplicon-equal mean of vals (finite only) with a cluster-bootstrap percentile 95% CI
    (pfunc_e3_panel_gate.boot_weights verbatim; clusters sorted by id)."""
    vals = np.asarray(vals, np.float64)
    cl = np.asarray(clusters)
    ok = np.isfinite(vals)
    vals, cl = vals[ok], cl[ok]
    n = len(vals)
    if n == 0:
        return {"n": 0, "mean": None, "ci95": [None, None], "n_clusters": 0}
    uc, inv = np.unique(cl, return_inverse=True)     # sorted cluster ids
    D = np.bincount(inv, weights=vals, minlength=len(uc))
    N = np.bincount(inv, minlength=len(uc)).astype(np.float64)
    K = len(uc)
    out = {"n": int(n), "mean": float(vals.mean()), "n_clusters": int(K)}
    if K >= 2 and B:
        W = EG.boot_weights(K, B, seed)
        stat = (W @ D) / (W @ N)
        lo, hi = EG.ci(stat)
        out["ci95"] = [lo, hi]
        out["boot_sd"] = float(np.nanstd(stat))
    else:
        out["ci95"] = [None, None]
    return out


def fnum(x, nd=6):
    if x is None:
        return None
    x = float(x)
    return None if not math.isfinite(x) else round(x, nd)


def rnd(blk):
    return {k: (fnum(v) if isinstance(v, float) else
                ([fnum(z) for z in v] if isinstance(v, list) else v)) for k, v in blk.items()}


def summarize(rows, tag):
    scored = [r for r in rows if r["outcome"] in SCORED_OUTCOMES and r.get("status") != "abstained"]
    strata = {"overall": scored, "n1": [r for r in scored if r["n"] == 1],
              "n2+": [r for r in scored if r["n"] >= 2]}
    res = OrderedDict()
    for st in STRATA:
        R = strata[st]
        cl = [r["src_genome_id"] for r in R]
        f1u = [r["f1_union"] for r in R]
        f1v = [r["f1_vote"] for r in R]
        d = [a - b for a, b in zip(f1v, f1u)]
        ds = [r["f1_vote_sens"] - r["f1_union"] for r in R]
        blk = OrderedDict()
        blk["n_amplicons"] = len(R)
        blk["n_sources"] = len(set(cl))
        blk["f1_union"] = rnd(cluster_mean_ci(f1u, cl))
        blk["f1_vote"] = rnd(cluster_mean_ci(f1v, cl))
        raw = cluster_mean_ci(d, cl)
        blk["delta_f1"] = rnd(raw)
        blk["delta_f1_ci95_lower_unrounded"] = raw["ci95"][0]
        blk["pass"] = bool(raw["ci95"][0] is not None and raw["ci95"][0] > THR_D)
        blk["delta_f1_sens_empty_voted_as_union"] = rnd(cluster_mean_ci(ds, cl))
        rcu = [r["recall_union"] for r in R]
        rcv = [r["recall_vote"] for r in R]
        blk["recall_union"] = rnd(cluster_mean_ci(rcu, cl))
        blk["recall_vote"] = rnd(cluster_mean_ci(rcv, cl))
        blk["delta_recall"] = rnd(cluster_mean_ci([a - b for a, b in zip(rcv, rcu)], cl))
        pu = [r["prec_union"] for r in R]
        pv = [r["prec_vote"] for r in R]
        both = [(a, b, c) for a, b, c in zip(pv, pu, cl) if math.isfinite(a) and math.isfinite(b)]
        blk["precision_union"] = rnd(cluster_mean_ci(pu, cl))
        blk["precision_vote"] = rnd(cluster_mean_ci(pv, cl))
        blk["delta_precision_both_defined"] = rnd(cluster_mean_ci(
            [a - b for a, b, _ in both], [c for _, _, c in both]))
        blk["mean_size_union"] = fnum(np.mean([r["union_size"] for r in R])) if R else None
        blk["mean_size_vote"] = fnum(np.mean([r["vote_size"] for r in R])) if R else None
        blk["status_counts"] = dict(Counter(r["status"] for r in R))
        # ok-only sensitivity
        Rok = [r for r in R if r["outcome"] == S.OUTCOME_OK]
        blk["ok_only_delta_f1"] = rnd(cluster_mean_ci(
            [r["f1_vote"] - r["f1_union"] for r in Rok], [r["src_genome_id"] for r in Rok]))
        # zero excluded weight
        Rz = [r for r in R if r["status"] == "vote" and r["w_missing"] + r["w_empty"] == 0]
        blk["zero_excluded_weight_delta_f1"] = rnd(cluster_mean_ci(
            [r["f1_vote"] - r["f1_union"] for r in Rz], [r["src_genome_id"] for r in Rz]))
        # weight lost to neighbours without PGFam sets
        V = [r for r in R if r.get("w_total")]
        wt = sum(r["w_total"] for r in V)
        blk["weight_lost"] = {
            "n_amplicons": len(V),
            "pooled_share_missing": fnum(sum(r["w_missing"] for r in V) / wt if wt else None),
            "pooled_share_empty": fnum(sum(r["w_empty"] for r in V) / wt if wt else None),
            "pooled_share_excluded": fnum(sum(r["w_missing"] + r["w_empty"] for r in V) / wt
                                          if wt else None),
            "mean_amplicon_share_excluded": fnum(np.mean([r["excluded_share"] for r in V]) if V else None),
            "median_amplicon_share_excluded": fnum(np.median([r["excluded_share"] for r in V]) if V else None),
            "mean_amplicon_share_missing": fnum(np.mean([r["w_missing"] / r["w_total"] for r in V]) if V else None),
            "mean_amplicon_share_empty": fnum(np.mean([r["w_empty"] / r["w_total"] for r in V]) if V else None),
            "amplicons_with_any_excluded": sum(1 for r in V if r["w_missing"] + r["w_empty"] > 0),
            "mean_fetched_share_of_kept": fnum(np.mean([r["fetched_share"] for r in V]) if V else None),
            "id1_neighbour_dropped": sum(1 for r in V if not r.get("id1_kept")),
            "median_n_raw": fnum(np.median([r["n_raw"] for r in V]) if V else None),
            "median_n_kept": fnum(np.median([r["n_kept"] for r in V]) if V else None),
        }
        res[st] = blk
    # per region (points only)
    per_region = OrderedDict()
    for reg in sorted({r["region"] for r in scored}):
        R = [r for r in scored if r["region"] == reg]
        per_region[reg] = {"n": len(R),
                           "f1_union": fnum(np.mean([r["f1_union"] for r in R])),
                           "f1_vote": fnum(np.mean([r["f1_vote"] for r in R])),
                           "delta_f1": fnum(np.mean([r["f1_vote"] - r["f1_union"] for r in R]))}
    # population incl. abstained (F1 0 both)
    pop = [r for r in rows if r["outcome"] in (S.OUTCOME_OK, S.OUTCOME_PRED_EMPTY, S.OUTCOME_ABSTAINED)]
    f1u = [0.0 if r["outcome"] == S.OUTCOME_ABSTAINED else r["f1_union"] for r in pop]
    f1v = [0.0 if r["outcome"] == S.OUTCOME_ABSTAINED else r["f1_vote"] for r in pop]
    cl = [r["src_genome_id"] for r in pop]
    popblk = {"n_amplicons": len(pop),
              "f1_union": rnd(cluster_mean_ci(f1u, cl)), "f1_vote": rnd(cluster_mean_ci(f1v, cl)),
              "delta_f1": rnd(cluster_mean_ci([a - b for a, b in zip(f1v, f1u)], cl))}
    # abstention parity
    ab = [r for r in rows if r["n_selected"] == 0]
    ans = [r for r in rows if r["n_selected"] > 0]
    parity = {
        "union_abstained": len(ab),
        "union_abstained_by_outcome": dict(Counter(r["outcome"] for r in ab)),
        "vote_abstained": sum(1 for r in rows if r.get("status") == "abstained"),
        "vote_ran_on_abstained": sum(1 for r in ab if r.get("status") != "abstained"),
        "answered": len(ans),
        "answered_without_vote_or_fallback": sum(
            1 for r in ans if r.get("status") not in ("vote", "fallback_d6", "empty_voted", "error")),
        "answered_vote_genome_empty_pgfam": sum(1 for r in ans if r.get("status") == "empty_voted"),
        "abstained_with_nonempty_vote_neighbours": sum(1 for r in ab if r.get("abstained_nb_len", 0) > 0),
        "abstained_neighbour_builder_errors": sum(1 for r in ab if r.get("abstained_nb_len") == -1),
        "note": ("Parity is structural: the vote runs only for answered amplicons (n_selected > 0), "
                 "as build_for_asv gates on the selector; abstained_with_nonempty_vote_neighbours "
                 "counts abstained re-selections whose vote neighbour list would not be empty, i.e. "
                 "the selector gate, not the vote, enforces parity."),
    }
    fb = {}
    for st in STRATA:
        R = strata[st]
        fb[st] = dict(Counter(r["status"] for r in R))
    fb["answered_all_outcomes"] = dict(Counter(r["status"] for r in ans))
    errors = [r for r in ans if r.get("status") == "error"]
    nbeq = [r for r in ans if "nb_equal" in r]
    nbchk = {"answered_checked": len(nbeq), "mismatch": sum(1 for r in nbeq if not r["nb_equal"]),
             "fallback_reps": sum(r.get("nb_fallback_reps", 0) for r in nbeq),
             "examples": [r["key"] for r in nbeq if not r["nb_equal"]][:10]}
    return res, per_region, popblk, parity, fb, errors, nbchk


# =========================================================================== main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--side", default=None, help="private PGFam side file (vote view only)")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    t_start = time.time()
    meta = OrderedDict()
    meta["predeclare"] = "/mnt/hot/prfba_taxfold_runs/vote_gates/GENECAP_GATE_PREDECLARE.md"
    meta["started"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    meta["args"] = vars(args)
    meta["modules"] = {m.__name__: {"file": os.path.realpath(m.__file__), "sha256": sha256(m.__file__)}
                       for m in (P, SR, CV, S, EG)}
    meta["modules"]["_common"] = {"file": os.path.realpath(sys.modules["_common"].__file__),
                                  "sha256": sha256(sys.modules["_common"].__file__)}
    meta["inputs"] = {p: os.path.getsize(p) for p in (PATHS.selection_out, PATHS.hits_json,
                                                       PATHS.pgfam_cache, PATHS.genecap_cells_csv)}
    meta["consensus_vote"] = {"K": CV.K, "TAU": CV.TAU, "HITS_USED": CV.HITS_USED, "DEDUP": CV.DEDUP,
                              "REPS_FIRST": CV.REPS_FIRST, "THR": CV.THR}
    log("modules: %s" % json.dumps({k: v["file"] for k, v in meta["modules"].items()}))

    limit_keys = None
    if args.limit:
        limit_keys = EG.first_hit_keys(args.limit)
        log("limit: %d hit keys" % len(limit_keys))
    sel_keys, _ = EG.selection_keys(limit_keys)
    log("%d selection keys" % len(sel_keys))

    log("streaming the shared PGFam cache into an int32 store (read-only)")
    store = EG.IntStore()
    store.fill(PATHS.pgfam_cache)
    cache_keys = set(store.off)
    log("store: %d genomes (%d empty), %d ids, %d distinct PGFams"
        % (len(store.off), store.n_empty, len(store.data), len(store.vocab)))
    meta["store"] = {"n_genomes": len(store.off), "n_empty": store.n_empty,
                     "n_ids": int(len(store.data)), "n_distinct_pgfams": len(store.vocab)}
    vstore, fetched = store, frozenset()
    if args.side:
        off, data, n_new = load_side(args.side, store.vocab)
        overlap = sum(1 for g in off if g in store.off)
        if overlap:
            raise SystemExit("side file overlaps the shared cache in %d genomes" % overlap)
        vstore = SideStore(store, off, data)
        fetched = frozenset(off)
        meta["side"] = {"path": args.side, "sha256": sha256(args.side), "n_genomes": len(off),
                        "n_empty": sum(1 for g, o in off.items() if o[1] == o[0]),
                        "n_new_pgfams": n_new}
        log("side file: %d genomes (%d new PGFam ids)" % (len(off), n_new))
    store.vocab = None

    ref = {}
    with open(PATHS.genecap_cells_csv) as fh:
        for r in csv.DictReader(fh):
            if r["self_mode"] != MODE or (limit_keys is not None and r["ampliconKey"] not in limit_keys):
                continue
            ref[r["ampliconKey"]] = (r["outcome"], int(r["n_reps"]), int(r["truth_size"]),
                                     int(r["pred_size"]), int(r["intersection"]))
    log("reference union cells: %d" % len(ref))

    G.update(store=store, vstore=vstore, cache_keys=cache_keys, fetched=fetched)
    sem = threading.BoundedSemaphore(max(64, args.workers * 16))
    want = set(limit_keys) if limit_keys else None

    def feed():
        n = 0
        for k, v in EG.stream_items(PATHS.hits_json):
            if k == "_meta" or not isinstance(v, dict) or k not in sel_keys:
                continue
            if want is not None and k not in want:
                continue
            sem.acquire()
            yield (k, v)
            n += 1
            if want is not None and n >= len(want):
                return

    rows, prov_misses, missing = [], set(), {}
    repro, repro_ex = Counter(), []
    ctx = mp.get_context("fork")
    n_done, t_loop = 0, time.time()
    log("scoring with %d workers" % args.workers)
    with ctx.Pool(args.workers, initializer=_init_worker) as pool:
        for out in pool.imap_unordered(work, feed(), chunksize=2):
            sem.release()
            n_done += 1
            row = out["row"]
            if "provider_misses" in out:
                prov_misses.update(out["provider_misses"])
            for g, (c, w) in (out.get("missing") or {}).items():
                m = missing.setdefault(g, [0, 0.0])
                m[0] += c
                m[1] += w
            r = ref.get(row["key"])
            mine = (row["outcome"], row["n"], row["truth_size"], row["union_size"], row["tp_union"])
            if r is None:
                repro["no_reference_row"] += 1
            elif r == mine:
                repro["match"] += 1
            else:
                repro["mismatch"] += 1
                if len(repro_ex) < 10:
                    repro_ex.append({"key": row["key"], "ref": r, "mine": mine})
            rows.append(row)
            if n_done % 2000 == 0:
                el = time.time() - t_loop
                log("%d amplicons (%.1f/s), statuses %s, cgroup %s"
                    % (n_done, n_done / el, dict(Counter(x.get("status") for x in rows)), EG.cgroup_mem()))
    log("scoring done: %d amplicons in %.0fs" % (n_done, time.time() - t_loop))
    meta["n_selection_keys"] = len(sel_keys)
    meta["n_amplicons_streamed"] = n_done
    meta["provider_misses"] = len(prov_misses)
    meta["reproduction_vs_gene_capture_cells"] = {"counts": dict(repro), "examples": repro_ex}

    # per-amplicon table
    cols = ["key", "src_genome_id", "region", "outcome", "tier", "n", "n_selected", "status",
            "truth_size", "union_size", "tp_union", "f1_union", "recall_union", "prec_union",
            "vote_size", "tp_vote", "f1_vote", "recall_vote", "prec_vote", "f1_vote_sens",
            "n_voted", "n_voted_q_lt_0p55", "n_families_seen", "n_raw", "n_kept", "n_missing",
            "n_empty", "w_total", "w_missing", "w_empty", "excluded_share", "fetched_share",
            "id1_kept", "nb_equal", "nb_fallback_reps", "abstained_nb_len", "n_removed_self",
            "t_select_ms", "t_ms", "error"]
    rows.sort(key=lambda r: r["key"])
    with gzip.open(os.path.join(args.out, "per_amplicon_%s.csv.gz" % args.tag), "wt", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            vals = []
            for c in cols:
                v = r.get(c, "")
                if isinstance(v, float):
                    v = "" if not math.isfinite(v) else ("%.6g" % v)
                elif isinstance(v, bool):
                    v = int(v)
                vals.append(v)
            w.writerow(vals)
    mlist = sorted(([g, c, round(wt, 6)] for g, (c, wt) in missing.items()), key=lambda x: -x[2])
    with open(os.path.join(args.out, "missing_%s.json" % args.tag), "w") as fh:
        json.dump({"note": "vote neighbours of answered amplicons absent from the store (this pass's "
                           "vote view): [genome_id, occurrences, summed weight]",
                   "n_distinct": len(mlist), "n_occurrences": int(sum(x[1] for x in mlist)),
                   "genomes": mlist}, fh)
    log("missing vote neighbours: %d distinct, %d occurrences"
        % (len(mlist), sum(x[1] for x in mlist)))

    log("statistics (B=%d, seed %d)" % (B_BOOT, SEED))
    res, per_region, popblk, parity, fb, errors, nbchk = summarize(rows, args.tag)
    valid_reasons = []
    if repro["mismatch"] or repro["no_reference_row"]:
        valid_reasons.append("union cells do not reproduce gene_capture_cells.csv: %s" % dict(repro))
    if prov_misses:
        valid_reasons.append("%d selector provider misses" % len(prov_misses))
    if parity["answered_without_vote_or_fallback"] or parity["vote_ran_on_abstained"]:
        valid_reasons.append("answered amplicon without a vote/fallback, or vote on an abstained one")
    valid = not valid_reasons
    passes = {st: res[st]["pass"] for st in STRATA}
    verdict = "PASS" if (valid and all(passes.values())) else ("FAIL" if valid else "INVALID")
    if args.limit:
        verdict = "SMOKE ONLY (not a gate decision): " + verdict
    meta["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    meta["elapsed_s"] = round(time.time() - t_start)
    meta["main_maxrss_gb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576, 2)
    meta["cgroup_memory_gb"] = EG.cgroup_mem()
    summary = OrderedDict()
    summary["_meta"] = meta
    summary["tag"] = args.tag
    summary["verdict"] = verdict
    summary["validity"] = {"valid": valid, "reasons": valid_reasons}
    summary["pass_by_stratum"] = passes
    summary["criterion"] = ("PASS iff the lower 95% cluster-bootstrap bound of mean(F1_vote - F1_union) "
                            "> -0.005 in overall, n = 1 and n >= 2 (exclude_0.987, scored = union "
                            "outcome ok or pred_empty; B = 2000, seed 1729, clusters = source genomes)")
    summary["results"] = res
    summary["population_incl_abstained"] = popblk
    summary["per_region"] = per_region
    summary["abstention_parity"] = parity
    summary["status_counts"] = fb
    summary["errors"] = {"n": len(errors), "examples": [{"key": r["key"], "error": r.get("error"),
                                                         "traceback": r.get("traceback")} for r in errors[:5]]}
    summary["neighbour_builder_agreement"] = nbchk
    with open(os.path.join(args.out, "summary_%s.json" % args.tag), "w") as fh:
        json.dump(summary, fh, indent=1)
    with open(os.path.join(args.out, "run_meta_%s.json" % args.tag), "w") as fh:
        json.dump(meta, fh, indent=1)
    log("VERDICT (%s): %s" % (args.tag, verdict))
    for st in STRATA:
        b = res[st]
        log("  %-7s n=%d  F1 union %s  vote %s  delta %s %s" % (
            st, b["n_amplicons"], b["f1_union"]["mean"], b["f1_vote"]["mean"],
            b["delta_f1"]["mean"], b["delta_f1"]["ci95"]))
    if not valid:
        log("INVALID: %s" % valid_reasons)
        sys.exit(3)


if __name__ == "__main__":
    main()
