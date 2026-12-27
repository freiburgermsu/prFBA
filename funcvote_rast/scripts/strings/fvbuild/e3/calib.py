#!/usr/bin/env python
"""Function-namespace E3 on the EC benchmark's 263 PILOT groups only: alpha / MIN_CLADE
re-validation and the calibration of five price arms, for the same (cell, function) pairs.

Only the pilot groups (~/prfba_funcvote/fv_pilot/pilot_groups.json) and only answered cells are
ever read, as every tuning pass in this project does; the other groups stay unread.

Arms, for one key (role or string), per answered cell and per candidate function:
  e3     q = (sum_j w_j 1[f in K(g_j)] + alpha*has*pi_clade(f)) / (sum_j w_j + alpha*has)
  q      the vote share: the same without the prior (alpha = 0)
  pgfam  the PGFam E3 of the family that the candidate's own source feature carries in its donor
         genome (the highest-weight kept neighbour carrying it: consensus_vote's donor rule) --
         "the PGFam estimator carried over to strings as today" (FUNCVOTE_DESIGN pricing (b)).
         A candidate whose donor feature has no PGFam is unpriced and keeps k/n, as production
         does; the unpriced share is reported.
  kn     the shipped base: the share of the selection's reps that carry the candidate.
Neighbours, weights, clade back-off, exclusions and clamps are pfunc_strings' (= PE's), so the
arms differ only in the key and the prior.

Leakage: the clade excludes the source genome, its species and its whole GENUS (the benchmark's
holdout blocks genera; the PGFam catalogue cannot do this, pfunc_strings' can). The block is only
as good as the catalogue's taxonomy: where the source's species or genus is unknown there, or a
member's genus is, the exclusion cannot fire -- counted per cell (src_species_known,
src_genus_known) and in the run's diagnostics, never assumed.

The MIN_CLADE arms use each threshold's OWN member list (members_for(min_clade=mc)): the
threshold decides the back-off rank as well as the admission, so one shared list would make every
arm below E3's 3 identical to it by construction and make the arms above it drop the prior where
the rule backs off to order instead. (Fixed 2026-12-22 in review; the runs of that afternoon --
summary.json, summary_alpha.json -- predate it, so their alpha arms stand and their MIN_CLADE
arms do not.)

Stages:  prep  (cells, neighbours, the genomes to load)  ->  run (per fold, fork pool)  ->  score
Interpreter: ~/Documents/py_venv/bin/python   FM: at most 12 threads, smoke-tested first.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import resource
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import orjson
import pandas as pd

FV = os.path.expanduser("~/Documents/prFBA-fv")
REPO = os.path.expanduser("~/Documents/prFBA")
SR = os.path.join(REPO, "region_validation", "shared_reference")
CONS = os.path.join(SR, "picrust2_matching_review", "consensus")
sys.path[:0] = [FV, os.path.join(SR, "picrust2_matching_review")]
import function_strings as F        # noqa: E402
import pfunc_estimator as P         # noqa: E402
import pfunc_strings as PS          # noqa: E402

OUT = os.path.expanduser("~/prfba_funcvote/fvbuild/e3")
PILOT = os.path.expanduser("~/prfba_funcvote/fv_pilot/pilot_groups.json")
CELLS = os.path.join(CONS, "work", "ec", "ec_scored_cells.csv.gz")
DATA = os.path.join(SR, "data")
CATALOGUE = os.environ.get("FV_CATALOGUE") or os.path.expanduser("~/prfba_funcvote/function_cache/e3_clade_catalogue_fv.json")
CLIP = (0.005, 0.995)              # ec_score.py's clip for the log loss
ALPHAS = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0)      # --alphas; 0 (= the vote share q) and the shipped
MIN_CLADES = (1, 2, 3, 5, 10)                # 2.0 / 3 are always kept, they are the arms
BINS = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0001])
SEED = 1729
G = {}


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


# ============================================================================ prep
def pilot_cells():
    """The answered cells of the pilot groups (fv_pilot's selection, verbatim)."""
    d = pd.read_csv(CELLS, usecols=["amplicon", "md5", "fold", "group_id", "src", "abstained"],
                    dtype={"src": str, "group_id": str, "md5": str})
    pg = set(json.load(open(PILOT)))
    d = d[d.group_id.isin(pg) & (d.abstained.astype(int) == 0)]
    log(f"in-pilot answered cells {len(d)}, groups {d.group_id.nunique()}")
    return d


def fold_jobs(d, cat, limit=0):
    """Per fold: [(md5, [(gid, w)], reps, [(src, group_id, n_cells)])] and the genome ids needed."""
    jobs, need = {}, set(d.src)
    for fold in sorted(d.fold.unique()):
        x = d[d.fold == fold]
        hits = orjson.loads(open(os.path.join(DATA, "prfba", f"f{fold:02d}_d100", "hits",
                                              "asv_top20_alignment_hits.json"), "rb").read())
        pred = orjson.loads(open(os.path.join(DATA, "prfba", f"f{fold:02d}_d100",
                                              "predictions.json"), "rb").read())["pred"]["exact_tie"]
        J = []
        for md5, g in x.groupby("md5"):
            reps = [str(r) for r in (pred.get(md5) or {}).get("reps") or []]
            nb = [(str(a), float(b)) for a, b in
                  P.neighbours_from_hits(hits[md5], reps=reps, dedup="species", reps_first=True)]
            srcs = [(s, h.group_id.iloc[0], len(h)) for s, h in g.groupby("src")]
            J.append((md5, nb, reps, srcs))
            need |= {a for a, _ in nb} | set(reps)
            for s, _gid, _n in srcs:                      # clade members, with the exclusions
                need |= set(members_for(reps, s, cat)[1])
            if limit and len(J) >= limit:
                break
        jobs[int(fold)] = J
        del hits, pred
        log(f"fold {fold}: {len(J)} queries, {len(need)} genomes needed so far")
    return jobs, need


def members_for(reps, src, cat, min_clade=None):
    """(rank, members) for one (query, organism): the anchor is reps[0], and the source genome,
    its species and its genus are excluded.

    The exclusions are only as good as the catalogue's taxonomy: a source genome whose species
    (or genus) is None there is excluded by genome id alone, so a conspecific (or congeneric)
    assembly can still be a member. run_fold counts those cells (src_species_unknown /
    src_genus_unknown, and the per-cell columns) instead of asserting a block that did not happen.
    `min_clade` is the admission threshold, which also decides the back-off rank; None = E3's."""
    if not reps:
        return None, []
    sp, gen, _fam, _ord = cat.ranks_for(src)
    return PS.clade_members(reps[0], cat, exclude_genomes={src},
                            exclude_species={sp} if sp else None,
                            exclude_genus={gen} if gen else None,
                            min_clade=PS.MIN_CLADE if min_clade is None else int(min_clade))


# ============================================================================ per cell
def sets_for(gids, st, key):
    """{gid: sorted id array} for one key; a genome with no record is absent (counted)."""
    out, miss = {}, []
    for g in gids:
        try:
            out[g] = st.ids(g, key)
        except F.FunctionStoreError:
            miss.append(g)
    return out, miss


def weighted_share(arrs, w):
    """(num, u): the weighted carrier sum of every value some array holds, and those values."""
    if not arrs:
        return np.zeros(0), np.zeros(0, np.int32)
    cat = np.concatenate(arrs)
    u, inv = np.unique(cat, return_inverse=True)
    owner = np.repeat(np.arange(len(arrs)), [len(a) for a in arrs])
    return np.bincount(inv, weights=w[owner], minlength=len(u)), u


def prevalence(arrs, u):
    """pi(f) for the values u: the share of the member arrays that hold f."""
    if not arrs or not len(u):
        return np.zeros(len(u))
    cat = np.concatenate([np.unique(a) for a in arrs])
    v, c = np.unique(cat, return_counts=True)
    out = np.zeros(len(u))
    ix = np.searchsorted(v, u)
    ok = (ix < len(v)) & (v[np.minimum(ix, len(v) - 1)] == u)
    out[ok] = c[ix[ok]] / len(arrs)
    return out


def brier_ll(p, y):
    """(sum of squared errors, sum of log loss) over one cell's pairs; the log loss is clipped as
    the benchmark clips it (ec_score.py CLIP)."""
    pc = np.clip(p, *CLIP)
    return np.array([float(((p - y) ** 2).sum()),
                     float(-(y * np.log(pc) + (1 - y) * np.log(1 - pc)).sum())])


def reliability(p, y, w=1.0):
    """Per-bin [n, sum p, sum y] on BINS (the benchmark's deciles; q = 0 falls in the first)."""
    b = np.clip(np.digitize(p, BINS) - 1, 0, len(BINS) - 2)
    n = np.bincount(b, minlength=len(BINS) - 1)
    return np.stack([n, np.bincount(b, weights=p, minlength=len(BINS) - 1),
                     np.bincount(b, weights=y, minlength=len(BINS) - 1)])


# ============================================================================ fold worker
def hood(key, nb, reps, st, diag):
    """Everything about one query that does not depend on the organism: the kept neighbours, the
    weighted carrier sum of every candidate function, the k/n base over the selection's reps, and
    (for a function key) the PGFam its donor genome carries for it."""
    S, miss = sets_for([g for g, _ in nb], st, key)
    kept = [(g, x) for g, x in nb if g in S and len(S[g])]
    diag[f"{key}_nbr_missing"] += len(miss)
    diag[f"{key}_nbr_empty"] += len(nb) - len(kept) - len(miss)
    if not kept:
        return None
    w = np.array([x for _, x in kept], float)
    num, cand = weighted_share([S[g] for g, _ in kept], w)
    R, rmiss = sets_for(reps, st, key)
    diag[f"{key}_rep_missing"] += len(rmiss)      # a rep without a record leaves k/n's denominator
    rk = [a for a in R.values() if len(a)]
    out = {"kept": kept, "w": w, "wsum": float(w.sum()), "num": num, "cand": cand,
           "kn": prevalence(rk, cand) if rk else np.zeros(len(cand)),
           "excluded_weight": float(sum(x for g, x in nb if g not in dict(kept)))}
    if key != "pgfam":
        out["donor_pg"] = donors(cand, kept, G["key_pgfam"], key)
    return out


def donors(cand, kept, km, key):
    """The PGFam of each candidate's source feature in its DONOR genome: the highest-weight kept
    neighbour that carries the function (consensus_vote step 5's rule, walking down the weight
    order). -1 where no carrier's feature has a PGFam -- production leaves those unpriced."""
    donor = np.full(len(cand), -1, np.int64)
    for j in sorted(range(len(kept)), key=lambda i: -kept[i][1]):
        if (donor < 0).sum() == 0:
            break
        m = km.get((kept[j][0], key))
        if m is None:
            continue
        rid, pid = m
        ix = np.searchsorted(rid, cand)
        ok = (ix < len(rid)) & (rid[np.minimum(ix, len(rid) - 1)] == cand) & (donor < 0)
        donor[ok] = pid[ix[ok]]
    return donor


def price_pgfam(h, hp, mem_pg, cand):
    """The PGFam E3 of each candidate's donor family, on the same neighbourhood and clade (the
    pricing production uses today for a string whose PGFam resolves). Returns (p, unpriced)."""
    have = h["donor_pg"] >= 0
    out = np.zeros(len(cand))
    if hp is None or not have.any():
        return out, int((~have).sum())
    usable = [a for a in mem_pg.values() if len(a)]
    has = 1.0 if len(usable) >= PS.MIN_CLADE else 0.0
    pip = prevalence(usable, hp["cand"])
    qp = (hp["num"] + PS.ALPHA * has * pip) / (hp["wsum"] + PS.ALPHA * has)
    qp = np.where(qp >= 1 - 1e-9, 1.0, np.where(qp <= 1e-12, 0.0, qp))
    d = h["donor_pg"][have]
    ix = np.searchsorted(hp["cand"], d)
    ok = (ix < len(hp["cand"])) & (hp["cand"][np.minimum(ix, len(hp["cand"]) - 1)] == d)
    v = np.zeros(len(d))
    v[ok] = qp[ix[ok]]
    out[have] = v
    return out, int((~have).sum())


def run_fold(job):
    """One fold: every query's neighbourhood once, then every organism of that query."""
    fold, J = job
    t0 = time.time()
    st, cat, keys = G["st"], G["cat"], G["keys"]
    arms = ("e3", "q", "kn", "pgfam")
    rows = []
    rel = {k: {a: np.zeros((3, len(BINS) - 1)) for a in arms} for k in keys}
    grid = {k: defaultdict(lambda: np.zeros(2)) for k in keys}
    diag = Counter()
    for md5, nb, reps, srcs in J:
        H = {key: hood(key, nb, reps, st, diag) for key in keys}
        hp = hood("pgfam", nb, reps, st, diag)
        for src, gid, n_cells in srcs:
            rank, mem = members_for(reps, src, cat)
            src_sp, src_gen, _f, _o = cat.ranks_for(src)
            diag["cells"] += 1
            diag[f"clade_{rank}"] += 1
            diag["src_species_unknown"] += int(src_sp is None)
            diag["src_genus_unknown"] += int(src_gen is None)
            mem_pg, _ = sets_for(mem, st, "pgfam")
            # One member list per MIN_CLADE arm. The threshold decides the BACK-OFF as well as
            # the admission, so reusing E3's list would make the arms below PS.MIN_CLADE
            # identical to it by construction (a family clade of 1-2 members is invisible) and
            # the arms above it drop the prior where the real rule backs off to order.
            mem_mc = {mc: (mem if mc == PS.MIN_CLADE else members_for(reps, src, cat, mc)[1])
                      for mc in MIN_CLADES}
            for key in keys:
                h = H[key]
                if h is None:
                    diag[f"{key}_no_neighbour"] += 1
                    continue
                cand, num, w = h["cand"], h["num"], h["wsum"]
                try:
                    truth = st.ids(src, key)
                except F.FunctionStoreError:
                    diag[f"{key}_source_missing"] += 1
                    continue
                M, mmiss = sets_for(mem, st, key)
                usable = [a for a in M.values() if len(a)]
                pi = prevalence(usable, cand)
                y = np.isin(cand, truth, assume_unique=True).astype(float)
                pgf, unp = price_pgfam(h, hp, mem_pg, cand)
                P_ = {"kn": h["kn"], "pgfam": pgf}
                pi_mc = {tuple(mem): (len(usable), pi)}   # one prevalence per distinct member list
                for mc in MIN_CLADES:                     # the alpha / MIN_CLADE grid
                    mm = mem_mc[mc]
                    got = pi_mc.get(tuple(mm))
                    if got is None:
                        Mm, _ = sets_for(mm, st, key)
                        um = [a_ for a_ in Mm.values() if len(a_)]
                        got = pi_mc[tuple(mm)] = (len(um), prevalence(um, cand))
                    n_use, pi_m = got
                    has = 1.0 if n_use >= mc else 0.0
                    for a in ALPHAS:
                        p = (num + a * has * pi_m) / (w + a * has)
                        p = np.where(p >= 1 - 1e-9, 1.0, np.where(p <= 1e-12, 0.0, p))
                        grid[key][(a, mc)] += brier_ll(p, y)
                        if (a, mc) == (PS.ALPHA, PS.MIN_CLADE):
                            P_["e3"] = p
                        elif a == 0.0 and mc == MIN_CLADES[0]:
                            P_["q"] = p
                for arm in arms:
                    rel[key][arm] += reliability(np.clip(P_[arm], 0, 1), y)
                b_ll = {arm: brier_ll(P_[arm], y) for arm in arms}
                rows.append({"md5": md5, "src": src, "group_id": gid, "fold": fold, "key": key,
                             "n_cells": n_cells, "n_pairs": len(cand), "n_truth": int(len(truth)),
                             "n_truth_only": int(len(truth) - y.sum()), "n_nbr": len(h["kept"]),
                             "n_mem": len(mem), "n_mem_usable": len(usable),
                             "n_mem_missing": len(mmiss), "clade_rank": rank or "none",
                             "src_species_known": src_sp is not None,
                             "src_genus_known": src_gen is not None,
                             "pgfam_unpriced": unp, "n_pgfam_nbr": 0 if hp is None else len(hp["kept"]),
                             "excluded_weight": h["excluded_weight"],
                             **{f"bs_{a}": b_ll[a][0] for a in arms},
                             **{f"ll_{a}": b_ll[a][1] for a in arms}})
    log(f"fold {fold}: {len(rows)} rows, {time.time() - t0:.0f}s, rss {rss():.1f} GB")
    return rows, {k: {a: v.tolist() for a, v in d.items()} for k, d in rel.items()}, \
        {k: {f"{a}|{mc}": v.tolist() for (a, mc), v in d.items()} for k, d in grid.items()}, dict(diag)



def build_key_pgfam(gids, st, keys, log_every=2000):
    """{(gid, key): (sorted key ids, the PGFam number of each key's source feature)} for the
    neighbour genomes: production resolves a function's PGFam through the feature that carries it
    (a string with a PGFam first, then the lowest feature number: FunctionStore.source's rule)."""
    out, lost = {}, Counter()
    for i, g in enumerate(gids, 1):
        try:
            rec = st.record(g)
        except F.FunctionStoreError:
            continue
        for key in keys:
            # the genome's own key ids, so a key is never looked up in a table that has not read
            # the genome's strings yet (to_ids would raise KeyNotCarried)
            arr = st.ids(g, key)
            idx = dict(zip(st.to_names(key, arr), arr.tolist()))
            best = {}
            for s, e in rec["fn"].items():
                pg = e["pgfam"]
                if not pg:
                    continue
                n = int(pg[4:])
                vals = [s] if key == "string" else [r.key for r in F.roles(s)]
                for v in vals:
                    if v not in best or (e["fid"], n) < best[v][1]:
                        best[v] = (n, (e["fid"], n))
            vals = [v for v in best if v in idx]
            lost[key] += len(best) - len(vals)
            if vals:
                ids = np.array([idx[v] for v in vals], np.int32)
                o = np.argsort(ids)
                out[(g, key)] = (ids[o], np.array([best[v][0] for v in vals], np.int32)[o])
        if i % log_every == 0:
            log(f"[pgfam map] {i}/{len(gids)} genomes, rss {rss():.1f} GB")
    if sum(lost.values()):
        log(f"[pgfam map] keys not in the genome's own key set: {dict(lost)}")
    return out


# ============================================================================ stages
def stage_run(a):
    os.makedirs(OUT, exist_ok=True)
    keys = tuple(a.keys.split(","))
    st = F.FunctionStore(log=log)
    cat = PS.load_clade_catalogue(CATALOGUE)
    log(f"catalogue {len(cat.genomes)} genomes, generated {cat.meta.get('generated')}, "
        f"current {PS.catalogue_is_current(cat)}")
    d = pilot_cells()
    if a.groups:
        keep = sorted(d.group_id.unique())[:a.groups]
        d = d[d.group_id.isin(keep)]
        log(f"limited to {len(keep)} groups, {len(d)} cells")
    jobs, need = fold_jobs(d, cat, limit=a.limit)
    rep = st.ensure(sorted(need), parse_workers=a.parse_workers)
    log(f"store: {json.dumps({k: (v if not isinstance(v, (list, dict)) else len(v)) for k, v in rep.items()})}")
    nbr = sorted({g for J in jobs.values() for _m, nb, _r, _s in J for g, _w in nb})
    t0 = time.time()
    km = build_key_pgfam(nbr, st, keys)
    log(f"pgfam maps for {len(nbr)} neighbour genomes in {time.time() - t0:.0f}s, rss {rss():.1f} GB")
    for key in keys:                       # warm the id arrays in the parent (shared by fork)
        for g in sorted(need):
            try:
                st.ids(g, key)
            except F.FunctionStoreError:
                pass
        log(f"warmed {key}, rss {rss():.1f} GB")
    G.update(st=st, cat=cat, keys=keys, key_pgfam=km)
    import multiprocessing as mp
    R, rel, grid, diag = [], {}, {}, Counter()
    with mp.get_context("fork").Pool(a.workers) as pool:
        for rows, rl, gr, dg in pool.imap_unordered(run_fold, sorted(jobs.items()), chunksize=1):
            R += rows
            diag.update(dg)
            for k, v in rl.items():
                for arm, m in v.items():
                    rel.setdefault(k, {}).setdefault(arm, np.zeros((3, len(BINS) - 1)))
                    rel[k][arm] += np.array(m)
            for k, v in gr.items():
                for kk, m in v.items():
                    grid.setdefault(k, {}).setdefault(kk, np.zeros(2))
                    grid[k][kk] += np.array(m)
    X = pd.DataFrame(R)
    X.to_parquet(os.path.join(OUT, f"cells{a.tag}.parquet"), index=False)
    json.dump({"reliability": {k: {a2: v.tolist() for a2, v in d2.items()} for k, d2 in rel.items()},
               "grid": {k: {kk: v.tolist() for kk, v in d2.items()} for k, d2 in grid.items()},
               "diag": dict(diag), "keys": list(keys), "n_rows": len(X),
               "catalogue": {k: cat.meta.get(k) for k in ("generated", "n_genomes", "store")},
               "store": {k: (v if not isinstance(v, (list, dict)) else len(v)) for k, v in rep.items()},
               "at": F.now_ct()},
              open(os.path.join(OUT, f"run{a.tag}.json"), "w"), indent=1)
    log(f"wrote {len(X)} rows; cells {diag['cells']}")


def stage_score(a):
    X = pd.read_parquet(os.path.join(OUT, f"cells{a.tag}.parquet"))
    run = json.load(open(os.path.join(OUT, f"run{a.tag}.json")))
    rng = np.random.default_rng(SEED)
    out = {"n_rows": len(X), "keys": run["keys"], "diag": run["diag"],
           "catalogue": run["catalogue"], "at": F.now_ct()}
    for key, Xk in X.groupby("key"):
        gk, inv = np.unique(Xk.group_id, return_inverse=True)
        I = rng.integers(0, len(gk), (2000, len(gk)))

        def ratio(num, den):
            a_ = np.bincount(inv, weights=num, minlength=len(gk))
            b_ = np.bincount(inv, weights=den, minlength=len(gk))
            v = a_[I].sum(1) / np.maximum(b_[I].sum(1), 1e-12)
            return [round(float(a_.sum() / b_.sum()), 5), round(float(np.percentile(v, 2.5)), 5),
                    round(float(np.percentile(v, 97.5)), 5)]
        npair = Xk.n_pairs.to_numpy(float)
        nto = Xk.n_truth_only.to_numpy(float)
        ll_to = -np.log(CLIP[0])
        r = {"n_cells": int(len(Xk)), "n_groups": int(len(gk)), "pairs": int(npair.sum()),
             "truth_only_pairs": int(nto.sum()),
             "median_pairs_per_cell": float(np.median(npair)),
             "clade_rank": Xk.clade_rank.value_counts().to_dict(),
             "member_coverage_mean": round(float((Xk.n_mem_usable / Xk.n_mem.clip(lower=1)).mean()), 4),
             "pgfam_unpriced_share": round(float(Xk.pgfam_unpriced.sum() / npair.sum()), 5)}
        for arm in ("e3", "q", "kn", "pgfam"):
            r[f"brier_{arm}"] = ratio(Xk[f"bs_{arm}"].to_numpy(), npair)
            r[f"logloss_{arm}"] = ratio(Xk[f"ll_{arm}"].to_numpy(), npair)
            r[f"brier_{arm}_with_truth_only"] = ratio(Xk[f"bs_{arm}"].to_numpy() + nto, npair + nto)
            r[f"logloss_{arm}_with_truth_only"] = ratio(Xk[f"ll_{arm}"].to_numpy() + ll_to * nto,
                                                        npair + nto)
        for arm in ("q", "kn", "pgfam"):
            r[f"brier_e3_minus_{arm}"] = ratio(Xk["bs_e3"].to_numpy() - Xk[f"bs_{arm}"].to_numpy(),
                                               npair)
            r[f"logloss_e3_minus_{arm}"] = ratio(Xk["ll_e3"].to_numpy() - Xk[f"ll_{arm}"].to_numpy(),
                                                 npair)
        # alpha / MIN_CLADE grid: pooled over the pilot cells of this key
        gr = run["grid"].get(key, {})
        tot = npair.sum()
        r["grid_logloss_per_pair"] = {k: round(v[1] / tot, 5) for k, v in sorted(gr.items())}
        r["grid_brier_per_pair"] = {k: round(v[0] / tot, 5) for k, v in sorted(gr.items())}
        if gr:
            best = min(gr, key=lambda k: gr[k][1])
            r["grid_best_logloss"] = {"alpha|min_clade": best,
                                      "logloss_per_pair": round(gr[best][1] / tot, 5),
                                      "shipped_alpha2_min_clade3":
                                          round(gr["2.0|3"][1] / tot, 5) if "2.0|3" in gr else None}
        rl = run["reliability"].get(key, {})
        r["reliability"] = {arm: [{"bin": f"{BINS[i]:.1f}-{min(BINS[i + 1], 1):.1f}",
                                   "n": int(m[0][i]), "mean_p": round(m[1][i] / m[0][i], 4),
                                   "obs": round(m[2][i] / m[0][i], 4)}
                                  for i in range(len(BINS) - 1) if m[0][i]]
                            for arm, m in ((a2, np.array(v)) for a2, v in rl.items())}
        out[key] = r
    json.dump(out, open(os.path.join(OUT, f"summary{a.tag}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("diag",)}, indent=1)[:12000])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=["run", "score"])
    ap.add_argument("--keys", default="role,string")
    ap.add_argument("--workers", type=int, default=5, help="fold workers (<= 12 threads on FM)")
    ap.add_argument("--parse-workers", type=int, default=4)
    ap.add_argument("--groups", type=int, default=0, help="smoke test: first N pilot groups")
    ap.add_argument("--limit", type=int, default=0, help="smoke test: first N queries per fold")
    ap.add_argument("--alphas", default="", help="comma list; 0 and 2 are always included")
    ap.add_argument("--min-clades", default="", help="comma list; 3 is always included")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    global ALPHAS, MIN_CLADES
    if a.alphas:
        ALPHAS = tuple(sorted({0.0, PS.ALPHA} | {float(x) for x in a.alphas.split(",")}))
    if a.min_clades:
        MIN_CLADES = tuple(sorted({PS.MIN_CLADE} | {int(x) for x in a.min_clades.split(",")}))
    log(f"grid: alphas {ALPHAS}, min_clades {MIN_CLADES}")
    globals()[f"stage_{a.stage}"](a)


if __name__ == "__main__":
    main()
