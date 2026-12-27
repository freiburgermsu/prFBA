#!/usr/bin/env python
"""Reference SELECTION keyed on PGFams vs on function strings (task 'selection', 2026-12-22).

Runs select_references.select_representatives over the same hit records with four gene keys
  pg_cache   BV-BRC PGFams from the benchmark's own per-fold PGFam cache (what production used)
  pg_store   the same PGFams, read from the fv1 function-string store (a one-source control)
  string     whole RAST function strings
  role       single functions (ModelSEED split + normalize_role) -- THE key (Andrew, 12-22)
  role_drop  role, hypothetical proteins removed
  role_split role, one key per hypothetical FEATURE (the opposite bound)
in both selection modes (tie = the shipped exact-tie union with the P3 gene-count tie-break on,
as run_prfba_fold.predict runs it; legacy = the ordered reducer, where the gene SETS drive
stage 7), and reports what changes: the selected set, its size, its order, the stage that
differs, and the EC / ModelSEED-reaction F1 of the union of the picks.

Scoring is ONE vocabulary for every arm: a genome's content is derived from its own function
strings (EC by function_maps.EC_RE, reactions by the template search roles), truth included, so
an arm differs only by WHICH genomes it picked. The vote stage is scored separately
(stage vote16s), where each key votes in its own space.

Stages: plan | run16s | mag | vote16s | report.  Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import copy
import glob
import hashlib
import json
import os
import resource
import sys
import time
from collections import Counter

import numpy as np
import orjson
import pandas as pd

FV = "/home/freiburger/Documents/prFBA-fv"
REPO = "/home/freiburger/Documents/prFBA"
SHARED = os.path.join(REPO, "region_validation", "shared_reference")
CONS = os.path.join(SHARED, "picrust2_matching_review", "consensus")
sys.path.insert(0, FV)
sys.path.insert(0, os.path.join(REPO, "region_validation_d100", "picrust2_comparison", "scripts"))
import function_maps as FM          # noqa: E402  (split_role, convert_to_search_role, EC_RE)
import function_strings as F        # noqa: E402
import pfunc_estimator as PE        # noqa: E402
import select_references as SR      # noqa: E402

OUT = os.path.expanduser("~/prfba_funcvote/fvbuild/selection")
PILOT = os.path.expanduser("~/prfba_funcvote/fv_pilot/pilot_groups.json")
CELLS = os.path.join(CONS, "work", "ec", "ec_scored_cells.csv.gz")
FMAPS = os.path.join(REPO, "region_validation_d100", "picrust2_comparison", "data", "function_maps.json")
MAGRUNS = os.path.join(REPO, "mag_pipeline", "runs", "salterns_all", "*", "iter0", "hits_mapped.json")
N_RECORDS = 2000

# the benchmark's frozen selection knobs (run_prfba_fold.FROZEN['prfba']); equal to DEFAULT_KNOBS
BASE = {"t_species": 0.987, "t_genus": 0.945, "t_family": 0.865, "family_floor": 0.865,
        "decay_tau": 0.01}
KEYS = ("pg_cache", "pg_store", "string", "role", "role_drop", "role_split")
MODES = {"tie": {}, "legacy": {"select_all": False}}


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def rss():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)


# ============================================================================ content
class Content:
    """Genome -> (EC ids, reaction ids), from the genome's own function strings. One memo per
    string id (the store's ids are stable for one index), so a string is parsed once."""

    def __init__(self, store):
        self.st = store
        self.RR, _ = FM.load_templates()
        self.ec_ix, self.rx_ix, self.role_ix = {}, {}, {}
        self.s_ec, self.s_rx = {}, {}          # string id -> np.int32 arrays
        self.r_ec, self.r_rx = {}, {}          # role key -> arrays (first spelling seen)
        self.g = {}                            # genome -> (ec, rxn)

    def _parts(self, text):
        ec = sorted(self.ec_ix.setdefault(e, len(self.ec_ix)) for e in set(FM.EC_RE.findall(text)))
        rx = set()
        for p in (q.strip() for q in FM.split_role(text) if q.strip()):
            rx |= self.RR.get(FM.convert_to_search_role(p), set())
        return (np.array(ec, np.int32),
                np.array(sorted(self.rx_ix.setdefault(r, len(self.rx_ix)) for r in rx), np.int32))

    def _string(self, sid, text):
        if sid not in self.s_ec:
            self.s_ec[sid], self.s_rx[sid] = self._parts(text)
            for part in (q.strip() for q in FM.split_role(text) if q.strip()):
                k = F.normalize_role(part)
                if k and k not in self.r_ec:
                    self.r_ec[k], self.r_rx[k] = self._parts(part)
        return self.s_ec[sid], self.s_rx[sid]

    def genome(self, gid):
        gid = str(gid)
        if gid not in self.g:
            sids = self.st.ids(gid, "string")
            new = [int(i) for i in sids.tolist() if i not in self.s_ec]
            for sid, text in zip(new, self.st.to_names("string", new)):
                self._string(sid, text)
            self.g[gid] = (_u([self.s_ec[int(i)] for i in sids.tolist()]),
                           _u([self.s_rx[int(i)] for i in sids.tolist()]))
        return self.g[gid]

    def union(self, gids):
        parts = [self.genome(g) for g in gids]
        return _u([p[0] for p in parts]), _u([p[1] for p in parts])

    def roles(self, keys):
        """Content of role keys (first spelling seen while parsing strings)."""
        have = [k for k in keys if k in self.r_ec]
        return _u([self.r_ec[k] for k in have]), _u([self.r_rx[k] for k in have]), len(keys) - len(have)


def _u(arrs):
    arrs = [a for a in arrs if len(a)]
    return np.unique(np.concatenate(arrs)) if arrs else np.zeros(0, np.int32)


def f1(pred, truth):
    n = len(pred) + len(truth)
    return 2 * int(np.intersect1d(pred, truth, assume_unique=True).size) / n if n else 1.0


# ============================================================================ providers
def cache_provider(sets):
    """bvbrc_gene_provider-shaped provider over an in-memory {gid: set} (the benchmark's
    per-fold PGFam subset), exactly as prfba_selection._cache_only_provider."""
    def provider(gid):
        v = sets.get(str(gid))
        return v if v is not None else set()
    provider.cache = sets
    return provider


def providers(store, pg_sets):
    out = {"pg_cache": cache_provider(pg_sets)}
    out["pg_store"] = SR.function_gene_provider("pgfam", store=store)
    out["string"] = SR.function_gene_provider("string", store=store)
    out["role"] = SR.function_gene_provider("role", store=store)
    out["role_drop"] = SR.function_gene_provider("role", store=store, hypothetical="drop")
    out["role_split"] = SR.function_gene_provider("role", store=store, hypothetical="split")
    return out


def select(rec, prov, mode, knobs=None):
    k = {**BASE, **MODES[mode], **(knobs or {})}
    return SR.select_representatives(rec, knobs=k, gene_provider=prov,
                                     gene_count_fn=SR.gene_count_from_provider(prov))


def picks(sel):
    return [str(s["genome_id"]) for s in sel.get("selected") or []]


def stage_of(sel):
    """{genome_id: the stage that excluded it} for one selection."""
    return {str(d["genome_id"]): d["stage"] for d in sel.get("decisions") or []
            if d["disposition"] == "excluded"}


# ============================================================================ plan
def stage_plan(a):
    pg = set(json.load(open(PILOT)))
    d = pd.read_csv(CELLS, usecols=["md5", "fold", "group_id", "src", "abstained"],
                    dtype={"src": str, "group_id": str, "md5": str})
    d = d[d.group_id.isin(pg) & (d.abstained.astype(int) == 0)]
    md5s = sorted(d.md5.unique())[:N_RECORDS]
    d = d[d.md5.isin(md5s)]
    plan = {}
    for (fold, md5), g in d.groupby(["fold", "md5"]):
        plan.setdefault(str(fold), {})[md5] = sorted(set(g.src))
    json.dump({"n_records": len(md5s), "n_cells": len(d), "groups": sorted(set(d.group_id)),
               "by_fold": plan}, open(os.path.join(OUT, "plan.json"), "w"))
    log(f"plan: {len(md5s)} records, {len(d)} (record, organism) pairs, "
        f"{d.group_id.nunique()} pilot groups, folds {sorted(plan)}")


# ============================================================================ 16S selection
def stage_run16s(a):
    plan = json.load(open(os.path.join(OUT, "plan.json")))["by_fold"]
    store = F.FunctionStore(log=None)
    con = Content(store)
    rows, misses, t0, prep = [], Counter(), time.time(), {}
    for fold in sorted(plan):
        want = plan[fold]
        if a.limit:
            want = {m: want[m] for m in sorted(want)[:a.limit]}
        hits = orjson.loads(open(os.path.join(SHARED, "data", "prfba", f"f{int(fold):02d}_d100",
                                              "hits", "asv_top20_alignment_hits.json"), "rb").read())
        pgc = json.load(open(os.path.join(SHARED, "data", "prfba", f"f{int(fold):02d}_d100",
                                          "_cache_pgfam_subset.json")))
        pg_sets = {g: set(v) for g, v in pgc.items()}
        del pgc
        prov = providers(store, pg_sets)
        log(f"fold {fold}: {len(want)} records, {len(pg_sets)} cached PGFam sets, rss {rss()} GB")
        for n, (md5, srcs) in enumerate(sorted(want.items()), 1):
            rec = hits.get(md5)
            if rec is None:
                misses["no_hit_record"] += 1
                continue
            gids = sorted({str(h["genome_id"]) for h in (rec.get("top20") or [])})
            store.ensure(gids)
            sels = {(k, m): select(rec, prov[k], m) for k in KEYS for m in MODES}
            base = sels[("pg_cache", "tie")]
            row = {"fold": int(fold), "md5": md5, "n_srcs": len(srcs),
                   "tier": base["tier"], "n_hits": len(rec.get("top20") or [])}
            for (k, m), s in sels.items():
                p = picks(s)
                row[f"picks_{k}_{m}"] = ",".join(p)
                row[f"n_{k}_{m}"] = len(p)
                ec, rx = con.union(p) if p else (np.zeros(0, np.int32), np.zeros(0, np.int32))
                row[f"necu_{k}_{m}"], row[f"nrxu_{k}_{m}"] = len(ec), len(rx)
                for src in srcs[:1]:        # F1 columns are per (record, organism): see below
                    pass
                row[f"_ec_{k}_{m}"], row[f"_rx_{k}_{m}"] = ec, rx
            for src in srcs:
                tec, trx = con.genome(src)
                r = dict(row, src=src, n_truth_ec=len(tec), n_truth_rxn=len(trx))
                for (k, m) in sels:
                    r[f"ecf1_{k}_{m}"] = f1(row[f"_ec_{k}_{m}"], tec)
                    r[f"rxf1_{k}_{m}"] = f1(row[f"_rx_{k}_{m}"], trx)
                for key in [c for c in r if c.startswith("_")]:
                    del r[key]
                rows.append(r)
            if n % 100 == 0:
                log(f"fold {fold}: {n}/{len(want)} records, {len(rows)} rows, {time.time()-t0:.0f}s, rss {rss()} GB")
        for k, v in prov.items():
            if hasattr(v, "report"):
                r = v.report()
                prep.setdefault(k, Counter()).update(
                    {x: (len(y) if isinstance(y, list) else (y if isinstance(y, int) else 0))
                     for x, y in r.items()})
        del hits, pg_sets, prov
    df = pd.DataFrame(rows)
    df.to_parquet(os.path.join(OUT, f"sel16s{a.tag}.parquet"))
    json.dump({"misses": dict(misses), "rows": len(df), "store": {k: dict(v) for k, v in prep.items()},
               "seconds": round(time.time() - t0, 1), "maxrss_gb": rss(),
               "n_ec_vocab": len(con.ec_ix), "n_rxn_vocab": len(con.rx_ix)},
              open(os.path.join(OUT, f"sel16s{a.tag}_meta.json"), "w"), indent=1)
    log(f"run16s: {len(df)} rows in {time.time()-t0:.0f}s, maxrss {rss()} GB")


# ============================================================================ MAG selection
def _mag_inputs():
    """([hits_mapped.json to run], [duplicate paths skipped]).

    `runs/salterns_all/*/iter0/hits_mapped.json` matches 78 directories but only 39 distinct
    files: every run `X` has a byte-identical copy in `X.combined_031` (checked 2026-12-22:
    78 paths, 39 md5s). Running both counted every MAG record TWICE, so the MAG arm's N and its
    change counts were doubled. Keep the shortest path of each identical file (the plain run)."""
    best = {}
    for p in sorted(glob.glob(MAGRUNS)):
        with open(p, "rb") as fh:
            h = hashlib.sha256(fh.read()).hexdigest()
        if h not in best or (len(p), p) < (len(best[h]), best[h]):
            best[h] = p
    keep = set(best.values())
    return sorted(keep), [p for p in sorted(glob.glob(MAGRUNS)) if p not in keep]


def stage_mag(a):
    """The MAG route: synth.select's record (majority filter + ANI_KNOBS) under each key.
    There is no truth genome for a MAG, so only the picks and the union's content are reported."""
    sys.path.insert(0, REPO)
    from mag_pipeline import synth as SY          # majority_filter, ANI_KNOBS via mag_skani_hits
    from mag_skani_hits import ANI_KNOBS
    import mag_pipeline.refs as R                 # noqa: F401  (AF_SELECT_MIN, used by synth)
    store = F.FunctionStore(log=None)
    con = Content(store)
    prov = providers(store, {})                   # no PGFam cache here: pg_store is the PGFam arm
    rows, t0 = [], time.time()
    files, dup = _mag_inputs()
    files = files[: a.limit or None]
    for i, path in enumerate(files, 1):
        run = path.split("/")[-3]
        recs = json.load(open(path))
        for mag, rec in sorted(recs.items()):
            rec2, info = SY.majority_filter(rec, ANI_KNOBS.get("anchor_af_rel"), ANI_KNOBS["family_floor"])
            gids = sorted({str(h["genome_id"]) for h in (rec2.get("top20") or [])})
            store.ensure(gids)
            row = {"run": run, "mag": mag, "n_hits": len(rec2.get("top20") or [])}
            for k in [x for x in KEYS if x != "pg_cache"]:
                for m in MODES:
                    s = select(rec2, prov[k], m, knobs=ANI_KNOBS)
                    p = picks(s)
                    row[f"picks_{k}_{m}"] = ",".join(p)
                    row[f"n_{k}_{m}"] = len(p)
                    row[f"tier"] = s["tier"]
                    ec, rx = con.union(p) if p else (np.zeros(0, np.int32), np.zeros(0, np.int32))
                    row[f"necu_{k}_{m}"], row[f"nrxu_{k}_{m}"] = len(ec), len(rx)
            rows.append(row)
        if i % 10 == 0:
            log(f"mag: {i}/{len(files)} runs, {len(rows)} MAGs, {time.time()-t0:.0f}s, rss {rss()} GB")
    df = pd.DataFrame(rows)
    df.to_parquet(os.path.join(OUT, f"selmag{a.tag}.parquet"))
    json.dump({"runs": len(files), "duplicate_inputs_skipped": dup, "mags": len(df), "seconds": round(time.time() - t0, 1),
               "maxrss_gb": rss(),
               "store": {k: {x: (y if not isinstance(y, list) else len(y)) for x, y in v.report().items()}
                         for k, v in prov.items() if hasattr(v, "report")}},
              open(os.path.join(OUT, f"selmag{a.tag}_meta.json"), "w"), indent=1)
    log(f"mag: {len(df)} MAGs in {time.time()-t0:.0f}s, maxrss {rss()} GB")


# ============================================================================ the vote
def stage_vote16s(a):
    """What the selection does to the VOTE. The vote's neighbours are built from the hits with
    reps_first=False, so the picks enter only (a) as the fallback when nothing survives stage 0
    and (b) through F2 (the PGFam vote's 'functions of the reps' PGFam-less features'). Both are
    measured here, per key, with each key voting in its own space."""
    plan = json.load(open(os.path.join(OUT, "plan.json")))["by_fold"]
    store = F.FunctionStore(log=None)
    con = Content(store)
    maps = json.load(open(FMAPS))
    pg_ec = {p: np.array(sorted({con.ec_ix.setdefault(e, len(con.ec_ix)) for e in v}), np.int32)
             for p, v in maps["pgfam_ec"].items()}
    pg_rx = {p: np.array(sorted({con.rx_ix.setdefault(r, len(con.rx_ix)) for r in v}), np.int32)
             for p, v in maps["pgfam_rxn"].items()}
    del maps
    rows, t0 = [], time.time()
    for fold in sorted(plan):
        want = plan[fold]
        if a.limit:
            want = {m: want[m] for m in sorted(want)[:a.limit]}
        hits = orjson.loads(open(os.path.join(SHARED, "data", "prfba", f"f{int(fold):02d}_d100",
                                              "hits", "asv_top20_alignment_hits.json"), "rb").read())
        pgc = json.load(open(os.path.join(SHARED, "data", "prfba", f"f{int(fold):02d}_d100",
                                          "_cache_pgfam_subset.json")))
        pg_sets = {g: set(v) for g, v in pgc.items()}
        del pgc
        prov = providers(store, pg_sets)
        log(f"vote fold {fold}: {len(want)} records, rss {rss()} GB")
        for n, (md5, srcs) in enumerate(sorted(want.items()), 1):
            rec = hits.get(md5)
            if rec is None:
                continue
            gids = sorted({str(h["genome_id"]) for h in (rec.get("top20") or [])})
            store.ensure(gids)
            row = {"fold": int(fold), "md5": md5}
            sels = {k: select(rec, prov[k], "tie") for k in ("pg_cache", "string", "role")}
            reps = {k: picks(s) for k, s in sels.items()}
            base = sels["pg_cache"]
            st = Counter(d["stage"] for d in base["decisions"] if d["disposition"] == "excluded")
            # how many records the P3 tie-break could even touch: a species collision inside the
            # exact-tie window is the ONLY way the gene key reaches a union-mode selection
            row["n_species_dedup"] = int(st.get("species_dedup", 0))
            row["n_in_window"] = int(len(reps["pg_cache"]) + st.get("species_dedup", 0))
            row["tier"] = base["tier"]
            for k, p in reps.items():
                row[f"picks_{k}"] = ",".join(p)
            for k, rp in reps.items():
                info = {}
                nb = PE.neighbours_from_hits(rec, reps=rp, dedup="species", reps_first=False, info=info)
                row[f"nbrs_{k}"] = ",".join(g for g, _ in nb)
                row[f"fallback_{k}"] = bool(info.get("fallback_reps"))
                ec, rx, nkept = _vote_content(k, nb, rp, store, con, pg_sets, pg_ec, pg_rx)
                row[f"nkept_{k}"], row[f"nec_{k}"], row[f"nrx_{k}"] = nkept, len(ec), len(rx)
                row[f"_ec_{k}"], row[f"_rx_{k}"] = ec, rx
            for src in srcs:
                tec, trx = con.genome(src)
                r = dict(row, src=src)
                for k in reps:
                    r[f"ecf1_{k}"] = f1(row[f"_ec_{k}"], tec)
                    r[f"rxf1_{k}"] = f1(row[f"_rx_{k}"], trx)
                for c in [x for x in r if x.startswith("_")]:
                    del r[c]
                rows.append(r)
            if n % 100 == 0:
                log(f"vote fold {fold}: {n}/{len(want)}, {time.time()-t0:.0f}s, rss {rss()} GB")
        del hits, pg_sets, prov
    df = pd.DataFrame(rows)
    df.to_parquet(os.path.join(OUT, f"vote16s{a.tag}.parquet"))
    log(f"vote16s: {len(df)} rows in {time.time()-t0:.0f}s, maxrss {rss()} GB")


def _vote_content(key, nb, reps, store, con, pg_sets, pg_ec, pg_rx):
    """The consensus vote in one key's space -> (EC ids, reaction ids, kept neighbours).
    PGFam: the shipped rule (q >= 0.5, then F2 = function strings only on the reps' PGFam-less
    features). string / role: the same vote in that key, no F2 (Andrew, 12-22: a function
    without a PGFam must WIN the vote, so nothing unvoted is added)."""
    thr = 0.5 - 1e-12
    if key == "pg_cache":
        kept = [(g, w) for g, w in nb if pg_sets.get(g)]
        tot = sum(w for _, w in kept)
        num = Counter()
        for g, w in kept:
            for p in pg_sets[g]:
                num[p] += w
        voted = [p for p, v in num.items() if tot and v / tot >= thr]
        ec = _u([pg_ec[p] for p in voted if p in pg_ec])
        rx = _u([pg_rx[p] for p in voted if p in pg_rx])
        f2e, f2r = _f2(reps, store, con)
        return _u([ec, f2e]), _u([rx, f2r]), len(kept)
    k = "string" if key == "string" else "role"
    kept, arrs = [], []
    for g, w in nb:
        a = store.ids(g, k)
        if len(a):
            kept.append((g, w))
            arrs.append(a)
    if not kept:
        return np.zeros(0, np.int32), np.zeros(0, np.int32), 0
    w = np.array([x for _, x in kept], float)
    cat = np.concatenate(arrs)
    u, inv = np.unique(cat, return_inverse=True)
    q = np.bincount(inv, weights=w[np.repeat(np.arange(len(arrs)), [len(x) for x in arrs])]) / w.sum()
    voted = u[q >= thr]
    if k == "string":
        names = store.to_names("string", voted)
        for sid, text in zip(voted.tolist(), names):
            con._string(int(sid), text)
        return (_u([con.s_ec[int(i)] for i in voted.tolist()]),
                _u([con.s_rx[int(i)] for i in voted.tolist()]), len(kept))
    ec, rx, _lost = con.roles(store.to_names("role", voted))
    return ec, rx, len(kept)


_F2 = {}


def _f2(reps, store, con):
    """F2 of the PGFam vote: the content of function strings carried ONLY by the reps' features
    without a PGFam (consensus_vote.f2_functions, read from the records; memoized per genome)."""
    ec, rx = [], []
    for g in reps:
        if g not in _F2:
            rec = store.record(g)
            with_pg = {s for s, e in rec["fn"].items() if e["pgfams"]}
            e1, r1 = [], []
            for s, e in rec["fn"].items():
                if not e["pgfams"] and s not in with_pg:
                    a, b = con._parts(s)
                    e1.append(a)
                    r1.append(b)
            _F2[g] = (_u(e1), _u(r1))
        a, b = _F2[g]
        ec.append(a)
        rx.append(b)
    return _u(ec), _u(rx)


# ============================================================================ deployment
EK = "/home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits_d100"


def stage_deploy(a):
    """The regime the benchmark cannot show: a real include-self deployment (EmilyKin d100,
    3,950 ASVs, the shipped exact-tie union with the P3 tie-break on), where conspecific
    assemblies DO collide in the tie window, so the gene key can decide a species' representative.
    The PGFam arm reads the deployment's own tie-set cache (the production numbers). ASVs whose
    tie-set genomes are not all in the function store are reported and scored separately, so a
    key difference is never a coverage difference."""
    store = F.FunctionStore(log=None)
    con = Content(store)
    hits = orjson.loads(open(os.path.join(EK, "asv_top20_alignment_hits.json"), "rb").read())
    tie = json.load(open(os.path.join(EK, "gene_families_tieset.json")))
    pg_sets = {g: set(v) for g, v in tie.items()}
    del tie
    prov = providers(store, pg_sets)
    have = store.available()
    log(f"deploy: {len(hits)} ASVs, {len(pg_sets)} tie-set PGFam sets, rss {rss()} GB")
    rows, t0 = [], time.time()
    for n, (asv, rec) in enumerate(sorted(hits.items()), 1):
        gids = sorted({str(h["genome_id"]) for h in (rec.get("top20") or [])})
        base = select(rec, prov["pg_cache"], "tie")
        bp = picks(base)
        st = Counter(d["stage"] for d in base["decisions"] if d["disposition"] == "excluded")
        # only the genomes the tie-break can be asked about need a record for a fair contrast
        pool = set(bp) | {str(d["genome_id"]) for d in base["decisions"]
                          if d["stage"] == "species_dedup"}
        covered = pool <= have
        row = {"asv": asv, "tier": base["tier"], "n_species_dedup": int(st.get("species_dedup", 0)),
               "covered": covered, "picks_pg_cache": ",".join(bp), "n_pg_cache": len(bp)}
        ec, rx = con.union([g for g in bp if g in have]) if bp else (np.zeros(0, np.int32), np.zeros(0, np.int32))
        row["necu_pg_cache"], row["nrxu_pg_cache"] = len(ec), len(rx)
        if covered:
            store.ensure([g for g in gids if g in have])
            for k in [x for x in KEYS if x != "pg_cache"]:
                s2 = select(rec, prov[k], "tie")
                p = picks(s2)
                row[f"picks_{k}"], row[f"n_{k}"] = ",".join(p), len(p)
                ec, rx = con.union([g for g in p if g in have]) if p else (np.zeros(0, np.int32),
                                                                           np.zeros(0, np.int32))
                row[f"necu_{k}"], row[f"nrxu_{k}"] = len(ec), len(rx)
        rows.append(row)
        if n % 500 == 0:
            log(f"deploy: {n}/{len(hits)} ASVs, {time.time()-t0:.0f}s, rss {rss()} GB")
    d = pd.DataFrame(rows)
    d.to_parquet(os.path.join(OUT, f"deploy{a.tag}.parquet"))
    cov = d[d.covered]
    out = {"asvs": len(d), "covered": int(len(cov)),
           "records_with_a_species_collision": int((d.n_species_dedup > 0).sum()),
           "collisions_total": int(d.n_species_dedup.sum()),
           "covered_with_a_collision": int((cov.n_species_dedup > 0).sum()),
           "mean_size_pg_cache": round(float(cov.n_pg_cache.mean()), 3),
           "by_key": {}}
    for k in [x for x in KEYS if x != "pg_cache"]:
        same = cov.picks_pg_cache == cov[f"picks_{k}"]
        setd = cov.apply(lambda r: set(r.picks_pg_cache.split(",")) != set(r[f"picks_{k}"].split(",")), axis=1)
        coll = cov.n_species_dedup > 0
        out["by_key"][k] = {
            "records_changed": int((~same).sum()), "set_changed": int(setd.sum()),
            "order_only": int((~same & ~setd).sum()),
            "size_changed": int((cov.n_pg_cache != cov[f"n_{k}"]).sum()),
            "changed_among_collision_records": int((~same & coll).sum()),
            "mean_size": round(float(cov[f"n_{k}"].mean()), 3),
            "mean_union_ec": [round(float(cov.necu_pg_cache.mean()), 1), round(float(cov[f"necu_{k}"].mean()), 1)],
            "mean_union_rxn": [round(float(cov.nrxu_pg_cache.mean()), 1), round(float(cov[f"nrxu_{k}"].mean()), 1)],
        }
    json.dump(out, open(os.path.join(OUT, f"deploy{a.tag}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    log(f"deploy: {len(d)} ASVs in {time.time()-t0:.0f}s, maxrss {rss()} GB")


# ============================================================================ why
def stage_why(a):
    """For every 16S record whose picks differ between the PGFam arm and a function-string arm,
    name the stage each arm gave the genomes in the symmetric difference, and the genomes' gene
    counts under both keys. Re-runs only those records."""
    df = pd.read_parquet(os.path.join(OUT, f"sel16s{a.tag}.parquet")).drop_duplicates("md5")
    todo = {}
    for m in MODES:
        for k in [x for x in KEYS if x != "pg_cache"]:
            d = df[df[f"picks_pg_cache_{m}"] != df[f"picks_{k}_{m}"]]
            for fold, md5 in zip(d.fold, d.md5):
                todo.setdefault(str(fold), set()).add(md5)
    log(f"why: {sum(len(v) for v in todo.values())} records differ in at least one arm")
    store = F.FunctionStore(log=None)
    rows = []
    for fold in sorted(todo):
        hits = orjson.loads(open(os.path.join(SHARED, "data", "prfba", f"f{int(fold):02d}_d100",
                                              "hits", "asv_top20_alignment_hits.json"), "rb").read())
        pg_sets = {g: set(v) for g, v in json.load(open(os.path.join(
            SHARED, "data", "prfba", f"f{int(fold):02d}_d100", "_cache_pgfam_subset.json"))).items()}
        prov = providers(store, pg_sets)
        for md5 in sorted(todo[fold]):
            rec = hits[md5]
            store.ensure(sorted({str(h["genome_id"]) for h in rec["top20"]}))
            sels = {(k, m): select(rec, prov[k], m) for k in KEYS for m in MODES}
            for m in MODES:
                b = sels[("pg_cache", m)]
                bp, bs = set(picks(b)), stage_of(b)
                for k in [x for x in KEYS if x != "pg_cache"]:
                    s = sels[(k, m)]
                    kp, ks = set(picks(s)), stage_of(s)
                    anchor = picks(b)[0] if picks(b) else None
                    for g in sorted(bp ^ kp):
                        row = {"fold": int(fold), "md5": md5, "mode": m, "arm": k, "genome": g,
                               "in_base": g in bp, "in_arm": g in kp,
                               "base_stage": bs.get(g, "selected"), "arm_stage": ks.get(g, "selected"),
                               "n_pgfam": len(prov["pg_cache"](g)), "n_key": len(prov[k](g)),
                               "anchor": anchor}
                        # the novelty the two keys see for this genome against the base anchor:
                        # |C \ A| / |C|, the quantity the legacy reducer's stage 7 thresholds
                        if anchor and anchor != g:
                            for nm, pv in (("pgfam", prov["pg_cache"]), ("key", prov[k])):
                                A, C = pv(anchor), pv(g)
                                row[f"novel_{nm}"] = round(len(C - A) / max(len(C), 1), 4)
                        rows.append(row)
        del hits, pg_sets, prov
    d = pd.DataFrame(rows)
    d.to_parquet(os.path.join(OUT, f"why{a.tag}.parquet"))
    out = {}
    for m in MODES:
        x = d[d["mode"] == m]
        out[m] = {"rows": len(x), "records": int(x.md5.nunique()),
                  "stage_pairs": {f"{a2}->{b2}": int(c) for (a2, b2), c in
                                  Counter(zip(x.base_stage, x.arm_stage)).most_common(12)},
                  "by_arm": {k: int((x.arm == k).sum()) for k in x.arm.unique()}}
    json.dump(out, open(os.path.join(OUT, f"why{a.tag}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


# ============================================================================ report
def _same(df, a, b, col="picks_"):
    return (df[col + a] == df[col + b])


def stage_report(a):
    out = {}
    p16 = os.path.join(OUT, f"sel16s{a.tag}.parquet")
    if os.path.exists(p16):
        out["16s"] = _report_sel(pd.read_parquet(p16), per_record="md5")
    pm = os.path.join(OUT, f"selmag{a.tag}.parquet")
    if os.path.exists(pm):
        out["mag"] = _report_sel(pd.read_parquet(pm), per_record=["run", "mag"],
                                 keys=[k for k in KEYS if k != "pg_cache"], base="pg_store", f1=False)
    pv = os.path.join(OUT, f"vote16s{a.tag}.parquet")
    if os.path.exists(pv):
        v = pd.read_parquet(pv)
        out["vote"] = {
            "rows": len(v), "records": int(v.md5.nunique()),
            "neighbours_equal_pg_vs_role": int((v.nbrs_pg_cache == v.nbrs_role).sum()),
            "neighbours_equal_pg_vs_string": int((v.nbrs_pg_cache == v.nbrs_string).sum()),
            "fallback_records": {k: int(v[f"fallback_{k}"].sum()) for k in ("pg_cache", "string", "role")},
            "mean_ec_f1": {k: round(float(v[f"ecf1_{k}"].mean()), 4) for k in ("pg_cache", "string", "role")},
            "mean_rxn_f1": {k: round(float(v[f"rxf1_{k}"].mean()), 4) for k in ("pg_cache", "string", "role")},
            "mean_size": {k: round(float(v[f"nec_{k}"].mean()), 1) for k in ("pg_cache", "string", "role")},
            "kept_neighbours": {k: round(float(v[f"nkept_{k}"].mean()), 2) for k in ("pg_cache", "string", "role")},
        }
    json.dump(out, open(os.path.join(OUT, f"report{a.tag}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


def _report_sel(df, per_record, keys=KEYS, base="pg_cache", f1=True):
    per_record = [per_record] if isinstance(per_record, str) else list(per_record)
    rec = df.drop_duplicates(per_record)
    o = {"rows": len(df), "records": len(rec)}
    for m in MODES:
        d = {}
        for k in keys:
            if k == base:
                continue
            same = (rec[f"picks_{base}_{m}"] == rec[f"picks_{k}_{m}"])
            sized = (rec[f"n_{base}_{m}"] != rec[f"n_{k}_{m}"])
            setd = rec.apply(lambda r: set(r[f"picks_{base}_{m}"].split(",")) !=
                             set(r[f"picks_{k}_{m}"].split(",")), axis=1)
            d[k] = {"records_changed": int((~same).sum()),
                    "set_changed": int(setd.sum()),
                    "size_changed": int(sized.sum()),
                    "order_only": int((~same & ~setd).sum()),
                    "mean_size": [round(float(rec[f"n_{base}_{m}"].mean()), 3),
                                  round(float(rec[f"n_{k}_{m}"].mean()), 3)],
                    "mean_union_ec": [round(float(rec[f"necu_{base}_{m}"].mean()), 1),
                                      round(float(rec[f"necu_{k}_{m}"].mean()), 1)],
                    "mean_union_rxn": [round(float(rec[f"nrxu_{base}_{m}"].mean()), 1),
                                       round(float(rec[f"nrxu_{k}_{m}"].mean()), 1)]}
            if f1:
                key = df[per_record].agg("|".join, axis=1)
                chg = key.isin(rec[per_record][~same].agg("|".join, axis=1))
                d[k].update(
                    mean_ec_f1=[round(float(df[f"ecf1_{base}_{m}"].mean()), 4),
                                round(float(df[f"ecf1_{k}_{m}"].mean()), 4)],
                    mean_rxn_f1=[round(float(df[f"rxf1_{base}_{m}"].mean()), 4),
                                 round(float(df[f"rxf1_{k}_{m}"].mean()), 4)],
                    changed_rows=int(chg.sum()),
                    changed_mean_ec_f1=[round(float(df[chg][f"ecf1_{base}_{m}"].mean()), 4) if chg.any() else None,
                                        round(float(df[chg][f"ecf1_{k}_{m}"].mean()), 4) if chg.any() else None],
                    changed_mean_rxn_f1=[round(float(df[chg][f"rxf1_{base}_{m}"].mean()), 4) if chg.any() else None,
                                         round(float(df[chg][f"rxf1_{k}_{m}"].mean()), 4) if chg.any() else None])
        o[m] = d
    if f1:
        o["mode_contrast"] = {k: {"ec_f1_tie_vs_legacy": [round(float(df[f"ecf1_{k}_tie"].mean()), 4),
                                                          round(float(df[f"ecf1_{k}_legacy"].mean()), 4)]}
                              for k in keys}
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["plan", "run16s", "mag", "vote16s", "deploy", "why", "report"])
    ap.add_argument("--limit", type=int, default=0, help="first N records per fold / runs (smoke)")
    ap.add_argument("--tag", default="", help="output suffix")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    globals()[f"stage_{a.stage}"](a)


if __name__ == "__main__":
    main()
