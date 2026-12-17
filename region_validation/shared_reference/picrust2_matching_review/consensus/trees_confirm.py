#!/usr/bin/env python
"""Clarification 14 of CONSENSUS_RUN_RULE.md: the tree kernel outside the pilot.

Stages (in order; each resumable from its outputs under work/trees/)
  prep   per fold: pilot-style and CV neighbourhoods for the outside-pilot and pilot queries, and one
         column-filtered alignment per outside-pilot query with >= 3 neighbours (plus 40 control
         pilot queries)                                                  -> hoods_f{F}.pkl, fa/, ctl_fa/
  trees  FastTree on every alignment, the pilot's binary and flags (no GPU path)  -> fa/*.nwk
  dist   query-to-tip patristic distances; controls 3 and 4                       -> dist.pkl
  score  primary (T vs I on the pilot's neighbourhoods, EC unit) and secondary (patristic weights
         inside CV's neighbourhood, PGFam unit, tau_d chosen on the pilot's cells); controls 1, 2
                                                                         -> summary.json, cells.csv.gz
Read-only on every benchmark artefact.  Interpreter: ~/Documents/py_venv/bin/python.
"""
from __future__ import annotations

import argparse
import glob
import io
import json
import math
import os
import pickle
import subprocess
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np
import orjson
import pandas as pd
from Bio import Phylo

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, REV)
import ec_run as ER                   # noqa: E402  (load_shared, G, pilot_neighbours, Hood, csr_union, nint, PE)
import ec_score as ES                 # noqa: E402  (Boot, f1)
import pilot_local_hsp as P           # noqa: E402  (D, DOM, FASTTREE, read_fasta, load_ec)

PE = ER.PE
OUT = os.path.join(HERE, "work", "trees")
FA = os.path.join(OUT, "fa")
CTL = os.path.join(OUT, "ctl_fa")
PO = os.path.join(REV, "pilot_out")
SEED = 1729
GRID = [0.0025, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16]                 # patristic tau_d (pilot grid)
IGRID = [0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.08]    # identity tau (pilot grid)
TAU_D, TAU_I, TAU_C = 0.08, 0.015, 0.02                              # pilot picks; C = pilot C
THR = ER.THR
N_CTL = 40


def log(m):
    print(f"{time.strftime('%H:%M:%S')} {m}", flush=True)


def tiers(x):
    return np.where(x < 0.865, "<0.865", np.where(x < 0.945, "0.865-0.945", ">=0.945"))


def cells_table():
    cols = ["amplicon", "md5", "fold", "group_id", "region", "domain", "src", "abstained", "rank1_identity",
            "tp_CV", "np_CV", "n_truth_ec"]
    X = pd.read_csv(os.path.join(HERE, "work", "ec", "ec_scored_cells.csv.gz"), usecols=cols,
                    dtype={"md5": str, "group_id": str, "src": str})
    pc = pd.read_csv(os.path.join(PO, "pilot_cells.csv.gz"), dtype={"md5": str, "group_id": str,
                                                                    "src_genome_id": str})
    X["key"] = [f"{int(f)}|{m}|{P.DOM[d]}" for f, m, d in zip(X.fold, X.md5, X.domain)]
    X["outside"] = ~X.group_id.isin(set(pc.group_id))
    X["pilot_cell"] = X.amplicon.isin(set(pc.amplicon))
    return X, pc


def write_fa(path, msa):
    """pilot_local_hsp.build_local_tree's alignment, byte for byte."""
    names = list(msa)
    seqs = [msa[n] for n in names]
    keepcol = [any(s[i] not in "-." for s in seqs) for i in range(len(seqs[0]))]
    with open(path, "w") as fh:
        for n, s in zip(names, seqs):
            fh.write(f">{n}\n{''.join(ch for ch, k in zip(s, keepcol) if k)}\n")


# ============================================================================ prep
def prep_fold(job):
    fold, out_keys, pilot_keys, ctl_keys, answered_md5 = job
    t0 = time.time()
    sets = ER.G["sets"]
    tips = {}
    for dom in ("bac", "arc"):
        z = np.load(os.path.join(ER.SIMD, f"f{fold}_{dom}.npz"))
        tips[dom] = {"g_" + str(g) for g in z["gids"]}
    pr = orjson.loads(open(os.path.join(P.D, "prfba", f"f{fold:02d}_d100", "predictions.json"), "rb").read())
    et = {m: (v.get("reps") or []) for m, v in pr["pred"]["exact_tie"].items()}
    del pr
    hits = orjson.loads(open(os.path.join(P.D, "prfba", f"f{fold:02d}_d100", "hits",
                                          "asv_top20_alignment_hits.json"), "rb").read())
    log(f"fold {fold}: hits loaded ({len(hits)} records; {len(out_keys)} outside, {len(pilot_keys)} pilot keys)")
    hoods, cv_by_md5 = {}, {}
    for key in sorted(out_keys | pilot_keys):
        _, md5, dom = key.split("|")
        rec = hits.get(md5)
        nh = 100
        if rec is None:
            pn = []
        else:
            pn = ER.pilot_neighbours(rec, tips[dom], 100)
            if len(pn) < 3:
                n2 = ER.pilot_neighbours(rec, tips[dom], 200)
                if len(n2) > len(pn):
                    pn, nh = n2, 200
        if md5 in answered_md5 and md5 not in cv_by_md5:
            r2 = rec if rec is not None else {"top20": [], "asv_len": 1}
            info = {}
            nb = PE.neighbours_from_hits(r2, reps=et.get(md5, []), dedup="species", reps_first=False, info=info)
            cv_by_md5[md5] = [(g, w) for g, w in nb if g in sets and len(sets[g])]
        hoods[key] = {"pilot": pn, "nhits": nh, "cv": cv_by_md5.get(md5)}
    del hits
    # alignments
    n_fa, no_row = 0, 0
    for dom in ("bac", "arc"):
        inter = os.path.join(P.D, "picrust2", f"f{fold:02d}_{dom}_d100", "intermediate")
        kd = [k for k in sorted(out_keys | ctl_keys) if k.endswith("|" + dom) and len(hoods[k]["pilot"]) >= 3]
        if not kd:
            continue
        need = {"g_" + g for k in kd for g, _ in hoods[k]["pilot"]}
        refs = P.read_fasta(os.path.join(inter, "ref_seqs_hmmalign.fasta"), need)
        qrows = P.read_fasta(os.path.join(inter, "study_seqs_hmmalign.fasta"), {k.split("|")[1] for k in kd})
        for k in kd:
            md5 = k.split("|")[1]
            if md5 not in qrows:
                hoods[k]["no_query_row"] = True
                no_row += 1
                continue
            msa = {"g_" + g: refs["g_" + g] for g, _ in hoods[k]["pilot"]}
            msa[md5] = qrows[md5]
            d = CTL if k in ctl_keys else FA
            path = os.path.join(d, k.replace("|", "_") + ".fa")
            if not (os.path.exists(path[:-3] + ".nwk") and os.path.getsize(path[:-3] + ".nwk") > 0):
                write_fa(path, msa)
            n_fa += 1
    with open(os.path.join(OUT, f"hoods_f{fold}.pkl"), "wb") as fh:
        pickle.dump(hoods, fh)
    log(f"fold {fold}: {len(hoods)} hoods, {n_fa} alignments, {no_row} without a query row "
        f"({time.time() - t0:.0f} s)")
    return fold, len(hoods), n_fa, no_row


def stage_prep(a):
    os.makedirs(FA, exist_ok=True)
    os.makedirs(CTL, exist_ok=True)
    ER.load_shared()
    X, pc = cells_table()
    prep = json.load(open(os.path.join(PO, "prepare.json")))["neighbours"]
    with tarfile.open(os.path.join(PO, "local_trees", "local_trees_nwk.tar.gz")) as tf:
        have = sorted("|".join(os.path.basename(m.name)[:-4].split("_")) for m in tf.getmembers()
                      if m.name.endswith(".nwk"))
    rng = np.random.default_rng(SEED)
    ctl = set(have[i] for i in sorted(rng.choice(len(have), N_CTL, replace=False)))
    jobs = []
    for f in range(5):
        Xf = X[X.fold == f]
        out_keys = set(Xf[Xf.outside].key)
        pilot_keys = {k for k in prep if int(k.split("|")[0]) == f}
        ctl_keys = {k for k in ctl if int(k.split("|")[0]) == f}
        answered = set(Xf[Xf.abstained == 0].md5) & {k.split("|")[1] for k in out_keys | pilot_keys}
        jobs.append((f, out_keys, pilot_keys, ctl_keys, answered))
    log(f"prep: {sum(len(j[1]) for j in jobs)} outside keys, {sum(len(j[2]) for j in jobs)} pilot keys, "
        f"{len(ctl)} control trees")
    with get_context("fork").Pool(a.workers) as pool:
        res = pool.map(prep_fold, jobs, chunksize=1)
    json.dump({"folds": res, "ctl_keys": sorted(ctl)}, open(os.path.join(OUT, "prep_meta.json"), "w"), indent=1)


# ============================================================================ trees
def run_tree(fa):
    nwk = fa[:-3] + ".nwk"
    if os.path.exists(nwk) and os.path.getsize(nwk) > 0:
        return fa, 0, True
    with open(nwk + ".tmp", "w") as fo, open(nwk + ".log", "w") as fl:
        r = subprocess.run([P.FASTTREE, "-nt", "-gtr", "-gamma", "-quiet", "-nopr", fa], stdout=fo, stderr=fl)
    if r.returncode == 0 and os.path.getsize(nwk + ".tmp") > 0:
        os.replace(nwk + ".tmp", nwk)
        if os.path.getsize(nwk + ".log") == 0:
            os.remove(nwk + ".log")
    return fa, r.returncode, False


def stage_trees(a):
    jobs = sorted(glob.glob(os.path.join(CTL, "*.fa"))) + sorted(glob.glob(os.path.join(FA, "*.fa")))
    todo = [j for j in jobs if not (os.path.exists(j[:-3] + ".nwk") and os.path.getsize(j[:-3] + ".nwk") > 0)]
    log(f"trees: {len(jobs)} alignments, {len(todo)} to build, {a.workers} workers")
    t0, done, bad = time.time(), 0, []
    with ProcessPoolExecutor(a.workers) as ex:
        for fa, rc, skipped in ex.map(run_tree, todo, chunksize=2):
            done += 1
            if rc != 0:
                bad.append(os.path.basename(fa))
            if done % 500 == 0 or done == len(todo):
                el = time.time() - t0
                log(f"trees: {done}/{len(todo)} in {el / 3600:.2f} h ({el / done * a.workers:.1f} s per tree per "
                    f"worker), {len(bad)} failed; ETA {(len(todo) - done) * el / done / 3600:.2f} h")
    json.dump({"n": len(jobs), "built": len(todo), "failed": bad}, open(os.path.join(OUT, "trees_meta.json"), "w"))
    for j in jobs:                     # the pilot removed its alignments after building
        if os.path.exists(j[:-3] + ".nwk") and os.path.getsize(j[:-3] + ".nwk") > 0:
            os.remove(j)


# ============================================================================ dist
def patristic(text, qname):
    """Path length from the query tip to every g_ tip, by one traversal of the unrooted tree."""
    tree = Phylo.read(io.StringIO(text), "newick")
    adj = {}
    for par in tree.find_clades(order="preorder"):
        for ch in par.clades:
            bl = ch.branch_length or 0.0
            adj.setdefault(id(par), []).append((id(ch), bl))
            adj.setdefault(id(ch), []).append((id(par), bl))
    name = {id(t): t.name for t in tree.get_terminals()}
    q = next((i for i, n in name.items() if n == qname), None)
    if q is None:
        return None, tree
    dist, stack = {q: 0.0}, [q]
    while stack:
        n = stack.pop()
        for m, bl in adj.get(n, ()):
            if m not in dist:
                dist[m] = dist[n] + bl
                stack.append(m)
    return {name[i][2:]: d for i, d in dist.items() if i in name and name[i].startswith("g_")}, tree


def stage_dist(a):
    out, bad = {}, []
    for p in sorted(glob.glob(os.path.join(FA, "*.nwk"))):
        f, md5, dom = os.path.basename(p)[:-4].split("_")
        d, _ = patristic(open(p).read(), md5)
        if d is None:
            bad.append(p)
            continue
        out[f"{f}|{md5}|{dom}"] = d
    log(f"dist: {len(out)} trees parsed, {len(bad)} without the query tip")
    # controls 3 and 4 against the stored pilot trees
    stored = {}
    with tarfile.open(os.path.join(PO, "local_trees", "local_trees_nwk.tar.gz")) as tf:
        for m in tf.getmembers():
            if m.name.endswith(".nwk"):
                stored["|".join(os.path.basename(m.name)[:-4].split("_"))] = tf.extractfile(m).read().decode()
    ctl_keys = json.load(open(os.path.join(OUT, "prep_meta.json")))["ctl_keys"]
    c3 = {"n": 0, "equal": 0, "max_abs_diff": 0.0, "fail": []}
    c4 = {"n": 0, "equal": 0, "max_abs_diff": 0.0}
    for k in ctl_keys:
        md5 = k.split("|")[1]
        ds, tree = patristic(stored[k], md5)
        q = next(t for t in tree.get_terminals() if t.name == md5)
        ref = {t.name[2:]: tree.distance(q, t) for t in tree.get_terminals() if t.name.startswith("g_")}
        mx = max(abs(ds[g] - ref[g]) for g in ref) if ref and set(ds) == set(ref) else float("inf")
        c4["n"] += 1
        c4["equal"] += int(mx <= 1e-9)
        c4["max_abs_diff"] = max(c4["max_abs_diff"], mx)
        p = os.path.join(CTL, k.replace("|", "_") + ".nwk")
        c3["n"] += 1
        if not os.path.exists(p):
            c3["fail"].append(k)
            continue
        dn, _ = patristic(open(p).read(), md5)
        mx3 = max(abs(dn[g] - ds[g]) for g in ds) if dn is not None and set(dn) == set(ds) else float("inf")
        c3["max_abs_diff"] = max(c3["max_abs_diff"], mx3)
        if mx3 <= 1e-6:
            c3["equal"] += 1
        else:
            c3["fail"].append(k)
    pilot = {}
    for k, txt in stored.items():
        d, _ = patristic(txt, k.split("|")[1])
        if d is not None:
            pilot[k] = d
    with open(os.path.join(OUT, "dist.pkl"), "wb") as fh:
        pickle.dump({"outside": out, "pilot": pilot, "no_query_tip": bad}, fh)
    json.dump({"control3_rebuilt_pilot_trees": c3, "control4_distance_code": c4},
              open(os.path.join(OUT, "dist_controls.json"), "w"), indent=1)
    log(f"control 3 (rebuilt pilot trees): {c3['equal']}/{c3['n']} equal, max |diff| {c3['max_abs_diff']:.2e}")
    log(f"control 4 (distance code): {c4['equal']}/{c4['n']} equal, max |diff| {c4['max_abs_diff']:.2e}")
    if c3["equal"] != c3["n"] or c4["equal"] != c4["n"]:
        raise SystemExit("CONTROL 3 OR 4 FAILED")


# ============================================================================ score
def stage_score(a):
    ER.load_shared()
    G = ER.G
    sets, g_ec, fam_ec = G["sets"], G["g_ec"], G["fam_ec"]
    empty = np.zeros(0, dtype=np.int32)
    X, pc = cells_table()
    hoods = {}
    for f in range(5):
        with open(os.path.join(OUT, f"hoods_f{f}.pkl"), "rb") as fh:
            hoods.update(pickle.load(fh))
    with open(os.path.join(OUT, "dist.pkl"), "rb") as fh:
        DD = pickle.load(fh)
    dist = dict(DD["pilot"])
    dist.update(DD["outside"])

    # control 2: pilot-style neighbourhoods of the pilot's keys
    prep = json.load(open(os.path.join(PO, "prepare.json")))["neighbours"]
    c2 = sum(1 for k, v in prep.items()
             if [[g, round(x, 10)] for g, x in hoods[k]["pilot"]] == [[g, round(x, 10)] for g, x in v["nbrs"]])
    log(f"control 2 (pilot neighbourhoods): {c2}/{len(prep)} equal")
    if c2 != len(prep):
        raise SystemExit("CONTROL 2 FAILED")

    def f1_idx(t, p):
        if t.size == 0 or p.size == 0:
            return 0.0
        return 2.0 * ER.nint(t, p) / (t.size + p.size)

    # ------------------------------------------------ primary: pilot neighbourhoods, EC unit
    O = X[X.outside].copy()
    cache = {}

    def primary(key):
        if key in cache:
            return cache[key]
        n = hoods[key]["pilot"]
        res = {"status": "lt3" if len(n) < 3 else "tree"}
        if len(n) < 3:
            u = np.unique(np.concatenate([g_ec.get(g, empty) for g, _ in n])) if n else empty
            for t in IGRID:
                res[f"I{t}"] = u
            for t in GRID:
                res[f"T{t}"] = u
            cache[key] = res
            return res
        h = ER.Hood([g_ec.get(g, empty) for g, _ in n])
        id1 = n[0][1]
        for t in IGRID:
            res[f"I{t}"] = h.members(np.array([math.exp(-(id1 - x) / t) for _, x in n]))
        d = dist.get(key)
        if d is None or any(g not in d for g, _ in n):
            res["status"] = "no_tree" if d is None else "tip_missing"
            for t in GRID:
                res[f"T{t}"] = res[f"I{TAU_I}"]
        else:
            ds = np.array([d[g] for g, _ in n])
            for t in GRID:
                res[f"T{t}"] = h.members(np.exp(-(ds - ds.min()) / t))
        cache[key] = res
        return res

    rows = []
    for r in O.itertuples(index=False):
        res = primary(r.key)
        t = g_ec.get(r.src, empty)
        row = {"amplicon": r.amplicon, "status": res["status"]}
        for t_ in IGRID:
            row[f"fI_{t_}"] = f1_idx(t, res[f"I{t_}"])
        for t_ in GRID:
            row[f"fT_{t_}"] = f1_idx(t, res[f"T{t_}"])
        row["T_differs_I"] = int(not np.array_equal(res[f"T{TAU_D}"], res[f"I{TAU_I}"]))
        rows.append(row)
    Pm = O.merge(pd.DataFrame(rows), on="amplicon")
    Pm["tier"] = tiers(Pm.rank1_identity.values)
    log(f"primary: {len(Pm)} cells, status {Pm.status.value_counts().to_dict()}")

    def contrast(D, a_, b_):
        bt = ES.Boot(D.group_id)
        m, (lo, hi) = bt.mean((D[a_] - D[b_]).values)
        return {"est": round(m, 5), "ci95": [round(lo, 5), round(hi, 5)], "n": int(len(D))}

    TD, TI, TC = f"fT_{TAU_D}", f"fI_{TAU_I}", f"fI_{TAU_C}"
    prim = {"n_cells": int(len(Pm)), "n_groups": int(Pm.group_id.nunique()),
            "n_keys": int(Pm.key.nunique()), "status_cells": Pm.status.value_counts().to_dict(),
            "f1_T": round(Pm[TD].mean(), 5), "f1_I": round(Pm[TI].mean(), 5), "f1_C": round(Pm[TC].mean(), 5),
            "T_minus_I": contrast(Pm, TD, TI), "T_minus_C": contrast(Pm, TD, TC),
            "share_cells_T_differs_I": round(Pm.T_differs_I.mean(), 4),
            "grid_T": {str(t): round(Pm[f"fT_{t}"].mean(), 5) for t in GRID},
            "grid_I": {str(t): round(Pm[f"fI_{t}"].mean(), 5) for t in IGRID},
            "by_tier": {}, "by_region": {}}
    prim["confirmed"] = bool(prim["T_minus_I"]["ci95"][0] > 0)
    for tr, D in Pm.groupby("tier"):
        prim["by_tier"][tr] = {"f1_T": round(D[TD].mean(), 5), "f1_I": round(D[TI].mean(), 5),
                               "T_minus_I": contrast(D, TD, TI)}
    for rg, D in Pm.groupby("region"):
        prim["by_region"][rg] = {"n": int(len(D)), "T_minus_I": round((D[TD] - D[TI]).mean(), 5)}
    tree_cells = Pm[Pm.status == "tree"]
    prim["tree_cells_only"] = {"n": int(len(tree_cells)), "T_minus_I": contrast(tree_cells, TD, TI)}
    log(f"primary: T {prim['f1_T']} I {prim['f1_I']} T-I {prim['T_minus_I']}")

    # ------------------------------------------------ secondary: CV neighbourhood, PGFam unit
    def cv_variants(key, taus, itaus):
        cv = hoods[key]["cv"]
        out = {}
        if not cv:
            out["CV"] = empty
            for t in taus:
                out[t] = empty
            for t in itaus:
                out[("I", t)] = empty
            return out, "no_cv_hood"
        gids = [g for g, _ in cv]
        w = np.array([x for _, x in cv], dtype=np.float64)
        h = ER.Hood([sets[g] for g in gids])
        out["CV"] = ER.csr_union(*fam_ec, h.members(w))
        for t in itaus:                      # identity kernel at width t: w ** (PE.TAU / t)
            out[("I", t)] = ER.csr_union(*fam_ec, h.members(w ** (PE.TAU / t)))
        d = dist.get(key)
        if d is None or any(g not in d for g in gids):
            st = "no_tree" if d is None else "tip_missing"
            for t in taus:
                out[t] = out["CV"]
            return out, st
        ds = np.array([d[g] for g in gids])
        for t in taus:
            out[t] = ER.csr_union(*fam_ec, h.members(np.exp(-(ds - ds.min()) / t)))
        return out, "tree"

    def sec_rows(D, taus, itaus):
        rows, cc = [], {}
        for r in D.itertuples(index=False):
            if r.key not in cc:
                cc[r.key] = cv_variants(r.key, taus, itaus)
            out, st = cc[r.key]
            t = g_ec.get(r.src, empty)
            row = {"amplicon": r.amplicon, "sec_status": st,
                   "tp_cv_re": ER.nint(t, out["CV"]), "np_cv_re": int(out["CV"].size)}
            for t_ in taus:
                row[f"tp_S{t_}"], row[f"np_S{t_}"] = ER.nint(t, out[t_]), int(out[t_].size)
            for t_ in itaus:
                row[f"tp_SI{t_}"], row[f"np_SI{t_}"] = ER.nint(t, out[("I", t_)]), int(out[("I", t_)].size)
            rows.append(row)
        S = D.merge(pd.DataFrame(rows), on="amplicon")
        S["fCV"] = ES.f1(S.tp_CV, S.np_CV, S.n_truth_ec)
        for t_ in taus:
            S[f"fS_{t_}"] = ES.f1(S[f"tp_S{t_}"], S[f"np_S{t_}"], S.n_truth_ec)
        for t_ in itaus:
            S[f"fSI_{t_}"] = ES.f1(S[f"tp_SI{t_}"], S[f"np_SI{t_}"], S.n_truth_ec)
        return S

    # selection on the pilot's CV-answered cells (pilot trees)
    Pc = X[X.pilot_cell & (X.abstained == 0)]
    Sp = sec_rows(Pc, GRID, IGRID)
    c1p = int(((Sp.tp_cv_re != Sp.tp_CV) | (Sp.np_cv_re != Sp.np_CV)).sum())
    c1p_id = int((Sp["fSI_0.02"] != Sp.fCV).sum())          # identity at 0.02 must be CV itself
    sel = {str(t): round(Sp[f"fS_{t}"].mean(), 5) for t in GRID}
    isel = {str(t): round(Sp[f"fSI_{t}"].mean(), 5) for t in IGRID}
    best = max(GRID, key=lambda t: (round(Sp[f"fS_{t}"].mean(), 12), -GRID.index(t)))
    ibest = max(IGRID, key=lambda t: (round(Sp[f"fSI_{t}"].mean(), 12), -IGRID.index(t)))
    log(f"secondary selection on {len(Sp)} pilot cells: {sel}; pick tau_d = {best}; identity {isel}, pick "
        f"tau = {ibest}; CV mismatches {c1p}, identity-0.02 vs CV mismatches {c1p_id}")
    # confirmation outside
    Oa = X[X.outside & (X.abstained == 0)]
    So = sec_rows(Oa, [best], sorted({ibest, 0.02}))
    c1 = int(((So.tp_cv_re != So.tp_CV) | (So.np_cv_re != So.np_CV)).sum())
    log(f"control 1 (CV recomputed, outside answered cells): {c1} mismatches of {len(So)}")
    if c1 or c1p or c1p_id:
        raise SystemExit("CONTROL 1 FAILED")
    So["tier"] = tiers(So.rank1_identity.values)
    sec = {"selection_pilot_cells": {"n": int(len(Sp)), "f1_CV": round(Sp.fCV.mean(), 5), "f1_by_tau_d": sel,
                                     "pick": best, "identity_f1_by_tau": isel, "identity_pick": ibest,
                                     "status": Sp.sec_status.value_counts().to_dict()},
           "n_cells": int(len(So)), "status_cells": So.sec_status.value_counts().to_dict(),
           "f1_CV": round(So.fCV.mean(), 5), "f1_S": round(So[f"fS_{best}"].mean(), 5),
           "f1_SI": round(So[f"fSI_{ibest}"].mean(), 5),
           "S_minus_CV": contrast(So, f"fS_{best}", "fCV"),
           "S_minus_SI": contrast(So, f"fS_{best}", f"fSI_{ibest}"),
           "SI_minus_CV": contrast(So, f"fSI_{ibest}", "fCV"), "by_tier": {}}
    sec["captured"] = bool(sec["S_minus_CV"]["ci95"][0] > 0)
    for tr, D in So.groupby("tier"):
        sec["by_tier"][tr] = {"S_minus_CV": contrast(D, f"fS_{best}", "fCV"),
                              "S_minus_SI": contrast(D, f"fS_{best}", f"fSI_{ibest}")}
    log(f"secondary: S {sec['f1_S']} CV {sec['f1_CV']} S-CV {sec['S_minus_CV']}")

    summary = {"rule": "CONSENSUS_RUN_RULE.md clarification 14", "tau_d": TAU_D, "tau_i": TAU_I,
               "controls": {"c1_cv_mismatch_outside": c1, "c1_cv_mismatch_pilot": c1p,
                            "c2_pilot_hoods_equal": [c2, len(prep)],
                            **json.load(open(os.path.join(OUT, "dist_controls.json")))},
               "primary": prim, "secondary": sec}
    json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    keep = ["amplicon", "fold", "group_id", "region", "domain", "rank1_identity", "tier", "status",
            TD, TI, TC, "T_differs_I"]
    Pm[keep].merge(So[["amplicon", "sec_status", "fCV", f"fS_{best}", f"fSI_{ibest}"]], on="amplicon", how="left") \
        .to_csv(os.path.join(OUT, "cells.csv.gz"), index=False)
    print(json.dumps(summary, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["prep", "trees", "dist", "score", "all"])
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    stages = ["prep", "trees", "dist", "score"] if a.stage == "all" else [a.stage]
    for s in stages:
        w = a.workers
        if s == "prep":
            a.workers = min(w, 2)
        globals()[f"stage_{s}"](a)
        a.workers = w
        log(f"stage {s} done")


if __name__ == "__main__":
    main()
