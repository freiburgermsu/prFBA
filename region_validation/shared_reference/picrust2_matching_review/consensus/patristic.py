#!/usr/bin/env python
"""Part 3 (c'): patristic kernel on the pilot's local FastTree trees (descriptive only).

On the pilot's own neighbourhoods (EC unit, truth-domain tips, genome dedup), the vote's identity
kernel is replaced by w_j = exp(-(d_j - d_min)/tau_d), d_j = the patristic distance from the
query tip to neighbour j on the query's local tree. Queries with < 3 neighbours keep the pilot's
union copy; queries without a tree keep pilot C's prediction. tau_d is chosen by leave-one-fold-out
over the pilot's five folds (mean EC F1 on the other four), and the cross-validated arm is compared
with pilot C on the same cells (cluster bootstrap over group_id, 2,000 draws, seed 1729).
Trees: pilot_out/local_trees/local_trees_nwk.tar.gz (copied out of the scratchpad).
"""
from __future__ import annotations

import io
import json
import math
import os
import sys
import tarfile

import numpy as np
import pandas as pd
from Bio import Phylo

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(HERE)
sys.path.insert(0, REV)
import pilot_local_hsp as P  # noqa: E402

PO = os.path.join(REV, "pilot_out")
GRID = [0.0025, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16]
IGRID = [0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.08]   # identity kernel, tuned the same way
SEED = 1729


def main():
    prep = json.load(open(os.path.join(PO, "prepare.json")))["neighbours"]
    predC = json.load(open(os.path.join(PO, "pred_C.json")))["pred"]
    EC = P.load_ec()
    dist = {}
    with tarfile.open(os.path.join(PO, "local_trees", "local_trees_nwk.tar.gz")) as tf:
        for m in tf.getmembers():
            name = os.path.basename(m.name)[:-4]                 # <fold>_<md5>_<dom>
            f, md5, dom = name.split("_")
            key = f"{f}|{md5}|{dom}"
            tree = Phylo.read(io.StringIO(tf.extractfile(m).read().decode()), "newick")
            q = next((t for t in tree.get_terminals() if t.name == md5), None)
            if q is None:
                continue
            d = {}
            for t in tree.get_terminals():
                if t.name.startswith("g_"):
                    d[t.name[2:]] = tree.distance(q, t)
            dist[key] = d
    print(f"trees parsed: {len(dist)}", flush=True)

    def vote(key, tau):
        n = prep[key]["nbrs"]
        if len(n) < 3 or key not in dist:
            return frozenset(predC.get(key, []))
        d = dist[key]
        ds = [d.get(g) for g, _ in n]
        if any(x is None for x in ds):
            return frozenset(predC.get(key, []))
        dmin = min(ds)
        w = np.array([math.exp(-(x - dmin) / tau) for x in ds])
        acc = {}
        for (g, _), wj in zip(n, w):
            for e in EC.get(g, ()):
                acc[e] = acc.get(e, 0.0) + wj
        tot = w.sum()
        return frozenset(e for e, s in acc.items() if s / tot >= 0.5 - 1e-12)

    def vote_id(key, tau):
        n = prep[key]["nbrs"]
        if len(n) < 3:
            return frozenset(predC.get(key, []))
        id1 = n[0][1]
        w = np.array([math.exp(-(id1 - x) / tau) for _, x in n])
        acc = {}
        for (g, _), wj in zip(n, w):
            for e in EC.get(g, ()):
                acc[e] = acc.get(e, 0.0) + wj
        tot = w.sum()
        return frozenset(e for e, s in acc.items() if s / tot >= 0.5 - 1e-12)

    pc = pd.read_csv(os.path.join(PO, "pilot_cells.csv.gz"), dtype={"src_genome_id": str, "md5": str, "group_id": str})
    rows = []
    for r in pc.itertuples(index=False):
        key = f"{int(r.fold)}|{r.md5}|{P.DOM[r.domain]}"
        t = EC.get(r.src_genome_id, frozenset())
        row = {"amplicon": r.amplicon, "fold": int(r.fold), "group_id": r.group_id,
               "has_tree": key in dist and len(prep[key]["nbrs"]) >= 3}
        row["f1_C"] = (P.prf(t, frozenset(predC.get(key, []))) or (0, 0, 0))[2]
        for tau in GRID:
            row[f"f1_{tau}"] = (P.prf(t, vote(key, tau)) or (0, 0, 0))[2]
        for tau in IGRID:
            row[f"fi_{tau}"] = (P.prf(t, vote_id(key, tau)) or (0, 0, 0))[2]
        rows.append(row)
    X = pd.DataFrame(rows)
    picks = {}
    X["f1_cv"] = np.nan
    for f in sorted(X.fold.unique()):
        tr = X[X.fold != f]
        best = max(GRID, key=lambda t: (tr[f"f1_{t}"].mean(), -GRID.index(t)))
        picks[int(f)] = best
        X.loc[X.fold == f, "f1_cv"] = X.loc[X.fold == f, f"f1_{best}"]
    ipicks = {}
    X["fi_cv"] = np.nan
    for f in sorted(X.fold.unique()):
        tr = X[X.fold != f]
        best = max(IGRID, key=lambda t: (tr[f"fi_{t}"].mean(), -IGRID.index(t)))
        ipicks[int(f)] = best
        X.loc[X.fold == f, "fi_cv"] = X.loc[X.fold == f, f"fi_{best}"]
    assert abs(X["fi_0.02"].mean() - X.f1_C.mean()) < 1e-12   # identity tau 0.02 == pilot C
    X["d"] = X.f1_cv - X.f1_C
    X["d2"] = X.f1_cv - X.fi_cv
    g = X.groupby("group_id")
    keys = sorted(g.groups)
    N = np.array([len(g.get_group(k)) for k in keys])
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, len(keys), size=(2000, len(keys)))

    def ci(col):
        S_ = np.array([g.get_group(k)[col].sum() for k in keys])
        return [round(x, 4) for x in np.percentile(S_[idx].sum(1) / N[idx].sum(1), [2.5, 97.5])]
    lo, hi = ci("d")
    ci2 = ci("d2")
    out = {"n_cells": len(X), "n_with_tree": int(X.has_tree.sum()), "grid": GRID,
           "mean_f1_by_tau_all_folds": {str(t): round(X[f"f1_{t}"].mean(), 4) for t in GRID},
           "lofo_picks": picks, "f1_C": round(X.f1_C.mean(), 4), "f1_cv": round(X.f1_cv.mean(), 4),
           "delta_cv_minus_C": {"est": round(X.d.mean(), 4), "ci95": [round(lo, 4), round(hi, 4)]},
           "gate_build_trees": bool(lo > 0),
           "identity_grid": IGRID,
           "identity_mean_f1_by_tau": {str(t): round(X[f"fi_{t}"].mean(), 4) for t in IGRID},
           "identity_lofo_picks": ipicks, "identity_f1_cv": round(X.fi_cv.mean(), 4),
           "delta_patristic_cv_minus_identity_cv": {"est": round(X.d2.mean(), 4), "ci95": ci2}}
    json.dump(out, open(os.path.join(HERE, "work", "patristic_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
