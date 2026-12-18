#!/usr/bin/env python
"""Consensus vote, full EC benchmark: the compute for CONSENSUS_RUN_RULE.md Parts 1-3.

Stages
  sim   per fold and domain, all-pairs full-length 16S identity of the PICRUSt2 reference rows
        (one-hot hmmalign rows, GPU via torch; exact integer counts)  -> work/sim/f{F}_{dom}.npz
  run   per fold (process pool): neighbours (production builder), PGFam / EC / reaction votes,
        genus and redundancy re-weightings, the forced route, the pilot control, per-cell
        counts, Brier sums and the calibration sample                  -> work/ec/*

Scoring, bootstrap, selection and calibration fits are in ec_score.py.  Read-only on every
benchmark artefact.  Interpreter: ~/Documents/py_venv/bin/python.
"""
from __future__ import annotations

import argparse
import gc
import json
import math
import os
import pickle
import sys
import time
import zlib
from multiprocessing import get_context

import numpy as np
import orjson
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(HERE)
REPO = os.path.expanduser("~/Documents/prFBA")
sys.path.insert(0, REV)
sys.path.insert(0, REPO)
import pilot_local_hsp as P          # noqa: E402  (norm_ec, load_ec, read_fasta, D, DOM)
import pfunc_estimator as PE         # noqa: E402  (production neighbour builder)

WORK = os.path.join(HERE, "work")
OUT = os.path.join(WORK, "ec")
SIMD = os.path.join(WORK, "sim")
FMAPS = os.path.join(REPO, "region_validation_d100", "picrust2_comparison", "data", "function_maps.json")
SEED = 1729
THR = 0.5 - 1e-12
BETAS = {"b0": 0.0, "b025": 0.25, "b05": 0.5}
TAURS = {"r005": 0.005, "r01": 0.01, "r02": 0.02}
VARS = list(BETAS) + list(TAURS)
CAL_N = 100
CLIP = (0.005, 0.995)


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


# ============================================================================ sim
def onehot(seqs):
    """rows -> (X one-hot n x 4L uint8 as float later, U ungapped n x L)."""
    L = len(seqs[0])
    n = len(seqs)
    raw = np.frombuffer("".join(seqs).upper().encode(), dtype=np.uint8).reshape(n, L)
    U = ~np.isin(raw, np.frombuffer(b"-.", dtype=np.uint8))
    X = np.stack([raw == ord(c) for c in "ACGT"], axis=2).reshape(n, 4 * L)
    return X, U


def stage_sim(a):
    import torch
    os.makedirs(SIMD, exist_ok=True)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    if dev == "cuda":
        torch.cuda.set_per_process_memory_fraction(0.12)   # ~2 GB of the 16 GB card
    log(f"sim on {dev}")
    for fold in range(5):
        for dom in ("bac", "arc"):
            fa = os.path.join(P.D, "picrust2", f"f{fold:02d}_{dom}_d100", "intermediate", "ref_seqs_hmmalign.fasta")
            msa = P.read_fasta(fa)
            names = list(msa)
            gids = [n[2:] if n.startswith("g_") else n for n in names]
            X, U = onehot([msa[n] for n in names])
            n = len(names)
            M = np.zeros((n, n), dtype=np.float32)
            B = np.zeros((n, n), dtype=np.float32)
            bs = 2048
            Xt = torch.from_numpy(X.astype(np.float32)).to(dev)
            for i in range(0, n, bs):
                M[i:i + bs] = (Xt[i:i + bs] @ Xt.T).cpu().numpy()
            del Xt
            Ut = torch.from_numpy(U.astype(np.float32)).to(dev)
            for i in range(0, n, bs):
                B[i:i + bs] = (Ut[i:i + bs] @ Ut.T).cpu().numpy()
            del Ut
            if dev == "cuda":
                torch.cuda.empty_cache()
            S = np.divide(M, B, out=np.zeros_like(M), where=B > 0)
            np.fill_diagonal(S, 1.0)
            # spot check against a direct count
            rng = np.random.default_rng(SEED)
            for _ in range(20):
                i, j = rng.integers(0, n, 2)
                si, sj = msa[names[i]].upper(), msa[names[j]].upper()
                both = [(x, y) for x, y in zip(si, sj) if x not in "-." and y not in "-."]
                direct = (sum(1 for x, y in both if x == y and x in "ACGT") / len(both)) if both else 0.0
                if i != j:
                    assert abs(direct - float(S[i, j])) < 1e-6, (fold, dom, i, j, direct, S[i, j])
            np.savez(os.path.join(SIMD, f"f{fold}_{dom}.npz"), S=S.astype(np.float32), gids=np.array(gids))
            log(f"sim f{fold} {dom}: {n} rows, width {len(msa[names[0]])}, median off-diag "
                f"{float(np.median(S[np.triu_indices(n, 1)])):.4f}")


# ============================================================================ shared state
G = {}   # filled in the parent before fork


def csr_from(dct, key_index, val_index):
    """dict key -> iterable of values  ->  CSR over key_index's integer space."""
    nk = len(key_index)
    rows = [[] for _ in range(nk)]
    for k, vs in dct.items():
        i = key_index.get(k)
        if i is None:
            continue
        rows[i] = sorted({val_index[v] for v in vs if v in val_index})
    lens = np.array([len(r) for r in rows], dtype=np.int64)
    indptr = np.zeros(nk + 1, dtype=np.int64)
    np.cumsum(lens, out=indptr[1:])
    indices = np.fromiter((x for r in rows for x in r), dtype=np.int32, count=int(lens.sum()))
    return indptr, indices


def csr_union(indptr, indices, rows):
    rows = np.asarray(rows, dtype=np.int64)
    if rows.size == 0:
        return np.zeros(0, dtype=np.int32)
    st = indptr[rows]
    ln = indptr[rows + 1] - st
    tot = int(ln.sum())
    if tot == 0:
        return np.zeros(0, dtype=np.int32)
    offs = np.repeat(st - np.concatenate(([0], np.cumsum(ln)[:-1])), ln) + np.arange(tot)
    return np.unique(indices[offs])


def load_shared():
    t0 = time.time()
    with open(os.path.join(WORK, "pgfam_sets.pkl"), "rb") as fh:
        ps = pickle.load(fh)
    vocab, sets = ps["vocab"], ps["sets"]
    fam_index = {p: i for i, p in enumerate(vocab)}
    maps = json.load(open(FMAPS))
    uni = json.load(open(os.path.join(P.D, "panel_ec_universe.json")))
    U = sorted(set(P.norm_ec(e) for e in uni["ec"]) - {None})
    ec_index = {e: i for i, e in enumerate(U)}
    pgfam_ec = {p: [x for x in (P.norm_ec(e) for e in v) if x in ec_index] for p, v in maps["pgfam_ec"].items()}
    fam_ec = csr_from(pgfam_ec, fam_index, ec_index)
    rxns = sorted({r for v in maps["pgfam_rxn"].values() for r in v})
    rxn_index = {r: i for i, r in enumerate(rxns)}
    fam_rxn = csr_from(maps["pgfam_rxn"], fam_index, rxn_index)
    EC = P.load_ec()
    g_ec = {g: np.array(sorted(ec_index[e] for e in v), dtype=np.int32) for g, v in EC.items()}
    g_rxn = {g: csr_union(*fam_rxn, s) for g, s in sets.items()}
    # check: rxn sets reproduce the stored rxn_role on a sample
    gfs = orjson.loads(open(os.path.join(os.path.dirname(FMAPS), "genome_function_sets.json"), "rb").read())
    rng = np.random.default_rng(SEED)
    sample = [g for g in rng.choice(sorted(sets), 300, replace=False) if g in gfs]
    bad = sum(1 for g in sample if set(rxns[i] for i in g_rxn[g]) != set(gfs[g]["rxn_role"]))
    del gfs
    log(f"shared state: {len(sets)} PGFam sets, vocab {len(vocab)}, {len(U)} ECs, {len(rxns)} reactions; "
        f"rxn_role check {len(sample) - bad}/{len(sample)} equal ({time.time() - t0:.0f} s)")
    G.update(vocab=vocab, sets=sets, fam_ec=fam_ec, fam_rxn=fam_rxn, ec_names=U, rxn_names=rxns,
             g_ec=g_ec, g_rxn=g_rxn, rxn_check=[len(sample) - bad, len(sample)])


# ============================================================================ neighbours
def stage0_nofloor(top, asv_len):
    """PE.stage0_hits without the family floor (the pilot's stage 0)."""
    L = asv_len or 1
    surv = []
    for h in top:
        cov = round(min(h["aligned_len"] / L, 1.0), 4)
        ei = h.get("edlib_identity")
        agree = None if ei is None else round(abs(h["identity"] - ei), 4)
        if cov < PE.COV_MIN or (agree is not None and agree > PE.SWED_MAX):
            continue
        surv.append(h)
    surv.sort(key=lambda h: (-h["identity"], -h["align_score"]))
    return surv


def forced_neighbours(rec, lf_reps, info):
    surv = stage0_nofloor((rec.get("top20") or [])[:PE.HITS_USED], rec.get("asv_len"))
    survivors = [(str(h["genome_id"]), float(h["identity"]), (h.get("lineage") or {}).get("Species")) for h in surv]
    reps = [(str(g), None, None) for g in (lf_reps or [])]
    return PE._assemble(reps, survivors, "species", PE.K, PE.TAU, False, info)


def pilot_neighbours(rec, tips, nhits):
    """The pilot's builder (pilot_local_hsp.neighbours), re-implemented on the new stage 0."""
    surv = stage0_nofloor(rec["top20"][:nhits], rec["asv_len"])
    seen, out = set(), []
    for h in surv:
        g = str(h["genome_id"])
        if g in seen or ("g_" + g) not in tips:
            continue
        seen.add(g)
        out.append((g, float(h["identity"])))
    return out


def lineage_of(rec):
    gen, ident = {}, {}
    for h in rec.get("top20") or []:
        g = str(h["genome_id"])
        if g not in gen:
            gen[g] = (h.get("lineage") or {}).get("Genus")
        x = float(h["identity"])
        if g not in ident or x > ident[g]:
            ident[g] = x
    return gen, ident


# ============================================================================ vote
class Hood:
    """One neighbourhood: units per neighbour, unique units, inverse map; votes by bincount."""

    def __init__(self, arrs):
        lens = np.array([len(x) for x in arrs], dtype=np.int64)
        self.n = len(arrs)
        if lens.sum() == 0:
            self.u = np.zeros(0, dtype=np.int32)
            self.inv = np.zeros(0, dtype=np.int64)
            self.owner = np.zeros(0, dtype=np.int64)
            return
        cat = np.concatenate(arrs)
        self.u, self.inv = np.unique(cat, return_inverse=True)
        self.owner = np.repeat(np.arange(self.n), lens)

    def q(self, w):
        w = np.asarray(w, dtype=np.float64)
        if self.u.size == 0:
            return np.zeros(0)
        return np.bincount(self.inv, weights=w[self.owner], minlength=self.u.size) / w.sum()

    def members(self, w):
        return self.u[self.q(w) >= THR]


def genus_weights(w, genera, beta):
    groups = {}
    for j, gn in enumerate(genera):
        groups.setdefault(gn if gn else f"__solo{j}", []).append(j)
    out = np.zeros_like(w)
    for js in groups.values():
        ws = w[js]
        s, m = ws.sum(), ws.max()
        WG = m * (s / m) ** beta
        out[js] = WG * ws / s
    return out


def redundancy_weights(w, Ssub, taur):
    K = np.exp(-(1.0 - Ssub) / taur)
    return w / K.sum(axis=1)


def sub_sim(gids, sim):
    """s_jk among the neighbours; rows missing from both domains get s_jj = 1, s_jk = 0."""
    n = len(gids)
    S = np.zeros((n, n), dtype=np.float64)
    for dom in ("bac", "arc"):
        idx, pos = sim[dom]["index"], []
        for j, g in enumerate(gids):
            i = idx.get(g)
            if i is not None:
                pos.append((j, i))
        if pos:
            jj = np.array([p[0] for p in pos])
            ii = np.array([p[1] for p in pos])
            S[np.ix_(jj, jj)] = sim[dom]["S"][np.ix_(ii, ii)]
    np.fill_diagonal(S, 1.0)
    return S


def nint(a, b):
    return int(np.intersect1d(a, b, assume_unique=True).size)


# ============================================================================ fold worker
def run_fold(job):
    fold, cells, pilot_keys = job
    t0 = time.time()
    sets, g_ec, g_rxn = G["sets"], G["g_ec"], G["g_rxn"]
    fam_ec, fam_rxn = G["fam_ec"], G["fam_rxn"]
    empty = np.zeros(0, dtype=np.int32)
    sim = {}
    for dom in ("bac", "arc"):
        z = np.load(os.path.join(SIMD, f"f{fold}_{dom}.npz"))
        sim[dom] = {"S": z["S"], "index": {str(g): i for i, g in enumerate(z["gids"])}}
    tips = {dom: {"g_" + g for g in sim[dom]["index"]} for dom in ("bac", "arc")}
    pr = orjson.loads(open(os.path.join(P.D, "prfba", f"f{fold:02d}_d100", "predictions.json"), "rb").read())
    et = {m: (v.get("reps") or [], bool(v.get("abstained"))) for m, v in pr["pred"]["exact_tie"].items()}
    del pr
    pr = orjson.loads(open(os.path.join(P.D, "prfba", f"f{fold:02d}_d100_forced", "predictions.json"), "rb").read())
    lf = {m: v.get("reps") or [] for m, v in pr["pred"]["legacy_forced"].items()}
    del pr
    gc.collect()
    hits = orjson.loads(open(os.path.join(P.D, "prfba", f"f{fold:02d}_d100", "hits", "asv_top20_alignment_hits.json"), "rb").read())
    log(f"fold {fold}: inputs loaded ({len(hits)} hit records, {len(cells)} cells, {time.time() - t0:.0f} s)")

    meta = {"fold": fold, "abstain_mismatch": 0, "missing_record": 0, "fallback_reps": 0, "no_nbr_answered": 0,
            "forced_nofloor": 0, "forced_reps": 0, "forced_empty": 0, "excl_weight_share": [],
            "n_md5": 0, "n_excluded_nbrs": 0}
    rows, cal = [], []
    by_md5 = {}
    for r in cells.itertuples(index=False):
        by_md5.setdefault(r.md5, []).append(r)
    for md5, crs in by_md5.items():
        meta["n_md5"] += 1
        rec = hits.get(md5)
        reps, abst_pred = et.get(md5, ([], None))
        if rec is None:
            meta["missing_record"] += 1
            rec = {"top20": [], "asv_len": 1}
        gen, ident = lineage_of(rec)
        abst_cells = {bool(r.abstained) for r in crs}
        if abst_pred is not None and abst_cells != {abst_pred}:
            meta["abstain_mismatch"] += 1
        if len(abst_cells) > 1:
            meta["cells_inconsistent"] = meta.get("cells_inconsistent", 0) + 1
        answered = not bool(crs[0].abstained)

        if answered:
            info = {}
            nb = PE.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False, info=info)
            if info.get("fallback_reps"):
                meta["fallback_reps"] += 1
            route = "fallback_reps" if info.get("fallback_reps") else "stage0"
        else:
            info = {}
            nb = forced_neighbours(rec, lf.get(md5), info)
            route = "forced_reps" if info.get("fallback_reps") else ("forced_nofloor" if nb else "forced_empty")
            meta[route] += 1
        keep = [(g, w) for g, w in nb if g in sets and len(sets[g])]
        wall = sum(w for _, w in nb)
        wex = wall - sum(w for _, w in keep)
        meta["n_excluded_nbrs"] += len(nb) - len(keep)
        if nb:
            meta["excl_weight_share"].append(wex / wall if wall > 0 else 0.0)
        gids = [g for g, _ in keep]
        w = np.array([x for _, x in keep], dtype=np.float64)
        top = (rec.get("top20") or [])[:PE.HITS_USED]
        s0 = PE.stage0_hits(top, rec.get("asv_len")) if answered else stage0_nofloor(top, rec.get("asv_len"))
        id1 = float(s0[0]["identity"]) if (s0 and route in ("stage0", "forced_nofloor")) else float("nan")

        def fam_union(gl):
            gl = [g for g in dict.fromkeys(str(x) for x in (gl or [])) if g in sets]
            return gl, (np.unique(np.concatenate([sets[g] for g in gl])) if gl else empty)

        rp, reps_fams = fam_union(reps)
        _, lf_fams = fam_union(lf.get(md5))
        res = {}
        fams = empty
        if keep:
            hf = Hood([sets[g] for g in gids])
            qf = hf.q(w)
            fams = hf.u[qf >= THR]
            res["CV"] = csr_union(*fam_ec, fams)
            if answered:
                he = Hood([g_ec.get(g, empty) for g in gids])
                res["CV_ec"] = he.members(w)
                hr = Hood([g_rxn[g] for g in gids])
                R_rxn = hr.members(w)
                R_fam = csr_union(*fam_rxn, fams)
                genera = [gen.get(g) for g in gids]
                Ssub = sub_sim(gids, sim)
                vf = {}
                for k, b in BETAS.items():
                    vf[k] = hf.u[hf.q(genus_weights(w, genera, b)) >= THR]
                for k, t in TAURS.items():
                    vf[k] = hf.u[hf.q(redundancy_weights(w, Ssub, t)) >= THR]
                for k in VARS:
                    res[k] = csr_union(*fam_ec, vf[k])
                # k/n over the exact_tie reps
                if rp:
                    hk = Hood([sets[g] for g in rp])
                    kn_u, kn_q = hk.u, hk.q(np.ones(len(rp)))
                else:
                    kn_u, kn_q = empty, np.zeros(0)
                cand = np.union1d(hf.u, kn_u)
                qc = np.zeros(cand.size)
                qc[np.searchsorted(cand, hf.u)] = qf
                kc = np.zeros(cand.size)
                if kn_u.size:
                    kc[np.searchsorted(cand, kn_u)] = kn_q
        elif answered:
            meta["no_nbr_answered"] += 1

        for r in crs:
            src = str(r.src_genome_id)
            t_ec = g_ec.get(src, empty)
            t_fam = sets.get(src, empty)
            row = {"amplicon": r.amplicon, "md5": md5, "fold": fold, "group_id": r.group_id, "region": r.region,
                   "domain": r.domain, "src": src, "abstained": int(answered is False), "route": route,
                   "rank1_identity": r.rank1_identity, "id1": id1, "n_nbrs": len(keep),
                   "n_nbrs_raw": len(nb), "excl_w": wex, "n_truth_ec": int(t_ec.size),
                   "n_truth_fam": int(t_fam.size)}
            # forced route: every cell
            p = res.get("CV", empty)
            row["tp_CV_forced"], row["np_CV_forced"] = nint(t_ec, p), int(p.size)
            row["tp_fam_lf"], row["np_fam_lf"] = nint(t_fam, lf_fams), int(lf_fams.size)
            if answered:
                for k in ["CV", "CV_ec"] + VARS:
                    p = res.get(k, empty)
                    row[f"tp_{k}"], row[f"np_{k}"] = nint(t_ec, p), int(p.size)
                row["tp_fam_CV"], row["np_fam_CV"] = nint(t_fam, fams), int(fams.size)
                row["tp_fam_et"], row["np_fam_et"] = nint(t_fam, reps_fams), int(reps_fams.size)
                if keep:
                    t_rxn = g_rxn.get(src, empty)
                    row["n_truth_rxn"] = int(t_rxn.size)
                    row["tp_Rfam"], row["np_Rfam"] = nint(t_rxn, R_fam), int(R_fam.size)
                    row["tp_Rrxn"], row["np_Rrxn"] = nint(t_rxn, R_rxn), int(R_rxn.size)
                    add = np.setdiff1d(R_rxn, R_fam, assume_unique=True)
                    rem = np.setdiff1d(R_fam, R_rxn, assume_unique=True)
                    row["n_add"], row["tp_add"] = int(add.size), nint(t_rxn, add)
                    row["n_rem"], row["tp_rem"] = int(rem.size), nint(t_rxn, rem)
                    y = np.isin(cand, t_fam, assume_unique=True).astype(np.float64)
                    qcl, kcl = np.clip(qc, *CLIP), np.clip(kc, *CLIP)
                    row["n_cand"] = int(cand.size)
                    row["n_truth_only"] = int(t_fam.size - y.sum())
                    row["bs_q"] = float(((qc - y) ** 2).sum())
                    row["bs_kn"] = float(((kc - y) ** 2).sum())
                    row["ll_q"] = float(-(y * np.log(qcl) + (1 - y) * np.log(1 - qcl)).sum())
                    row["ll_kn"] = float(-(y * np.log(kcl) + (1 - y) * np.log(1 - kcl)).sum())
                    rng = np.random.default_rng([SEED, zlib.crc32(r.amplicon.encode())])
                    m = min(CAL_N, cand.size)
                    pick = rng.choice(cand.size, size=m, replace=False)
                    cal.append(pd.DataFrame({"amplicon": r.amplicon, "fold": fold, "q": qc[pick], "kn": kc[pick],
                                             "y": y[pick], "id1": id1, "rank1_identity": r.rank1_identity,
                                             "wt": cand.size / m}))
                else:
                    row["n_truth_rxn"] = int(g_rxn.get(src, empty).size)
            rows.append(row)

    # ---------------------------------------------------------------- pilot control
    ctl = {"n": 0, "nbr_equal": 0, "pred_equal": 0, "diffs": []}
    if pilot_keys:
        prep, predC = pilot_keys
        ecn = G["ec_names"]
        for key, v in prep.items():
            f, md5, dom = key.split("|")
            rec = hits.get(md5)
            ctl["n"] += 1
            if rec is None:
                n = []
            else:
                n = pilot_neighbours(rec, tips[dom], 100)
                if len(n) < 3:
                    n2 = pilot_neighbours(rec, tips[dom], 200)
                    if len(n2) > len(n):
                        n = n2
            same_nb = [[g, round(x, 10)] for g, x in n] == [[g, round(x, 10)] for g, x in v["nbrs"]]
            ctl["nbr_equal"] += int(same_nb)
            if len(n) < 3:
                pe = np.unique(np.concatenate([g_ec.get(g, empty) for g, _ in n])) if n else empty
            else:
                id1p = n[0][1]
                wp = np.array([math.exp(-(id1p - x) / P.TAU) for _, x in n])
                pe = Hood([g_ec.get(g, empty) for g, _ in n]).members(wp)
            got = sorted(ecn[i] for i in pe)
            want = sorted(predC.get(key, []))
            if got == want:
                ctl["pred_equal"] += 1
            elif len(ctl["diffs"]) < 20:
                ctl["diffs"].append({"key": key, "nbr_equal": same_nb, "only_new": sorted(set(got) - set(want))[:10],
                                     "only_pilot": sorted(set(want) - set(got))[:10]})
    del hits
    gc.collect()
    ex = meta.pop("excl_weight_share")
    meta["excl_weight_share_mean"] = float(np.mean(ex)) if ex else 0.0
    meta["excl_weight_share_max"] = float(np.max(ex)) if ex else 0.0
    meta["seconds"] = round(time.time() - t0, 1)
    log(f"fold {fold}: done, {len(rows)} cells, {meta}")
    return fold, rows, (pd.concat(cal, ignore_index=True) if cal else pd.DataFrame()), meta, ctl


def stage_run(a):
    os.makedirs(OUT, exist_ok=True)
    load_shared()
    cols = ["amplicon", "md5", "region", "domain", "src_genome_id", "fold", "group_id", "density", "arm", "space",
            "outcome", "abstained", "rank1_identity"]
    c = pd.read_csv(os.path.join(P.D, "cells.csv.gz"), usecols=cols, low_memory=False,
                    dtype={"src_genome_id": str, "md5": str, "group_id": str})
    c = c[(c.space == "ec") & (c.density == 1.0)]
    keep = set(c[(c.arm == "picrust2") & ~c.outcome.str.startswith("unscoreable")].amplicon)
    et = c[(c.arm == "prfba_exact_tie") & c.amplicon.isin(keep)].copy()
    log(f"cells: {len(et)} (picrust2-scoreable), exact_tie abstained {et.abstained.mean():.4f}")
    assert len(et) == len(keep)
    prep = json.load(open(os.path.join(REV, "pilot_out", "prepare.json")))["neighbours"]
    predC = json.load(open(os.path.join(REV, "pilot_out", "pred_C.json")))["pred"]
    folds = [int(x) for x in a.folds.split(",")]
    jobs = []
    for f in folds:
        pk = {k: v for k, v in prep.items() if int(k.split("|")[0]) == f}
        ef = et[et.fold == f]
        if a.limit:
            ef = ef[ef.md5.isin(sorted(ef.md5.unique())[:a.limit])]
        jobs.append((f, ef, (pk, {k: predC.get(k, []) for k in pk})))
    ctx = get_context("fork")
    with ctx.Pool(min(a.workers, len(jobs))) as pool:
        results = pool.map(run_fold, jobs, chunksize=1)
    rows, cals, metas, ctls = [], [], {}, {}
    for f, r, cal, m, ctl in results:
        rows += r
        cals.append(cal)
        metas[f] = m
        ctls[f] = ctl
    tag = "" if (a.folds == "0,1,2,3,4" and not a.limit) else "_f" + a.folds.replace(",", "") + (f"_lim{a.limit}" if a.limit else "")
    X = pd.DataFrame(rows)
    X.to_csv(os.path.join(OUT, f"ec_cells{tag}.csv.gz"), index=False)
    pd.concat(cals, ignore_index=True).to_parquet(os.path.join(OUT, f"calib_pairs{tag}.parquet"), index=False)
    tot = {k: sum(c[k] for c in ctls.values()) for k in ("n", "nbr_equal", "pred_equal")}
    json.dump({"control": {"total": tot, "by_fold": ctls}, "meta": metas, "rxn_role_check": G["rxn_check"]},
              open(os.path.join(OUT, f"run_meta{tag}.json"), "w"), indent=1)
    log(f"control: {tot}")
    log(f"wrote {len(X)} cell rows")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["sim", "run"])
    ap.add_argument("--folds", default="0,1,2,3,4")
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--limit", type=int, default=0, help="test: first N md5s per fold")
    a = ap.parse_args()
    globals()[f"stage_{a.stage}"](a)


if __name__ == "__main__":
    main()
