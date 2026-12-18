#!/usr/bin/env python
"""Pilot: PICRUSt2-type gene prediction (castor max-parsimony HSP) inside prFBA, against the
old copy/union arms on the same genomes.  The rule is PILOT_RULE.md (written before any
prediction was computed).  Read-only on the benchmark artefacts; writes only under --out and
--work.

Stages (run in order; each is resumable from its outputs):
  prepare   sample genomes -> pilot cells, queries, neighbourhoods      (pilot_out/prepare.json)
  control   castor wrapper on PICRUSt2's full placed tree, fold 0 Bacteria; must reproduce
            PICRUSt2's predictions on every non-tie call                (pilot_out/control.json)
  hsp       arms H (local FastTree tree) and Hp (pruned placed.tre)     (pilot_out/pred_*.json)
  vote      arm C (identity-weighted vote)                               (pilot_out/pred_C.json)
  score     per-cell table + paired cluster-bootstrap contrasts         (pilot_out/summary.json)

Interpreter: ~/Documents/py_venv/bin/python.  R, castor 1.8.7 and FastTree come from
~/opt/picrust2 (PICRUSt2's own toolchain).  CPU only: tree building and parsimony have no GPU
path in this stack.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import orjson
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.dirname(HERE)
D = os.path.join(SR, "data")
P2BIN = os.path.expanduser("~/opt/picrust2/bin")
RSCRIPT = os.path.join(P2BIN, "Rscript")
FASTTREE = os.path.join(P2BIN, "FastTree")
HSP_R = os.path.join(HERE, "hsp_wrap.R")
SEED = 1729
N_PER_FOLD = 80
STAGE0 = dict(cov_min=0.90, swed_max=0.02)       # family floor removed (forced-answer knobs)
TAU = 0.02
OLD_ARMS = ["picrust2", "prfba_legacy", "prfba_legacy_forced", "prfba_exact_tie",
            "prfba_exact_tie_forced", "base_nn1"]
NEW_ARMS = ["H", "Hp", "C"]
DOM = {"Bacteria": "bac", "Archaea": "arc"}


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def norm_ec(e):
    e = str(e).strip()
    if e.upper().startswith("EC:"):
        e = e[3:].strip()
    return None if ("-" in e or not e) else e


def load_ec():
    uni = json.load(open(f"{D}/panel_ec_universe.json"))
    U = set(norm_ec(e) for e in uni["ec"]) - {None}
    cache = json.load(open(f"{D}/_cache_panel_ec.json"))
    return {g: frozenset(x for x in (norm_ec(e) for e in v["ec"]) if x in U) for g, v in cache.items()}


def prf(t, p):
    if not t:
        return None
    if not p:
        return 0.0, 0.0, 0.0
    tp = len(t & p)
    r, pr = tp / len(t), tp / len(p)
    return pr, r, (0.0 if tp == 0 else 2 * pr * r / (pr + r))


def read_fasta(path, want=None):
    out, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (want is None or name in want):
                    out[name] = "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name is not None and (want is None or name in want):
        out[name] = "".join(buf)
    return out


def fasta_names(path):
    with open(path) as fh:
        return [l[1:].strip().split()[0] for l in fh if l.startswith(">")]


# ------------------------------------------------------------------ prepare
def neighbours(rec, tips, nhits):
    L = rec["asv_len"]
    surv = []
    for h in rec["top20"][:nhits]:
        cov = round(min(h["aligned_len"] / L, 1.0), 4)
        ei = h.get("edlib_identity")
        agree = None if ei is None else round(abs(h["identity"] - ei), 4)
        if cov < STAGE0["cov_min"] or (agree is not None and agree > STAGE0["swed_max"]):
            continue
        surv.append(h)
    surv.sort(key=lambda h: (-h["identity"], -h["align_score"]))
    seen, out = set(), []
    for h in surv:
        g = str(h["genome_id"])
        if g in seen or ("g_" + g) not in tips:
            continue
        seen.add(g)
        out.append((g, float(h["identity"])))
    return out


def stage_prepare(a):
    cols = ["amplicon", "md5", "region", "domain", "src_genome_id", "fold", "group_id", "density",
            "arm", "space", "outcome", "f1", "precision", "recall", "n_pred", "abstained",
            "rank1_identity"]
    c = pd.read_csv(f"{D}/cells.csv.gz", usecols=cols, low_memory=False,
                    dtype={"src_genome_id": str, "md5": str, "group_id": str})
    c = c[(c.space == "ec") & (c.density == 1.0) & c.arm.isin(OLD_ARMS)]
    p2 = c[(c.arm == "picrust2") & ~c.outcome.str.startswith("unscoreable")]
    rng = np.random.default_rng(SEED)
    picked = []
    for fold in sorted(p2.fold.unique()):
        gids = sorted(p2[p2.fold == fold].src_genome_id.unique())
        idx = rng.choice(len(gids), size=min(N_PER_FOLD, len(gids)), replace=False)
        picked += [(int(fold), gids[i]) for i in sorted(idx)]
    pk = set(g for _, g in picked)
    pc = p2[p2.src_genome_id.isin(pk)][["amplicon", "md5", "region", "domain", "src_genome_id",
                                         "fold", "group_id"]].copy()
    old = c[c.amplicon.isin(set(pc.amplicon))]
    old.to_csv(os.path.join(a.out, "old_cells.csv.gz"), index=False)
    log(f"sample: {len(picked)} genomes, {len(pc)} cells, {pc.group_id.nunique()} groups")
    queries = {}
    for r in pc.itertuples(index=False):
        queries.setdefault((int(r.fold), r.md5), set()).add(DOM[r.domain])
    multi = sum(1 for v in queries.values() if len(v) > 1)
    log(f"queries (fold, md5): {len(queries)}; with >1 truth domain: {multi}")
    nb = {}
    stats = {"n_200_fallback": 0, "n_lt3": 0, "n_zero": 0, "missing_record": 0}
    for fold in sorted(set(f for f, _ in queries)):
        tips = {d: set(fasta_names(f"{D}/picrust2/f{fold:02d}_{d}_d100/intermediate/ref_seqs_hmmalign.fasta"))
                for d in ("bac", "arc")}
        t0 = time.time()
        hits = orjson.loads(open(f"{D}/prfba/f{fold:02d}_d100/hits/asv_top20_alignment_hits.json", "rb").read())
        log(f"fold {fold}: hits loaded ({len(hits)} records, {time.time() - t0:.0f} s)")
        for (f, md5), doms in queries.items():
            if f != fold:
                continue
            rec = hits.get(md5)
            for d in sorted(doms):
                key = f"{fold}|{md5}|{d}"
                if rec is None:
                    stats["missing_record"] += 1
                    nb[key] = {"nbrs": [], "nhits": 0}
                    continue
                n = neighbours(rec, tips[d], 100)
                nh = 100
                if len(n) < 3:
                    n2 = neighbours(rec, tips[d], 200)
                    if len(n2) > len(n):
                        stats["n_200_fallback"] += 1
                        n, nh = n2, 200
                if len(n) < 3:
                    stats["n_lt3"] += 1
                if not n:
                    stats["n_zero"] += 1
                nb[key] = {"nbrs": n, "nhits": nh}
        del hits
    sizes = [len(v["nbrs"]) for v in nb.values()]
    stats.update(n_queries=len(nb), nbr_median=float(np.median(sizes)), nbr_min=int(min(sizes)),
                 nbr_max=int(max(sizes)))
    log(f"neighbourhoods: {stats}")
    pc.to_csv(os.path.join(a.out, "pilot_cells.csv.gz"), index=False)
    json.dump({"picked": picked, "neighbours": nb, "stats": stats}, open(os.path.join(a.out, "prepare.json"), "w"))


# ------------------------------------------------------------------ helpers for HSP
def run_r_chunks(manifests, big_tree, logpath, workers):
    """Run hsp_wrap.R over manifest files, at most `workers` at a time."""
    procs, pending = [], list(manifests)
    with open(logpath, "a") as lg:
        while pending or procs:
            while pending and len(procs) < workers:
                m = pending.pop(0)
                procs.append(subprocess.Popen(["nice", "-n", "10", RSCRIPT, HSP_R, m, big_tree or "NONE"],
                                              stdout=lg, stderr=subprocess.STDOUT))
            time.sleep(0.5)
            still = []
            for p in procs:
                if p.poll() is None:
                    still.append(p)
                elif p.returncode != 0:
                    raise SystemExit(f"hsp_wrap.R failed ({p.returncode}); see {logpath}")
            procs = still


def write_manifest(path, rows):
    with open(path, "w") as fh:
        fh.write("id\ttree\ttraits\tout\tkeep\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


def calls_from_probs(path, coin):
    """{tip: (present set, n_ties)} with PICRUSt2's argmax; exact 0.5 ties -> seeded coin."""
    df = pd.read_csv(path, sep="\t", index_col=0, dtype={"tip": str})
    out = {}
    cols = np.array(df.columns)
    for tip, row in df.iterrows():
        v = row.to_numpy(dtype=float)
        pres = set(cols[v > 0.5])
        tie = np.isclose(v, 0.5, atol=1e-12) & ~np.isnan(v)
        nt = int(tie.sum())
        if nt:
            flips = coin.random(nt) < 0.5
            pres |= set(cols[tie][flips])
        out[str(tip)] = (pres, nt, int(np.isnan(v).sum()))
    return out


# ------------------------------------------------------------------ control
def stage_control(a):
    prep = json.load(open(os.path.join(a.out, "prepare.json")))
    qs = sorted({k.split("|")[1] for k in prep["neighbours"] if k.startswith("0|") and k.endswith("|bac")})
    run = f"{D}/picrust2/f00_bac_d100"
    pred = json.load(open(f"{run}/predictions.json"))["pred"]
    qs = [q for q in qs if q in pred]
    work = os.path.join(a.work, "control")
    os.makedirs(work, exist_ok=True)
    tr = pd.read_csv(f"{D}/refs/f00_bac_d100/traits_EC.txt.gz", sep="\t", index_col=0)
    # The whole placed tree, unpruned: pruning the other queries merges the edge segments their
    # graft points split, and castor's 1/L^0.5 edge weighting is not additive, so a pruned tree
    # is not PICRUSt2's run (first attempt: 111 of 1,323,504 calls differed).  Every query not in
    # the trait table is an unknown tip and adds no cost, exactly as in hsp.py.
    keep = "ALL"
    chunks = np.array_split(np.arange(tr.shape[1]), a.workers)
    mans = []
    for i, ix in enumerate(chunks):
        tp = os.path.join(work, f"traits_{i}.tsv")
        tr.iloc[:, ix].to_csv(tp, sep="\t")
        m = os.path.join(work, f"man_{i}.tsv")
        write_manifest(m, [(f"ctrl{i}", "-", tp, os.path.join(work, f"probs_{i}.tsv"), keep)])
        mans.append(m)
    log(f"control: {len(qs)} fold-0 bacterial pilot queries, {tr.shape[1]} traits, {tr.shape[0]} reference tips, whole placed tree")
    t0 = time.time()
    run_r_chunks(mans, f"{run}/placed.tre", os.path.join(a.out, "control_r.log"), a.workers)
    log(f"control: castor done in {time.time() - t0:.0f} s")
    P = pd.concat([pd.read_csv(os.path.join(work, f"probs_{i}.tsv"), sep="\t", index_col=0, dtype={"tip": str})
                   for i in range(len(chunks))], axis=1)
    P = P.loc[qs]
    n_calls = n_agree = n_tie = n_dis = 0
    dis_examples = []
    for q in qs:
        v = P.loc[q].to_numpy(dtype=float)
        cols = P.columns
        theirs = set(pred[q]["ec"])
        tie = np.isclose(v, 0.5, atol=1e-12)
        mine = set(cols[v > 0.5])
        for j, e in enumerate(cols):
            if tie[j]:
                n_tie += 1
                continue
            n_calls += 1
            if (e in mine) == (e in theirs):
                n_agree += 1
            else:
                n_dis += 1
                if len(dis_examples) < 10:
                    dis_examples.append((q, e, float(v[j]), e in theirs))
    res = {"n_queries": len(qs), "n_traits": int(P.shape[1]), "n_nontie_calls": n_calls,
           "n_agree": n_agree, "n_disagree": n_dis, "n_tie_calls": n_tie,
           "pass": n_dis == 0, "disagreement_examples": dis_examples,
           "wall_seconds": round(time.time() - t0, 1)}
    json.dump(res, open(os.path.join(a.out, "control.json"), "w"), indent=1)
    log(f"control: {res}")
    if not res["pass"]:
        raise SystemExit("POSITIVE CONTROL FAILED")


# ------------------------------------------------------------------ arms H and Hp
def build_local_tree(job):
    key, msa, out_tree = job
    fa = out_tree + ".fa"
    names = list(msa)
    seqs = [msa[n] for n in names]
    keepcol = [any(s[i] not in "-." for s in seqs) for i in range(len(seqs[0]))]
    with open(fa, "w") as fh:
        for n, s in zip(names, seqs):
            fh.write(f">{n}\n{''.join(ch for ch, k in zip(s, keepcol) if k)}\n")
    with open(out_tree, "w") as fo, open(out_tree + ".log", "w") as fl:
        r = subprocess.run(["nice", "-n", "10", FASTTREE, "-nt", "-gtr", "-gamma", "-quiet", "-nopr", fa],
                           stdout=fo, stderr=fl)
    os.remove(fa)
    return key, r.returncode


def stage_hsp(a):
    prep = json.load(open(os.path.join(a.out, "prepare.json")))
    nb = prep["neighbours"]
    EC = load_ec()
    work = os.path.join(a.work, "hsp")
    os.makedirs(work, exist_ok=True)
    plan = {}          # key -> dict(kind, const_present, traits_path, ...)
    tree_jobs = []
    by_fd = {}
    for key in nb:
        f, md5, d = key.split("|")
        by_fd.setdefault((int(f), d), []).append(key)
    for (fold, d), keys in sorted(by_fd.items()):
        inter = f"{D}/picrust2/f{fold:02d}_{d}_d100/intermediate"
        need = {"g_" + g for k in keys for g, _ in nb[k]["nbrs"]}
        refs = read_fasta(f"{inter}/ref_seqs_hmmalign.fasta", need)
        qrows = read_fasta(f"{inter}/study_seqs_hmmalign.fasta", {k.split("|")[1] for k in keys})
        for k in keys:
            md5 = k.split("|")[1]
            gs = [g for g, _ in nb[k]["nbrs"]]
            tag = k.replace("|", "_")
            if len(gs) < 3 or md5 not in qrows:
                union = frozenset().union(*[EC.get(g, frozenset()) for g in gs]) if gs else frozenset()
                plan[k] = {"kind": "copy" if gs else "empty", "pred": sorted(union),
                           "why": "lt3" if md5 in qrows else "no_query_row"}
                continue
            sets = [EC.get(g, frozenset()) for g in gs]
            allec = sorted(frozenset().union(*sets))
            const = sorted(frozenset.intersection(*sets))
            var = [e for e in allec if e not in set(const)]
            tp = os.path.join(work, f"{tag}.traits.tsv")
            with open(tp, "w") as fh:
                fh.write("tip\t" + "\t".join(var) + "\n")
                for g, s in zip(gs, sets):
                    fh.write("g_" + g + "\t" + "\t".join("1" if e in s else "0" for e in var) + "\n")
            plan[k] = {"kind": "hsp", "const": const, "n_var": len(var), "traits": tp, "tag": tag,
                       "fold": fold, "dom": d, "md5": md5, "keep": ",".join(["g_" + g for g in gs] + [md5])}
            msa = {"g_" + g: refs["g_" + g] for g in gs}
            msa[md5] = qrows[md5]
            tree_jobs.append((k, msa, os.path.join(work, f"{tag}.nwk")))
        log(f"fold {fold} {d}: {len(keys)} queries planned")
    n_hsp = sum(1 for v in plan.values() if v["kind"] == "hsp")
    log(f"plan: {n_hsp} HSP queries, {len(plan) - n_hsp} copy/empty; median variable ECs "
        f"{np.median([v['n_var'] for v in plan.values() if v['kind'] == 'hsp']):.0f}")
    # local trees (arm H)
    t0 = time.time()
    bad = []
    with ProcessPoolExecutor(a.workers) as ex:
        for k, rc in ex.map(build_local_tree, tree_jobs, chunksize=4):
            if rc != 0:
                bad.append(k)
    log(f"FastTree: {len(tree_jobs)} local trees in {time.time() - t0:.0f} s, {len(bad)} failed")
    # castor runs
    results = {}
    for arm in ("H", "Hp"):
        t0 = time.time()
        rlog = os.path.join(a.out, f"hsp_{arm}_r.log")
        keys = [k for k, v in plan.items() if v["kind"] == "hsp" and k not in bad]
        if arm == "H":
            groups = {None: keys}
        else:
            groups = {}
            for k in keys:
                groups.setdefault((plan[k]["fold"], plan[k]["dom"]), []).append(k)
        for gk, ks in groups.items():
            mans = []
            for i, part in enumerate(np.array_split(np.array(ks, dtype=object), a.workers)):
                if not len(part):
                    continue
                m = os.path.join(work, f"man_{arm}_{gk[0] if gk else 'all'}_{gk[1] if gk else ''}_{i}.tsv")
                write_manifest(m, [(plan[k]["tag"], os.path.join(work, plan[k]["tag"] + ".nwk"),
                                    plan[k]["traits"], os.path.join(work, f"{plan[k]['tag']}.{arm}.probs.tsv"),
                                    plan[k]["keep"] if arm == "Hp" else "-") for k in part])
                mans.append(m)
            big = None if gk is None else f"{D}/picrust2/f{gk[0]:02d}_{gk[1]}_d100/placed.tre"
            run_r_chunks(mans, big, rlog, a.workers)
        log(f"castor {arm}: {len(keys)} queries in {time.time() - t0:.0f} s")
        coin = np.random.default_rng(SEED)
        pred, ties, nas = {}, 0, 0
        for k, v in plan.items():
            if v["kind"] != "hsp" or k in bad:
                pred[k] = v.get("pred", [])
                continue
            calls = calls_from_probs(os.path.join(work, f"{v['tag']}.{arm}.probs.tsv"), coin)
            pres, nt, nna = calls[v["md5"]]
            ties += nt
            nas += nna
            pred[k] = sorted(set(v["const"]) | pres)
        results[arm] = {"n_tie_calls": ties, "n_castor_errors": nas, "failed_trees": bad}
        json.dump({"pred": pred, "meta": results[arm]}, open(os.path.join(a.out, f"pred_{arm}.json"), "w"))
    json.dump({k: {kk: vv for kk, vv in v.items() if kk not in ("pred", "const", "keep")}
               for k, v in plan.items()}, open(os.path.join(a.out, "hsp_plan.json"), "w"))
    log(f"hsp done: {results}")


# ------------------------------------------------------------------ arm C
def stage_vote(a):
    prep = json.load(open(os.path.join(a.out, "prepare.json")))
    EC = load_ec()
    pred = {}
    for k, v in prep["neighbours"].items():
        n = v["nbrs"]
        if len(n) < 3:
            pred[k] = sorted(frozenset().union(*[EC.get(g, frozenset()) for g, _ in n])) if n else []
            continue
        id1 = n[0][1]
        w = np.array([math.exp(-(id1 - i) / TAU) for _, i in n])
        acc = {}
        for (g, _), wj in zip(n, w):
            for e in EC.get(g, ()):
                acc[e] = acc.get(e, 0.0) + wj
        tot = w.sum()
        pred[k] = sorted(e for e, s in acc.items() if s / tot >= 0.5 - 1e-12)
    json.dump({"pred": pred, "meta": {"tau": TAU, "threshold": 0.5}}, open(os.path.join(a.out, "pred_C.json"), "w"))
    log(f"vote: {len(pred)} queries")


# ------------------------------------------------------------------ score
def boot(df, cols, B=2000):
    g = df.groupby("group_id")
    keys = sorted(g.groups)
    S = np.array([g.get_group(k)[cols].sum().to_numpy() for k in keys])
    N = np.array([len(g.get_group(k)) for k in keys])
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, len(keys), size=(B, len(keys)))
    means = S[idx].sum(1) / N[idx].sum(1)[:, None]
    return np.percentile(means, [2.5, 97.5], axis=0)


def stage_score(a):
    pc = pd.read_csv(os.path.join(a.out, "pilot_cells.csv.gz"), dtype={"src_genome_id": str, "md5": str, "group_id": str})
    old = pd.read_csv(os.path.join(a.out, "old_cells.csv.gz"), dtype={"md5": str})
    EC = load_ec()
    preds = {arm: json.load(open(os.path.join(a.out, f"pred_{arm}.json")))["pred"] for arm in NEW_ARMS}
    rows = []
    for r in pc.itertuples(index=False):
        t = EC.get(r.src_genome_id, frozenset())
        key = f"{int(r.fold)}|{r.md5}|{DOM[r.domain]}"
        row = {"amplicon": r.amplicon, "group_id": r.group_id, "region": r.region, "domain": r.domain}
        for arm in NEW_ARMS:
            p = frozenset(preds[arm].get(key, []))
            pr, rc, f = prf(t, p)
            row.update({f"f1_{arm}": f, f"P_{arm}": pr if p else np.nan, f"R_{arm}": rc, f"n_{arm}": len(p)})
        rows.append(row)
    X = pd.DataFrame(rows).set_index("amplicon")
    for v, pre in (("f1", "f1_"), ("precision", "P_"), ("recall", "R_"), ("n_pred", "n_"), ("abstained", "abs_")):
        W = old.pivot_table(index="amplicon", columns="arm", values=v, aggfunc="first")
        X = X.join(W.add_prefix(pre))
    r1 = old[old.arm == "prfba_legacy_forced"].set_index("amplicon").rank1_identity
    X["rank1_identity"] = r1
    for arm in OLD_ARMS:
        X[f"f1_{arm}"] = X[f"f1_{arm}"].fillna(0.0)
    X.to_csv(os.path.join(a.out, "pilot_scored_cells.csv.gz"))
    arms = OLD_ARMS + NEW_ARMS
    summ = {"n_cells": len(X), "n_groups": int(X.group_id.nunique()), "arms": {}, "contrasts": {}, "strata": {}}
    for arm in arms:
        summ["arms"][arm] = {"pop_f1": round(X[f"f1_{arm}"].mean(), 4),
                             "precision_answered": round(X[f"P_{arm}"].mean(), 4),
                             "recall_pop": round(X[f"R_{arm}"].fillna(0).mean(), 4),
                             "n_pred_answered": round(X.loc[X[f"n_{arm}"] > 0, f"n_{arm}"].mean(), 1)}
    pairs = [(n, o) for n in NEW_ARMS for o in ("picrust2", "prfba_legacy_forced", "prfba_legacy", "base_nn1")]
    pairs += [("H", "Hp"), ("H", "C"), ("prfba_legacy_forced", "picrust2")]
    dcols = []
    for n, o in pairs:
        c = f"d_{n}__{o}"
        X[c] = X[f"f1_{n}"] - X[f"f1_{o}"]
        dcols.append(c)
    lo, hi = boot(X.reset_index(), dcols)
    for i, c in enumerate(dcols):
        summ["contrasts"][c[2:]] = {"delta": round(X[c].mean(), 4), "ci95": [round(lo[i], 4), round(hi[i], 4)]}
    for name, m in (("rank1_lt_0.865", X.rank1_identity < 0.865), ("rank1_ge_0.865", X.rank1_identity >= 0.865)):
        summ["strata"][name] = {"n": int(m.sum()), **{arm: round(X.loc[m, f"f1_{arm}"].mean(), 4) for arm in arms}}
    for reg, s in X.groupby("region"):
        summ["strata"][f"region_{reg}"] = {"n": len(s), **{arm: round(s[f"f1_{arm}"].mean(), 4) for arm in arms}}
    json.dump(summ, open(os.path.join(a.out, "summary.json"), "w"), indent=1)
    log(json.dumps(summ["arms"], indent=1))
    log(json.dumps(summ["contrasts"], indent=1))
    log(json.dumps({k: v for k, v in summ["strata"].items() if k.startswith("rank1")}, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["prepare", "control", "hsp", "vote", "score", "all"])
    ap.add_argument("--out", default=os.path.join(HERE, "pilot_out"))
    ap.add_argument("--work", required=True, help="scratch dir for per-query trees/traits/probs")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    os.makedirs(a.work, exist_ok=True)
    stages = ["prepare", "control", "hsp", "vote", "score"] if a.stage == "all" else [a.stage]
    for s in stages:
        log(f"== stage {s}")
        globals()[f"stage_{s}"](a)


if __name__ == "__main__":
    main()
