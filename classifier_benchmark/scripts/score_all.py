#!/usr/bin/env python
"""score_all.py: score every classifier and prFBA on the same keys, ranks, truth and masks.

Cells follow prFBA's score_taxacc.rank_correct: per rank Phylum..Species, a call is the tool's
name at that rank (placeholder "unclassified_..." or empty = no call); compared with the truth
name after _common._norm; ranks whose truth is undefined are left out.  A tool's confidence
threshold is applied top-down: the first rank below the threshold and every rank under it
are no-calls (QIIME 2's rule; for RDP, SINTAX and IDTAXA the confidence never rises with depth).

Outcomes (Edgar 2018) need to know whether the true taxon is still in the reference the tool
saw: present = some reference outside E(key, tau) carries the true name at that rank
(include: the whole reference).
    TP correct call            MC wrong call, truth present      OC call, truth absent
    UC no call, truth present  TN no call, truth absent
prFBA's cells come from taxacc_per_record.jsonl (anchor and consensus predictors, exact-tie
and legacy trees, depth 100); the same presence table is used for prFBA.

Writes RESULTS/:
  counts.csv        panel, mode, method, region, rank, subset (all | common), n, TP, MC, OC, UC, TN
  paired.csv        per panel, mode, rank, subset: method minus prFBA reference in population
                    accuracy (TP / n), 95% bootstrap CI clustered by source genome (B = 2000)
  equivalence.json  GPU ports vs the official RDP / SINTAX runs (include mode)
Usage: score_all.py --inputs inputs --excl-dir inputs --pred out_gpu,out_vsearch,out_official --results results
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

PRFBA = "/home/freiburger/Documents/prFBA"
TREES = {  # panel -> (exact-tie tree, legacy tree), depth 100
    "original": ("region_validation_d100", "region_validation_d100_legacy"),
    "kmeans": ("region_validation_kmeans_d100", "region_validation_kmeans_d100_legacy"),
    "random": ("region_validation_random_d100", "region_validation_random_d100_legacy"),
}
SCORED = BC.RANKS[1:]  # Phylum..Species (prFBA SCORED)
MODES = ["include", "exclude_0.987", "exclude_0.995"]
# method -> thresholds (first = the tool's default)
# port (or emulation) -> the official tool it reproduces
PORTS = {"rdp": "rdp_official", "sintax": "sintax_official", "q2nb": "q2nb_official",
         "vsearch_consensus": "vsearch_consensus_official"}
CONFIGS = {
    "rdp": [0.8, 0.5], "rdp_official": [0.8, 0.5],
    "sintax": [0.8, 0.5], "sintax_official": [0.8, 0.5],
    "q2nb": [0.7], "q2nb_region": [0.7],
    "q2nb_official": [0.7],  # QIIME 2's own output, already cut at 0.7 (conf = 1 down to the call)
    "vsearch_consensus_official": [0.0],
    "idtaxa": [0.6, 0.5],
    "vsearch_consensus": [0.0],  # min_consensus 0.51 already applied
    "vsearch_tophit": [0.0],
    "vsearch_consensus_noN": [0.0], "vsearch_tophit_noN": [0.0],
    "kraken2": [0.0], "emu": [0.0], "emu_per_read": [0.0],
}
_PREFIX = re.compile(r"^(Candidatus\s+|Ca[._]\s*|midas_[a-z]_)\s*", re.I)


def norm(s):
    if not s or BC.is_placeholder(s):
        return ""
    return _PREFIX.sub("", str(s).strip()).casefold()


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


class Names:
    """global id per normalized name ('' -> -1)."""

    def __init__(self):
        self.ix = {}

    def id(self, s):
        n = norm(s)
        return -1 if not n else self.ix.setdefault(n, len(self.ix))


def prfba_cells(panel, cache_dir):
    """-> dict (tree, predictor, mode) -> int8 [n_keys, 6] (1 TP, 0 wrong, -1 no call), keyed by amplicon order."""
    path = os.path.join(cache_dir, f"prfba_cells_{panel}.npz")
    if os.path.exists(path):
        z = np.load(path)
        return list(z["keys"]), {tuple(k.split("|")): z[k] for k in z.files if k != "keys"}
    out, keys = {}, None
    for tree_name, tree in zip(("exacttie", "legacy"), TREES[panel]):
        rows, ks = {}, []
        with open(os.path.join(PRFBA, tree, "data", "taxacc_per_record.jsonl")) as fh:
            for line in fh:
                d = __import__("json").loads(line)
                ks.append(d["amplicon"])
                for mode in MODES:
                    sm = d["self_modes"].get(mode)
                    for pred in ("anchor", "consensus"):
                        cells = sm["scores"][pred]["cells"] if sm else {}
                        rows.setdefault((tree_name, pred, mode), []).append(
                            [1 if cells.get(r) is True else (0 if cells.get(r) is False else -1) for r in SCORED])
        if keys is None:
            keys = ks
        assert ks == keys, "trees list amplicons in different orders"
        for k, v in rows.items():
            out[k] = np.array(v, np.int8)
    np.savez_compressed(path, keys=np.array(keys), **{"|".join(k): v for k, v in out.items()})
    return keys, out


def load_pred(path, refs, N, leafname, nodename):
    z = np.load(path)
    if "leaf" in z.files:
        leaf = z["leaf"]
        ids = np.where(leaf[:, None] >= 0, leafname[:, np.maximum(leaf, 0)].T, -1)
    elif "node" in z.files:
        node = z["node"]
        ids = np.full(node.shape, -1, np.int64)
        for r in range(7):
            ok = node[:, r] >= 0
            ids[ok, r] = nodename[r][node[ok, r]]
    else:
        vid = np.array([N.id(s) for s in z["vocab"]], np.int64)
        nm = z["name"]
        ids = np.where(nm >= 0, vid[np.maximum(nm, 0)], -1)
    return list(z["keys"]), ids, z["conf"]


def apply_threshold(ids, conf, thr):
    ok = np.cumprod(conf >= thr - 1e-6, axis=1).astype(bool)
    return np.where(ok, ids, -1)


def outcomes(pred, truth, present):
    """pred/truth int [n, 6] (-1 none), present bool [n, 6] -> int8 codes: 0 TP 1 MC 2 OC 3 UC 4 TN, -1 n/a."""
    code = np.full(pred.shape, -1, np.int8)
    d = truth >= 0
    called = pred >= 0
    code[d & called & (pred == truth)] = 0
    code[d & called & (pred != truth) & present] = 1
    code[d & called & (pred != truth) & ~present] = 2
    code[d & ~called & present] = 3
    code[d & ~called & ~present] = 4
    return code


def outcomes_cells(cells, truth, present):
    code = np.full(cells.shape, -1, np.int8)
    d = truth >= 0
    code[d & (cells == 1)] = 0
    code[d & (cells == 0) & present] = 1
    code[d & (cells == 0) & ~present] = 2
    code[d & (cells == -1) & present] = 3
    code[d & (cells == -1) & ~present] = 4
    return code


def boot_weights(n_groups, B=2000, seed=11):
    """B multinomial resamples of the panel's source genomes (drawn once per panel)."""
    rng = np.random.default_rng(seed)
    return rng.multinomial(n_groups, np.full(n_groups, 1.0 / n_groups), size=B).astype(np.float64)


def cluster_boot(diff, valid, groups, W):
    """mean of diff over valid cells, 95% CI by resampling source genomes (W from boot_weights;
    genomes without a valid cell carry zero weight in every replicate)."""
    G = W.shape[1]
    s = np.bincount(groups[valid], weights=diff[valid].astype(np.float64), minlength=G)
    c = np.bincount(groups[valid], minlength=G).astype(np.float64)
    est = (W @ s) / np.maximum(W @ c, 1)
    return float(s.sum() / c.sum()), float(np.percentile(est, 2.5)), float(np.percentile(est, 97.5)), int((c > 0).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--excl-dir", required=True)
    ap.add_argument("--pred", required=True, help="comma-separated prediction directories")
    ap.add_argument("--results", required=True)
    ap.add_argument("--panels", default="original,kmeans,random")
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    refs = BC.Refs(a.inputs)
    N = Names()
    leafname = np.array([[N.id(p[r]) for p in refs.leaf_path] for r in range(7)], np.int64)  # [7, L]
    nodename = []
    for r in range(7):
        arr = np.full(int(refs.anc[r].max()) + 1, -1, np.int64)
        arr[refs.anc[r]] = leafname[r]
        nodename.append(arr)
    refname = leafname[:, refs.leaf_of_ref]  # [7, n_ref]
    files = []
    for d in a.pred.split(","):
        files += glob.glob(os.path.join(d, "*.npz"))
    rows, prow, equiv = [], [], {}
    for panel in a.panels.split(","):
        Q = BC.Queries(a.inputs, panel)
        n = Q.n
        truth = np.array([[N.id(t[r]) for r in range(1, 7)] for t in Q.truth], np.int64)
        region = np.array(Q.region)
        groups = pd.factorize(pd.Series(Q.src_genome))[0]
        W = boot_weights(int(groups.max()) + 1, B=a.boot)
        ex = np.load(os.path.join(a.excl_dir, f"excl_{panel}.npz"))
        assert list(ex["keys"]) == Q.key
        # presence of the true name per rank in the (masked) reference
        present = {}
        cnt = [np.bincount(refname[r + 1][refname[r + 1] >= 0], minlength=len(N.ix) + 1) for r in range(6)]
        base = np.stack([np.where(truth[:, r] >= 0, cnt[r][np.maximum(truth[:, r], 0)], 0) for r in range(6)], 1)
        present["include"] = base > 0
        for tau in ("0.987", "0.995"):
            ip, rr = ex[f"indptr_{tau}"], ex[f"refs_{tau}"]
            rem = np.zeros((n, 6), np.int64)
            for i in range(n):
                E = rr[ip[i]: ip[i + 1]]
                if len(E):
                    rem[i] = (refname[1:, E] == truth[i][:, None]).sum(1)
            present[f"exclude_{tau}"] = (base - rem) > 0
        common = {"include": np.ones(n, bool)}
        for tau in ("0.987", "0.995"):
            common[f"exclude_{tau}"] = ~ex[f"emptied_{tau}"]
        # sensitivity: keys whose exclusion search found every prFBA record hit at >= tau (no canary
        # miss), where an out-of-record reference at >= tau is least likely to have leaked past E
        clean = {"include": np.ones(n, bool)}
        for tau in ("0.987", "0.995"):
            clean[f"exclude_{tau}"] = ex[f"miss_{tau}"] == 0
        SUB = {"all": None, "common": common, "clean": clean}
        log(f"{panel}: truth present after masking (Genus) "
            + ", ".join(f"{m} {present[m][:, 4][truth[:, 4] >= 0].mean():.3f}" for m in MODES))

        codes = {}  # (method label, mode) -> int8 [n, 6]
        pk, pc = prfba_cells(panel, a.results)
        order = pd.Index(pk).get_indexer(Q.key)
        assert (order >= 0).all()
        for (tree, pred, mode), cells in pc.items():
            codes[(f"prFBA_{pred}_{tree}", mode)] = outcomes_cells(cells[order], truth, present[mode])
        for f in sorted(files):
            base_name = os.path.basename(f)[:-4]
            m = re.match(rf"(.+)_{panel}_(include|include_emulated|exclude_0\.987|exclude_0\.995)$", base_name)
            if not m:
                continue
            method, mode = m.group(1), m.group(2)
            keys, ids, conf = load_pred(f, refs, N, leafname, nodename)
            order = pd.Index(keys).get_indexer(Q.key)
            assert (order >= 0).all(), f
            ids, conf = ids[order], conf[order]
            pmode = "include" if mode == "include_emulated" else mode
            for thr in CONFIGS.get(method, [0.0]):
                lab = method if thr == 0 else f"{method}@{thr:g}"
                if mode == "include_emulated":
                    lab += "[emulated]"
                pr = apply_threshold(ids, conf, thr)[:, 1:]
                oc = outcomes(pr, truth, present[pmode])
                if method.startswith("emu"):  # Emu is a full-length (long-read) classifier: FL keys only
                    oc[region != "FullLength16S"] = -1
                codes[(lab, pmode)] = oc
            if method in PORTS and mode == "include":
                equiv.setdefault(panel, {})[method] = (ids, conf)
            if method in PORTS.values():
                equiv.setdefault(panel, {})[method] = (ids, conf)
        # port vs official tool, include mode (QIIME 2's outputs carry no per-rank confidence: calls only)
        for m, om in PORTS.items():
            e = equiv.get(panel, {})
            if m in e and om in e:
                (gi, gc), (oi, oc) = e[m], e[om]
                rec = {"keys": int(n)}
                if not om.startswith(("q2nb", "vsearch")):
                    rec.update({"same_name_per_rank": (gi == oi).mean(0).round(5).tolist(),
                                "max_abs_conf_diff_per_rank": np.abs(gc - oc).max(0).round(4).tolist(),
                                "mean_abs_conf_diff_per_rank": np.abs(gc - oc).mean(0).round(5).tolist()})
                for thr in CONFIGS[m]:
                    a1 = apply_threshold(gi, gc, thr)
                    a2 = apply_threshold(oi, oc, thr)
                    rec[f"same_call_at_{thr:g}_per_rank"] = (a1 == a2).mean(0).round(5).tolist()
                equiv.setdefault("_summary", {})[f"{panel}|{m}"] = rec
                log(f"equivalence {panel} {m}: same call at {CONFIGS[m][0]} per rank "
                    f"{rec[f'same_call_at_{CONFIGS[m][0]:g}_per_rank']}")

        regions = ["ALL"] + sorted(set(Q.region))
        for (lab, mode), c in codes.items():
            for subset in SUB:
                keep = SUB[subset][mode] if SUB[subset] is not None else np.ones(n, bool)
                for reg in regions:
                    km = keep & ((region == reg) if reg != "ALL" else True)
                    for r in range(6):
                        cc = c[km, r]
                        cc = cc[cc >= 0]
                        k = np.bincount(cc, minlength=5)
                        rows.append((panel, mode, lab, reg, SCORED[r], subset, len(cc), *k.tolist()))
        # paired: each method vs the prFBA references, population accuracy (TP / n)
        for refm in ("prFBA_consensus_exacttie", "prFBA_anchor_exacttie"):
            for (lab, mode), c in codes.items():
                if lab == refm or (refm, mode) not in codes:
                    continue
                c0 = codes[(refm, mode)]
                for subset in SUB:
                    keep = SUB[subset][mode] if SUB[subset] is not None else np.ones(n, bool)
                    for r in range(6):
                        v = keep & (c[:, r] >= 0) & (c0[:, r] >= 0)
                        diff = (c[:, r] == 0).astype(np.int8) - (c0[:, r] == 0).astype(np.int8)
                        est, lo, hi, ng = cluster_boot(diff, v, groups, W)
                        prow.append((panel, mode, lab, refm, SCORED[r], subset, int(v.sum()), ng, est, lo, hi))
        log(f"{panel}: scored {len(codes)} method x mode series")
    cols = ["panel", "mode", "method", "region", "rank", "subset", "n", "TP", "MC", "OC", "UC", "TN"]
    pd.DataFrame(rows, columns=cols).to_csv(os.path.join(a.results, "counts.csv"), index=False)
    pd.DataFrame(prow, columns=["panel", "mode", "method", "reference", "rank", "subset", "n", "genomes",
                                "diff_pop_acc", "ci_lo", "ci_hi"]).to_csv(os.path.join(a.results, "paired.csv"),
                                                                          index=False)
    with open(os.path.join(a.results, "equivalence.json"), "w") as fh:
        json.dump(equiv.get("_summary", {}), fh, indent=1)
    log("done")


if __name__ == "__main__":
    main()
