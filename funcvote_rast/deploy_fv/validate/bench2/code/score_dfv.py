#!/usr/bin/env python
"""Scorer of the species-count domain-filter test on the genus-held-out 16S benchmark
(bench2/PREDECLARE.md, with amendment 1). PrGR gene content only.

  python -B score_dfv.py --depth 100|200 [--without DIR] [--with DIR] [--sel-root DIR] [--out DIR] [--smoke] [--no-pdf]

Joins two stage-2 runs (stage2_ec.py --cond without / with, same depth) per amplicon over every scoreable
cell of consensus work/ec/ec_scored_cells.csv.gz (63,871), and stage 1's per-query records.

Per cell and condition: F1 = 2 tp / (npred + ntruth) (fv_bench ec.f1). An abstained cell scores 0 (the
population regime). A cell whose truth is empty in a measure is unscoreable there (NaN in fv_bench) in both
conditions alike: it leaves that measure's population and is counted. The truth size comes from the cell's
own source genome; ecf's truth is checked to equal the benchmark's n_truth_ec and to be > 0 everywhere.

Statistic: the paired per-cell difference (with - without), averaged over cells; 95% CI by ec_score.Boot
(cluster bootstrap over group_id, 2,000 draws, seed 1729, percentile), imported from the consensus folder
without running its main(). One Boot per population, the measure's scoreable cells as the ratio's
denominator (fv_bench ec.boot's est; for ecf, where every cell is scoreable, this is Boot.mean). The
decision uses the unrounded values. Self-check: Boot(all cells).mean(f1_CV - f1_prfba_exact_tie)
reproduces ec_summary.json part1.all.P1_CV_minus_exact_tie_pop.

Outputs (OUT): verdict_d{DEPTH}.json, REPORT_d{DEPTH}.md (+ .pdf), scores_d{DEPTH}.json (every number),
cells_joined_d{DEPTH}.parquet (per-cell F1 and flags). The verdict is computed only from the pre-declared
rule R1-R3 (amendment 1: R3 per truth domain). --smoke scores whatever cells both runs hold, labels every
output SMOKE, and refuses to write into bench2/out.

Integrity (stops the scoring outside --smoke): the stage-1 files read here must be the files both stage-2 runs
used (sha256 and folder), each run's outputs must match the hashes in its stage2_meta.json, and every cell's
status must match stage 1's side ('before' for without, 'after' for with): abstention, reps used, neighbour
source and flags.
Controls gate (an addition on top of R1-R3; fail-closed): default_changes needs 'outperforms' AND clean controls:
pair integrity (the integrity above, unchanged cells identical, the same genome set and store in both runs, the
Boot self-check, the pilot list) and, at depth 100, reproduction of the stored benchmark (stage 1's control
counts, stage 2's stored-vs-before counters, 'without' = fv_bench's stored cells). R1-R3 and the outcome code
are computed as before; the gate changes only default_changes and the outcome text.
Depths: when the other depth's scores in OUT come from the same family of inputs (smoke flag, stage-1 root,
scorer sha256, cell set), both verdicts name each other and both depths' files and reports are rewritten;
otherwise this verdict says that the depth comparison is missing.
"""
import sys
sys.dont_write_bytecode = True        # first: no __pycache__ in the consensus or review folders

import argparse  # noqa: E402
import gzip  # noqa: E402
import hashlib  # noqa: E402
import io  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import orjson  # noqa: E402
import pandas as pd  # noqa: E402

HOME = os.path.expanduser("~")
BENCH2 = os.path.join(HOME, "prfba_funcvote", "deploy_fv", "validate", "bench2")
CONS = os.path.join(HOME, "Documents", "prFBA", "region_validation", "shared_reference", "picrust2_matching_review", "consensus")
CELLS = os.path.join(CONS, "work", "ec", "ec_scored_cells.csv.gz")
EC_SUMMARY = os.path.join(CONS, "work", "ec", "ec_summary.json")
MD2PDF = os.path.join(HOME, "Documents", "repo_reports", "md_to_pdf.py")
N_CELLS = 63871
MEASURES = ("ecf", "ec", "rx", "fn")
ARMS = {"ecf": ("pgfam", "role", "cvmap"), "ec": ("pgfam", "role"), "rx": ("pgfam", "role"), "fn": ("pgfam", "role")}
CONTROL_ARMS = {"ecf": ("pgfam", "string", "role", "cvmap", "picrust2"), "ecu": ("pgfam", "string", "role", "cvmap", "picrust2"),
                "ec": ("pgfam", "string", "role"), "rx": ("pgfam", "string", "role"), "fn": ("pgfam", "string", "role")}
INFO_ARMS = {"fnb": ("pgfam", "string", "role", "ecfree"), "fns": ("pgfam", "string"), "ec": ("ecfree",), "rx": ("ecfree",), "fn": ("ecfree",)}
RULE_ARMS = ("pgfam", "role")                  # configuration A, configuration B
CONFIG = {"pgfam": "A (pgfam arm, package default)", "role": "B (role arm, deployed function-string configuration)",
          "cvmap": "secondary (cvmap)"}
DOMAINS = ("Bacteria", "Archaea")
R2_BOUND = -0.005
EMPTY_FV1 = "1503470.4"
sys.path.insert(0, CONS)
import ec_score  # noqa: E402  (Boot only; main() is never called)

assert os.path.dirname(os.path.abspath(ec_score.__file__)) == CONS, ec_score.__file__


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def now_ct():
    return time.strftime("%Y-%m-%d %-I:%M %p %Z")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


# ============================================================================ estimates
def est(boot, x, valid):
    """{mean, ci95, n} of x over the valid cells of a population (fv_bench ec.boot's est, unrounded)."""
    x = np.asarray(x, float)
    v = np.asarray(valid, bool) & ~np.isnan(x)
    if v.sum() == 0:
        return {"mean": None, "ci95": None, "n": 0}
    m, ci = boot.ratio(np.where(v, x, 0.0), v.astype(float))
    return {"mean": m, "ci95": ci, "n": int(v.sum())}


def boot_of(groups):
    groups = np.asarray(groups)
    return ec_score.Boot(groups) if len(groups) else None


def boot_selfcheck(X):
    S = json.load(open(EC_SUMMARY))["part1"]["all"]["P1_CV_minus_exact_tie_pop"]
    b = ec_score.Boot(X.group_id)
    got = ec_score.est(b, X.f1_CV - X.f1_prfba_exact_tie)
    return {"stored": S, "recomputed": got, "equal": got == S}


# ============================================================================ loading
def load_stage1(root, depth, folds, smoke):
    """{md5: Q}, metas, the folder, {fold: sha256 of the bytes read here}. Each file must be of this depth and fold;
    outside --smoke also a full fold (no --limit, no --md5-file)."""
    d = root if os.path.basename(os.path.abspath(root)) == f"d{depth}" else os.path.join(root, f"d{depth}")
    Q, metas, files = {}, {}, {}
    for f in folds:
        p = os.path.join(d, f"f{f}.json.gz")
        raw = open(p, "rb").read()
        files[int(f)] = hashlib.sha256(raw).hexdigest()
        z = orjson.loads(gzip.decompress(raw))
        meta = z["meta"]
        if int(meta.get("depth", -1)) != depth or int(meta.get("fold", -1)) != int(f):
            sys.exit(f"{p} holds depth {meta.get('depth')} fold {meta.get('fold')}, not depth {depth} fold {f}")
        if not smoke and (meta.get("limit") or meta.get("md5_file") is not None):
            sys.exit(f"{p} is a partial fold (limit {meta.get('limit')}, md5_file {meta.get('md5_file')}): only --smoke scores it")
        metas[int(f)] = meta
        for m, q in z["queries"].items():
            q = dict(q)
            q["fold"] = int(f)
            Q[m] = q
    return Q, metas, os.path.abspath(d), files


def load_run(d, cond, depth):
    """status, counted cells, stage2_meta, ec.py's meta, and the outputs whose sha256 differs from stage2_meta's."""
    e = os.path.join(d, "ec")
    meta = json.load(open(os.path.join(e, "stage2_meta.json")))
    assert meta["condition"] == cond and int(meta["depth"]) == depth, (d, meta["condition"], meta["depth"])
    raw = {n: open(os.path.join(e, n), "rb").read() for n in ("status.parquet", "cells_all.parquet", "meta_all.json")}
    want = meta.get("outputs_sha256") or {}
    bad = [n for n, b in raw.items() if want.get(n) != hashlib.sha256(b).hexdigest()]
    return (pd.read_parquet(io.BytesIO(raw["status.parquet"])), pd.read_parquet(io.BytesIO(raw["cells_all.parquet"])),
            meta, json.loads(raw["meta_all.json"]), bad)


def truth_sizes(Rw, Rf, X):
    """{measure: per-cell truth size} from the cell's source genome (identical in both runs; checked)."""
    both = pd.concat([Rw, Rf], ignore_index=True)
    out, chk = {}, {}
    for m in MEASURES:
        s = both[["src", f"nt_{m}"]].drop_duplicates()
        chk[f"nt_{m}_srcs_with_two_values"] = int(s.src.duplicated().sum())
        nt = X.src.map(s.drop_duplicates("src").set_index("src")[f"nt_{m}"])
        out[m] = nt.to_numpy(float)
        chk[f"nt_{m}_zero_cells"] = int((nt == 0).sum())
        chk[f"nt_{m}_unknown_cells"] = int(nt.isna().sum())
    a = both[["amplicon", "nt_ecf"]].drop_duplicates("amplicon").merge(X[["amplicon", "n_truth_ec"]], on="amplicon")
    chk["nt_ecf_equals_n_truth_ec"] = int((a.nt_ecf == a.n_truth_ec).sum())
    chk["nt_ecf_compared"] = int(len(a))
    chk["n_truth_ec_zero_cells_all"] = int((X.n_truth_ec == 0).sum())
    if chk["nt_ecf_equals_n_truth_ec"] != chk["nt_ecf_compared"]:
        raise SystemExit(f"ecf truth sizes differ from the benchmark's n_truth_ec: {chk}")
    out["ecf"] = X.n_truth_ec.to_numpy(float)              # every cell, abstained ones included
    chk["nt_ecf_source"] = "benchmark n_truth_ec (equal to nt_ecf on every answered cell)"
    chk["note_unknown"] = ("ec, rx, fn: a cell abstained in both runs whose source genome has no answered cell has no known truth size; "
                           "it stays in the denominator and scores 0 in both conditions")
    return out, chk


def f1_cols(T, R, tag, nt):
    """Per-cell F1 of every measure and arm for one condition: abstained 0, empty truth NaN."""
    cols = ["amplicon"] + [f"{p}_{m}_{a}" for m in MEASURES for a in ARMS[m] for p in ("tp", "np")]
    J = T[["amplicon"]].merge(R[cols], on="amplicon", how="left")
    ans = T[f"answered_{tag}"].to_numpy(bool)
    for m in MEASURES:
        t = nt[m]
        for a in ARMS[m]:
            tp, n_ = J[f"tp_{m}_{a}"].to_numpy(float), J[f"np_{m}_{a}"].to_numpy(float)
            if np.isnan(tp[ans]).any():
                raise SystemExit(f"{tag}: {int(np.isnan(tp[ans]).sum())} answered cells have no counts ({m}, {a})")
            with np.errstate(invalid="ignore", divide="ignore"):
                f = np.where(ans, 2 * tp / (n_ + t), 0.0)
            f = np.where(t == 0, np.nan, f)          # empty truth: unscoreable in this measure, both conditions
            T[f"f1_{m}_{a}_{tag}"] = f
    return T


def compare(T, mask, measures=MEASURES, arms=ARMS):
    """Population F1 per condition and the paired difference, every measure and arm, over T[mask]."""
    D = T[mask]
    b = boot_of(D.group_id)
    out = {"n_cells": int(len(D)), "n_groups": int(D.group_id.nunique()),
           "n_answered_without": int(D.answered_w.sum()), "n_answered_with": int(D.answered_f.sum())}
    for m in measures:
        out[m] = {}
        for a in arms[m]:
            w, f = D[f"f1_{m}_{a}_w"].to_numpy(), D[f"f1_{m}_{a}_f"].to_numpy()
            v = ~np.isnan(w) & ~np.isnan(f)
            if b is None:
                out[m][a] = {"without": est(None, [], []), "with": est(None, [], []), "delta": est(None, [], []), "n_unscoreable": 0}
                continue
            out[m][a] = {"without": est(b, w, v), "with": est(b, f, v), "delta": est(b, f - w, v),
                         "n_unscoreable": int((~v).sum()),
                         "cells_up": int(((f - w) > 0)[v].sum()), "cells_down": int(((f - w) < 0)[v].sum())}
    return out


# ============================================================================ domain correctness (stage 1 fields)
def wrong_reps(doms, truth):
    return any(d is not None and d != truth for d in doms or [])


def wrong_weight(nbw, truth):
    return float(sum(v for k, v in (nbw or {}).items() if k not in (truth, "unknown")))


def domain_tables(T, Q):
    """Wrong-domain answers, wrong-domain vote weight and rank-1 corrections/harms, per truth domain."""
    q = lambda m, k: Q[m].get(k)  # noqa: E731
    T["wrong_rep_w"] = [bool(a) and wrong_reps(q(m, "rep_domains_before"), t) for m, t, a in zip(T.md5, T.domain, T.answered_w)]
    T["wrong_rep_f"] = [bool(a) and wrong_reps(q(m, "rep_domains_after"), t) for m, t, a in zip(T.md5, T.domain, T.answered_f)]
    T["wrong_w_w"] = [wrong_weight(q(m, "nbw_before"), t) if a else np.nan for m, t, a in zip(T.md5, T.domain, T.answered_w)]
    T["wrong_w_f"] = [wrong_weight(q(m, "nbw_after"), t) if a else np.nan for m, t, a in zip(T.md5, T.domain, T.answered_f)]
    T["unknown_rep_w"] = [bool(a) and any(d is None for d in q(m, "rep_domains_before") or []) for m, a in zip(T.md5, T.answered_w)]
    T["unknown_rep_f"] = [bool(a) and any(d is None for d in q(m, "rep_domains_after") or []) for m, a in zip(T.md5, T.answered_f)]
    T["rank1_domain"] = T.md5.map(lambda m: q(m, "rank1_domain"))
    T["rank1_dropped"] = T.md5.map(lambda m: bool(q(m, "rank1_dropped"))).astype(bool)
    T["correction"] = T.rank1_dropped & T.rank1_domain.notna() & (T.rank1_domain != T.domain)
    T["harm"] = T.rank1_dropped & (T.rank1_domain == T.domain)
    g = T.groupby("md5").domain.nunique()
    mixed = set(g[g > 1].index)
    out = {}
    for dom in DOMAINS + ("all",):
        D = T if dom == "all" else T[T.domain == dom]
        pairs = D.drop_duplicates(["md5", "domain"])           # (md5, truth domain) pairs
        px = pairs[~pairs.md5.isin(mixed)]
        ans_any = pairs.answered_w | pairs.answered_f            # a rank-1 drop on a doubly abstained query changes no answer
        Dx = D[~D.md5.isin(mixed)]
        wb, wa = D.wrong_rep_w, D.wrong_rep_f
        both = D.answered_w & D.answered_f
        out[dom] = {
            "cells": int(len(D)), "queries": int(D.md5.nunique()),
            "wrong_domain_answered_cells": {"without": int(wb.sum()), "with": int(wa.sum()),
                                            "fixed_by_new_abstention": int((wb & ~D.answered_f).sum()),
                                            "fixed_answered_right_domain": int((wb & D.answered_f & ~wa).sum()),
                                            "still_wrong": int((wb & wa).sum()), "newly_wrong": int((~wb & wa).sum())},
            "unknown_domain_rep_cells": {"without": int(D.unknown_rep_w.sum()), "with": int(D.unknown_rep_f.sum())},
            "wrong_domain_vote_weight_mean": {"without": float(np.nanmean(D.wrong_w_w)) if D.answered_w.any() else None,
                                              "with": float(np.nanmean(D.wrong_w_f)) if D.answered_f.any() else None,
                                              "both_answered_without": float(D.wrong_w_w[both].mean()) if both.any() else None,
                                              "both_answered_with": float(D.wrong_w_f[both].mean()) if both.any() else None,
                                              "cells_with_any_wrong_weight_without": int((D.wrong_w_w > 0).sum()),
                                              "cells_with_any_wrong_weight_with": int((D.wrong_w_f > 0).sum())},
            "rank1": {"query_pairs": {"corrections": int(pairs.correction.sum()), "harms": int(pairs.harm.sum()),
                                      "rank1_wrong_domain": int((pairs.rank1_domain.notna() & (pairs.rank1_domain != pairs.domain)).sum()),
                                      "rank1_wrong_kept": int((pairs.rank1_domain.notna() & (pairs.rank1_domain != pairs.domain) & ~pairs.rank1_dropped).sum()),
                                      "rank1_unknown": int(pairs.rank1_domain.isna().sum())},
                      "cells": {"corrections": int(D.correction.sum()), "harms": int(D.harm.sum())},
                      "query_pairs_ending_in_new_abstention": {
                          "corrections": int((pairs.correction & pairs.answered_w & ~pairs.answered_f).sum()),
                          "harms": int((pairs.harm & pairs.answered_w & ~pairs.answered_f).sum())},
                      "query_pairs_answered_in_either": {"corrections": int((pairs.correction & ans_any).sum()),
                                                         "harms": int((pairs.harm & ans_any).sum())},
                      "query_pairs_abstained_both": {"pairs": int((~ans_any).sum()), "corrections": int((pairs.correction & ~ans_any).sum()),
                                                     "harms": int((pairs.harm & ~ans_any).sum())}},
            "excluding_mixed_truth_md5s": {"md5s_excluded": int(D.md5.isin(mixed).groupby(D.md5).first().sum()),
                                           "wrong_domain_answered_cells": {"without": int(Dx.wrong_rep_w.sum()), "with": int(Dx.wrong_rep_f.sum())},
                                           "corrections": int(px.correction.sum()), "harms": int(px.harm.sum())},
        }
    # the filter's decision crossed with the truth domain, (md5, truth domain) pairs
    P = T.drop_duplicates(["md5", "domain"])
    dec = pd.crosstab(P.md5.map(lambda m: f"{q(m, 'decision')}:{q(m, 'domain')}"), P.domain)
    out["decision_by_truth_pairs"] = {r: {c: int(v) for c, v in row.items()} for r, row in dec.iterrows()}
    return out


def mixed_list(T, Q):
    g = T.groupby("md5").domain.nunique()
    rows = []
    for m in sorted(g[g > 1].index):
        D, q = T[T.md5 == m], Q[m]
        rows.append({"md5": m, "fold": int(D.fold.iloc[0]), "cells": {d: int((D.domain == d).sum()) for d in DOMAINS},
                     "decision": q.get("decision"), "kept_domain": q.get("domain"), "dropped_domain": q.get("dropped_domain"),
                     "species_bacteria": q.get("species_bacteria"), "species_archaea": q.get("species_archaea"),
                     "rank1_domain": q.get("rank1_domain"), "rank1_dropped": bool(q.get("rank1_dropped")),
                     "rep_domains_before": q.get("rep_domains_before"), "rep_domains_after": q.get("rep_domains_after"),
                     "answered_without": bool(D.answered_w.iloc[0]), "answered_with": bool(D.answered_f.iloc[0]),
                     "delta_ecf": {a: [round(float(x), 4) for x in (D[f"f1_ecf_{a}_f"] - D[f"f1_ecf_{a}_w"])] for a in ARMS["ecf"]}})
    return rows


def archaea_falls(T, Q):
    D = T[(T.domain == "Archaea")].copy()
    d = {a: D[f"f1_ecf_{a}_f"] - D[f"f1_ecf_{a}_w"] for a in ARMS["ecf"]}
    fall = np.zeros(len(D), bool)
    for a in ARMS["ecf"]:
        fall |= (d[a] < 0).to_numpy()
    rows = []
    for (_, r), i in zip(D[fall].iterrows(), np.flatnonzero(fall)):
        q = Q[r.md5]
        rows.append({"md5": r.md5, "amplicon": r.amplicon, "region": r.region, "fold": int(r.fold),
                     "rank1_identity": float(r.rank1_identity), "bi_before": q.get("bi_before"), "bi_after": q.get("bi_after"),
                     "tier_before": q.get("tier_before"), "tier_after": q.get("tier_after"),
                     "filter_domain": q.get("domain"), "decision": q.get("decision"), "dropped_domain": q.get("dropped_domain"),
                     "species_bacteria": q.get("species_bacteria"), "species_archaea": q.get("species_archaea"),
                     "rank1_domain": q.get("rank1_domain"), "rank1_dropped": bool(q.get("rank1_dropped")),
                     "answered_without": bool(r.answered_w), "answered_with": bool(r.answered_f),
                     "delta_ecf": {a: round(float(d[a].iloc[i]), 4) for a in ARMS["ecf"]},
                     "f1_ecf_without": {a: round(float(r[f"f1_ecf_{a}_w"]), 4) for a in ARMS["ecf"]},
                     "f1_ecf_with": {a: round(float(r[f"f1_ecf_{a}_f"]), 4) for a in ARMS["ecf"]}})
    return rows


def integrity(T, Q, Mw, Mf, Rw, Rf, s1files, sdir, out_bad, nbdiff):
    """Do the stage-1 files scored here and both stage-2 runs belong together? ({n_failures, counts, examples},
    md5s failing a per-cell check). Per-cell checks are counted in cells: 'before' side for without, 'after' for with."""
    c, ex, bad_md5 = {}, [], set()

    def fail(key, n=1, item=None):
        c[key] = c.get(key, 0) + int(n)
        if item is not None and len(ex) < 20:
            ex.append({"check": key, **item})

    for tag, M in (("without", Mw), ("with", Mf)):
        if os.path.realpath(M.get("sel_dir") or "") != os.path.realpath(sdir):
            fail(f"sel_dir_{tag}", item={"run": M.get("sel_dir"), "scored": sdir})
        used = {int(f): (x or {}).get("sha256") for f, x in (M.get("stage1_files") or {}).items()}
        for f, h in s1files.items():
            if used.get(int(f)) != h:
                fail(f"stage1_sha256_{tag}", item={"fold": int(f), "run": used.get(int(f)), "scored": h})
        if set(used) != {int(f) for f in s1files}:
            fail(f"stage1_folds_{tag}", item={"run": sorted(used), "scored": sorted(s1files)})
        for n in out_bad[tag]:
            fail(f"stage2_output_sha256_{tag}", item={"file": n})
    for tag, R, col in (("without", Rw, "answered_w"), ("with", Rf, "answered_f")):
        got, exp = set(R.amplicon), set(T.amplicon[T[col]])
        if got != exp:
            fail(f"counted_cells_ne_answered_{tag}", len(got ^ exp))
    cols = ["md5"] + [f"{x}_{t}" for t in ("sw", "sf") for x in ("answered", "reps_used", "nb_source", "nb_changed", "reps_changed",
                                                                  "abst_before", "abst_after")]
    for r in T[cols].itertuples(index=False):
        q = Q[r.md5]
        for t, side in (("sw", "before"), ("sf", "after")):
            g = lambda x: getattr(r, f"{x}_{t}")  # noqa: E731
            ans = bool(g("answered"))
            checks = {f"abstention_ne_abst_{side}": ans == bool(q[f"abst_{side}"]),
                      f"reps_used_ne_reps_{side}": ans and g("reps_used") != " ".join(map(str, q[f"reps_{side}"])),
                      f"flags_ne_stage1_{t}": (bool(g("nb_changed")) != bool(q.get("nb_changed")) or bool(g("reps_changed")) != bool(q.get("reps_changed"))
                                               or bool(g("abst_before")) != bool(q["abst_before"]) or bool(g("abst_after")) != bool(q["abst_after"]))}
            want = (f"stage1_nb_{side}" if q.get("nb_changed") else "stage1_unfiltered" if r.md5 in nbdiff else "fvbench") if ans else "abstained"
            checks[f"nb_source_ne_expected_{t}"] = g("nb_source") != want
            for k, bad in checks.items():
                if bad:
                    fail(k, item={"md5": r.md5})
                    bad_md5.add(r.md5)
    return {"n_failures": int(sum(c.values())), "counts": c, "examples": ex, "failed_md5s": len(bad_md5)}, bad_md5


def unchanged_control(T, Rw, Rf, ctl_bad):
    """Cells of queries that neither the filter nor a control mismatch touched: every count equal in both runs."""
    U = T[~T.changed & T.answered_w & T.answered_f & ~T.md5.isin(ctl_bad)]
    cols = [f"nt_{m}" for m in CONTROL_ARMS] + [f"{p}_{m}_{a}" for m, arms in CONTROL_ARMS.items() for a in arms for p in ("tp", "np")]
    info = [f"nt_{m}" for m in ("fnb", "fns")] + [f"{p}_{m}_{a}" for m, arms in INFO_ARMS.items() for a in arms for p in ("tp", "np")]
    J = U[["amplicon"]].merge(Rw[["amplicon"] + cols + info], on="amplicon").merge(Rf[["amplicon"] + cols + info], on="amplicon", suffixes=("_w", "_f"))
    bad = np.zeros(len(J), bool)
    per = {}
    for c in cols:
        x = (J[f"{c}_w"] != J[f"{c}_f"]).to_numpy()
        per[c] = int(x.sum())
        bad |= x
    pinfo = {c: int((J[f"{c}_w"] != J[f"{c}_f"]).sum()) for c in info}
    dz = {}
    for m in MEASURES:
        for a in ARMS[m]:
            x = (U[f"f1_{m}_{a}_f"] - U[f"f1_{m}_{a}_w"]).to_numpy()
            dz[f"{m}_{a}"] = int((np.abs(np.nan_to_num(x)) > 0).sum())
    return {"cells": int(len(U)), "cells_compared": int(len(J)), "cells_any_count_differs": int(bad.sum()),
            "columns_differing": {k: v for k, v in per.items() if v}, "delta_nonzero_cells": {k: v for k, v in dz.items() if v},
            "informational_fnb_fns_ecfree_differing": {k: v for k, v in pinfo.items() if v},
            "excluded_control_mismatch_md5s": int(len(ctl_bad))}


def stored_reproduction(T, Rw):
    """'without' against fv_bench's stored cells_pilot/rest.parquet on the same cells (ec, ecf, rx, fn columns)."""
    fvb = os.path.join(HOME, "prfba_funcvote", "fv_bench", "out", "ec")
    S = pd.concat([pd.read_parquet(os.path.join(fvb, f"cells_{g}.parquet")) for g in ("pilot", "rest")], ignore_index=True)
    cols = [f"nt_{m}" for m in CONTROL_ARMS] + [f"{p}_{m}_{a}" for m, arms in CONTROL_ARMS.items() for a in arms for p in ("tp", "np")]
    info = [f"nt_{m}" for m in ("fnb", "fns")] + [f"{p}_{m}_{a}" for m, arms in INFO_ARMS.items() for a in arms for p in ("tp", "np")]
    J = Rw[["amplicon"] + cols + info].merge(S[["amplicon"] + cols + info], on="amplicon", suffixes=("", "_stored"))
    per = {c: int((J[c] != J[f"{c}_stored"]).sum()) for c in cols}
    bad = np.zeros(len(J), bool)
    for c in cols:
        bad |= (J[c] != J[f"{c}_stored"]).to_numpy()
    return {"cells_without": int(len(Rw)), "cells_in_stored": int(len(J)), "cells_not_in_stored": int(len(Rw) - len(J)),
            "cells_any_count_differs": int(bad.sum()), "columns_differing": {k: v for k, v in per.items() if v},
            "informational_fnb_fns_ecfree_differing": {c: int((J[c] != J[f"{c}_stored"]).sum()) for c in info if (J[c] != J[f"{c}_stored"]).any()},
            "examples": J.amplicon[bad].head(10).tolist()}


# ============================================================================ the pre-declared rule
def verdict(S, depth, smoke):
    pop, dt = S["populations"], S["domain_correctness"]
    v = {"depth": depth, "role": "primary (the decision follows depth 100)" if depth == 100 else "sensitivity only (the decision follows depth 100)",
         "smoke": smoke, "rule": "PREDECLARE.md R1-R3 with amendment 1 (R3 per truth domain); measure ecf, population regime, abstained = 0"}
    r1 = {}
    for a in RULE_ARMS:
        d = pop["all"]["ecf"][a]["delta"]
        ok = d["mean"] is not None and d["mean"] > 0 and d["ci95"][0] > 0
        r1[a] = {"config": CONFIG[a], "delta": d["mean"], "ci95": d["ci95"], "n": d["n"], "holds": bool(ok),
                 "ci_includes_0": None if d["ci95"] is None else bool(d["ci95"][0] <= 0 <= d["ci95"][1]),
                 "ci_below_0": None if d["ci95"] is None else bool(d["ci95"][1] < 0)}
    v["R1"] = {"text": "pgfam AND role: population delta F1 (ecf, all cells) > 0 with its 95% CI excluding 0", "arms": r1,
               "holds": all(x["holds"] for x in r1.values())}
    r2 = {}
    for a in RULE_ARMS:
        for dom in DOMAINS:
            d = pop[dom]["ecf"][a]["delta"]
            ev = d["ci95"] is not None
            r2[f"{a}|{dom}"] = {"delta": d["mean"], "ci95": d["ci95"], "n": d["n"], "evaluable": ev,
                                "holds": bool(ev and d["ci95"][0] >= R2_BOUND)}
    v["R2"] = {"text": f"pgfam AND role, Bacteria cells AND Archaea cells: 95% CI lower bound of the population delta F1 >= {R2_BOUND}",
               "cases": r2, "holds": all(x["holds"] for x in r2.values())}
    r3 = {}
    for dom in DOMAINS:
        w = dt[dom]["wrong_domain_answered_cells"]
        k, kc = dt[dom]["rank1"]["query_pairs"], dt[dom]["rank1"]["cells"]
        fewer, more = w["with"] < w["without"], k["corrections"] > k["harms"]
        r3[dom] = {"wrong_domain_answered_cells_without": w["without"], "wrong_domain_answered_cells_with": w["with"],
                   "fewer_wrong_domain_answers": bool(fewer), "corrections": k["corrections"], "harms": k["harms"],
                   "unit": "queries ((md5, truth domain) pairs)", "more_corrections_than_harms": bool(more),
                   "holds": bool(fewer and more), "evaluable": dt[dom]["cells"] > 0,
                   "cell_unit": {"corrections": kc["corrections"], "harms": kc["harms"],
                                 "holds": bool(fewer and kc["corrections"] > kc["harms"])}}
        r3[dom]["unit_sensitive"] = r3[dom]["cell_unit"]["holds"] != r3[dom]["holds"]
        x = dt[dom]["excluding_mixed_truth_md5s"]
        r3[dom]["information_excluding_mixed_truth_md5s"] = {
            **x, "would_hold": bool(x["wrong_domain_answered_cells"]["with"] < x["wrong_domain_answered_cells"]["without"] and x["corrections"] > x["harms"])}
        ae, ab = dt[dom]["rank1"]["query_pairs_answered_in_either"], dt[dom]["rank1"]["query_pairs_abstained_both"]
        r3[dom]["information_answered_in_either"] = {
            "corrections": ae["corrections"], "harms": ae["harms"], "abstained_both_pairs": ab["pairs"],
            "abstained_both_corrections": ab["corrections"], "abstained_both_harms": ab["harms"],
            "would_hold": bool(fewer and ae["corrections"] > ae["harms"])}
        r3[dom]["holds"] = r3[dom]["holds"] and r3[dom]["evaluable"]
    v["R3"] = {"text": "per truth domain (Bacteria AND Archaea): fewer answered cells with a selected genome of the wrong domain "
                       "with the filter, and more rank-1 corrections than harms", "domains": r3, "holds": all(x["holds"] for x in r3.values())}
    R1, R2, R3 = v["R1"]["holds"], v["R2"]["holds"], v["R3"]["holds"]
    if R1 and R2 and R3:
        code, text = "outperforms", ("R1, R2 and R3 hold: the filter outperforms. It becomes the default (--domain-filter species) "
                                     "in a second commit on fv-domain with its tests and README; landing it in the live tree is a separate step for Andrew.")
    elif R2 and R3:
        failing = [a for a, x in r1.items() if not x["holds"]]
        if all(r1[a]["ci_includes_0"] for a in failing):
            code, text = "no_measurable_gain", ("R1 fails only because a CI includes 0, while R2 and R3 hold: no measurable gain in gene "
                                                "content. The default is NOT changed, and the result goes to Andrew.")
        else:
            code, text = "r1_measurable_loss", ("R1 fails with a CI entirely below 0 (a measurable loss) while R2 and R3 hold. The rule "
                                                "lists no outcome for this; the default changes only when all three hold, so it is NOT "
                                                "changed, and the result goes to Andrew.")
    else:
        parts = [n for n, h in (("R2", R2), ("R3", R3)) if not h]
        code, text = "harm", (f"{' and '.join(parts)} fail{'s' if len(parts) == 1 else ''}: the default is NOT changed, and the harm goes to "
                              f"Andrew." + ("" if R1 else " (R1 fails too.)"))
    if not r3["Archaea"]["holds"]:
        text += " Archaea is not clearly positive (amendment 1): the default is NOT changed and the result goes to Andrew."
    if depth != 100:
        text += " Depth 200 is the sensitivity analysis: if its verdict differs from depth 100's, both go to Andrew; the decision follows depth 100."
    gate = controls_gate(S, depth)
    if not gate["pair_integrity_clean"]:
        text += (f" CONTROLS NOT CLEAN, pair integrity ({gate_list(gate['pair_integrity'])}): the paired difference is not the "
                 "filter's alone. The default is NOT changed, and the result goes to Andrew.")
    if not gate["reproduction_clean"]:
        if depth == 100:
            text += (f" CONTROLS NOT CLEAN, reproduction ({gate_list(gate['reproduction'])}): the recomputed 'without' does not "
                     "reproduce the stored benchmark at depth 100. The default is NOT changed, and the result goes to Andrew.")
        else:
            text += (f" Information: at depth {depth} the recomputed 'without' differs from the stored benchmark "
                     f"({gate_list(gate['reproduction'])}); the pre-declared control is at depth 100.")
    if smoke:
        code, text = "SMOKE_" + code, "SMOKE TEST ON A SUBSET, NOT A VERDICT. " + text
    v["R_all"] = {"R1": R1, "R2": R2, "R3": R3}
    v["outcome"], v["outcome_text"], v["outcome_text_base"] = code, text, text
    v["controls_gate"] = gate
    # the decision follows depth 100; the gate can only keep the default unchanged, never change the outcome code
    v["default_changes"] = (code == "outperforms" and gate["clean"]) if depth == 100 else None
    k = S["controls"]
    u, st_ = k["unchanged_cells_identical"], k["without_vs_stored_fv_bench"]
    v["controls"] = {
        "note": "the controls gate (controls_gate) reads these; R1-R3 do not",
        "unchanged_cells_compared": u["cells_compared"], "unchanged_cells_any_count_differs": u["cells_any_count_differs"],
        "unchanged_cells_delta_nonzero": u["delta_nonzero_cells"],
        "without_vs_stored_fv_bench_compared": st_["cells_in_stored"], "without_vs_stored_fv_bench_differing": st_["cells_any_count_differs"],
        "integrity": {"n_failures": k["integrity"]["n_failures"], "counts": k["integrity"]["counts"]},
        "control_mismatch_md5s": {x: y for x, y in k["control_mismatch_md5s"].items() if x != "examples"},
        "stage1": {f: {x: m.get(x) for x in ("n_queries", "control_reps_equal_stored", "control_abstain_equal_stored", "control_nb_equal_fvbench",
                                              "rank1_check_disagree", "species_dedup_collisions_after")} for f, m in k["stage1"].items()},
        "stage2": {t: {x: y for x, y in k["stage2"][t]["checks"].items() if x not in ("examples", "folds")} for t in ("without", "with")},
        "boot_selfcheck_equal": k["boot_selfcheck"]["equal"],
        "pilot_membership_equal": k["in_pilot_fvbench_equals_consensus"] == S["n_cells"]}
    return v


def gate_list(d):
    return ", ".join(f"{k} {v}" for k, v in d.items() if v) or "none"


def controls_gate(S, depth):
    """Fail-closed gate on default_changes, on top of R1-R3. Pair integrity: the paired difference is the filter's
    alone. Reproduction (required at depth 100, PREDECLARE "Control"): the recomputed 'without' is the stored benchmark.
    Every value is a count of failures (0 = clean)."""
    k = S["controls"]
    u, st_, ig = k["unchanged_cells_identical"], k["without_vs_stored_fv_bench"], k["integrity"]
    s2 = k["stage2"]
    pair = {"stage1_stage2_integrity_failures": ig["n_failures"],
            "unchanged_cells_any_count_differs": u["cells_any_count_differs"],
            "unchanged_cells_delta_nonzero": int(sum(u["delta_nonzero_cells"].values())),
            "unchanged_cells_excluded_md5s": u["excluded_control_mismatch_md5s"],
            "runs_answered_cells_not_equal": sum(not s2[t]["checks"].get("answered_cells_equal", False) for t in ("without", "with")),
            "runs_folds_built_not_equal": sum(not s2[t]["checks"].get("folds_built_equal", False) for t in ("without", "with")),
            "genomes_loaded_union_differs": int(s2["without"]["checks"].get("genomes_loaded_union") != s2["with"]["checks"].get("genomes_loaded_union")
                                                or s2["without"]["checks"].get("genomes_loaded_union") is None),
            "store_records_sha256_differs": int(s2["without"]["store"] != s2["with"]["store"]),
            "boot_selfcheck_differs": int(not k["boot_selfcheck"]["equal"]),
            "pilot_membership_differs": int(k["in_pilot_fvbench_equals_consensus"] != S["n_cells"])}
    rep = {}
    for f, m in sorted(k["stage1"].items(), key=lambda x: int(x[0])):
        expect = int(m.get("n_queries") or 0) - int(m.get("missing_record") or 0)
        for x in ("control_reps_equal_stored", "control_abstain_equal_stored", "control_nb_equal_fvbench"):
            rep[f"f{f}_{x}_short"] = expect - int(m.get(x) or 0)
        rep[f"f{f}_missing_stored"] = int(m.get("missing_stored") or 0)
    for x in ("abst_before_ne_stored", "reps_before_ne_stored", "nb_before_ne_fvbench", "nb_unchanged_ne_fvbench"):
        rep[f"stage2_{x}"] = max(int(s2[t]["checks"].get(x, 0)) for t in ("without", "with"))
    rep["without_vs_stored_cells_differing"] = st_["cells_any_count_differs"]
    rep["without_cells_not_in_stored"] = st_["cells_not_in_stored"]
    pc, rc = not any(pair.values()), not any(rep.values())
    return {"pair_integrity": pair, "pair_integrity_clean": pc, "reproduction": rep, "reproduction_clean": rc,
            "reproduction_required": depth == 100, "clean": bool(pc and (rc or depth != 100))}


def family(S, sdir, T, s1meta):
    """What must be equal for the two depths' verdicts to be compared: the scorer, the cell set, the stage-1 root and the
    depth-independent stage-1 provenance of every fold (input files, domain map, filter commit, stage-1 script, the live
    pfunc_estimator, knobs, subset). Fold keys are strings so that the fingerprint survives the JSON round trip."""
    s1 = {}
    for f, m in sorted(s1meta.items(), key=lambda x: int(x[0])):
        code = m.get("code") or {}
        s1[str(f)] = {"inputs_sha256": {x: (y or {}).get("sha256") for x, y in sorted((m.get("inputs") or {}).items())},
                      "domain_map_sha256": (m.get("domain_map") or {}).get("sha256"), "filter_commit": code.get("commit_full"),
                      "stage1_script_sha256": code.get("script_sha256"),
                      "pfunc_estimator_live": (code.get("pfunc_estimator_live") or {}).get("blob_sha1"),
                      "knobs": m.get("knobs"), "limit": m.get("limit"), "md5_file": m.get("md5_file")}
    return {"smoke": bool(S["smoke"]), "sel_root": os.path.dirname(os.path.realpath(sdir)), "cells": CELLS,
            "scorer_sha256": sha256_file(os.path.abspath(__file__)),
            "cell_set_sha256": hashlib.sha256("\n".join(sorted(map(str, T.amplicon))).encode()).hexdigest(), "n_cells": int(len(T)),
            "stage1": json.loads(json.dumps(s1))}


def link(v, w):
    """v names the other depth's verdict w; both go to Andrew when they differ. default_changes is not touched."""
    agrees = v["outcome"] == w["outcome"]
    v["other_depth"] = {"depth": w["depth"], "comparable": True, "outcome": w["outcome"], "agrees": agrees,
                        "controls_clean": (w.get("controls_gate") or {}).get("clean"), "default_changes": w.get("default_changes")}
    v["outcome_text"] = v["outcome_text_base"] + ("" if agrees else f" Depth {w['depth']} gives '{w['outcome']}': both verdicts go "
                                                  "to Andrew; the decision follows depth 100.")


def cross_depth(S, out):
    """Compare with the other depth's verdict in OUT. Same family of inputs: both verdicts name each other and the other
    depth's S is returned for rewriting. Otherwise this verdict says loudly that the comparison is missing."""
    o, v = 300 - S["depth"], S["verdict"]
    vp, sp = os.path.join(out, f"verdict_d{o}.json"), os.path.join(out, f"scores_d{o}.json")
    if not (os.path.exists(vp) or os.path.exists(sp)):
        v["other_depth"] = {"depth": o, "comparable": None, "why": ["not scored in this folder yet"]}
        v["outcome_text"] = v["outcome_text_base"] + f" Depth {o} is not scored in this folder yet: the depth comparison is pending."
        return None
    why, So, Vo = [], None, None
    try:
        So, Vo = json.load(open(sp)), json.load(open(vp))
    except (OSError, ValueError) as e:
        why.append(f"unreadable ({type(e).__name__}: {e})")
    if not why:
        fo, fs = So.get("family"), S["family"]
        if not fo:
            why.append("written by an earlier scorer version (no input fingerprint)")
        else:
            why += [f"{x} differs ({fo.get(x)} vs {y})" for x, y in fs.items() if fo.get(x) != y]
        if So.get("depth") != o or Vo != So.get("verdict") or "outcome_text_base" not in Vo:
            why.append("its verdict and scores files disagree")
    if why:
        v["other_depth"] = {"depth": o, "comparable": False, "why": why}
        v["outcome_text"] = v["outcome_text_base"] + (f" NOT COMPARED with the depth-{o} verdict in this folder ({'; '.join(why)}): "
                                                      f"score depth {o} again with this code and these inputs.")
        return None
    link(v, So["verdict"])
    link(So["verdict"], v)
    return So


def write_outputs(S, out, no_pdf):
    D_ = S["depth"]
    dump(S, os.path.join(out, f"scores_d{D_}.json"))
    dump(S["verdict"], os.path.join(out, f"verdict_d{D_}.json"))
    md = os.path.join(out, f"REPORT_d{D_}.md")
    with open(md, "w") as fh:
        fh.write("\n".join(report(S)) + "\n")
    if not no_pdf:
        subprocess.run([sys.executable, "-B", MD2PDF, md], check=True)


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--depth", type=int, choices=(100, 200), required=True)
    ap.add_argument("--without", default=None, help="stage-2 output folder of the 'without' run (default bench2/stage2/d{D}_without)")
    ap.add_argument("--with", dest="with_", default=None, help="stage-2 output folder of the 'with' run (default bench2/stage2/d{D}_with)")
    ap.add_argument("--sel-root", default=os.path.join(BENCH2, "sel"))
    ap.add_argument("--out", default=os.path.join(BENCH2, "out"))
    ap.add_argument("--smoke", action="store_true", help="score the cells both runs hold (a subset); every output is labelled SMOKE")
    ap.add_argument("--no-pdf", action="store_true")
    a = ap.parse_args()
    D_ = a.depth
    a.without = a.without or os.path.join(BENCH2, "stage2", f"d{D_}_without")
    a.with_ = a.with_ or os.path.join(BENCH2, "stage2", f"d{D_}_with")
    out = os.path.realpath(a.out)
    if not out.startswith(os.path.realpath(BENCH2) + os.sep):
        sys.exit(f"--out must be under {BENCH2}")
    if a.smoke and out == os.path.realpath(os.path.join(BENCH2, "out")):
        sys.exit("--smoke may not write into bench2/out")
    t0 = time.time()
    X = pd.read_csv(CELLS, dtype={"md5": str, "src": str, "group_id": str}, low_memory=False,
                    usecols=["amplicon", "md5", "fold", "group_id", "region", "domain", "src", "abstained", "rank1_identity",
                             "n_truth_ec", "in_pilot", "tier", "f1_CV", "f1_prfba_exact_tie"])
    assert len(X) == N_CELLS, len(X)
    Sw, Rw, Mw, Ew, hw = load_run(a.without, "without", D_)
    Sf, Rf, Mf, Ef, hf = load_run(a.with_, "with", D_)
    scope = set(Sw.amplicon)
    if set(Sf.amplicon) != scope:
        sys.exit(f"the two runs cover different cells ({len(scope)} vs {Sf.amplicon.nunique()})")
    if not a.smoke and len(scope) != N_CELLS:
        sys.exit(f"the runs cover {len(scope)} cells, not {N_CELLS}: use --smoke for a subset")
    T = X[X.amplicon.isin(scope)].sort_values("amplicon").reset_index(drop=True)
    flags = ["amplicon", "answered", "in_pilot", "nb_changed", "reps_changed", "abst_changed", "abst_before", "abst_after", "reps_used", "nb_source"]
    T = T.merge(Sw[flags].rename(columns={c: f"{c}_sw" for c in flags if c != "amplicon"}), on="amplicon")
    T = T.merge(Sf[flags].rename(columns={c: f"{c}_sf" for c in flags if c != "amplicon"}), on="amplicon")
    T["answered_w"], T["answered_f"] = T.answered_sw.astype(bool), T.answered_sf.astype(bool)
    T["in_pilot_fvb"] = T.in_pilot_sw.astype(bool)
    for c in ("nb_changed", "reps_changed", "abst_changed"):
        T[c] = T[f"{c}_sf"].astype(bool)
    T["changed"] = T.nb_changed | T.reps_changed | T.abst_changed | (T.answered_w != T.answered_f)
    Q, s1meta, sdir, s1files = load_stage1(a.sel_root, D_, sorted(int(f) for f in T.fold.unique()), a.smoke)
    missing = sorted(set(T.md5) - set(Q))
    if missing:
        sys.exit(f"{len(missing)} md5s have no stage-1 record, e.g. {missing[:3]}")
    # stage 1's unfiltered lists that differ from fv_bench's (reproduction; both conditions use them)
    nbdiff = set()
    for m_ in s1meta.values():
        nbdiff |= set(m_.get("nb_before_differs_from_fvbench_unchanged") or {})
    # the stage-1 files scored here are the ones both runs used, and each run used stage 1's side
    integ, ctl_bad = integrity(T, Q, Mw, Mf, Rw, Rf, s1files, sdir, {"without": hw, "with": hf}, nbdiff)
    if integ["n_failures"]:
        msg = f"stage-1/stage-2 integrity: {integ['n_failures']} failures {integ['counts']}, e.g. {integ['examples'][:3]}"
        if not a.smoke:
            sys.exit(msg + ": not scored")
        log("WARNING (smoke): " + msg + "; the controls gate is not clean")
    nt, ntchk = truth_sizes(Rw, Rf, T)
    T = f1_cols(T, Rw, "w", nt)
    T = f1_cols(T, Rf, "f", nt)
    log(f"{len(T)} cells, {T.md5.nunique()} md5s, answered {int(T.answered_w.sum())} / {int(T.answered_f.sum())}, "
        f"changed {int(T.changed.sum())} cells; integrity failures {integ['n_failures']} ({len(ctl_bad)} md5s)")

    S = {"depth": D_, "smoke": a.smoke, "written": now_ct(), "inputs": {
        "without": os.path.abspath(a.without), "with": os.path.abspath(a.with_), "stage1": sdir, "cells": CELLS,
        "stage1_sha256": s1files, "stage2_outputs_sha256": {"without": Mw.get("outputs_sha256"), "with": Mf.get("outputs_sha256")}},
        "n_cells": int(len(T)), "n_md5": int(T.md5.nunique()), "n_groups": int(T.group_id.nunique())}
    S["family"] = family(S, sdir, T, s1meta)
    pops = {"all": np.ones(len(T), bool), "outside_pilot": ~T.in_pilot_fvb.to_numpy(),
            "Bacteria": (T.domain == "Bacteria").to_numpy(), "Archaea": (T.domain == "Archaea").to_numpy()}
    S["populations"] = {k: compare(T, m) for k, m in pops.items()}
    both = (T.answered_w & T.answered_f).to_numpy()
    new_ans = (T.answered_f & ~T.answered_w).to_numpy()
    matched = both | new_ans
    S["matched"] = {"definition": "cells both conditions answer (SPEC D7), plus newly answered cells (amendment 1)",
                    "n_both_answered": int(both.sum()), "n_newly_answered": int(new_ans.sum()),
                    "n_newly_abstained": int((T.answered_w & ~T.answered_f).sum()),
                    "all": compare(T, matched), "Bacteria": compare(T, matched & pops["Bacteria"]),
                    "Archaea": compare(T, matched & pops["Archaea"]), "both_answered_only": compare(T, both)}
    ch = T.changed.to_numpy()
    S["changed"] = {"definition": "cells of queries whose neighbour list, representatives or abstention changed",
                    "all": compare(T, ch), "Bacteria": compare(T, ch & pops["Bacteria"]), "Archaea": compare(T, ch & pops["Archaea"]),
                    "by_kind_cells": {"nb_changed": int(T.nb_changed.sum()), "reps_changed": int(T.reps_changed.sum()),
                                      "abst_changed": int(T.abst_changed.sum()), "any": int(ch.sum())}}
    S["domain_correctness"] = domain_tables(T, Q)
    S["mixed_truth_md5s"] = mixed_list(T, Q)
    S["archaea_cells_f1_falls"] = archaea_falls(T, Q)
    S["counts"] = counts(T, Q, Rw, Rf)
    S["controls"] = {"unchanged_cells_identical": unchanged_control(T, Rw, Rf, ctl_bad),
                     "without_vs_stored_fv_bench": stored_reproduction(T, Rw),
                     "boot_selfcheck": boot_selfcheck(X), "truth_sizes": ntchk,
                     "in_pilot_fvbench_equals_consensus": int((T.in_pilot_fvb == T.in_pilot.astype(bool)).sum()),
                     "integrity": integ,
                     "control_mismatch_md5s": {"integrity_failed_md5s": len(ctl_bad), "nb_unchanged_ne_fvbench_md5s": len(nbdiff & set(T.md5)),
                                               "examples": sorted(ctl_bad)[:10]},
                     "stage1": {f: {k: v for k, v in m.items() if not isinstance(v, (dict, list))} | {"domain_filter_counts": (m.get("domain_filter") or {}).get("counts"),
                                    "commit": (m.get("code") or {}).get("commit"), "domain_map": (m.get("domain_map") or {}).get("path")}
                                for f, m in s1meta.items()},
                     "stage2": {"without": {"checks": Mw["checks"], "overrides": Mw["overrides"], "seconds": Mw["seconds"], "peak_gb": Mw["peak_gb_parent"],
                                            "ec_controls": Ew["controls"], "store": Ew["store"]["records_sha256"]},
                                "with": {"checks": Mf["checks"], "overrides": Mf["overrides"], "seconds": Mf["seconds"], "peak_gb": Mf["peak_gb_parent"],
                                         "ec_controls": Ef["controls"], "store": Ef["store"]["records_sha256"]}}}
    S["verdict"] = verdict(S, D_, a.smoke)
    os.makedirs(out, exist_ok=True)
    So = cross_depth(S, out)
    keep = ["amplicon", "md5", "fold", "group_id", "region", "domain", "src", "in_pilot_fvb", "rank1_identity", "answered_w", "answered_f",
            "nb_changed", "reps_changed", "abst_changed", "changed", "wrong_rep_w", "wrong_rep_f", "wrong_w_w", "wrong_w_f",
            "rank1_domain", "rank1_dropped", "correction", "harm"] + [c for c in T.columns if c.startswith("f1_") and c[-2:] in ("_w", "_f")]
    T[keep].to_parquet(os.path.join(out, f"cells_joined_d{D_}.parquet"))
    write_outputs(S, out, a.no_pdf)
    if So is not None:                     # the other depth's verdict, scores and report now name this depth's verdict
        write_outputs(So, out, a.no_pdf)
        log(f"depth {So['depth']}'s verdict ({So['verdict']['outcome']}) linked: agrees {S['verdict']['other_depth']['agrees']}; its files rewritten")
    else:
        log(f"other depth: {S['verdict']['other_depth']}")
    log(f"verdict d{D_}: {S['verdict']['outcome']} (R1 {S['verdict']['R_all']['R1']}, R2 {S['verdict']['R_all']['R2']}, "
        f"R3 {S['verdict']['R_all']['R3']}); wrote {out} in {time.time() - t0:.0f} s")


def dump(obj, path):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
    os.replace(tmp, path)


def counts(T, Q, Rw, Rf):
    md = T.drop_duplicates("md5")
    na = T.answered_w & ~T.answered_f
    nw = ~T.answered_w & T.answered_f
    out = {"newly_abstained": {"md5s": int(md.pipe(lambda d: (d.answered_w & ~d.answered_f).sum())), "cells": int(na.sum()),
                               "cells_by_domain": {d: int((na & (T.domain == d)).sum()) for d in DOMAINS},
                               "stage1_flag_md5s": int(sum(1 for m in md.md5 if not Q[m]["abst_before"] and Q[m]["abst_after"]))},
           "newly_answered": {"md5s": int(md.pipe(lambda d: (~d.answered_w & d.answered_f).sum())), "cells": int(nw.sum()),
                              "cells_by_domain": {d: int((nw & (T.domain == d)).sum()) for d in DOMAINS},
                              "stage1_flag_md5s": int(sum(1 for m in md.md5 if Q[m]["abst_before"] and not Q[m]["abst_after"]))},
           "abstained_cells": {"without": int((~T.answered_w).sum()), "with": int((~T.answered_f).sum())}}
    e = []
    for m in md.md5:
        q = Q[m]
        rb, ra = [str(x) for x in q["reps_before"]], [str(x) for x in q["reps_after"]]
        if EMPTY_FV1 in rb or EMPTY_FV1 in ra:
            D = T[T.md5 == m]
            row = {"md5": m, "fold": int(D.fold.iloc[0]), "cells": int(len(D)), "sole_before": rb == [EMPTY_FV1], "sole_after": ra == [EMPTY_FV1],
                   "answered_without": bool(D.answered_w.iloc[0]), "answered_with": bool(D.answered_f.iloc[0])}
            for tag, R in (("without", Rw), ("with", Rf)):
                r = R[R.md5 == m]
                row[f"role_answers_{tag}"] = int((r.np_ecf_role > 0).sum()) if len(r) else 0
                row[f"pgfam_answers_{tag}"] = int((r.np_ecf_pgfam > 0).sum()) if len(r) else 0
                row[f"n_nb_{tag}"] = int(r.n_nb.iloc[0]) if len(r) else None
                row[f"n_out_role_{tag}"] = int(r.n_out_role.iloc[0]) if len(r) else None
                row[f"n_out_pgfam_{tag}"] = int(r.n_out_pgfam.iloc[0]) if len(r) else None
            e.append(row)
    out["empty_fv1_1503470.4"] = {"md5s": len(e), "sole_rep_before": sum(r["sole_before"] for r in e),
                                  "sole_rep_after": sum(r["sole_after"] for r in e), "cells": sum(r["cells"] for r in e),
                                  "cells_role_arm_answers": {t: sum(r[f"role_answers_{t}"] for r in e) for t in ("without", "with")},
                                  "queries": e}
    return out


# ============================================================================ report
def ci(e, sign=False, k=None):
    """'0.8063 (0.7845 to 0.8135)'; differences (sign=True) get 5 decimals by default."""
    if not e or e.get("mean") is None:
        return "n = 0 (not evaluable)"
    k = k or (5 if sign else 4)
    s = f"{e['mean']:{'+' if sign else ''}.{k}f}"
    return s + (f" ({e['ci95'][0]:+.{k}f} to {e['ci95'][1]:+.{k}f})" if sign else f" ({e['ci95'][0]:.{k}f} to {e['ci95'][1]:.{k}f})")


def table(head, rows):
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(str(x) for x in r) + " |" for r in rows] + [""]


def yn(x):
    return "holds" if x else "FAILS"


MNAME = {"ecf": "EC F1, benchmark's PGFam-based truth (primary)", "ec": "EC F1, organism's own strings", "rx": "Template-reaction F1",
         "fn": "Named-function F1"}
PNAME = {"all": "All cells", "outside_pilot": "Outside the 263 pilot groups", "Bacteria": "Bacteria cells", "Archaea": "Archaea cells"}


def report(S):
    V, D_ = S["verdict"], S["depth"]
    L = [f"# Species-count domain filter on the genus-held-out 16S benchmark: depth {D_}" + (" (SMOKE TEST, NOT A VERDICT)" if S["smoke"] else ""), "",
         f"Written {S['written']}. Specification: bench2/PREDECLARE.md with amendment 1, fixed before scoring. "
         f"PrGR gene content (no prFBA simulation). Depth {D_}: {V['role']}.", "",
         f"{S['n_cells']:,} cells, {S['n_md5']:,} query sequences, {S['n_groups']:,} holdout groups. "
         "Intervals: 95% cluster bootstrap over holdout groups (2,000 draws, seed 1729, percentile; ec_score.Boot). "
         "Differences are paired per cell, with filter minus without. An abstained cell scores 0.", "",
         "## Verdict", "", f"**{V['outcome']}**: {V['outcome_text']}", ""]
    g = V["controls_gate"]
    L += [f"Default changes: **{V['default_changes']}** (the decision follows depth 100 and needs R1, R2, R3 and clean controls). "
          "Controls gate (fail-closed, added on top of R1-R3; it never changes the outcome code): pair integrity "
          f"{'clean' if g['pair_integrity_clean'] else 'NOT CLEAN: ' + gate_list(g['pair_integrity'])}; reproduction of the stored "
          f"benchmark {'clean' if g['reproduction_clean'] else 'NOT CLEAN: ' + gate_list(g['reproduction'])}"
          f"{' (required at depth 100)' if g['reproduction_required'] else ' (information at this depth)'}.", ""]
    rows = [[f"R1 {a} ({V['R1']['arms'][a]['config']})", ci({"mean": x["delta"], "ci95": x["ci95"]}, True, 6), x["n"], yn(x["holds"])] for a, x in V["R1"]["arms"].items()]
    rows += [[f"R2 {k.replace('|', ', ')}", ci({"mean": x["delta"], "ci95": x["ci95"]}, True, 6), x["n"], yn(x["holds"])] for k, x in V["R2"]["cases"].items()]
    L += table(["Part of the rule", "Population ΔF1 (ecf)", "Cells", "Result"], rows)
    rows = [[d, f"{x['wrong_domain_answered_cells_without']:,} → {x['wrong_domain_answered_cells_with']:,}", f"{x['corrections']} vs {x['harms']}",
             f"{x['cell_unit']['corrections']} vs {x['cell_unit']['harms']}" + (" (unit-sensitive)" if x["unit_sensitive"] else ""), yn(x["holds"])]
            for d, x in V["R3"]["domains"].items()]
    L += table(["R3, truth domain", "Wrong-domain answered cells, without → with", "Rank-1 corrections vs harms (queries)",
                "the same in cells (not the rule's unit)", "Result"], rows)
    L += ["Information only (not the rule): R3 without the queries that have cells of both truth domains: " +
          "; ".join(f"{d} {x['information_excluding_mixed_truth_md5s']['wrong_domain_answered_cells']['without']} → "
                    f"{x['information_excluding_mixed_truth_md5s']['wrong_domain_answered_cells']['with']} wrong-domain cells, "
                    f"{x['information_excluding_mixed_truth_md5s']['corrections']} vs {x['information_excluding_mixed_truth_md5s']['harms']} "
                    f"({'would hold' if x['information_excluding_mixed_truth_md5s']['would_hold'] else 'would fail'})" for d, x in V["R3"]["domains"].items()) + ".", ""]
    L += ["Information only (not the rule): rank-1 corrections vs harms among queries answered in at least one condition: " +
          "; ".join(f"{d} {x['information_answered_in_either']['corrections']} vs {x['information_answered_in_either']['harms']} "
                    f"({'would hold' if x['information_answered_in_either']['would_hold'] else 'would fail'}; "
                    f"{x['information_answered_in_either']['abstained_both_pairs']} queries abstained in both conditions hold "
                    f"{x['information_answered_in_either']['abstained_both_corrections']} corrections and "
                    f"{x['information_answered_in_either']['abstained_both_harms']} harms)" for d, x in V["R3"]["domains"].items()) + ".", ""]
    od = V.get("other_depth") or {}
    if od.get("comparable"):
        ods = f" Depth {od['depth']} verdict: {od['outcome']} ({'agrees' if od['agrees'] else 'DIFFERS'})."
    elif od:
        ods = f" Depth {od['depth']} verdict: not compared ({'; '.join(od.get('why') or [])})."
    else:
        ods = ""
    L += [f"R1 {yn(V['R_all']['R1'])}, R2 {yn(V['R_all']['R2'])}, R3 {yn(V['R_all']['R3'])}." + ods, ""]
    L += ["## Population F1 (primary regime)", ""]
    for m in MEASURES:
        L += [f"**{MNAME[m]}**", ""]
        rows = []
        for p, P in S["populations"].items():
            for a in ARMS[m]:
                x = P[m][a]
                rows.append([PNAME[p], a, f"{P['n_cells']:,}", ci(x["without"]), ci(x["with"]), ci(x["delta"], True), f"{x.get('cells_up', 0)} / {x.get('cells_down', 0)}", x["n_unscoreable"]])
        L += table(["Population", "Arm", "Cells", "Without", "With", "Δ (with − without)", "Cells up / down", "Unscoreable"], rows)
    L += ["## Matched answered subset (SPEC D7) and changed cells", "",
          f"Matched: {S['matched']['n_both_answered']:,} cells both conditions answer, plus {S['matched']['n_newly_answered']} newly answered "
          f"(amendment 1); {S['matched']['n_newly_abstained']} newly abstained cells are outside it. Changed: cells of queries whose neighbour list, "
          f"representatives or abstention changed ({S['changed']['by_kind_cells']}).", ""]
    rows = []
    for name, blk in (("Matched", S["matched"]), ("Changed", S["changed"])):
        for p in ("all", "Bacteria", "Archaea"):
            P = blk[p]
            for m in ("ecf", "ec", "rx", "fn"):
                for a in ARMS[m]:
                    x = P[m][a]
                    rows.append([name, PNAME[p], m, a, f"{P['n_cells']:,}", ci(x["without"]), ci(x["with"]), ci(x["delta"], True)])
    L += table(["Subset", "Population", "Measure", "Arm", "Denominator (cells)", "Mean without", "Mean with", "Δ"], rows)
    b = S["matched"]["both_answered_only"]
    L += [f"Both answered only ({b['n_cells']:,} cells): ecf Δ " + "; ".join(f"{a} {ci(b['ecf'][a]['delta'], True)}" for a in ARMS["ecf"]) + ".", ""]
    dc = S["domain_correctness"]
    L += ["## Domain correctness", "", "Stage 1's domains (the cached panel domain map); each cell under its own truth domain. "
          "Rank-1 corrections: the rank-1 hit is of the wrong domain and the filter removes it; harms: of the right domain and removed. "
          "Counted per (query, truth domain) pair and, beside it, per cell.", ""]
    rows = []
    for d in DOMAINS + ("all",):
        x = dc[d]
        w, ww, r = x["wrong_domain_answered_cells"], x["wrong_domain_vote_weight_mean"], x["rank1"]
        f = lambda v: "–" if v is None else f"{v:.5f}"  # noqa: E731
        rows.append([d, f"{x['cells']:,}", f"{w['without']:,} → {w['with']:,}", w["fixed_by_new_abstention"], w["fixed_answered_right_domain"], w["still_wrong"],
                     w["newly_wrong"], f"{f(ww['without'])} → {f(ww['with'])}", f"{ww['cells_with_any_wrong_weight_without']:,} → {ww['cells_with_any_wrong_weight_with']:,}",
                     f"{r['query_pairs']['corrections']} / {r['query_pairs']['harms']}", f"{r['cells']['corrections']} / {r['cells']['harms']}",
                     f"{r['query_pairs']['rank1_wrong_domain']} ({r['query_pairs']['rank1_wrong_kept']} kept)"])
    L += table(["Truth", "Cells", "Wrong-domain answered cells", "fixed by abstention", "fixed, answered right", "still wrong", "newly wrong",
                "Mean wrong-domain vote weight", "Cells with any", "Corrections / harms (queries)", "(cells)", "Rank-1 of the wrong domain (queries)"], rows)
    L += ["Information only: the rule's rank-1 counts split by whether the query is answered in at least one condition (a rank-1 drop "
          "on a query abstained in both conditions changes no answer); (query, truth domain) pairs.", ""]
    L += table(["Truth", "Corrections / harms, all queries (the rule)", "Answered in at least one condition", "Abstained in both: queries",
                "their corrections / harms"],
               [[d, f"{dc[d]['rank1']['query_pairs']['corrections']} / {dc[d]['rank1']['query_pairs']['harms']}",
                 f"{dc[d]['rank1']['query_pairs_answered_in_either']['corrections']} / {dc[d]['rank1']['query_pairs_answered_in_either']['harms']}",
                 dc[d]['rank1']['query_pairs_abstained_both']['pairs'],
                 f"{dc[d]['rank1']['query_pairs_abstained_both']['corrections']} / {dc[d]['rank1']['query_pairs_abstained_both']['harms']}"]
                for d in DOMAINS + ("all",)])
    L += ["Rank-1 corrections and harms whose query ends in a new abstention ((query, truth domain) pairs): " +
          "; ".join(f"{d} {dc[d]['rank1']['query_pairs_ending_in_new_abstention']['corrections']} of {dc[d]['rank1']['query_pairs']['corrections']} corrections, "
                    f"{dc[d]['rank1']['query_pairs_ending_in_new_abstention']['harms']} of {dc[d]['rank1']['query_pairs']['harms']} harms" for d in DOMAINS) + ".", ""]
    L += ["Filter decision : kept domain, by truth domain ((query, truth domain) pairs):", ""]
    L += table(["Decision", *DOMAINS], [[k, v.get("Bacteria", 0), v.get("Archaea", 0)] for k, v in sorted(dc["decision_by_truth_pairs"].items())])
    mx = S["mixed_truth_md5s"]
    L += [f"**{len(mx)} queries with cells of both truth domains** (in the population, each cell under its own truth):", ""]
    L += table(["md5", "Fold", "Cells B/A", "Decision", "Kept", "Species B/A", "Rank-1 (dropped)", "Rep domains before → after", "Answered w/o → with", "ecf Δ pgfam / role"],
               [[r["md5"][:12], r["fold"], f"{r['cells']['Bacteria']}/{r['cells']['Archaea']}", r["decision"], r["kept_domain"], f"{r['species_bacteria']}/{r['species_archaea']}",
                 f"{r['rank1_domain']} ({r['rank1_dropped']})", f"{','.join(map(str, r['rep_domains_before'] or []))} → {','.join(map(str, r['rep_domains_after'] or []))}",
                 f"{r['answered_without']} → {r['answered_with']}", f"{r['delta_ecf']['pgfam']} / {r['delta_ecf']['role']}"] for r in mx])
    af = S["archaea_cells_f1_falls"]
    ch = S["changed"]["Archaea"]
    L += ["## Archaea (amendment 1)", "", f"Changed archaeal cells: {ch['n_cells']}; mean ecf Δ on them: " +
          "; ".join(f"{a} {ci(ch['ecf'][a]['delta'], True)}" for a in ARMS["ecf"]) + ".", "",
          f"**{len(af)} archaeal cells whose ecf F1 falls in at least one arm:**", ""]
    L += table(["md5", "Region", "Fold", "Rank-1 identity", "Best identity before → after", "Filter domain (decision)", "Species B/A", "Rank-1 (dropped)",
                "Answered w/o → with", "Δ pgfam", "Δ role", "Δ cvmap"],
               [[r["md5"][:12], r["region"], r["fold"], f"{r['rank1_identity']:.4f}", f"{r['bi_before']} → {r['bi_after']}", f"{r['filter_domain']} ({r['decision']})",
                 f"{r['species_bacteria']}/{r['species_archaea']}", f"{r['rank1_domain']} ({r['rank1_dropped']})", f"{r['answered_without']} → {r['answered_with']}",
                 r["delta_ecf"]["pgfam"], r["delta_ecf"]["role"], r["delta_ecf"]["cvmap"]] for r in af])
    c = S["counts"]
    e = c["empty_fv1_1503470.4"]
    L += ["## Counts", "",
          f"Newly abstained: {c['newly_abstained']['md5s']} queries (stage-1 flag {c['newly_abstained']['stage1_flag_md5s']}), {c['newly_abstained']['cells']} cells "
          f"{c['newly_abstained']['cells_by_domain']}. Newly answered: {c['newly_answered']['md5s']} queries (stage-1 flag {c['newly_answered']['stage1_flag_md5s']}), "
          f"{c['newly_answered']['cells']} cells. Abstained cells: {c['abstained_cells']['without']:,} without, {c['abstained_cells']['with']:,} with.", "",
          f"Genome {EMPTY_FV1} (empty function record): {e['md5s']} queries hold it as a representative, {e['sole_rep_before']} as the sole one before and "
          f"{e['sole_rep_after']} after ({e['cells']} cells); left as fv_bench handles them.", ""]
    if e["queries"]:
        ra = e["cells_role_arm_answers"]
        n1 = sum(1 for r in e["queries"] if r["n_nb_without"] == 1 and r["n_nb_with"] in (1, None))
        L += [f"Cells where the role arm predicts at least one EC: {ra['without']} without, {ra['with']} with (amendment 1 expected the role arm to "
              f"answer from neighbours). {n1} of these {e['md5s']} queries have this genome as their only neighbour, so every arm predicts nothing "
              "there and the cell scores 0.", ""]
        L += table(["md5", "Fold", "Cells", "Sole before/after", "Answered w/o → with", "Neighbours w/o / with", "Role functions w/o / with",
                    "PGFam-vote strings w/o / with", "Role ECs > 0 (cells) w/o / with", "PGFam ECs > 0 (cells) w/o / with"],
                   [[r["md5"][:12], r["fold"], r["cells"], f"{r['sole_before']}/{r['sole_after']}", f"{r['answered_without']} → {r['answered_with']}",
                     f"{r['n_nb_without']} / {r['n_nb_with']}", f"{r['n_out_role_without']} / {r['n_out_role_with']}",
                     f"{r['n_out_pgfam_without']} / {r['n_out_pgfam_with']}",
                     f"{r['role_answers_without']} / {r['role_answers_with']}", f"{r['pgfam_answers_without']} / {r['pgfam_answers_with']}"] for r in e["queries"]])
    k = S["controls"]
    u, s, bs = k["unchanged_cells_identical"], k["without_vs_stored_fv_bench"], k["boot_selfcheck"]
    L += ["## Controls", "",
          f"- Unchanged queries' cells answered in both runs: {u['cells_compared']:,}; cells with any differing count (ec, ecu, ecf, rx, fn; every arm): "
          f"{u['cells_any_count_differs']}; non-zero Δ: {u['delta_nonzero_cells'] or 'none'}; informational (fnb, fns, ecfree, which depend on the loaded genome set): "
          f"{u['informational_fnb_fns_ecfree_differing'] or 'none'}. Excluded for a control mismatch: {u['excluded_control_mismatch_md5s']} queries.",
          f"- 'without' against fv_bench's stored cells (pilot + rest): {s['cells_in_stored']:,} of {s['cells_without']:,} cells compared; "
          f"{s['cells_any_count_differs']} with any differing count {s['columns_differing'] or ''}; informational {s['informational_fnb_fns_ecfree_differing'] or 'none'}.",
          f"- ec_score.Boot self-check (P1 CV − exact_tie, population): stored {bs['stored']}, recomputed {bs['recomputed']}: {'equal' if bs['equal'] else 'DIFFERENT'}.",
          f"- Truth sizes: {k['truth_sizes']}.",
          f"- Pilot membership (fv_bench's list vs the consensus table): equal in {k['in_pilot_fvbench_equals_consensus']:,} of {S['n_cells']:,} cells.",
          f"- Stage-1/stage-2 integrity (the stage-1 files both runs used are the files scored here, each run used stage 1's side, "
          f"output hashes): {k['integrity']['n_failures']} failures {k['integrity']['counts'] or ''}; md5s {k['control_mismatch_md5s']}.", ""]
    rows = [[f, x.get("n_queries"), x.get("control_reps_equal_stored"), x.get("control_abstain_equal_stored"), x.get("control_nb_equal_fvbench"),
             x.get("changed_hits"), x.get("changed_reps"), x.get("changed_nb"), x.get("newly_abstained"), x.get("newly_answered"),
             x.get("species_dedup_collisions_after"), x.get("peak_gb"), x.get("commit")] for f, x in sorted(k["stage1"].items())]
    L += table(["Fold", "Queries", "Reps = stored", "Abstention = stored", "Neighbours = fv_bench", "Lose hits", "Reps change", "Neighbours change",
                "Newly abstain", "Newly answer", "Species-dedup collisions (filtered)", "Peak GB", "Filter commit"], rows)
    for tag in ("without", "with"):
        x = k["stage2"][tag]
        L += [f"- Stage 2 '{tag}': {x['seconds']} s, peak {x['peak_gb']} GB, store records {x['store'][:12]}; overrides {x['overrides']}; "
              f"checks {{{', '.join(f'{a}: {b}' for a, b in x['checks'].items() if a not in ('examples', 'folds'))}}}; ec.py controls {x['ec_controls']}."]
    L += ["", "## Definitions", "",
          "- Population F1: every in-scope cell; an abstained cell scores 0; a cell with an empty truth in a measure is unscoreable there in both conditions "
          "(counted in 'Unscoreable'). ecf's truth exists for every cell (the benchmark's n_truth_ec). For ec, rx and fn a cell abstained in both "
          "runs whose source genome has no answered cell has no known truth size: it stays in the denominator at 0 in both conditions.",
          "- Arms: pgfam = configuration A (the shipped PGFam consensus vote with donor strings and F2), role = configuration B (the deployed function-string "
          "configuration), cvmap = the CV vote through the family→EC map (secondary).",
          "- Selected genome of the wrong domain: any representative whose domain differs from the cell's truth domain. Wrong-domain vote weight: the share of "
          "the neighbour list's weight on genomes of another domain.",
          f"- Inputs: {S['inputs']}.", ""]
    return L


if __name__ == "__main__":
    main()
