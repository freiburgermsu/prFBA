"""Scoring and statistics of the step-7 length study (mag_pipeline DESIGN.md 8.1).

Cells. A window's predicted PGFam set is the union of its selected references' PGFams and its
truth is the source genome's PGFams, scored by region_validation's own
`score_genecap.score_one` (imported, not re-implemented), so precision, recall, F1, Jaccard and
the outcome classes (ok / abstained / pred_empty / truth_empty / pgfam_missing) are exactly the
V4 arm's. PGFam sets come from mag_validation/pgfam_panel.json (int-encoded from the same BV-BRC
cache the V4 cells were scored from; set sizes and intersections are preserved by the encoding,
and `check_truth_sizes` verifies every source against its V4 cell's truth_size).

Genome level, per (engine, variant, L):
  * conditional fragment F1 = mean F1 over the genome's `ok` windows; the genome answers when
    at least one window is `ok`;
  * population fragment F1 = mean over its scorable windows (abstained / pred_empty = 0;
    truth_empty / pgfam_missing are undefined and dropped, as in score_genecap POP_OUTCOMES).
Pairs with V4 exclude_0.987 (d100 union):
  * conditional: the genome answered and its V4 cell is `ok`;
  * population: the genome has a scorable window and its V4 outcome is ok / abstained /
    pred_empty (V4 F1 0 unless ok), as gene_capture_by_region macro_pop does.
Statistics: mean difference (fragment - V4) with a 95% percentile bootstrap CI (B = 2000,
genomes resampled with numpy default_rng(1729) per cell). A cell is estimable when it has at
least MIN_PAIRS = 20 paired genomes (pre-declared 2026-12-03): with n <= 3 the percentile
bootstrap's 2.5th percentile is min(d) exactly (all n draws hit the minimum with probability
n^-n >= 1/27 > 2.5%), and the percentile interval undercovers for small n generally, so a
smaller cell is reported (its CI too) but never holds. Non-inferiority at L holds when the cell
is estimable and the CI's lower bound is above -0.02; L* is the shortest ladder length at which
it holds and keeps holding at every longer length (`l_star`; a non-estimable cell breaks it).
"""
from __future__ import annotations

import collections
import csv
import math
import os
import sys

import numpy as np

from mag_pipeline import common as C

V4_CELLS = os.path.join(C.PRFBA, "region_validation_d100", "data", "gene_capture_cells.csv")
PGFAM_PANEL = os.path.join(C.PRFBA, "mag_validation", "pgfam_panel.json")
GENECAP_SCRIPTS = os.path.join(C.PRFBA, "region_validation", "scripts")
V4_REGION, V4_MODE = "V4", "exclude_0.987"
POP_OUTCOMES = ("ok", "abstained", "pred_empty")
MARGIN = 0.02
B_BOOT = 2000
SEED = 1729
MIN_PAIRS = 20

_SG = None


def genecap():
    """region_validation/scripts/score_genecap (byte-identical to the region_validation_d100
    copy that scored the V4 cells), imported read-only on first use."""
    global _SG
    if _SG is None:
        if GENECAP_SCRIPTS not in sys.path:
            sys.path.insert(0, GENECAP_SCRIPTS)
        import score_genecap
        _SG = score_genecap
    return _SG


# -------------------------------------------------------------------------- inputs
def load_v4_cells(path=V4_CELLS, region=V4_REGION, mode=V4_MODE):
    """{src_genome_id: {outcome, f1, recall, precision, truth_size, pred_size, intersection,
    n_selected, tier}} of the V4 exclude_0.987 cells (f1 etc. None when blank)."""
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["region"] != region or r["self_mode"] != mode:
                continue
            fl = lambda k: float(r[k]) if r[k] not in ("", None) else None   # noqa: E731
            out[r["src_genome_id"]] = dict(
                ampliconKey=r["ampliconKey"], outcome=r["outcome"], f1=fl("f1"),
                recall=fl("recall"), precision=fl("precision"),
                truth_size=int(r["truth_size"] or 0), pred_size=int(r["pred_size"] or 0),
                intersection=int(r["intersection"] or 0), n_selected=int(r["n_selected"] or 0),
                tier=r["tier"])
    return out


def load_pgfams(path=PGFAM_PANEL, want=None):
    """{gid: frozenset(int PGFam ids)} streamed from a panel index ({"genomes": {gid: [...]}},
    the shape score_mag.load_pgfams reads) for the genomes in `want` (None: all). Streaming
    keeps memory to the requested genomes (the whole index is ~2 GB as Python sets)."""
    import ijson
    want = None if want is None else set(want)
    out = {}
    with open(path, "rb") as fh:
        for g, v in ijson.kvitems(fh, "genomes"):
            if want is None or g in want:
                out[g] = frozenset(int(x) for x in v)
                if want is not None and len(out) == len(want):
                    break
    return out


def panel_index_keys(path=PGFAM_PANEL):
    import ijson
    with open(path, "rb") as fh:
        return {g for g, _ in ijson.kvitems(fh, "genomes")}


def check_truth_sizes(sources, pgf, v4):
    """[(gid, panel_truth_size, v4_truth_size)] where the panel index's set size differs from
    the V4 cell's truth_size (both arms must score against the same truth)."""
    bad = []
    for g in sources:
        t = len(pgf.get(g) or ())
        if g not in pgf or t != v4[g]["truth_size"]:
            bad.append((g, t if g in pgf else None, v4[g]["truth_size"]))
    return bad


# ---------------------------------------------------------------------------- cells
def score_selection(fragment_id, src_gid, selection, pgf, *, label="fragment",
                    mode="genome_exclusion"):
    """One window's gene-capture cell: score_genecap.score_one on `selection` (a
    select_representatives record, or None for a window with no hit = an abstention) with
    provider = the panel PGFam sets and cache = their keys."""
    SG = genecap()
    sel = selection if selection is not None else {"selected": [], "tier": "below",
                                                    "n_selected": 0, "best_identity": None}
    return SG.score_one(fragment_id, mode, sel, str(src_gid), SG._src_taxon_id(src_gid), label,
                        None, lambda g: pgf.get(g, frozenset()), pgf, available=True)


# --------------------------------------------------------------------- genome level
def _f(x):
    if x in (None, ""):
        return None
    v = float(x)
    return None if math.isnan(v) else v


def genome_table(cells):
    """{(engine, variant, L, src): {n_windows, n_scorable, n_ok, cond_f1, pop_f1, answered}}
    from window cells (dicts with engine, variant, L, src, outcome, f1)."""
    acc = collections.defaultdict(lambda: dict(n_windows=0, ok=[], pop=[]))
    for c in cells:
        k = (c["engine"], c["variant"], int(c["L"]), c["src"])
        a = acc[k]
        a["n_windows"] += 1
        if c["outcome"] == "ok":
            a["ok"].append(_f(c["f1"]))
            a["pop"].append(_f(c["f1"]))
        elif c["outcome"] in ("abstained", "pred_empty"):
            a["pop"].append(0.0)
    out = {}
    for k, a in acc.items():
        out[k] = dict(n_windows=a["n_windows"], n_scorable=len(a["pop"]), n_ok=len(a["ok"]),
                      cond_f1=(sum(a["ok"]) / len(a["ok"])) if a["ok"] else None,
                      pop_f1=(sum(a["pop"]) / len(a["pop"])) if a["pop"] else None,
                      answered=bool(a["ok"]))
    return out


def pairs_for(gtab, v4, engine, variant, L, genomes=None):
    """(conditional pairs, population pairs) [(gid, fragment_f1, v4_f1)] at one (engine,
    variant, L), using the V4 cells {gid: {outcome, f1}}; genomes (a set) restricts them, e.g.
    to the genomes with windows at every L."""
    cond, pop = [], []
    for (e, v, l, g), r in gtab.items():
        if (e, v, l) != (engine, variant, L) or g not in v4:
            continue
        if genomes is not None and g not in genomes:
            continue
        vc = v4[g]
        if r["answered"] and vc["outcome"] == "ok" and vc["f1"] is not None:
            cond.append((g, r["cond_f1"], vc["f1"]))
        if r["n_scorable"] and vc["outcome"] in POP_OUTCOMES:
            pop.append((g, r["pop_f1"], vc["f1"] if vc["outcome"] == "ok" else 0.0))
    cond.sort()
    pop.sort()
    return cond, pop


# ------------------------------------------------------------------------ statistics
def bootstrap_mean_ci(values, B=B_BOOT, seed=SEED, alpha=0.05):
    """Percentile bootstrap CI of the mean of `values` (resampled with replacement, B draws,
    numpy default_rng(seed)). (lo, hi); (None, None) for fewer than 2 values."""
    x = np.asarray(values, dtype=float)
    n = len(x)
    if n < 2:
        return (None, None)
    rng = np.random.default_rng(seed)
    means = np.empty(B)
    step = max(1, 2_000_000 // n)          # bounded memory for large n
    for s in range(0, B, step):
        e = min(B, s + step)
        means[s:e] = x[rng.integers(0, n, size=(e - s, n))].mean(axis=1)
    lo, hi = np.percentile(means, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return (float(lo), float(hi))


def paired_stats(pairs, *, B=B_BOOT, seed=SEED, margin=MARGIN, min_pairs=MIN_PAIRS):
    """Paired summary of [(gid, fragment, v4)]: n, means, mean / median difference, bootstrap
    CI of the mean difference (from n >= 2, for display), wins/losses/ties (1e-9 tolerance),
    `estimable` (n >= min_pairs) and `holds` (estimable and CI lower bound > -margin)."""
    n = len(pairs)
    if n == 0:
        return dict(n=0, mean_fragment=None, mean_v4=None, mean_diff=None, median_diff=None,
                    ci_lo=None, ci_hi=None, wins=0, losses=0, ties=0, estimable=False,
                    holds=False)
    fr = np.array([p[1] for p in pairs], dtype=float)
    v4 = np.array([p[2] for p in pairs], dtype=float)
    d = fr - v4
    lo, hi = bootstrap_mean_ci(d, B=B, seed=seed)
    est = n >= min_pairs
    return dict(n=n, mean_fragment=float(fr.mean()), mean_v4=float(v4.mean()),
                mean_diff=float(d.mean()), median_diff=float(np.median(d)),
                ci_lo=lo, ci_hi=hi, wins=int((d > 1e-9).sum()), losses=int((d < -1e-9).sum()),
                ties=int((np.abs(d) <= 1e-9).sum()), estimable=est,
                holds=bool(est and lo is not None and lo > -margin))


def l_star(holds_by_L):
    """L* of DESIGN 8.1 from {L: holds}: the shortest ladder length at which non-inferiority
    holds and keeps holding at every longer length; None when it fails at the longest."""
    best = None
    for L in sorted(holds_by_L, reverse=True):
        if not holds_by_L[L]:
            break
        best = L
    return best
