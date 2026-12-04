"""Report of the step-7 length study: per engine x variant x L statistics, L* (DESIGN.md 8.1),
report.json, REPORT.md and an optional curves.png. Reads only the study directory (cells.tsv.gz,
genomes.tsv, windows.tsv, shortfall.tsv, config.json, engine summaries, pilot checks)."""
from __future__ import annotations

import collections
import json
import os

from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline.validation.length_study import scorer as S
from mag_pipeline.validation.length_study.study import EXCLUSION_VARIANTS as EXCLUSION_ORDER

# reference palette (dataviz skill, categorical slots 1-2 in fixed order; text inks). One curve
# per engine; e1_naive (the pilot's shadowed frozen-flag run) is tabulated, never plotted.
ENGINE_COLORS = {"e1": "#257de0", "e2": "#f47230"}
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
ENGINE_LABELS = {"e1": "E1 minimap2", "e2": "E2 skani", "e1_naive": "E1 naive (shadowed)"}
ENGINE_ORDER = ("e1", "e2", "e1_naive")
# the L* that sets the step-7 floor (DESIGN 8.1, 2026-12-03): matched exclusion (excl_v4: the
# fragment arm also loses every panel genome the source's V4 exclude_0.987 cell removed, so both
# arms see the same references; the literal rule left the fragment arm genus-mates V4 never saw)
# on the common genome set (DESIGN 8.2's "the same genomes at every L")
DECIDING = dict(variant="excl_v4", view="common")


def deciding(rep):
    """{engine: {'variant', 'view', 'l_star', 'n_genomes'}}: L* under DECIDING, per engine that
    has the deciding variant."""
    out = {}
    for eng, vars_ in rep["engines"].items():
        v = vars_.get(DECIDING["variant"])
        if not v:
            continue
        src = v["common"] if DECIDING["view"] == "common" else v
        out[eng] = dict(DECIDING, l_star=src["l_star"],
                        n_genomes=src.get("n_genomes", rep["meta"]["n_genomes"]))
    return out


def _fmt(x, nd=3):
    if x is None:
        return "-"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def _ci(st):
    if st["ci_lo"] is None:
        return "-"
    return f"[{st['ci_lo']:+.3f}, {st['ci_hi']:+.3f}]"


def _holds(st):
    """'yes' / 'no', or 'n<20' for a cell below scorer.MIN_PAIRS (never holds)."""
    if not st.get("estimable", True):
        return f"n<{S.MIN_PAIRS}"
    return _fmt(st["holds"])


def _lstars(vars_, names):
    """'name: L* (common set: L*)' for each variant name present."""
    return "; ".join(f"{n}: {_lstar(vars_[n]['l_star'])} (common set: "
                     f"{_lstar(vars_[n]['common']['l_star'])})" for n in names if n in vars_)


def _lstar(x):
    return "not reached" if x is None else str(x)


def ladder_rows(cs, gtab, v4, eng, var, genomes=None):
    """Per-L statistics of one (engine, variant) from its window cells `cs`; genomes (a set)
    restricts every number to those source genomes (the common-set view)."""
    rows = []
    for L in sorted({int(c["L"]) for c in cs}):
        lc = [c for c in cs if int(c["L"]) == L and (genomes is None or c["src"] in genomes)]
        oc = collections.Counter(c["outcome"] for c in lc)
        scorable = sum(oc[o] for o in S.POP_OUTCOMES)
        gl = [r for k, r in gtab.items() if k[:3] == (eng, var, L)
              and (genomes is None or k[3] in genomes)]
        gs = [r for r in gl if r["n_scorable"]]
        cond, popp = S.pairs_for(gtab, v4, eng, var, L, genomes=genomes)
        rows.append(dict(
            L=L, n_genomes_with_windows=len(gl), n_windows=len(lc), window_outcomes=dict(oc),
            window_resolve_rate=(oc["ok"] / scorable) if scorable else None,
            # the chance that ONE fragment of a genome resolves, averaged over genomes: the
            # quantity comparable with V4's single-amplicon answer rate
            single_window_resolve_rate=(sum(r["n_ok"] / r["n_scorable"] for r in gs) / len(gs))
            if gs else None,
            # a genome answers when ANY of its windows resolves (higher with more windows)
            genome_answer_rate=(sum(1 for r in gs if r["answered"]) / len(gs)) if gs else None,
            n_capped=sum(1 for c in lc if c["capped"] == "1"),
            n_capped_emptied=sum(1 for c in lc if c["capped"] == "1" and c["n_hits"] == "0"),
            median_n_selected=_median([int(c["n_selected"]) for c in lc if c["outcome"] == "ok"]),
            tiers=dict(collections.Counter(c["tier"] for c in lc if c["outcome"] == "ok")),
            cond=S.paired_stats(cond, seed=S.SEED), pop=S.paired_stats(popp, seed=S.SEED)))
    return rows


def compute(work):
    cfg = C.read_json(os.path.join(work, "config.json"))
    ladder = [int(x) for x in cfg["ladder"]]
    genomes = {r["gid"]: r for r in C.read_tsv(os.path.join(work, "genomes.tsv"))}
    v4 = {g: dict(outcome=r["v4_outcome"], f1=(float(r["v4_f1"]) if r["v4_f1"] else None))
          for g, r in genomes.items()}
    cells = C.read_tsv(os.path.join(work, "cells.tsv.gz"))
    windows = C.read_tsv(os.path.join(work, "windows.tsv"))
    short = C.read_tsv(os.path.join(work, "shortfall.tsv"))
    gtab = S.genome_table(cells)
    by_ev = collections.defaultdict(list)
    for c in cells:
        by_ev[(c["engine"], c["variant"])].append(c)

    # genomes with >= 1 window at each L (the denominator of everything at that L)
    gw = collections.defaultdict(set)
    acgt = collections.defaultdict(list)
    for w in windows:
        gw[int(w["L"])].add(w["src"])
        acgt[int(w["L"])].append(int(w["acgt_bp"]))
    # the common set: genomes with windows at every ladder length (DESIGN 8.2's "the same
    # genomes at every L"); the primary view uses every genome with a window at L
    common = set(genomes)
    for L in ladder:
        common &= gw[L]
    counts = cfg.get("counts") or {}
    out = dict(meta=dict(generated=C.now_ct(), work=os.path.abspath(work), pilot=cfg["pilot"],
                         n_genomes=cfg["n_genomes"], windows_per_genome=cfg["windows_per_genome"],
                         ladder=ladder, margin=S.MARGIN, bootstrap_B=S.B_BOOT, seed=S.SEED,
                         min_pairs=S.MIN_PAIRS, fragment_knobs=F.FRAGMENT_KNOBS,
                         variants=cfg["variants"], n_common=len(common),
                         n_targets=cfg["n_targets"], targets_all_panel=cfg["targets_all_panel"],
                         exclusion=dict(sets=counts.get("exclusion_sets"),
                                        sources_without_genus=counts.get("sources_without_genus"),
                                        v4_saturated=counts.get("v4_saturated"),
                                        v4_record_missing=counts.get("v4_record_missing")),
                         rule="paired conditional gene-capture F1 (fragment - V4 exclude_0.987, "
                              "d100 union), macro over genomes where both answered; holds at L "
                              f"when n >= {S.MIN_PAIRS} paired genomes and the 95% bootstrap CI "
                              "lower bound > -0.02; L* = shortest L holding at L and every "
                              "longer L"),
               windows={str(L): dict(n_genomes_with_windows=len(gw[L]),
                                     n_windows=len(acgt[L]),
                                     min_acgt_bp=min(acgt[L]) if acgt[L] else None,
                                     n_windows_acgt_below_90pct=sum(1 for x in acgt[L] if x < 0.9 * L))
                        for L in ladder},
               shortfall={str(L): collections.Counter(r["reason"] for r in short
                                                      if int(r["L"]) == L) for L in ladder},
               engines={})
    # V4 reference on the sample (and its population view)
    ok = [v["f1"] for v in v4.values() if v["outcome"] == "ok"]
    pop = [(v["f1"] if v["outcome"] == "ok" else 0.0) for v in v4.values()
           if v["outcome"] in S.POP_OUTCOMES]
    out["v4_sample"] = dict(n=len(v4), n_ok=len(ok), answer_rate=len(ok) / len(v4) if v4 else None,
                            cond_f1=sum(ok) / len(ok) if ok else None,
                            pop_f1=sum(pop) / len(pop) if pop else None,
                            panel_reference=dict(cond_f1=0.5594, pop_f1=0.4928,
                                                 answer_rate=0.8809, n_ok=8430, n_pop=9570))
    var_order = list(cfg.get("variants") or {})

    def ev_key(k):
        e, v = k
        return (ENGINE_ORDER.index(e) if e in ENGINE_ORDER else 99, e,
                var_order.index(v) if v in var_order else 99, v)
    for (eng, var), cs in sorted(by_ev.items(), key=lambda kv: ev_key(kv[0])):
        rows = ladder_rows(cs, gtab, v4, eng, var)
        crows = ladder_rows(cs, gtab, v4, eng, var, genomes=common)
        out["engines"].setdefault(eng, {})[var] = dict(
            ladder=rows, l_star=S.l_star({r["L"]: r["cond"]["holds"] for r in rows}),
            common=dict(n_genomes=len(common), ladder=crows,
                        l_star=S.l_star({r["L"]: r["cond"]["holds"] for r in crows})))
    # engine summaries and pilot checks, when present
    extras = {}
    for name in ("e1/map.json", "e1_naive/map.json", "e2/search.json", "e1_single/compare.json",
                 "check_exclusion.json", "score.json"):
        p = os.path.join(work, name)
        if os.path.exists(p):
            d = C.read_json(p)
            if name == "check_exclusion.json":
                d = dict(summary=d.get("summary"), sources=d.get("sources"),
                         mismatches=[r for r in d.get("per_window", [])
                                     if not r["selection_equal"]][:20])
            if name == "e1_single/compare.json":
                d = {k: v for k, v in d.items() if k not in ("single", "split")}
            if name == "score.json":
                d = {k: v for k, v in d.items() if k != "provenance"}
            extras[name] = d
    out["runs"] = extras
    fp = floor_probe(work)
    if fp:
        out["e2_floor_probe"] = fp
    out["deciding"] = deciding(out)
    return out


def _median(v):
    if not v:
        return None
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def floor_probe(work):
    """skani detection of short self windows (pilot: 'floorprobe__<gid>__L<L>__w0' queries
    against the panel sketch, which holds the source itself)."""
    p = os.path.join(work, "e2", "hits.tsv.gz")
    q = os.path.join(work, "queries_e2.fa")
    if not (os.path.exists(p) and os.path.exists(q)):
        return None
    probes = [n for n, _, _ in C.read_fasta(q) if n.startswith("floorprobe__")]
    if not probes:
        return None
    rows = collections.defaultdict(set)
    selfrow = set()
    import csv
    with C.open_text(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n = r["Query_name"].split()[0]
            if n.startswith("floorprobe__"):
                rows[n].add(F.ref_genome_of(r["Ref_file"]))
                if F.ref_genome_of(r["Ref_file"]) == n.split("__")[1]:
                    selfrow.add(n)
    by_L = collections.defaultdict(lambda: [0, 0, 0])
    for n in probes:
        L = int(n.split("__L")[1].split("__")[0])
        by_L[L][0] += 1
        by_L[L][1] += bool(rows.get(n))
        by_L[L][2] += n in selfrow
    return {str(L): dict(n_queries=a, n_with_any_row=b, n_with_self_row=c)
            for L, (a, b, c) in sorted(by_L.items())}


def markdown(rep):
    m = rep["meta"]
    L = []
    L.append(f"# Step-7 fragment-length study{' (PILOT: correctness only)' if m['pilot'] else ''}")
    L.append("")
    L.append(f"Generated {m['generated']}. {m['n_genomes']} source genomes x "
             f"{m['windows_per_genome']} window(s) per length; {m['n_targets']} target genomes"
             f"{' (whole panel)' if m['targets_all_panel'] else ' (restricted target set)'}.")
    L.append("")
    L.append(f"Rule (DESIGN.md 8.1): {m['rule']}. Bootstrap B = {m['bootstrap_B']}, seed "
             f"{m['seed']}, genomes resampled.")
    if rep.get("deciding"):
        L.append("")
        L.append(f"**Deciding L\\* (DESIGN 8.1, 2026-12-03: {DECIDING['variant']} exclusion, "
                 f"{DECIDING['view']} genome set):** "
                 + "; ".join(f"{ENGINE_LABELS.get(e, e)} {_lstar(d['l_star'])} "
                             f"(n {d['n_genomes']} genomes)" for e, d in rep["deciding"].items())
                 + ". The literal-exclusion primary and the other variants follow for comparison;"
                   " excl_v4 is a lower bound on V4's exclusion for saturated V4 records (count "
                   "below), so it can still favour the fragment arm slightly.")
    v = rep["v4_sample"]
    L.append("")
    L.append(f"V4 exclude_0.987 on this sample: answer rate {_fmt(v['answer_rate'])}, "
             f"conditional F1 {_fmt(v['cond_f1'])} (n {v['n_ok']}), population F1 "
             f"{_fmt(v['pop_f1'])} (panel: 0.881 / 0.559 / 0.493).")
    L.append("")
    L.append(f"A cell needs n >= {m['min_pairs']} paired genomes to be estimable (holds 'n<"
             f"{m['min_pairs']}' otherwise, never holding). Window resolve = resolved / scorable "
             "windows; single-window resolve = the chance that one fragment of a genome resolves, "
             "averaged over genomes (comparable with V4's answer rate); genome answer = a genome "
             f"with any of its {m['windows_per_genome']} window(s) resolved.")
    ex = m.get("exclusion") or {}
    if ex.get("sets"):
        L.append("")
        L.append("Exclusion rules (excluded panel genomes per source, median / max): " + ", ".join(
            f"{r} {d['median_per_source']} / {d['max_per_source']}" for r, d in ex["sets"].items())
            + f". Sources without a genus (excl_genus = literal for them): "
            f"{len(ex.get('sources_without_genus') or [])}; saturated V4 records (excl_v4 is a "
            f"lower bound for them): {len(ex.get('v4_saturated') or [])}; V4 records missing: "
            f"{len(ex.get('v4_record_missing') or [])}.")
    for eng, vars_ in rep["engines"].items():
        prim = vars_.get("primary")
        if not prim:
            continue
        L.append("")
        L.append(f"## {ENGINE_LABELS.get(eng, eng)}: primary variant, L* = {_lstar(prim['l_star'])}")
        L.append("")
        L.append("| L | genomes | windows | window resolve | single-window resolve | genome answer "
                 "(any window) | n paired | fragment F1 | V4 F1 | diff | 95% CI | holds | pop n | "
                 "pop fragment | pop V4 | pop diff | pop 95% CI |")
        L.append("|" + "---|" * 17)
        for r in prim["ladder"]:
            c, p = r["cond"], r["pop"]
            L.append(f"| {r['L']} | {r['n_genomes_with_windows']} | {r['n_windows']} | "
                     f"{_fmt(r['window_resolve_rate'])} | "
                     f"{_fmt(r['single_window_resolve_rate'])} | "
                     f"{_fmt(r['genome_answer_rate'])} | "
                     f"{c['n']} | {_fmt(c['mean_fragment'])} | {_fmt(c['mean_v4'])} | "
                     f"{_fmt(c['mean_diff'])} | {_ci(c)} | {_holds(c)} | {p['n']} | "
                     f"{_fmt(p['mean_fragment'])} | {_fmt(p['mean_v4'])} | "
                     f"{_fmt(p['mean_diff'])} | {_ci(p)} |")
        L.append("")
        L.append("L* by exclusion rule (all genomes with windows at L; common set in "
                 "parentheses): " + _lstars(vars_, EXCLUSION_ORDER) + ".")
        cm = prim["common"]
        L.append("")
        L.append(f"Common genome set ({cm['n_genomes']} genomes with windows at every L, DESIGN "
                 f"8.2's 'the same genomes at every L'), primary variant: L* = "
                 f"{_lstar(cm['l_star'])}")
        L.append("")
        L.append("| L | n paired | fragment F1 | V4 F1 | diff | 95% CI | holds | single-window "
                 "resolve |")
        L.append("|" + "---|" * 8)
        for r in cm["ladder"]:
            c = r["cond"]
            L.append(f"| {r['L']} | {c['n']} | {_fmt(c['mean_fragment'])} | "
                     f"{_fmt(c['mean_v4'])} | {_fmt(c['mean_diff'])} | {_ci(c)} | {_holds(c)} | "
                     f"{_fmt(r['single_window_resolve_rate'])} |")
    L.append("")
    L.append("## Secondary: variants (re-scored from the stored hits)")
    L.append("")
    L.append("Conditional paired difference (fragment - V4) and its CI lower bound, with the "
             "window resolve rate. primary = literal exclusion (DESIGN 8.2), production minimap2 "
             "selection re-applied after exclusion, FRAGMENT_KNOBS (exact-score ties); "
             "excl_genus / excl_v4 = literal + the source's genus / + what its V4 exclude_0.987 "
             "cell removed (V4 identity >= 0.987); excl_af15 = ANI >= 95 neighbours count only at "
             "max(AF) >= 15; identity_ties = exact-identity tie union; cov0.3 / cov0.8 = cov_min; "
             "no_emulation = E1 hits as mapped with the permissive flags.")
    for eng, vars_ in rep["engines"].items():
        L.append("")
        L.append(f"### {ENGINE_LABELS.get(eng, eng)}")
        L.append("")
        names = list(vars_)
        L.append("| L | " + " | ".join(f"{n}: n / diff / CI lo / resolve" for n in names) + " |")
        L.append("|" + "---|" * (len(names) + 1))
        Ls = sorted({r["L"] for n in names for r in vars_[n]["ladder"]})
        for Lx in Ls:
            cells = []
            for n in names:
                r = next((r for r in vars_[n]["ladder"] if r["L"] == Lx), None)
                if r is None:
                    cells.append("-")
                    continue
                c = r["cond"]
                cells.append(f"{c['n']} / {_fmt(c['mean_diff'])} / {_fmt(c['ci_lo'])} / "
                             f"{_fmt(r['window_resolve_rate'])}")
            L.append(f"| {Lx} | " + " | ".join(cells) + " |")
        L.append("")
        L.append("L* by variant (all genomes; common set in parentheses): "
                 + _lstars(vars_, names) + ".")
        L.append("")
        L.append("Windows at the -N cap (all variants share them) and those left without a hit "
                 "after exclusion, summed over L: " + ", ".join(
                     f"{n} {sum(r['n_capped'] for r in vars_[n]['ladder'])} / "
                     f"{sum(r['n_capped_emptied'] for r in vars_[n]['ladder'])}" for n in names)
                 + ".")
    L.append("")
    L.append("## Windows and shortfalls")
    L.append("")
    L.append("| L | genomes with windows | windows | min ACGT bp | windows < 90% ACGT | shortfall |")
    L.append("|---|---|---|---|---|---|")
    for Lx, w in rep["windows"].items():
        sf = rep["shortfall"].get(Lx) or {}
        L.append(f"| {Lx} | {w['n_genomes_with_windows']} | {w['n_windows']} | "
                 f"{_fmt(w['min_acgt_bp'])} | {w['n_windows_acgt_below_90pct']} | "
                 f"{', '.join(f'{k} {v}' for k, v in sf.items()) or '-'} |")
    if rep.get("e2_floor_probe"):
        L.append("")
        L.append("## skani floor probe (self windows vs the panel sketch, which holds the source)")
        L.append("")
        L.append("| L | queries | any row | self row |")
        L.append("|---|---|---|---|")
        for Lx, r in rep["e2_floor_probe"].items():
            L.append(f"| {Lx} | {r['n_queries']} | {r['n_with_any_row']} | {r['n_with_self_row']} |")
    runs = rep.get("runs") or {}
    if runs:
        L.append("")
        L.append("## Runs and checks")
        L.append("")
        for name, d in runs.items():
            L.append(f"* `{name}`: " + json.dumps(_brief(name, d), default=str))
    L.append("")
    return "\n".join(L)


def _brief(name, d):
    if name.endswith("map.json"):
        return {k: d.get(k) for k in ("extra", "split_index", "threads", "seconds", "paf_lines",
                                      "peak_child_rss_gb", "n_target_files", "target_bytes",
                                      "target_records_renamed")}
    if name == "e2/search.json":
        return {k: d.get(k) for k in ("seconds", "rows", "peak_child_rss_gb", "db")}
    if name == "check_exclusion.json":
        return d.get("summary")
    return {k: v for k, v in d.items() if not isinstance(v, (dict, list)) or k in ("examples",)}


def plot(rep, path):
    import math
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator
    ladder = rep["meta"]["ladder"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=150)
    ax1, ax2 = axes
    n_on = {ax1: 0, ax2: 0}
    nan = float("nan")
    for eng, vars_ in rep["engines"].items():
        prim = vars_.get("primary")
        if not prim or eng not in ENGINE_COLORS:
            continue
        col = ENGINE_COLORS[eng]
        by_L = {r["L"]: r for r in prim["ladder"]}
        # left: estimable cells only (>= MIN_PAIRS pairs); a skipped length breaks the line
        ys, lo, hi = [], [], []
        for L in ladder:
            c = (by_L.get(L) or {}).get("cond") or {}
            if c.get("estimable") and c.get("ci_lo") is not None:
                ys.append(c["mean_diff"])
                lo.append(c["mean_diff"] - c["ci_lo"])
                hi.append(c["ci_hi"] - c["mean_diff"])
            else:
                ys.append(nan)
                lo.append(0.0)
                hi.append(0.0)
        if any(not math.isnan(y) for y in ys):
            n_on[ax1] += 1
            ax1.errorbar(ladder, ys, yerr=[lo, hi], color=col, lw=2, marker="o", ms=6,
                         capsize=3, elinewidth=1, label=ENGINE_LABELS[eng])
            last = max(i for i, y in enumerate(ys) if not math.isnan(y))
            ax1.annotate(ENGINE_LABELS[eng], (ladder[last], ys[last]), xytext=(6, 0),
                         textcoords="offset points", color=TEXT, fontsize=8, va="center")
        # right: one fragment's chance to resolve (averaged over genomes), the quantity
        # comparable with V4's single-amplicon answer rate; the any-of-n-windows genome answer
        # rate is higher by construction and stays in REPORT.md's table
        rows2 = [r for r in prim["ladder"] if r["single_window_resolve_rate"] is not None]
        xs2 = [r["L"] for r in rows2]
        ys2 = [r["single_window_resolve_rate"] for r in rows2]
        if xs2:
            n_on[ax2] += 1
            ax2.plot(xs2, ys2, color=col, lw=2, marker="o", ms=6, label=ENGINE_LABELS[eng])
            ax2.annotate(ENGINE_LABELS[eng], (xs2[-1], ys2[-1]), xytext=(6, 0),
                         textcoords="offset points", color=TEXT, fontsize=8, va="center")
    ax1.axhline(0, color=TEXT2, lw=0.8)
    ax1.axhline(-S.MARGIN, color=TEXT2, lw=1, ls="--")
    ax1.annotate(f"non-inferiority margin -{S.MARGIN}", (0.01, -S.MARGIN),
                 xycoords=("axes fraction", "data"), xytext=(0, 4), textcoords="offset points",
                 color=TEXT2, fontsize=8)
    lo_y, hi_y = ax1.get_ylim()
    ax1.set_ylim(min(lo_y, -S.MARGIN - 0.03), max(hi_y, 0.05))
    ax1.set_ylabel("paired conditional F1, fragment - V4", color=TEXT)
    ax1.set_title(f"Gene-capture F1 vs V4 exclude_0.987 (95% bootstrap CI; cells with "
                  f">= {S.MIN_PAIRS} pairs)", color=TEXT, fontsize=10)
    if not n_on[ax1]:
        ax1.annotate(f"no cell with >= {S.MIN_PAIRS} paired genomes", (0.5, 0.6),
                     xycoords="axes fraction", ha="center", color=TEXT2, fontsize=9)
    va = rep["v4_sample"]["answer_rate"]
    if va is not None:                             # named in the legend: no label to collide
        ax2.axhline(va, color=TEXT2, lw=1, ls="--", label=f"V4 answer rate ({va:.2f})")
    ax2.set_ylim(0, 1.02)
    ax2.set_ylabel("single-fragment resolve rate", color=TEXT)
    ax2.set_title("Single-fragment resolve rate (mean over genomes) vs V4", color=TEXT,
                  fontsize=10)
    for ax in axes:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator(ladder))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels([f"{x // 1000}k" if x >= 1000 else str(x) for x in ladder])
        ax.set_xlim(min(ladder) / 1.3, max(ladder) * 2.5)     # room for the direct labels
        ax.set_xlabel("fragment length L (bp)", color=TEXT)
        ax.grid(True, color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=TEXT2, labelsize=8)
    if n_on[ax1] >= 2:                             # one series: the direct label names it
        ax1.legend(frameon=False, fontsize=8, loc="best")
    if n_on[ax2] >= 1:                             # the V4 reference line needs its key
        ax2.legend(frameon=False, fontsize=8, loc="best")
    if rep["meta"]["pilot"]:
        fig.suptitle("PILOT (correctness only; not results)", color=TEXT2, fontsize=9)
    fig.tight_layout()
    C.check_writable(path)
    fig.savefig(path)
    plt.close(fig)


def write_report(work, png=True):
    rep = compute(work)
    C.write_json(os.path.join(work, "report.json"), rep)
    with C.atomic_open(os.path.join(work, "REPORT.md")) as fh:
        fh.write(markdown(rep))
    if png:
        try:
            plot(rep, os.path.join(work, "curves.png"))
        except Exception as exc:                   # noqa: BLE001 - the figure is optional
            C.log(f"figure skipped: {type(exc).__name__}: {exc}", "lenstudy")
    for eng, vars_ in rep["engines"].items():
        C.log(f"{eng}: L* (primary) = {vars_.get('primary', {}).get('l_star')}; deciding "
              f"({DECIDING['variant']}, {DECIDING['view']}) = "
              f"{(rep.get('deciding', {}).get(eng) or {}).get('l_star')}", "lenstudy")
    return rep
