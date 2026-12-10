#!/usr/bin/env python
"""Manuscript text of the GEM flux validation, generated from the scored run so that no number
is transcribed by hand:
  <run>/paper_construction.tex  the Construction paragraph (paper_draft_construction.tex with
                                its data placeholders filled)
  <run>/paper_results.tex       the Results paragraph, one sentence per line
  <run>/paper_table.tex         the table environment (body from tables.py)
  <run>/paper_figure.tex        the F17 figure environment
  <run>/paper_abstract.tex      the abstract sentence
  <run>/paper_limitations.tex   the limitations sentence
Every wording that depends on a result (direction, significance, order, equality) is chosen
here from the numbers by one predicate per claim, so no sentence can be false for data the
scorer accepts. Reads summary.json, table_gemflux.tex and identity_control.json, and refuses to
write without an identity control in which every model is identical.
"""
import argparse
import json
import math
import os

ARM_TXT = {"s16_fl_excl": "full-length 16S", "s16_v4_excl": "V4",
           "mag_c100_excl": "the complete MAG", "mag_c50_excl": "the 50\\%-complete MAG",
           "s16_fl_incl": "full-length 16S with the source present",
           "s16_v4_incl": "V4 with the source present",
           "null_family": "the same-family baseline", "null_template": "the other-phylum baseline"}
METHOD = ("s16_fl_excl", "s16_v4_excl", "mag_c100_excl")
NULLS = ("null_family", "null_template")
PRIMARY3 = ("biolog_jaccard", "flux_glc_internal", "flux_glc_exchange")
METRIC_TXT = {"biolog_jaccard": "growth sets", "flux_glc_internal": "internal fluxes",
              "flux_glc_exchange": "exchange fluxes"}
ALPHA = 0.05


def f2(x):
    return "n/a" if x is None else "%.2f" % x


def f3(x):
    return "n/a" if x is None else "%.3f" % x


def num(n):
    return ("%d" % n) if n < 1000 else "{:,}".format(n).replace(",", "{,}")


def sgn(x, d=3):
    s = ("%+." + str(d) + "f") % x
    if float(s) == 0:
        s = ("%." + str(d) + "f") % 0.0
    return "$" + s + "$"


def pct0(x):
    """A percentage to whole points, halves rounded up (Python's format rounds 90.5 to 90)."""
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(repr(x)).quantize(Decimal("1"), rounding=ROUND_HALF_UP))


def f3x(x):
    """Three decimals, or as many as it takes to show a nonzero value's sign (an interval bound
    of -0.00003 would print as -0.000 and hide that the interval excludes zero)."""
    if x is None:
        return "n/a"
    if x != 0 and abs(x) < 0.0005:
        d = 4
        while round(abs(x), d) == 0:
            d += 1
        return "%.*f" % (d, x)
    return "%.3f" % x


def floor2(x):
    return "%.2f" % (math.floor(x * 100) / 100)


def ci(d, k="median_ci", fmt=f2):
    c = d.get(k)
    return "$[%s, %s]$" % (fmt(c[0]), fmt(c[1])) if c else "(no interval)"


def qtxt(q):
    """q in math mode, never in scientific notation."""
    if q < 1e-3:
        return "$q < 0.001$"
    if q < 0.01:
        return "$q = %.3f$" % q
    return "$q = %.2f$" % q if q >= 0.1 else "$q = %.3f$" % q


def direction(r):
    """+1 / -1 / 0: sign of the paired median difference, the mean's sign breaking a zero."""
    for k in ("median_diff", "mean_diff"):
        v = r.get(k) or 0.0
        if v > 0:
            return 1
        if v < 0:
            return -1
    return 0


def diff_txt(r):
    """'median difference +x', or with the mean when the median difference is zero."""
    if abs(r.get("median_diff") or 0.0) < 5e-4:
        return f"median difference 0, mean {sgn(r.get('mean_diff') or 0.0)}"
    return f"median difference {sgn(r['median_diff'])}"


def call(r):
    """'ahead' / 'behind' / 'nd' (not distinguishable) for a paired test record."""
    if r.get("q_bh") is None or r.get("n", 0) < 5 or r["q_bh"] >= ALPHA:
        return "nd"
    d = direction(r)
    return "ahead" if d > 0 else "behind" if d < 0 else "nd"


def series(items):
    items = list(items)
    if len(items) <= 1:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=os.path.join(os.path.dirname(__file__), "..", "data", "main"))
    ap.add_argument("--allow-no-identity", action="store_true",
                    help="testing only: write the text without the identity control")
    args = ap.parse_args()
    S = json.load(open(os.path.join(args.run, "summary.json")))
    idc_p = os.path.join(args.run, "identity_control.json")
    idc = json.load(open(idc_p)) if os.path.exists(idc_p) else None
    if not args.allow_no_identity:
        if idc is None:
            raise SystemExit("paper_text: identity_control.json is missing; run identity_control.py")
        if idc["n_identical"] != idc["n"]:
            raise SystemExit("paper_text: identity control %d/%d identical; investigate before "
                             "writing" % (idc["n_identical"], idc["n"]))
    meta, A, P = S["meta"], S["arms"], S["paired"]
    lo_p = os.path.join(args.run, "loop_origin.json")      # scripts/diag/loop_origin.py
    LO = json.load(open(lo_p)) if os.path.exists(lo_p) else None
    plan_orgs = json.load(open(os.path.join(args.run, "plan.json")))["organisms"]
    md = lambda arm, m: A[arm]["metrics"][m]  # noqa: E731
    st = meta["org_status"]
    n_ok = st.get("ok", 0)
    n_org = meta["n_organisms"]
    gated = {k.split(":", 1)[1]: v for k, v in st.items() if k.startswith("truth_gated:")}
    n_err = st.get("error", 0) + st.get("not_run", 0)
    by_t = meta["org_status_by_template"]
    n_arch_ok = by_t.get("archaea", {}).get("ok", 0)
    gr = meta["gate_rate_all_organisms"]
    tp = S["truth_profile"]
    n_inf = meta["truth_biolog_informative"]
    L = []

    # --- what was built and what is scoreable
    L.append(f"The run built {num(meta['n_models_built'])} models ({num(meta['n_distinct_models'])} "
             f"distinct function sets) for the {n_org} organisms"
             + (f", {n_err} of which did not finish" if n_err else "") + ".")
    why = {"sanity_gate": "make biomass or ATP from water and protons",
           "gs_atp_empty": "make ATP on the empty medium",
           "no_growth_on_gapfill_medium": "fail to grow on glucose",
           "gapfill_error": "fail to gapfill"}
    s = (f"{n_ok} truth models pass the gates ({n_ok - n_arch_ok} bacteria and {n_arch_ok} "
         f"archaea), so {n_ok} organisms are scoreable")
    if len(gated) == 1:
        (k, v), = gated.items()
        s += f"; all {v} gated truth models {why.get(k, k)}"
    elif gated:
        s += (f"; of the {sum(gated.values())} gated truth models, "
              + "; ".join(f"{v} {why.get(k, k)}" for k, v in
                          sorted(gated.items(), key=lambda x: -x[1])))
    L.append(s + ".")
    arm_pass = {a: 100 * gr[a]["pass"] / gr[a]["built"] for a in gr if gr[a]["built"]}
    lo = min(arm_pass[a] for a in METHOD + NULLS)
    hi = max(arm_pass[a] for a in METHOD + NULLS)
    loopk = ("sanity_gate", "gs_atp_empty")
    loops = sum(gr[a]["gated"].get(k, 0) for a in gr for k in loopk)
    allg = sum(sum(gr[a]["gated"].values()) for a in gr)
    truth_loops = sum(gr["truth"]["gated"].get(k, 0) for k in loopk)
    arm_loops = loops - truth_loops
    rng = f"{pct0(lo)}\\%" if pct0(lo) == pct0(hi) else f"{pct0(lo)}--{pct0(hi)}\\%"
    s = (f"Counted over every organism, {pct0(arm_pass['truth'])}\\% of truth models pass the gates "
         f"and {rng} of the models of each self-excluded and baseline arm")
    if allg:
        share = ("all" if loops == allg else f"{loops} of the {allg}")
        s += (f"; {share} gate failures are ATP loops of the kind the pilot found (biomass or "
              "ATP from nothing)")
        if truth_loops and arm_loops:
            s += ", in truth and arm models alike"
        if LO and LO["n_models"]:
            k, n = LO["n_loop_needs_added"], LO["n_models"]
            s += ("; switching off the reactions the glucose gapfill added removes the loop "
                  + (f"from every one of the {n} distinct gated models" if k == n else
                     f"from {k} of the {n} distinct gated models"))
    L.append(s + ".")

    # --- the truth models' Biolog profile
    bp = tp["biolog_npos"]
    L.append(f"The truth models grow on a median of {bp['median']:g} of the "
             f"{meta['n_biolog_scored_media']} scored Biolog media (interquartile range "
             f"{bp['q1']:g}--{bp['q3']:g}), and {n_ok - n_inf} of the {n_ok} grow on none, "
             f"so the Biolog readout scores {n_inf} organisms.")

    # --- primary metrics, per arm
    def arm_line(m, label, show_n=False):
        nn = (lambda a: f" ($n = {md(a, m)['n']}$)") if show_n else (lambda a: "")  # noqa: E731
        parts = [f"{ARM_TXT[a]} {f2(md(a, m)['median'])} {ci(md(a, m))}{nn(a)}" for a in METHOD]
        nul = [f"{f2(md(a, m)['median'])} {ci(md(a, m))}{nn(a)} for {ARM_TXT[a]}" for a in NULLS]
        return f"{label} the median agreement is " + series(parts) + ", against " + \
            " and ".join(nul) + "."
    L.append(arm_line("biolog_jaccard", "On the Biolog growth sets (Jaccard, over the organisms "
                      "whose truth model grows on a scored medium),", show_n=True))
    b0 = {a: md(a, "biolog_jaccard_329") for a in METHOD + NULLS}
    rise = {a: b0[a]["median"] - md(a, "biolog_jaccard")["median"] for a in METHOD + NULLS}
    if min(rise.values()) > 0:
        raise_txt = ("raise every arm, the baselines most"
                     if min(rise[a] for a in NULLS) > max(rise[a] for a in METHOD)
                     else "raise every arm")
    else:
        raise_txt = "change every arm's score"
    order323 = (min(md(a, "biolog_jaccard")["median"] for a in METHOD)
                > md("null_family", "biolog_jaccard")["median"]
                > md("null_template", "biolog_jaccard")["median"])
    order329 = (min(b0[a]["median"] for a in METHOD) > b0["null_family"]["median"]
                > b0["null_template"]["median"])
    ng0 = meta["nontest_growth"]
    subj = ("the five base media every model grows on" if ng0["n_positive_on_all"] == ng0["n_models"]
            else "the five base media")
    ns = [b0[a]["n"] for a in METHOD + NULLS]
    below = [a for a in METHOD if b0[a]["median"] <= b0["null_family"]["median"]]
    L.append(f"Scored as planned, over all 329 Biolog media, {subj} {raise_txt} ("
             + ", ".join(f"{ARM_TXT[a]} {f2(b0[a]['median'])}" for a in METHOD + NULLS)
             + f"; {min(ns)}--{max(ns)} organisms per arm"
             + ("), and the arms keep their order." if order323 and order329 else
                "); on this score " + series(ARM_TXT[a] for a in below)
                + (" falls" if len(below) == 1 else " fall")
                + (" below" if all(b0[a]["median"] < b0["null_family"]["median"] for a in below)
                   else " to or below") + " the same-family baseline." if below else ")."))
    P329 = S.get("paired_329")
    if P329:
        chg = []
        for k, r in P329.items():
            k0 = k.replace("biolog_jaccard_329", "biolog_jaccard")
            old, new = call(P[k0]), call(r)
            if old != new:
                m0, pair = k0.split("|")
                a, b = pair.split("-", 1)
                what = ("is no longer ahead" if old == "ahead" else
                        "is no longer behind" if old == "behind" else
                        f"becomes {'ahead' if new == 'ahead' else 'behind'}")
                chg.append(f"{ARM_TXT[a]} against {ARM_TXT[b]} on {METRIC_TXT[m0]} {what} "
                           f"({diff_txt(r)} over {r['n']} organisms, {qtxt(r['q_bh'])})")
        words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
        nch = words.get(len(chg), str(len(chg)))
        L.append(f"Substituting this score for the scored one in the {len(P329)} declared tests, a "
                 "sensitivity added after the results were known, "
                 + ("changes no call." if not chg else
                    f"changes {nch} call{'s' if len(chg) != 1 else ''}: " + "; ".join(chg)
                    + "; every other call stands." if len(chg) <= 4 else
                    f"changes {len(chg)} of the {len(P329)} calls (each is listed in the run's "
                    "summary)."))
    L.append(arm_line("flux_glc_internal",
                      "On the glucose fluxes (signed Ruzicka over internal reactions),"))
    L.append(arm_line("flux_glc_exchange", "On the glucose exchange fluxes,"))

    # --- declared paired tests: arms against the baselines
    fam = P["biolog_jaccard|s16_fl_excl-null_family"]["family_size"]
    vs_null = {(m, a, n): P[f"{m}|{a}-{n}"] for m in PRIMARY3 for a in METHOD for n in NULLS}
    calls = {k: call(r) for k, r in vs_null.items()}
    head = ("(paired Wilcoxon, Benjamini--Hochberg over the "
            f"{fam} declared tests")
    if all(c == "ahead" for c in calls.values()):
        qmax = max(r["q_bh"] for r in vs_null.values())
        L.append("Each of the three arms agrees with the truth model better than either baseline "
                 f"on all three primary readouts {head}; every {qtxt(qmax).replace('=', '\\le')}).")
    elif all(c == "nd" for c in calls.values()):
        qmin = min(r["q_bh"] for r in vs_null.values())
        L.append(f"Against the baselines {head}), none of the {len(calls)} comparisons of the three "
                 f"arms is distinguishable from zero (every $q \\ge {floor2(qmin)}$).")
    else:
        # group the comparisons that are not 'ahead' by arm, baseline and call
        grp = {}
        for (m, a, n), c in calls.items():
            if c != "ahead":
                grp.setdefault((a, n, c), []).append(m)
        notahead = []
        for (a, n, c), ms in grp.items():
            qs = [vs_null[(m, a, n)]["q_bh"] for m in ms]
            if len(qs) == 1:
                qd = qtxt(qs[0])
            elif c == "nd":
                qd = f"every $q \\ge {floor2(min(qs))}$"
            else:
                qd = "every " + qtxt(max(qs)).replace("=", "\\le")
            notahead.append(f"{ARM_TXT[a]} against {ARM_TXT[n]} on "
                            + series(METRIC_TXT[m] for m in ms)
                            + f" ({'behind' if c == 'behind' else 'not distinguishable'}, {qd})")
        n_ahead = sum(1 for c in calls.values() if c == "ahead")
        n_not = len(calls) - n_ahead
        L.append(f"Against the baselines {head}), {n_ahead} of the {len(calls)} comparisons of "
                 "the three arms find the arm ahead; "
                 + ("the other is " if n_not == 1 else "the others are ")
                 + "; ".join(notahead) + ".")
    verb = {"ahead": "leads", "behind": "trails", "nd": "is not distinguishable from"}
    parts = []
    for m, lab in (("biolog_jaccard", "growth-set Jaccard"),
                   ("flux_glc_internal", "internal-flux Ruzicka")):
        r = P[f"{m}|s16_fl_excl-null_family"]
        parts.append(f"{verb[call(r)]} it in {lab} ({diff_txt(r)} over {r['n']} organisms, "
                     f"{qtxt(r['q_bh'])})")
    L.append("Paired within organism against the same-family baseline, full-length 16S "
             + " and ".join(parts) + ".")

    # --- declared paired tests: arm against arm (all three primary readouts)
    a2a = []
    for m in PRIMARY3:
        for a, b in (("s16_fl_excl", "s16_v4_excl"), ("mag_c100_excl", "s16_fl_excl"),
                     ("mag_c100_excl", "s16_v4_excl")):
            a2a.append((m, a, b, P[f"{m}|{a}-{b}"]))
    sig = [(m, a, b, r) for m, a, b, r in a2a if call(r) != "nd"]
    if sig:
        L.append("Between the arms, " + "; ".join(
            f"{ARM_TXT[a]} {'leads' if call(r) == 'ahead' else 'trails'} {ARM_TXT[b]} on "
            f"{METRIC_TXT[m]} ({diff_txt(r)}, {qtxt(r['q_bh'])})"
            for m, a, b, r in sig)
            + (f"; the other {len(a2a) - len(sig)} arm-to-arm differences are not "
               "distinguishable from zero." if len(sig) < len(a2a) else "."))
    else:
        qmin = min(r["q_bh"] for *_, r in a2a)
        L.append("No difference among full-length 16S, V4 and the complete MAG on the three "
                 f"primary readouts is distinguishable from zero (every $q \\ge {floor2(qmin)}$).")

    # --- the rest of the declared family: self-included arms and MAG c50 against the baselines
    rest = {k: r for k, r in P.items()
            if k.split("|")[1].split("-", 1)[0] in ("s16_fl_incl", "s16_v4_incl", "mag_c50_excl")}
    rc = [call(r) for r in rest.values()]
    if rest and all(c == "ahead" for c in rc):
        L.append(f"The other {len(rest)} declared tests, the self-included arms and the "
                 "50\\%-complete MAG against the baselines, all find the arm ahead (every "
                 + qtxt(max(r["q_bh"] for r in rest.values())).replace("=", "\\le") + ").")
    elif rest:
        L.append(f"Of the other {len(rest)} declared tests, the self-included arms and the "
                 f"50\\%-complete MAG against the baselines, {rc.count('ahead')} find the arm "
                 f"ahead, {rc.count('behind')} behind and {rc.count('nd')} neither.")
    n50 = sum(1 for o in plan_orgs.values() if o["arms"]["mag_c50_excl"]["reps"])
    c50 = {m: md("mag_c50_excl", m)["median"] for m in ("biolog_jaccard", "flux_glc_internal")}
    c100 = {m: md("mag_c100_excl", m)["median"] for m in ("biolog_jaccard", "flux_glc_internal")}
    close = all(abs(c50[m] - c100[m]) <= 0.02 for m in c50)
    L.append(("The 50\\%-complete MAG scores as the complete one" if close else
              "The 50\\%-complete MAG scores") + f" (growth sets {f2(c50['biolog_jaccard'])} "
             f"against {f2(c100['biolog_jaccard'])}, fluxes {f2(c50['flux_glc_internal'])} against "
             f"{f2(c100['flux_glc_internal'])}): its selection gives the complete MAG's model for "
             f"{meta['plan_c50_same_model_as_c100']} of the {n50} organisms for which it answers.")

    # --- self-included arms
    same = meta["plan_same_model_as_truth"]
    inc = {a: {m: md(a, m)["median"] for m in ("biolog_jaccard", "flux_glc_internal")}
           for a in ("s16_fl_incl", "s16_v4_incl")}
    inc_txt = []
    for a, lab in (("s16_fl_incl", "full-length 16S"), ("s16_v4_incl", "V4")):
        v = inc[a]
        if min(v.values()) >= 1.0 - 1e-12:
            inc_txt.append(f"{lab} reproduces the truth model at the median (median agreement "
                           "1 on growth sets and fluxes)")
        else:
            inc_txt.append(f"{lab} reaches median agreements of {f2(v['biolog_jaccard'])} on "
                           f"growth sets and {f2(v['flux_glc_internal'])} on fluxes")
    both1 = all(min(v.values()) >= 1.0 - 1e-12 for v in inc.values())
    if both1:
        inc_txt = ["full-length 16S and V4 both reproduce the truth model at the median (median "
                   "agreement 1 on growth sets and fluxes)"]
    L.append("With the source present, " + "; ".join(inc_txt) + f"; the model is the truth "
             f"model itself for {same['s16_fl_incl']} of {n_org} organisms with full-length 16S "
             f"and {same['s16_v4_incl']} with V4, whose selection is the source alone or "
             "shares its function set.")

    # --- secondary readouts (exchange fluxes are primary and are reported above)
    sec = ("atp_gs_jaccard", "fva_required_jaccard", "rxn_jaccard_final")
    order_all = all(min(md(a, m)["median"] for a in METHOD) > md("null_family", m)["median"]
                    > md("null_template", m)["median"] for m in sec)
    order_fl = all(md("s16_fl_excl", m)["median"] > md("null_family", m)["median"]
                   > md("null_template", m)["median"] for m in sec)
    lead = ("The three secondary readouts of the table put every arm above the same-family "
            "baseline and that above the other-phylum baseline" if order_all else
            "On the three secondary readouts of the table full-length 16S is above the "
            "same-family baseline and that above the other-phylum baseline" if order_fl else
            "The three secondary readouts of the table do not all order full-length 16S and the "
            "baselines the same way")
    # every other readout the scorer reports that has a better direction (higher, or lower for
    # distances and error counts): name each one on which an arm does not beat the same-family
    # baseline, and each tie
    HIGHER = (("biolog_sensitivity", "Biolog sensitivity"), ("biolog_precision", "Biolog precision"),
              ("biolog_mcc", "Biolog MCC"), ("biolog_rate_spearman", "Biolog growth-rate Spearman"),
              ("biolog_carbon_jaccard", "carbon-source growth sets"),
              ("biolog_nitrogen_jaccard", "nitrogen-source growth sets"),
              ("biolog_phosphate_jaccard", "phosphorus-source growth sets"),
              ("biolog_sulfate_jaccard", "sulfur-source growth sets"),
              ("atp_core_jaccard", "core ATP Jaccard"), ("atp_core_spearman", "core ATP Spearman"),
              ("flux_complete_internal", "complete-medium internal fluxes"),
              ("flux_biolog_internal_mean", "internal fluxes on the Biolog media"),
              ("flux_biolog_exchange_mean", "exchange fluxes on the Biolog media"),
              ("rxn_jaccard_draft", "draft reactions"), ("rxn_jaccard_gene", "gene-backed reactions"),
              ("prfba_shipped_vs_truth", "prFBA internal fluxes"),
              ("prfba_shipped_vs_truth_ex", "prFBA exchange fluxes"))
    LOWER = (("biolog_hamming", "Biolog Hamming distance"), ("biolog_gained", "Biolog media gained"),
             ("biolog_lost", "Biolog media lost"), ("atp_core_hamming", "core ATP Hamming distance"),
             ("atp_gs_hamming", "genome-scale ATP Hamming distance"),
             ("growth_biolog_abslog2_mean", "absolute log2 growth ratio on the Biolog media"))
    COUNTS = {"biolog_hamming", "biolog_gained", "biolog_lost", "atp_core_hamming",
              "atp_gs_hamming"}
    # every metric the scorer reports is either scanned here or set aside for a stated reason,
    # so a new scorer metric cannot drop out of "all but these" silently
    ASIDE = {"biolog_jaccard", "flux_glc_internal", "flux_glc_exchange",       # primary, above
             "atp_gs_jaccard", "fva_required_jaccard", "rxn_jaccard_final",     # the table's three
             "biolog_jaccard_329",                                              # as planned, above
             "pgfam_f1", "pgfam_recall", "pgfam_precision",                     # gene capture
             "truth_biolog_npos", "pred_biolog_npos", "atp_core_truth_npos",    # counts, no
             "atp_core_pred_npos", "atp_gs_truth_npos", "atp_gs_pred_npos",     # better direction
             "n_media_both_grow", "n_biolog_both_grow", "gapfill_new", "gapfill_new_truth",
             "growth_glc_log2", "growth_complete_log2", "growth_biolog_log2_mean",  # signed
             "prfba_twotier_vs_truth", "prfba_twotier_vs_truth_ex",            # no baseline value
             "prfba_weighting_effect", "prfba_weighting_effect_ex",
             "prfba_shipped_vs_twotier_self"}
    unclassified = (set(A["s16_fl_excl"]["metrics"]) - ASIDE - {m for m, _ in HIGHER + LOWER})
    if unclassified:
        raise SystemExit("paper_text: classify these scorer metrics for the secondary-readout "
                         f"sentence: {sorted(unclassified)}")
    fmt = lambda m, x: ("%g" % x) if m in COUNTS else f2(x)  # noqa: E731
    worse, tie = {}, {}
    n_other = 0
    for m, lab in HIGHER + LOWER:
        if not md("null_family", m).get("n"):
            continue
        n_other += 1
        hi = (m, lab) in HIGHER
        nf = md("null_family", m)["median"]
        for a in METHOD:
            if not md(a, m).get("n"):
                continue
            v = md(a, m)["median"]
            if v == nf:
                tie.setdefault(m, []).append(a)
            elif (v < nf) if hi else (v > nf):
                worse.setdefault(a, []).append((m, lab))
    labs = dict(HIGHER + LOWER)
    tie_all = [m for m, aa in tie.items() if len(aa) == len(METHOD)]
    tie_arm = {}
    for m, aa in tie.items():
        if m not in tie_all:
            for a in aa:
                tie_arm.setdefault(a, []).append(m)
    item = lambda a, m: (f"{labs[m]} ({fmt(m, md(a, m)['median'])} against "  # noqa: E731
                         f"{fmt(m, md('null_family', m)['median'])})")
    parts = []
    for a in METHOD:
        w, ti = worse.get(a, []), tie_arm.get(a, [])
        if not w and not ti:
            continue
        s_ = ARM_TXT[a] + (" trails it on " + series(item(a, m) for m, _ in w) if w else "")
        if ti:
            s_ += ((" and ties it on " if w else " ties it on ")
                   + series(f"{labs[m]} ({fmt(m, md(a, m)['median'])})" for m in ti))
        parts.append(s_)
    if tie_all:
        parts.append("every arm ties it on " + series(
            f"{labs[m]} ({fmt(m, md('null_family', m)['median'])})" for m in tie_all))
    scope = (f"the scorer's {n_other} other model readouts with a better direction (the "
             "references' gene capture, and the as-planned Biolog score above, aside)")
    exc_txt = (f"; of {scope}, the same-family baseline is beaten by every arm on all but these: "
               + "; ".join(parts) if parts else
               f"; every arm also beats the same-family baseline on {scope}")
    L.append(lead + " (\\Cref{tab:gemflux}; full-length 16S against the two baselines): "
             f"genome-scale ATP Jaccard {f2(md('s16_fl_excl', 'atp_gs_jaccard')['median'])} against "
             f"{f2(md('null_family', 'atp_gs_jaccard')['median'])} and "
             f"{f2(md('null_template', 'atp_gs_jaccard')['median'])}; Jaccard of the reactions "
             "that must carry flux on glucose, the face-robust check of the flux metric, "
             f"{f2(md('s16_fl_excl', 'fva_required_jaccard')['median'])} against "
             f"{f2(md('null_family', 'fva_required_jaccard')['median'])} and "
             f"{f2(md('null_template', 'fva_required_jaccard')['median'])}; final reaction-set "
             f"Jaccard {f2(md('s16_fl_excl', 'rxn_jaccard_final')['median'])} against "
             f"{f2(md('null_family', 'rxn_jaccard_final')['median'])} and "
             f"{f2(md('null_template', 'rxn_jaccard_final')['median'])}{exc_txt}.")

    # --- gene capture vs model agreement
    pr = S["f1_spearman_pooled_excl_and_nulls"]
    rf, rb = pr["flux_glc_internal"]["rho"], pr["biolog_jaccard"]["rho"]
    defined = rf is not None and rb is not None
    lead = ("Model agreement tracks gene capture" if defined and min(rf, rb) >= 0.5 else
            "Model agreement rises with gene capture" if defined and min(rf, rb) > 0 else
            "Model agreement and gene capture are not consistently related" if defined else
            "Model agreement against gene capture")
    L.append(f"{lead}: over the cells of the three arms and the "
             "two baselines, the Spearman correlation of the PGFam F1 of an arm's references with "
             f"its model's flux agreement is {f2(rf)} ({num(pr['flux_glc_internal']['n'])} cells) "
             f"and with its growth-set agreement {f2(rb)} ({num(pr['biolog_jaccard']['n'])} "
             "cells); cells of one organism are not independent, so these are descriptive.")

    # --- prFBA weighting (exploratory)
    pw = S["prfba_weighting"]
    w, wv = pw["s16_fl_excl"]["internal"], pw["s16_v4_excl"]["internal"]
    if w.get("n") and wv.get("n"):
        def small(d):
            c = d.get("median_ci")
            return d["n"] >= 10 and c is not None and -0.02 <= c[0] and c[1] <= 0.02
        def spans0(d):
            c = d.get("median_ci")
            return c is None or c[0] <= 0 <= c[1]
        lead = ("Under self-exclusion, the prFBA weighting itself moves internal-flux agreement "
                "little" if small(w) and small(wv) else
                "Under self-exclusion, no effect of the prFBA weighting itself on internal-flux "
                "agreement is resolved" if spans0(w) and spans0(wv) else
                "Under self-exclusion, the prFBA weighting itself shifts internal-flux agreement")
        L.append(lead + ": on glucose, the released objective with each arm's weights, minus the "
                 "same objective with every gene-backed reaction at probability 1, both scored "
                 "against the truth model's solution with every gene-backed reaction at 1, has a "
                 f"median of {sgn(w['median'])} {ci(w, fmt=f3)} for full-length 16S ({w['n']} "
                 f"organism{'s' if w['n'] != 1 else ''} with two or more genomes selected) and "
                 f"{sgn(wv['median'])} {ci(wv, fmt=f3)} for V4 ({wv['n']})"
                 + "".join(f"; with the source present it "
                           f"{'lowers' if d['median'] < 0 else 'raises'} "
                           f"{ARM_TXT[a.replace('_incl', '_excl')]}'s agreement slightly "
                           f"(median {sgn(d['median'])} {ci(d, fmt=f3x)}, mean "
                           f"{sgn(d['mean'])} {ci(d, 'mean_ci', fmt=f3x)}, {d['n']} organisms)"
                           for a in ("s16_fl_incl", "s16_v4_incl")
                           for d in [pw[a]["internal"]]
                           if d.get("n", 0) >= 10 and not spans0(d))
                 + "; this comparison is exploratory and outside the declared family.")

    # --- bacteria only, and the archaea
    PB = S["paired_bacteria"]
    ab, aa = S["arms_bacteria"], S["arms_archaea"]
    tot = len(P)
    nsame = sum(1 for k in P if call(PB[k]) == call(P[k]))
    s = (f"Without the archaea, {'all ' + str(tot) if nsame == tot else str(nsame) + ' of the ' + str(tot)}"
         f" declared test{'s' if tot != 1 else ''} reach{'es' if nsame == 1 else ''} the same call (full-length 16S "
         f"{f2(ab['s16_fl_excl']['flux_glc_internal']['median'])} against "
         f"{f2(ab['null_family']['flux_glc_internal']['median'])} for the same-family baseline "
         "on internal fluxes)")
    na = aa["s16_fl_excl"]["flux_glc_internal"].get("n", 0)
    if n_arch_ok:
        s += (f"; the {n_arch_ok} scoreable archaea are too few to test, and give "
              + (f"a median of {f2(aa['s16_fl_excl']['flux_glc_internal']['median'])} for "
                 f"full-length 16S over {na} of them" if na else
                 "no full-length 16S flux cell"))
    L.append(s + ".")

    # --- identity control
    if idc:
        n_idorg = len({k.split("|")[0] for k in idc.get("organisms", {})})
        what = (f" (the truth model of each of {n_idorg} organisms drawn by a salted hash, and "
                "the model the main-run worker built last for that organism)" if n_idorg else "")
        L.append(f"Rebuilt from scratch, {idc['n_identical']} of {idc['n']} models of the identity "
                 f"control{what} reproduce the main run's record exactly: reaction sets, gapfill "
                 "solution and sinks, ATP and Biolog vectors, and growth on glucose.")

    # --- abstract sentence and limitations sentence
    ahead_all = [a for a in METHOD
                 if all(calls[(m, a, n)] == "ahead" for m in PRIMARY3 for n in NULLS)]
    verdict = ("each agrees with that model better than both baselines on every primary "
               "readout" if len(ahead_all) == len(METHOD) else
               "of these three, only " + series(ARM_TXT[a] for a in ahead_all) + " agree"
               + ("s" if len(ahead_all) == 1 else "") + " with that model significantly better "
               "than both baselines on every primary readout" if ahead_all else
               "no arm agrees with that model better than both baselines on every primary readout")
    ns = [md(a, m)["n"] for a in METHOD + ("null_family",)
          for m in ("biolog_jaccard", "flux_glc_internal")]
    absl = (f"Genome-scale metabolic models built by one procedure from the probabilistic genomes "
            f"of {n_org} panel organisms agree with the model of the organism's own genome at a "
            "median Biolog growth-set Jaccard of "
            + ", ".join(f2(md(a, "biolog_jaccard")["median"]) for a in METHOD[:2])
            + f" and {f2(md(METHOD[2], 'biolog_jaccard')['median'])} for full-length 16S, V4 "
            "and the complete synthetic MAG under self-exclusion, against "
            f"{f2(md('null_family', 'biolog_jaccard')['median'])} for a genome of another genus "
            "in the same family (glucose-flux Ruzicka "
            + ", ".join(f2(md(a, "flux_glc_internal")["median"]) for a in METHOD[:2])
            + f" and {f2(md(METHOD[2], 'flux_glc_internal')['median'])} against "
            f"{f2(md('null_family', 'flux_glc_internal')['median'])}; medians over the "
            f"{min(ns)}--{max(ns)} organisms each readout scores), and {verdict}.")
    open(os.path.join(args.run, "paper_abstract.tex"), "w").write(absl + "\n")
    tg = sum(gated.values())
    lo_ok = bool(LO) and LO["n_truth_loop_needs_added"] == truth_loops
    gate_txt = (f"its gate removes {tg} of the {n_org - n_err} truth models built"
                + ((", all for ATP loops that need reactions the pinned gapfiller adds"
                    if lo_ok else ", all for ATP loops of the kind the pilot traced to "
                    "gapfilled reactions") if truth_loops == tg and tg
                   else (f", {truth_loops} of them for ATP loops that need reactions the pinned "
                         "gapfiller adds" if lo_ok else f", {truth_loops} of them for ATP loops "
                         "of the kind the pilot traced to gapfilled reactions")
                   if truth_loops else ""))
    lim = ("The genome-scale model comparison measures models against models, not against "
           "measured phenotypes, under one reconstruction procedure: every model is gapfilled "
           f"on glucose minimal medium, which leaves {n_ok - n_inf} of the {n_ok} scoreable truth "
           "models growing on no scored Biolog medium and the median one on "
           f"{bp['median']:g} of {meta['n_biolog_scored_media']}"
           + (", so each growth-set Jaccard rests on few media"
              if bp["median"] <= 0.1 * meta["n_biolog_scored_media"] else "")
           + f"; {gate_txt}; and its sample is "
           "conditional on full-length 16S, V4 and the complete MAG all answering under "
           "self-exclusion, so it does not reach the organisms on which the selector abstains.")
    open(os.path.join(args.run, "paper_limitations.tex"), "w").write(lim + "\n")

    # --- construction paragraph: data placeholders
    ng = meta["nontest_growth"]
    fa = S["family_agreement"]
    pa = meta["plan_abstentions"]
    if ng["n_positive_on_all"] == ng["n_models"]:
        nontest = (f"and every model built grows on the first five ({num(ng['n_positive_on_all'])} "
                   f"of {num(ng['n_models'])}), so they would add the same positives to every arm")
    else:
        nontest = (f"and {num(ng['n_positive_on_all'])} of the {num(ng['n_models'])} models built "
                   "grow on all of the first five, so they would add nearly the same positives "
                   "to every arm")
    con = open(os.path.join(os.path.dirname(__file__), "..",
                            "paper_draft_construction.tex")).read()
    for k, v in (("NONTESTSENT", nontest),
                 ("FAMSAME", "all" if fa["n_same_call_at_0.05"] == fa["n_tests_compared"]
                  else str(fa["n_same_call_at_0.05"])),
                 ("NFPLACE", str(pa["null_family"]["placeholder_family"])),
                 ("NFNOGENUS", str(pa["null_family"]["no_reference"])),
                 ("C50ABST", str(pa["mag_c50_excl"]["no_reference"]))):
        assert con.count(k) == 1, k
        con = con.replace(k, v)
    open(os.path.join(args.run, "paper_construction.tex"), "w").write(con)
    open(os.path.join(args.run, "paper_results.tex"), "w").write(
        "\\paragraph{Results.} " + "\n".join(L) + "\n")

    # --- table
    body = open(os.path.join(args.run, "table_gemflux.tex")).read()
    tab = (
        "\\begin{table}[h!]\n\\centering\n"
        "\\caption{Agreement of each arm's model with the truth genome's model, over the "
        f"{n_ok} scoreable organisms.\n"
        "Medians over organisms, with 95\\% bootstrap intervals for the two primary metrics; "
        "Biolog Jaccard is over the organisms whose truth model grows on a scored Biolog "
        f"medium ({n_inf}).\n"
        "$n$ counts the organisms an arm is scored on; its gated models and abstentions are "
        "counted and excluded.\n"
        "Exchange: Ruzicka similarity of the glucose exchange fluxes; ATP: Jaccard of the "
        "genome-scale ATP-positive media sets; FVA: Jaccard of the reactions whose 95\\% "
        "flux range on glucose excludes zero; Rxn: Jaccard of the final reaction sets; "
        "F1: PGFam F1 of the arm's references against the source genome.}\n"
        "\\label{tab:gemflux}\n\\footnotesize\n\\setlength{\\tabcolsep}{3.5pt}\n"
        "\\begin{tabular}{lrrrccccccc}\n\\toprule\n"
        "Arm & $n$ & Gated & Abst. & Biolog Jaccard & Flux Ruzicka & Exchange & ATP & FVA & "
        "Rxn & F1 \\\\\n\\midrule\n" + body + "\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    open(os.path.join(args.run, "paper_table.tex"), "w").write(tab)
    beats = all(c == "ahead" for c in calls.values())
    fig = (
        "\\begin{figure}[h!]\n\\centering\n"
        "\\includegraphics[width=\\linewidth]{images/prfba/F17_gem_flux.pdf}\n"
        "\\caption{" + ("Metabolic models built from the probabilistic genomes agree with the "
                         "true genome's model more than baseline genomes do.\n" if beats else
                         "Agreement of each arm's metabolic model with the true genome's model.\n")
        + f"(A) Jaccard of the growth-positive sets over {meta['n_biolog_scored_media']} Biolog "
        "media, (B) signed Ruzicka similarity of the glucose pFBA fluxes; each point is one "
        "organism, with the median (open marker) and interquartile range (bar).\n"
        "(C) Growth-set agreement against the PGFam F1 of the arm's references, one point per "
        "organism for full-length 16S, V4 and the complete MAG under self-exclusion and the "
        "two baselines.}\n\\label{fig:gemflux}\n\\end{figure}\n")
    open(os.path.join(args.run, "paper_figure.tex"), "w").write(fig)
    print("\n".join(L))


if __name__ == "__main__":
    main()
