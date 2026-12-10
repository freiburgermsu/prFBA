#!/usr/bin/env python
"""Manuscript text of the GEM flux validation, generated from the scored run so that no number
is transcribed by hand: <run>/paper_results.tex (the Results paragraph, one sentence per line),
<run>/paper_table.tex (the table environment, body from tables.py) and
<run>/paper_figure.tex (the F17 figure environment). Every wording that depends on a result
(direction, significance) is chosen here from the numbers, and asserted where the text makes
a claim. Reads summary.json, numbers.json, table_gemflux.tex and identity_control.json.
"""
import argparse
import json
import os

ARM_TXT = {"s16_fl_excl": "full-length 16S", "s16_v4_excl": "V4",
           "mag_c100_excl": "the complete MAG", "mag_c50_excl": "the 50\\%-complete MAG",
           "s16_fl_incl": "full-length 16S with the source present",
           "s16_v4_incl": "V4 with the source present",
           "null_family": "the same-family baseline", "null_template": "the other-phylum baseline"}
METHOD = ("s16_fl_excl", "s16_v4_excl", "mag_c100_excl")
METRIC_TXT = {"biolog_jaccard": "growth sets", "flux_glc_internal": "internal fluxes",
              "flux_glc_exchange": "exchange fluxes"}
NULLS = ("null_family", "null_template")


def f2(x):
    return "%.2f" % x


def f3(x):
    return "%.3f" % x


def num(n):
    return ("%d" % n) if n < 1000 else "{:,}".format(n).replace(",", "{,}")


def sgn(x, d=3):
    s = ("%+." + str(d) + "f") % x
    if float(s) == 0:
        s = ("%." + str(d) + "f") % 0.0
    return "$" + s + "$"


def ci(d, k="median_ci", fmt=f2):
    c = d.get(k)
    return "[%s, %s]" % (fmt(c[0]), fmt(c[1])) if c else "[no interval]"


def qtxt(q):
    if q < 1e-3:
        return "$q < 0.001$"
    return "$q = %.2g$" % q if q < 0.01 else "$q = %.3f$" % q if q < 0.1 else "$q = %.2f$" % q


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
    med = lambda arm, m: A[arm]["metrics"][m]  # noqa: E731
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
           "no_growth_on_gapfill_medium": "do not grow on glucose",
           "gapfill_error": "fail to gapfill"}
    gtxt = "; ".join(f"{v} {why.get(k, k)}" for k, v in sorted(gated.items(), key=lambda x: -x[1]))
    L.append(f"{n_ok} truth models pass the gates ({n_ok - n_arch_ok} bacteria and {n_arch_ok} "
             f"archaea), so {n_ok} organisms are scoreable; of the {sum(gated.values())} gated "
             f"truth models, {gtxt}.")
    arm_pass = {a: 100 * gr[a]["pass_rate"] for a in gr if gr[a]["built"]}
    lo = min(arm_pass[a] for a in METHOD + NULLS)
    hi = max(arm_pass[a] for a in METHOD + NULLS)
    loops = sum(gr[a]["gated"].get(k, 0) for a in gr for k in ("sanity_gate", "gs_atp_empty"))
    allg = sum(sum(gr[a]["gated"].values()) for a in gr)
    loop_share = loops / allg if allg else 1.0
    L.append(f"Counted over every organism, {arm_pass['truth']:.0f}\\% of truth models pass "
             f"and {lo:.0f}--{hi:.0f}\\% of the models of the self-excluded and baseline arms; "
             + (f"{100 * loop_share:.0f}\\% of all gate failures are ATP loops of the kind the "
                "pilot found (biomass or ATP from nothing), which arise in truth and arm models "
                "alike." if loop_share >= 0.9 else
                f"ATP loops account for {100 * loop_share:.0f}\\% of all gate failures."))
    # --- the truth models' Biolog profile
    bp = tp["biolog_npos"]
    L.append(f"The truth models grow on a median of {bp['median']:g} of the "
             f"{meta['n_biolog_scored_media']} scored Biolog media (interquartile range "
             f"{bp['q1']:g}--{bp['q3']:g}), and {n_ok - n_inf} of the {n_ok} grow on none, "
             f"so the Biolog readout scores {n_inf} organisms: a ModelSEED model gapfilled on "
             "glucose seldom grows on another single carbon, nitrogen, phosphorus or sulfur "
             "source.")
    # --- primary metrics
    def arm_line(m, label):
        parts = [f"{ARM_TXT[a]} {f2(med(a, m)['median'])} {ci(med(a, m))}" for a in METHOD]
        nul = [f"{f2(med(a, m)['median'])} {ci(med(a, m))} for {ARM_TXT[a]}" for a in NULLS]
        return (f"{label} the median agreement is " + ", ".join(parts[:-1]) + f" and {parts[-1]}"
                f", against " + " and ".join(nul) + ".")
    L.append(arm_line("biolog_jaccard", "On the Biolog growth sets (Jaccard),"))
    b0 = {a: med(a, "biolog_jaccard_329") for a in METHOD + NULLS}
    rise = {a: b0[a]["median"] - med(a, "biolog_jaccard")["median"] for a in METHOD + NULLS}
    raise_txt = ("raise every arm, the baselines most" if min(rise.values()) > 0 and
                 min(rise[a] for a in NULLS) > max(rise[a] for a in METHOD) else
                 "raise every arm" if min(rise.values()) > 0 else "shift the arms")
    L.append("Scored as planned, over all 329 Biolog media, the five media every model grows on "
             f"{raise_txt} (full-length 16S "
             f"{f2(b0['s16_fl_excl']['median'])}, the same-family baseline "
             f"{f2(b0['null_family']['median'])}, the other-phylum baseline "
             f"{f2(b0['null_template']['median'])}, over {b0['s16_fl_excl']['n']} organisms)"
             + (", without changing the order of the arms." if
                min(b0[a]["median"] for a in METHOD) > b0["null_family"]["median"]
                > b0["null_template"]["median"] else "."))
    L.append(arm_line("flux_glc_internal", "On the glucose fluxes (signed Ruzicka over internal reactions),"))
    # paired tests
    fam = P["biolog_jaccard|s16_fl_excl-null_family"]["family_size"]
    beat = {(m, a, n): P[f"{m}|{a}-{n}"] for m in ("biolog_jaccard", "flux_glc_internal",
                                                    "flux_glc_exchange")
            for a in METHOD for n in NULLS}
    allsig = all(r["median_diff"] >= 0 and r["mean_diff"] > 0 and r["q_bh"] < 0.05
                 for r in beat.values())
    qmax = max(r["q_bh"] for r in beat.values())
    if allsig:
        L.append("Each of the three arms agrees with the truth model better than either baseline "
                 "on all three primary readouts (paired Wilcoxon, Benjamini--Hochberg over the "
                 f"{fam} declared tests; largest $q = {qmax:.2g}$).")
    else:
        bad = [f"{ARM_TXT[a]} against {ARM_TXT[n]} on {METRIC_TXT[m]} ({qtxt(r['q_bh'])})"
               for (m, a, n), r in beat.items()
               if not (r["mean_diff"] > 0 and r["q_bh"] < 0.05)]
        L.append("Against the baselines (paired Wilcoxon, Benjamini--Hochberg over the "
                 f"{fam} declared tests) the arms are ahead except for " + "; ".join(bad) + ".")
    for m, lab in (("biolog_jaccard", "Biolog Jaccard"), ("flux_glc_internal", "flux Ruzicka")):
        r = P[f"{m}|s16_fl_excl-null_family"]
        L.append(f"Paired within organism, full-length 16S leads the same-family baseline by a "
                 f"median {f3(r['median_diff'])} in {lab} over {r['n']} organisms "
                 f"({qtxt(r['q_bh'])}).")
    cmp_txt = []
    for m, lab in (("biolog_jaccard", "growth sets"), ("flux_glc_internal", "fluxes")):
        for a, b in (("s16_fl_excl", "s16_v4_excl"), ("mag_c100_excl", "s16_fl_excl"),
                     ("mag_c100_excl", "s16_v4_excl")):
            r = P[f"{m}|{a}-{b}"]
            cmp_txt.append((m, a, b, r))
    sig = [(m, a, b, r) for m, a, b, r in cmp_txt if r["q_bh"] < 0.05]
    if sig:
        L.append("Between the arms, " + "; ".join(
            f"{ARM_TXT[a]} {'leads' if r['median_diff'] > 0 or r['mean_diff'] > 0 else 'trails'} "
            f"{ARM_TXT[b]} on {'growth sets' if m == 'biolog_jaccard' else 'fluxes'} "
            f"(median difference {sgn(r['median_diff'])}, {qtxt(r['q_bh'])})"
            for m, a, b, r in sig) + "; the other arm-to-arm differences are not distinguishable "
            "from zero.")
    else:
        L.append("No arm-to-arm difference among full-length 16S, V4 and the complete MAG is "
                 f"distinguishable from zero (every $q \\ge {min(r['q_bh'] for *_, r in cmp_txt):.2f}$).")
    # self-included arms
    inc = [med(a, m)["median"] for a in ("s16_fl_incl", "s16_v4_incl")
           for m in ("biolog_jaccard", "flux_glc_internal")]
    same = {a: A[a]["n_same_model_as_truth"] / A[a]["n_ok"] for a in ("s16_fl_incl", "s16_v4_incl")}
    L.append(f"With the source present, both 16S arms reproduce the truth model at the median "
             f"(median agreement {f2(min(inc))}--{f2(max(inc))}): the model is the truth model "
             f"itself for {100 * same['s16_fl_incl']:.0f}\\% of full-length and "
             f"{100 * same['s16_v4_incl']:.0f}\\% of V4 organisms, whose selection is the "
             "source genome alone or shares its function set.")
    # secondary
    order = all(med("s16_fl_excl", m)["median"] > med("null_family", m)["median"]
                > med("null_template", m)["median"]
                for m in ("flux_glc_exchange", "atp_gs_jaccard", "fva_required_jaccard",
                          "rxn_jaccard_final"))
    L.append(("The secondary readouts order the arms the same way" if order else
              "The secondary readouts do not all order the arms the same way")
             + " (\\Cref{tab:gemflux}): "
             f"exchange-flux Ruzicka {f2(med('s16_fl_excl', 'flux_glc_exchange')['median'])} for "
             f"full-length 16S against {f2(med('null_family', 'flux_glc_exchange')['median'])} and "
             f"{f2(med('null_template', 'flux_glc_exchange')['median'])} for the baselines, "
             f"genome-scale ATP Jaccard {f2(med('s16_fl_excl', 'atp_gs_jaccard')['median'])} against "
             f"{f2(med('null_family', 'atp_gs_jaccard')['median'])} and "
             f"{f2(med('null_template', 'atp_gs_jaccard')['median'])}, Jaccard of the reactions "
             "that must carry flux on glucose (the face-robust check of the flux metric) "
             f"{f2(med('s16_fl_excl', 'fva_required_jaccard')['median'])} against "
             f"{f2(med('null_family', 'fva_required_jaccard')['median'])} and "
             f"{f2(med('null_template', 'fva_required_jaccard')['median'])}, and final reaction-set "
             f"Jaccard {f2(med('s16_fl_excl', 'rxn_jaccard_final')['median'])} against "
             f"{f2(med('null_family', 'rxn_jaccard_final')['median'])} and "
             f"{f2(med('null_template', 'rxn_jaccard_final')['median'])}.")
    # gene capture vs model agreement
    pr = S["f1_spearman_pooled_excl_and_nulls"]
    L.append("Model agreement tracks gene capture: over the cells of the three arms and the two "
             "baselines, the PGFam F1 of an arm's references correlates with its model's flux "
             f"agreement (Spearman {f2(pr['flux_glc_internal']['rho'])}, "
             f"{num(pr['flux_glc_internal']['n'])} cells) and growth-set agreement "
             f"({f2(pr['biolog_jaccard']['rho'])}, {num(pr['biolog_jaccard']['n'])} cells); cells "
             "of one organism are not independent, so the correlations are descriptive.")
    # prFBA weighting
    pw = S["prfba_weighting"]
    w = pw["s16_fl_excl"]["internal"]
    wv = pw["s16_v4_excl"]["internal"]
    if w.get("n") and wv.get("n"):
        small = max(abs(w["median"]), abs(wv["median"])) < 0.02
        L.append(("The prFBA weighting itself moves little" if small else
                  "The prFBA weighting itself changes the agreement")
                 + ": on glucose, the released objective with each arm's weights, minus the same "
                 "objective with every gene-backed reaction at probability 1, both scored against "
                 "the truth model's solution with every gene-backed reaction at 1, has a median of "
                 f"{sgn(w['median'])} for full-length 16S ({w['n']} organism"
                 f"{'s' if w['n'] != 1 else ''} with two or more genomes selected) and "
                 f"{sgn(wv['median'])} for V4 ({wv['n']}); this comparison is exploratory and "
                 "outside the declared family.")
    # archaea and bacteria-only
    ab, aa = S["arms_bacteria"], S["arms_archaea"]
    PB = S["paired_bacteria"]
    bsig = all(PB[f"{m}|{a}-{n}"]["q_bh"] < 0.05 and PB[f"{m}|{a}-{n}"]["mean_diff"] > 0
               for m in ("biolog_jaccard", "flux_glc_internal", "flux_glc_exchange")
               for a in METHOD for n in NULLS)
    na = aa["s16_fl_excl"]["flux_glc_internal"].get("n", 0)
    L.append(f"Without the archaea the conclusions are unchanged "
             if bsig == allsig else "Without the archaea the conclusions change ")
    L[-1] += (f"(full-length 16S {f2(ab['s16_fl_excl']['flux_glc_internal']['median'])} against "
              f"{f2(ab['null_family']['flux_glc_internal']['median'])} on fluxes), and the "
              f"{n_arch_ok} scoreable archaea, too few to test, give "
              + (f"{f2(aa['s16_fl_excl']['flux_glc_internal']['median'])} for full-length 16S"
                 if na else "no full-length 16S flux cell") + ".")
    # identity control
    if idc:
        L.append(f"Rebuilt from scratch, {idc['n_identical']} of {idc['n']} models of the identity "
                 "control reproduce the main run's record exactly (reaction sets, gapfill "
                 "solution and sinks, ATP and Biolog vectors, growth on glucose).")
    ng = meta["nontest_growth"]
    fa = S["family_agreement"]
    con = open(os.path.join(os.path.dirname(__file__), "..", "paper_draft_construction.tex")).read()
    for k, v in (("NONTESTPOS", num(ng["n_positive_on_all"])), ("NONTESTN", num(ng["n_models"])),
                 ("FAMSAME", "all" if fa["n_same_call_at_0.05"] == fa["n_tests_compared"]
                  else str(fa["n_same_call_at_0.05"]))):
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
        "$n$ counts scored organisms; gated arm models and abstentions are excluded and counted.\n"
        "Exchange: Ruzicka similarity of the glucose exchange fluxes; ATP: Jaccard of the "
        "genome-scale ATP-positive media sets; FVA: Jaccard of the reactions whose 95\\% "
        "flux range on glucose excludes zero; Rxn: Jaccard of the final reaction sets; "
        "F1: PGFam F1 of the arm's references against the source genome.}\n"
        "\\label{tab:gemflux}\n\\footnotesize\n\\setlength{\\tabcolsep}{3.5pt}\n"
        "\\begin{tabular}{lrrrccccccc}\n\\toprule\n"
        "Arm & $n$ & Gated & Abst. & Biolog Jaccard & Flux Ruzicka & Exchange & ATP & FVA & "
        "Rxn & F1 \\\\\n\\midrule\n" + body + "\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    open(os.path.join(args.run, "paper_table.tex"), "w").write(tab)
    fig = (
        "\\begin{figure}[h!]\n\\centering\n"
        "\\includegraphics[width=\\linewidth]{images/prfba/F17_gem_flux.pdf}\n"
        "\\caption{" + ("Metabolic models built from the probabilistic genomes agree with the "
                         "true genome's model more than baseline genomes do.\n" if allsig else
                         "Agreement of each arm's metabolic model with the true genome's model.\n")
        + 
        f"(A) Jaccard of the growth-positive sets over {meta['n_biolog_scored_media']} Biolog "
        "media, (B) signed Ruzicka similarity of the glucose pFBA fluxes; each point is one "
        "organism, with the median (open marker) and interquartile range (bar).\n"
        "(C) Growth-set agreement against the PGFam F1 of the arm's references, one point per "
        "organism and arm.}\n\\label{fig:gemflux}\n\\end{figure}\n")
    open(os.path.join(args.run, "paper_figure.tex"), "w").write(fig)
    print("\n".join(L))


if __name__ == "__main__":
    main()
