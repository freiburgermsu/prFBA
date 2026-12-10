#!/usr/bin/env python
"""Paper/deck numbers for the GEM flux validation, computed from score.py's summary.json so
nothing is transcribed by hand. Writes <run>/table_gemflux.tex (the manuscript table body) and
<run>/numbers.json (every number the text quotes), and prints both."""
import argparse
import json
import os

ARMS = [("s16_fl_excl", "Full-length 16S, self-excluded"), ("s16_v4_excl", "V4, self-excluded"),
        ("mag_c100_excl", "MAG 100\\%, ANI-95 excluded"), ("mag_c50_excl", "MAG 50\\%, ANI-95 excluded"),
        ("s16_fl_incl", "Full-length 16S, self-included"), ("s16_v4_incl", "V4, self-included"),
        ("null_family", "Baseline: same family, other genus"),
        ("null_template", "Baseline: same template, other phylum")]
COLS = ["biolog_jaccard", "flux_glc_internal", "flux_glc_exchange", "atp_gs_jaccard",
        "atp_core_jaccard", "atp_core_spearman", "fva_required_jaccard", "rxn_jaccard_final",
        "pgfam_f1", "biolog_mcc", "biolog_sensitivity", "biolog_precision",
        "growth_glc_log2", "growth_biolog_abslog2_mean", "growth_biolog_log2_mean",
        "flux_biolog_internal_mean", "flux_complete_internal", "gapfill_new"]


def f3(x):
    return "--" if x is None else "%.3f" % x


def f2(x):
    return "--" if x is None else "%.2f" % x


# the manuscript table: short labels under group rows, two decimals, intervals in small type
TEX_GROUPS = [("Source excluded (16S: every hit at identity $\\geq 0.987$; MAGs: every genome within 95 ANI)",
               [("s16_fl_excl", "Full-length 16S"), ("s16_v4_excl", "V4"),
                ("mag_c100_excl", "MAG 100\\%"), ("mag_c50_excl", "MAG 50\\%")]),
              ("Source included", [("s16_fl_incl", "Full-length 16S"), ("s16_v4_incl", "V4")]),
              ("Baselines", [("null_family", "Same family"), ("null_template", "Other phylum")])]
TEX_NCOL = 11


def med_ci(d):
    if not d or not d.get("n"):
        return "--"
    ci = d.get("median_ci")
    if ci:
        return "%s {\\scriptsize[%s, %s]}" % (f2(d["median"]), f2(ci[0]), f2(ci[1]))
    return f2(d["median"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=os.path.join(os.path.dirname(__file__), "..", "data", "main"))
    args = ap.parse_args()
    S = json.load(open(os.path.join(args.run, "summary.json")))
    rows, nums = [], {"meta": S["meta"], "arms": {}, "paired": {}, "prfba_weighting": {},
                      "f1_spearman": S["f1_spearman"], "by_n": {}}
    for arm, label in ARMS:
        a = S["arms"][arm]
        m = a["metrics"]
        nums["arms"][arm] = {
            "n_cells": a["n_cells"], "n_ok": a["n_ok"], "n_gated": a["n_gated"],
            "n_abstained": a["n_abstained"], "n_same_model_as_truth": a["n_same_model_as_truth"],
            "abstain_reasons": a.get("abstain_reasons"),
            "n_pgfam_pred_empty": a.get("n_pgfam_pred_empty"),
            **{c: {k: m.get(c, {}).get(k) for k in ("n", "median", "median_ci", "mean",
                                                     "mean_ci", "q1", "q3")} for c in COLS}}
    for gi, (glabel, members) in enumerate(TEX_GROUPS):
        if gi:
            rows.append("\\addlinespace")
        rows.append("\\multicolumn{%d}{l}{\\textit{%s}} \\\\" % (TEX_NCOL, glabel))
        for arm, label in members:
            a = S["arms"][arm]
            m = a["metrics"]
            cells = ["\\quad " + label, "%d" % a["n_ok"], "%d" % a["n_gated"],
                     "%d" % a["n_abstained"],
                     med_ci(m.get("biolog_jaccard")), med_ci(m.get("flux_glc_internal")),
                     f2((m.get("flux_glc_exchange") or {}).get("median")),
                     f2((m.get("atp_gs_jaccard") or {}).get("median")),
                     f2((m.get("fva_required_jaccard") or {}).get("median")),
                     f2((m.get("rxn_jaccard_final") or {}).get("median")),
                     f2((m.get("pgfam_f1") or {}).get("median"))]
            rows.append(" & ".join(cells) + " \\\\")
    nums["paired"] = S["paired"]
    nums["prfba_weighting"] = S["prfba_weighting"]
    nums["by_n"] = S["by_n"]
    nums["arms_bacteria"] = S["arms_bacteria"]
    nums["arms_archaea"] = S["arms_archaea"]
    nums["paired_bacteria"] = S["paired_bacteria"]
    nums["f1_spearman_pooled"] = S["f1_spearman_pooled"]
    nums["f1_spearman_pooled_excl_and_nulls"] = S["f1_spearman_pooled_excl_and_nulls"]
    # truth model's own Biolog and gapfill profile (for the text)
    nums["truth_profile"] = S.get("truth_profile")
    tex = "\n".join(rows) + "\n"
    open(os.path.join(args.run, "table_gemflux.tex"), "w").write(tex)
    json.dump(nums, open(os.path.join(args.run, "numbers.json"), "w"), indent=1)
    print(tex)
    print(json.dumps(S["meta"], indent=1))
    for k, v in S["paired"].items():
        print(k, {x: (round(v[x], 4) if isinstance(v.get(x), float) else v.get(x))
                  for x in ("n", "median_diff", "mean_diff", "mean_diff_ci", "wilcoxon_p", "q_bh",
                            "frac_a_better", "frac_tie")})
    for arm, v in S["prfba_weighting"].items():
        print("prfba_weighting", arm, {k: (x.get("n"), x.get("median"), x.get("mean"), x.get("mean_ci"))
                                       if isinstance(x, dict) else x for k, x in v.items()})


if __name__ == "__main__":
    main()
