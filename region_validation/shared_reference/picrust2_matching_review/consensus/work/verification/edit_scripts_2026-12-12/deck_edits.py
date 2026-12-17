import sys; sys.path.insert(0, '/tmp/claude-1000/-home-freiburger-Documents-prFBA/0d5f9fac-fbf1-57cf-b710-0be7653100ff/scratchpad/fix3')
from apply import apply
E = []
# helper: magnitude-form CI
E.append(('''def _card(slide, x, y, w, h, head, body, *, head_color=INK, fill=LIGHT):''',
'''def _cons_ci_mag(v, d=3):
    """'a to b' for a {"est", "ci95"} block whose bounds share a sign, in magnitude form (for
    sentences that state the size of a gap: "trails by 0.006 (0.003 to 0.011)")."""
    lo, hi = sorted(abs(x) for x in v["ci95"])
    return f"{rd(lo, d)} to {rd(hi, d)}"


def _card(slide, x, y, w, h, head, body, *, head_color=INK, fill=LIGHT):'''))
# s16c notes (#28)
E.append(('''        f"PICRUSt2 still leads in population F1 by {rd(abs(gp['est']))} "
        f"({_cons_ci(gp)}) because the vote declines the same "''',
'''        f"PICRUSt2 still leads in population F1 by {rd(abs(fp['CV_minus_picrust2_pop']['est']))} "
        f"({_cons_ci_mag(fp['CV_minus_picrust2_pop'])}) because the vote declines the same "'''))
E.append(('''        "over the forced legacy arm, and trails PICRUSt2 by "
        f"{rd(abs(sec['CV_forced_minus_picrust2_pop']['est']))} "
        f"({_cons_ci(sec['CV_forced_minus_picrust2_pop'])}), against 0.031 for forced legacy "
        "prFBA. "''',
'''        "over the forced legacy arm, and trails PICRUSt2 by "
        f"{rd(abs(fp['CVf_minus_picrust2_pop']['est']))} "
        f"({_cons_ci_mag(fp['CVf_minus_picrust2_pop'])}), against 0.031 for the forced legacy "
        "arm (0.033 for the forced exact-tie rule). "'''))
# s16e notes (#31, #25)
E.append(('''f"{100 * h[2]['obs']:.0f}%. So the 0.5 threshold admits mid-identity families that are "
        "more often absent than present. The threshold stays (it defines the vote; Andrew's "
        "decision). A logistic calibration on (1 − id₁), cross-fitted by fold, describes those "
        f"families better: Brier {rd(a3['brier_raw']['est'], 4)} → "
        f"{rd(a3['brier_cal']['est'], 4)} ({sg(a3['brier_cal_minus_raw']['est'], 4)}, CI "
        f"{_cons_ci(a3['brier_cal_minus_raw'], 4)}); whether it would price prFBA's objective "
        "better is untested. "''',
'''f"{100 * h[2]['obs']:.0f}%. So at mid identity the 0.5 threshold admits a band of "
        "families (q 0.5–0.7) that are more often absent than present. The threshold stays (it "
        "defines the vote; Andrew's decision). A logistic calibration of q on (1 − id₁), "
        "cross-fitted by fold, lowers the Brier score over all candidate families (the "
        f"100-family sample per cell) from {rd(a3['brier_raw']['est'], 4)} to "
        f"{rd(a3['brier_cal']['est'], 4)} ({sg(a3['brier_cal_minus_raw']['est'], 4)}, CI "
        f"{_cons_ci(a3['brier_cal_minus_raw'], 4)}), most of it in the 0.865–0.945 band "
        f"({rd(a3['by_tier']['0.865-0.945']['brier_raw'], 4)} → "
        f"{rd(a3['by_tier']['0.865-0.945']['brier_cal'], 4)}); whether it would price prFBA's "
        "objective better is untested. "'''))
# s16f: tree bar, card, notes
E.append(('''    pat = C["patristic"]
    r1 = a["part2"]
    bars = [("Reaction-level vote (reaction F1)", r1["delta_Rrxn_minus_Rfam"]["est"], SEAFOAM),
            ("Tree kernel vs tuned identity (pilot only)",
             pat["delta_patristic_cv_minus_identity_cv"]["est"], MUTED),''',
'''    pat = C["patristic"]
    r1 = a["part2"]
    trf = C["fp"].get("trees")          # the tree kernel outside the pilot (clarification 14)
    bars = [("Reaction-level vote (reaction F1)", r1["delta_Rrxn_minus_Rfam"]["est"], SEAFOAM),
            ("Tree kernel vs tuned identity (outside pilot)", trf["T_minus_I"]["est"], TEAL)
            if trf else ("Tree kernel vs tuned identity (pilot only)",
                         pat["delta_patristic_cv_minus_identity_cv"]["est"], MUTED),'''))
E.append(('''    title(s, "Five refinements: real gains, all small",
          sub="Genus and redundancy: chosen on the pilot's groups, confirmed outside them")''',
'''    title(s, "Five refinements: real gains, all small",
          sub=("Genus, redundancy, tree kernel: set on the pilot's groups, confirmed outside them"
               if trf else "Genus and redundancy: chosen on the pilot's groups, confirmed outside "
               "them"))'''))
E.append(('''    n_out = C["fp"]["outside_pilot"]["distinct_answered_queries"]
    n_all = C["fp"]["all"]["distinct_answered_queries"]
    cpuh = 64 * n_out / n_all                    # the pilot's ~64 CPU-h for every answered query
    stat(s, rx, BODY_TOP + 1.8, rw, f"~{round(n_out, -3):,.0f}",
         f"local trees to test the tree kernel outside the pilot (~{cpuh:.0f} CPU-h)",
         color=MUTED, h=1.45)''',
'''    n_out = C["fp"]["outside_pilot"]["distinct_answered_queries"]
    n_all = C["fp"]["all"]["distinct_answered_queries"]
    cpuh = 64 * n_out / n_all                    # the pilot's ~64 CPU-h for every answered query
    if trf:
        stat(s, rx, BODY_TOP + 1.8, rw, sg(trf["S_minus_CV"]["est"], 4),
             f"tree weights inside the vote, cells it answers · CI {_cons_ci(trf['S_minus_CV'], 4)}",
             color=MUTED, h=1.45)
    else:
        stat(s, rx, BODY_TOP + 1.8, rw, f"~{round(n_out, -3):,.0f}",
             f"local trees to test the tree kernel outside the pilot (~{cpuh:.0f} CPU-h)",
             color=MUTED, h=1.45)'''))
E.append(('''        "cross-fitted by fold. The tree kernel was tried only on the pilot's cells, against "
        "an identity kernel re-tuned the same way on the same neighbourhoods. "''',
'''        "cross-fitted by fold. The tree kernel was tuned on the pilot's cells, against an "
        "identity kernel re-tuned the same way on the same neighbourhoods, and "
        + ("then confirmed outside the pilot's groups with both widths fixed (clarification 14; "
           "next slide). " if trf else "not yet confirmed outside them. ")'''))
E.append(('''        f"tuned the same way (τ = 0.015), {blk(pat['delta_patristic_cv_minus_identity_cv'])}. "
        "Its confirmation gate passed, but confirming it outside the pilot's groups means one "
        f"local tree per answered query there, about {round(n_out, -3):,.0f} trees "
        f"(~{cpuh:.0f} CPU-hours, no GPU path for FastTree); not launched, Andrew's call. "
        "Every F1 gain is distinguishable from zero and below a third of the 0.02 SESOI. The "
        "vote was frozen before these were tested; none is part of its reported results, and "
        "whether to adopt any of them is open."))''',
'''        f"tuned the same way (τ = 0.015), {blk(pat['delta_patristic_cv_minus_identity_cv'])}. "
        + ((f"Outside the pilot's groups ({trf['T_minus_I']['n']:,} cells, a new local tree per "
            f"query): {rd(trf['T_minus_I']['a'], 4)} against {rd(trf['T_minus_I']['b'], 4)}, "
            f"{blk(trf['T_minus_I'])}; the bar shows this. Inside the vote itself (its own "
            "neighbourhood and families, tree weights in place of identity weights, cells it "
            f"answers) it adds nothing: {blk(trf['S_minus_CV'])}, the card. ")
           if trf else "")
        + "Every extension's primary contrast is distinguishable from zero and every F1 gain over "
        "all cells is below a third of the 0.02 SESOI. The vote was frozen before these were "
        "tested; none is part of its reported results, and whether to adopt any of them is "
        "open."))'''))
# s16g (#24, #26, #27, #29, #30, plus #2/#14/#16/#21 parity with the paper)
E.append(('''    so, gem = C["stage_o"], C["gem"]
    wu, wc = so["within"]["union"]["mean_taf_mid"], so["within"]["cons"]["mean_taf_mid"]
    s = blank(prs)
    title(s, "The vote in models: less truth-absent flux only",''',
'''    so, gem = C["stage_o"], C["gem"]
    sof = C["fp"].get("stage_o") or so      # full precision: the summary's 5-dp bounds re-round
    wu, wc = so["within"]["union"]["mean_taf_mid"], so["within"]["cons"]["mean_taf_mid"]
    s = blank(prs)
    title(s, "Vote models: less truth-absent flux, no Biolog gain",'''))
E.append(('''    q1 = so["Q1_two_tier_taf_mid"]["B"]''', '''    q1 = sof["Q1_two_tier_taf_mid"]["B"]'''))
E.append(('''         "gene-family F1, V4 consensus vs V4 genome (GEM organisms)", color=SEA_TXT, h=1.45)''',
'''         "gene-family F1, V4 consensus vs V4 16S probabilistic genome (all 200 organisms)",
         color=SEA_TXT, h=1.45)'''))
E.append(('''    sa, ua = so["secondary"], so["within"]''', '''    sa, ua = sof["secondary"], sof["within"]'''))
E.append(('''    pc = gem["factorial"]["fl"]["pricing_on_cons"]
    def ci(v, d=3, k="ci95"):
        return f"{sg(v[k][0], d)} to {sg(v[k][1], d)}"''',
'''    pc = gem["factorial"]["fl"]["pricing_on_cons"]
    pv = gem["factorial"]["v4"]["pricing_on_cons"]
    def ci(v, d=3, k="ci95"):
        return f"{sg(v[k][0], d)} to {sg(v[k][1], d)}"
    def cim(v, d=3):
        return _cons_ci_mag(v, d)
    QA, QB = sof["Q1_two_tier_taf_mid"]["A"], sof["Q1_two_tier_taf_mid"]["B"]
    TA, TB = sof["Q2_tuned_taf_mid"]["A"], sof["Q2_tuned_taf_mid"]["B"]'''))
E.append(('''        "Two flux tests, declared with the vote's rule and specified before any model was built from "
        "it. Stage O: each of the objective test's 360 amplicons rebuilt with the vote's EC set in place "
        "of the union's, everything else unchanged (same harness, pins c2e31a0/21a8084). At matched "
        f"two-tier pricing, truth-absent flux falls by {rd(abs(q1['est']))} (CI {ci(q1)}) at population "
        f"weights and by {rd(abs(so['Q1_two_tier_taf_mid']['A']['est']))} in the multi-genome strata "
        f"(CI {ci(so['Q1_two_tier_taf_mid']['A'])}), four times the 0.01 SESOI; under the tuned "
        f"objective {rd(abs(so['Q2_tuned_taf_mid']['B']['est']))} and "
        f"{rd(abs(so['Q2_tuned_taf_mid']['A']['est']))}. Caveat: each model's TAF is divided by its own "
        "gene-backed flux and charges only reactions the model has that the source lacks, so it credits "
        "the vote's precision and not its recall: in the multi-genome strata the vote's models hold "
        f"{abs(sa['n_gene_backed']['A']['est']):.0f} fewer gene-backed reactions at a static precision "
        f"{sg(sa['static_precision_gb']['A']['est'])} higher, and are gapfilled with "
        f"{sa['n_gapfilled']['A']['est']:.1f} more. Pricing adds less on the vote's content (tuned − "
        f"two-tier {sg(ua['cons']['tuned_minus_two_tier']['A']['est'])} vs "
        f"{sg(ua['union']['tuned_minus_two_tier']['A']['est'])} on the union's, multi-genome strata); "
        "at population weights the vote at flat pricing is below the union under oracle pricing. "''',
'''        "Two flux tests, declared in the vote's rule before any consensus model was built and detailed "
        "in clarifications written before any of their results were scored. Stage O: each of the "
        "objective test's 360 amplicons rebuilt with the vote's EC set in place of the union's, "
        "everything else unchanged (same harness, pins c2e31a0/21a8084). At matched two-tier pricing, "
        f"truth-absent flux falls by {rd(abs(QB['est']))} (CI {cim(QB)}) at population weights and by "
        f"{rd(abs(QA['est']))} in the multi-genome strata (CI {cim(QA)}), four times Stage O's 0.01 "
        f"SESOI; under the tuned objective by {rd(abs(TB['est']))} (CI {cim(TB)}) and "
        f"{rd(abs(TA['est']))} (CI {cim(TA)}). Caveat: each model's TAF is divided by its own "
        "gene-backed flux and charges only reactions the model has that the source lacks, so it credits "
        "the vote's precision and not its recall: in the multi-genome strata the vote's models hold "
        f"{abs(sa['n_gene_backed']['A']['est']):.0f} fewer gene-backed reactions at a static precision "
        f"{sg(sa['static_precision_gb']['A']['est'])} higher, and are gapfilled with "
        f"{sa['n_gapfilled']['A']['est']:.1f} more; at population weights (single-genome selections "
        f"carry {so['pooling_weights']['B']['n1']:.3f} of the weight) they hold about as many "
        f"({sg(sa['n_gene_backed']['B']['est'], 0)}, CI {ci(sa['n_gene_backed']['B'], 0)}), at a "
        f"static precision {sg(sa['static_precision_gb']['B']['est'])} higher, and are gapfilled with "
        f"{abs(sa['n_gapfilled']['B']['est']):.1f} fewer. In the multi-genome strata pricing adds less "
        f"on the vote's content (tuned − two-tier {sg(ua['cons']['tuned_minus_two_tier']['A']['est'])} "
        f"vs {sg(ua['union']['tuned_minus_two_tier']['A']['est'])} on the union's), and the vote at "
        f"two-tier pricing ({rd(wc['two_tier/lin/G0/X100']['A'])}) is below the union under oracle "
        f"pricing ({rd(wu['oracle/lin/G0/X100']['A'])}); at population weights neither difference is "
        "distinguishable from zero. "'''))
E.append(('''        f"uncorrected) but need {vg['mean_diff']:.1f} more gapfilled reactions. Pricing the vote's "
        f"functions at q instead of 1 lowered prFBA glucose-flux agreement ({sg(pc['mean_diff'])}, "
        f"CI {ci(pc, k='mean_diff_ci')}). Reaction-level vote models: Biolog "''',
'''        f"uncorrected) but need {vg['mean_diff']:.1f} more gapfilled reactions. Pricing the vote's "
        "functions at q instead of 1 lowered the full-length 16S models' prFBA glucose-flux "
        f"agreement ({sg(pc['mean_diff'])}, CI {ci(pc, k='mean_diff_ci')}; V4 {sg(pv['mean_diff'])}, "
        f"CI {ci(pv, k='mean_diff_ci')}). Reaction-level vote models: Biolog "'''))
E.append(('''        "worse flux. Controls passed (empty scores 16/16, penalty factor exact, stored fluxes "
        "reproduced 338/338)."))''',
'''        "worse flux. Controls passed (empty scores reproduced all 20 control organisms, 16 with a "
        "scoreable truth model; penalty factor exact; stored fluxes reproduced 338/338)."))'''))
# s15_next
E.append(('''"Vote of relatives scored (post hoc)"''', '''"Vote + tree kernel scored (post hoc)"'''))
apply('/home/freiburger/Documents/prFBA/presentations/make_deck.py', E, dry=('--dry' in sys.argv))
