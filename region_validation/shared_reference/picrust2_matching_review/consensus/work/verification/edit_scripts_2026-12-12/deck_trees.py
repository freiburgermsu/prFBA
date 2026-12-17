import sys; sys.path.insert(0, '/tmp/claude-1000/-home-freiburger-Documents-prFBA/0d5f9fac-fbf1-57cf-b710-0be7653100ff/scratchpad/fix3')
from apply import apply
NEW = '''def s16f2_vote_trees(prs, D):
    """The tree kernel outside the pilot (clarification 14): where it helps, and inside the vote."""
    from pptx.enum.dml import MSO_LINE_DASH_STYLE
    C = D["cons"]
    tr, f = C["trees"], C["fp"]["trees"]
    pr, sc = tr["primary"], tr["secondary"]
    bt, ph = f["by_tier"], f["posthoc"]
    nb = bt["<0.865"]["n"]
    bars = [(f"Below the family floor (vote abstains; {nb:,} cells)", bt["<0.865"]["est"], SEAFOAM),
            (f"Identity 0.865–0.945 ({bt['0.865-0.945']['n']:,})", bt["0.865-0.945"]["est"], TEAL),
            (f"Identity ≥ 0.945 ({bt['>=0.945']['n']:,})", bt[">=0.945"]["est"], TEAL),
            (f"Inside the vote, cells it answers ({f['S_minus_CV']['n']:,})",
             f["S_minus_CV"]["est"], MUTED)]
    s = blank(prs)
    title(s, "The tree kernel helps only where the vote abstains",
          sub=f"Patristic vs identity kernel · {pr['n_cells']:,} cells outside the pilot · "
              f"{tr['trees_meta']['built'] - tr['n_ctl_trees']:,} new local trees")
    ch = hbar(s, M - 0.1, BODY_TOP, 8.4, 4.6, [b[0] for b in bars], [b[1] for b in bars],
              colors=[b[2] for b in bars], fmt="+0.0000", vmin=-0.005, vmax=0.02, gap=55,
              axis=True)
    va = ch.value_axis
    va.major_unit = 0.005
    va.tick_labels.number_format, va.tick_labels.number_format_is_linked = "0.000", False
    va.has_major_gridlines = True
    gl = va.major_gridlines.format.line
    gl.color.rgb, gl.width, gl.dash_style = MUTED, Pt(1), MSO_LINE_DASH_STYLE.DASH
    chart_title(ch, "ΔEC F1, tree − identity weights (axis ends at the SESOI, 0.02)")
    rx = 9.3
    rw = W - M - rx
    stat(s, rx, BODY_TOP + 0.2, rw, sg(f["T_minus_I"]["est"], 4),
         f"all cells · CI {_cons_ci(f['T_minus_I'], 4)} · confirms the pilot", color=SEA_TXT,
         h=1.45)
    b2, b3 = ph["below_floor_T_minus_picrust2"], ph["below_floor_T_minus_CV_forced"]
    stat(s, rx, BODY_TOP + 1.8, rw, f"{rd(b2['a'])} vs {rd(b2['b'])}",
         f"tree vote vs PICRUSt2 below the floor (forced vote {rd(b3['b'])}) · post hoc",
         color=AMBER_TXT, h=1.45)
    tf = takeaway(s, "Adds below the floor; nothing inside the vote", M, BODY_TOP + 4.85,
                  W - 2 * M, h=0.5)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, f"EC F1 · cluster bootstrap, {pr['n_groups']:,} groups · τd = {tr['tau_d']}, "
              f"τ = {tr['tau_i']} fixed from the pilot · folds 1–4 · clarification 14")
    def blk(v, d=4):
        return f"{sg(v['est'], d)} ({_cons_ci(v, d)})"
    c = tr["controls"]
    st = pr["status_cells"]
    ss = sc["status_cells"]
    notes(s, (
        "Clarification 14 of the consensus rule, written after Andrew's go-ahead and before any "
        "tree outside the pilot was built. One local FastTree tree (-nt -gtr -gamma, the pilot's "
        "binary and alignment) per query outside the pilot's groups, on the pilot's own "
        "neighbourhoods: EC numbers, the first 100 hits passing the reliability gate, one per "
        "genome, no family floor. Patristic weights exp(−(d − dmin)/τd) at the pilot's τd = "
        f"{tr['tau_d']}, against identity weights at the pilot's τ = {tr['tau_i']}; both fixed "
        "before the run. "
        f"Primary: {rd(f['T_minus_I']['a'], 4)} against {rd(f['T_minus_I']['b'], 4)}, "
        f"{blk(f['T_minus_I'])} over {pr['n_cells']:,} cells ({st['tree']:,} with a tree; "
        f"{st.get('lt3', 0)} cells with fewer than 3 neighbours copy their union under both "
        f"kernels); against identity at τ = 0.02 {blk(f['T_minus_C'])}. Confirmed. Each kernel's "
        "grid outside the pilot peaks at the pilot's width. "
        f"By rank-1 identity: below the family floor {blk(bt['<0.865'])}, 0.865–0.945 "
        f"{blk(bt['0.865-0.945'])}, ≥ 0.945 {blk(bt['>=0.945'])}. The prediction differs from the "
        f"identity kernel's on {100 * pr['share_cells_T_differs_I']:.0f}% of cells. "
        "Secondary (what adoption into the vote would mean): tree weights in place of identity "
        "weights inside the vote's own neighbourhood and families, τd re-chosen on the pilot's "
        f"answered cells ({sc['selection_pilot_cells']['pick']}), on the {f['S_minus_CV']['n']:,} "
        f"answered cells outside the pilot: {blk(f['S_minus_CV'])}, not captured; against an "
        f"identity kernel re-tuned the same way {blk(f['S_minus_SI'])}. "
        f"{100 * ss['tip_missing'] / f['S_minus_CV']['n']:.0f}% of those cells have a vote "
        "neighbour missing from the local tree and keep the vote's prediction. "
        "Post hoc, descriptive (chosen after these results were read): below the floor the "
        f"tree vote scores {rd(b2['a'])} against PICRUSt2's {rd(b2['b'])} ({blk(b2, 3)}) and the "
        f"forced vote's {rd(b3['b'])} ({blk(b3, 3)}); part of that lead over the forced vote is "
        "unit and neighbourhood, since the identity kernel on the same neighbourhoods already "
        f"leads it by {blk(ph['below_floor_I_minus_CV_forced'], 3)}. Over all cells, forced to "
        f"answer, the tree vote scores {rd(ph['all_T_minus_picrust2']['a'])} against PICRUSt2's "
        f"{rd(ph['all_T_minus_picrust2']['b'])} ({blk(ph['all_T_minus_picrust2'])}), within the "
        "SESOI; it is an EC-number vote, so it yields no gene-associated genome. On the vote's "
        "answered cells the same neighbourhoods at identity weights already score "
        f"{blk(ph['answered_I_minus_CV'])} above the vote, of which the EC unit is "
        f"{blk(ph['answered_CV_ec_minus_CV'])}. "
        f"Controls passed: the vote recomputed equals the stored vote ({c['c1_cv_mismatch_outside']} "
        f"mismatches); pilot neighbourhoods rebuilt {c['c2_pilot_hoods_equal'][0]:,}/"
        f"{c['c2_pilot_hoods_equal'][1]:,}; {c['control3_rebuilt_pilot_trees']['equal']} of "
        f"{c['control3_rebuilt_pilot_trees']['n']} rebuilt pilot trees give identical distances; "
        "distance code equals Bio.Phylo to 3e-16. Compute: FastTree has no GPU path; 12 workers "
        "on FM's CPU, about 3.5 hours (TF saturated, poplar under the weekend exception). "
        "Source: consensus/work/trees (summary.json, cells.csv.gz, posthoc_paired.json)."))
    return s


def s16g_vote_flux(prs, D):'''
E = [('''def s16g_vote_flux(prs, D):''', NEW),
     ('''                   s16e_vote_calibration, s16f_vote_extensions)
    if D["cons"] is None:''',
      '''                   s16e_vote_calibration, s16f_vote_extensions, s16f2_vote_trees)
    if D["cons"] is None:'''),
     ('''               s16f_vote_extensions, s14_depth, s14b_rule,''',
      '''               s16f_vote_extensions, s16f2_vote_trees, s14_depth, s14b_rule,'''),
     ('''        if fn is s16g_vote_flux and (D["cons"] is None or not D["cons"].get("gem")''',
      '''        if fn is s16f2_vote_trees and (D["cons"] is None or not D["cons"].get("trees")):
            continue
        if fn is s16g_vote_flux and (D["cons"] is None or not D["cons"].get("gem")''')]
apply('/home/freiburger/Documents/prFBA/presentations/make_deck.py', E)
