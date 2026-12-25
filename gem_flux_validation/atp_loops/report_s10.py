# executed by report_vars.py: page-1 texts of December 23 and section S10
N9, C9, PR9, FR9, Q9 = J('nine_tests.json'), J('nine_census.json'), J('pfba_reverse.json'), J('cytc_routes.json'), J('tetra_tests.json')
n14, nall = PR9['glucose']['any_of_14'], PR9['models']; g1 = lambda x, d=1: ('0%' if abs(100 * x) < 0.5 * 10 ** -d else f'{100 * x:+.{d}f}%')
def r10(lab, t, a='without', b='with'):
    g, m = t['glucose'], t['complete']; return [lab, t['n'], f"{t['leak'][0]} → {t['leak'][1]}", f"{g['grow'][1]} of {t['n']}", f"{g1(g['median'])} ({g1(g['range'][0], 0)} to {g1(g['range'][1], 0)})", f"{g1(m['median'])} ({g1(m['range'][0], 0)} to {g1(m['range'][1], 0)})"]
rows10 = [r10('All truth models that depended on the nine', N9['split_dependent_14_vs_23']), r10('Random 40 of the 189 that only grew slower without them', N9['split_slower_14_vs_23']), r10('Random others', N9['split_random_14_vs_23']), r10('Bacteria tested for pull request 22', N9['bacteria_corrected']), r10('Archaea tested for pull request 22', N9['archaea_corrected']),
          r10('Leaky models, panel gapfiller', N9['leaky_original_gapfiller']), r10('Healthy models, panel gapfiller', N9['healthy_original_gapfiller'])]
P25 = Q9['pairs']['23_vs_25']; QC = Q9['census']; bk = lambda a, x='rxn48586', m='glucose': Q9['back'][f'{a}|{m}'][x]
dep9 = C9['nine']['lose_growth_on_any_medium']; rev146 = C9['per_reaction']['rxn00146']['pfba_glucose_fwd_rev'][1]
