#!/usr/bin/env python
"""Evidence table and test summary for the template PR (14 directions). Writes
<clone>/validation/gapfill_loop_directions/{evidence.tsv,tests.json}"""
import json, glob, os, collections, statistics as st
OUT = os.path.expanduser("~/Documents/ModelSEEDTemplates-gapfill-loops/validation/gapfill_loop_directions")
os.makedirs(OUT, exist_ok=True)
N = ['rxn00362','rxn00131','rxn00940','rxn00797','rxn02154','rxn00697','rxn01375','rxn00232','rxn00007','rxn00749','rxn08166','rxn13647','rxn13648','rxn05563']
NAME = {'rxn00362':'CMP nucleosidase','rxn00131':'AMP nucleosidase','rxn00940':'NMN nucleosidase','rxn00797':'uridine nucleosidase','rxn02154':'deamido-NAD+ pyrophosphatase',
 'rxn00697':'ADP-glucose pyrophosphatase','rxn01375':'ADP-ribose pyrophosphatase','rxn00232':'acetyl-adenylate hydrolase','rxn00007':'trehalase','rxn00749':'acetaldehyde:PQQ oxidoreductase',
 'rxn08166':'L-aspartate oxidase (ubiquinone)','rxn13647':'nitrite reductase (ubiquinol)','rxn13648':'nitrite reductase (menaquinol)','rxn05563':'glucose-6-phosphate:phosphate antiport'}
R = json.load(open('data/db_v220.json'))['reactions']
L = [json.loads(l) for l in open('data/loop_census.jsonl')]
c, sole, cov = collections.Counter(), collections.Counter(), 0
for l in L:
    h = [x[0].split('_')[0] for x in l['loop'] if x[1] == '<' and x[0].split('_')[0] in N]
    cov += bool(h); c.update(h)
    if len(h) == 1: sole[h[0]] += 1
TT = json.load(open(os.path.expanduser('~/Documents/ModelSEEDTemplates-gapfill-loops/templates/v7.0/GramNegModelTemplateV7.json'))); CN = {x['id']: x['name'] for x in TT['compounds']}
TR = {r['id'][:-2]: r for r in TT['reactions'] if r['id'][:-2] in N}
def eq(r):
    side = {-1: [], 1: []}
    for x in r['templateReactionReagents']:
        i, k = x['templatecompcompound_ref'].split('/')[-1], x['coefficient']; cid, comp = i.rsplit('_', 1)
        nm = {'cpd00009': 'phosphate', 'cpd00013': 'NH4+'}.get(cid) or CN[cid]
        side[1 if k > 0 else -1].append(('' if abs(k) == 1 else '%g ' % abs(k)) + nm + ('[e]' if comp == 'e' else ''))
    return ' + '.join(side[-1]) + ' -> ' + ' + '.join(side[1])
BB = json.load(open('data/bigg_bounds.json')); BB['ADPGLC'] = {'rxn': 'rxn00697', 'bounds': {m: [(0.0, 1000.0)] for m in ('iCHOv1', 'iCN900', 'iJB785', 'iMM1415', 'RECON1')}}
def bigg(n):
    o = []
    for b, d in BB.items():
        if d.get('rxn') == n:
            v = list(d['bounds'].values()); assert all(isinstance(x, list) and x for x in v), b
            o.append('%s %d/%d' % (b, sum(all(l >= 0 for l, _ in x) for x in v), len(v)))
    return ', '.join(o) or 'none found'
with open(f'{OUT}/evidence.tsv', 'w') as fh:
    fh.write('reaction\tname\ttemplate_equation\tModelSEEDDatabase_v2.2.0_direction\tBiGG_models_forward_only_of_all_with_it\tmodels_whose_ATP_loop_runs_it_backwards_of_%d\n' % len(L))
    for n in sorted(N, key=lambda n: -c[n]):
        fh.write('\t'.join([n, NAME[n], eq(TR[n]), R[n]['reversibility'], bigg(n), str(c[n])]) + '\n')
        print('|', ' | '.join([n, NAME[n], '`%s`' % R[n]['reversibility'], bigg(n), str(c[n])]), '|')
out = {'loops': len(L), 'loops_with_one_of_14_backwards': cov}
r14 = [json.loads(l) for l in open('data/retro14.jsonl')]; err = [r for r in r14 if 'error' in r]; r14 = [r for r in r14 if 'error' not in r]
g0 = {json.loads(l)['unit']: json.loads(l)['growth0'] for l in open('data/retro.jsonl')}
fixed = [r for r in r14 if r['atp'] is not None and r['atp'] < 1e-6]
grow0 = [r for r in fixed if (g0[r['unit']] or 0) > 1e-5]; still = [r for r in grow0 if (r['growth'] or 0) > 1e-5]
out['saved_models'] = {'n': len(r14), 'errors': len(err), 'atp_zero_after_closing_14': len(fixed), 'of_those_grew_before': len(grow0), 'and_still_grow': len(still)}
def rec(arm, u):
    p = f'data/arms/{arm}/{u}.json'
    return json.load(open(p)) if os.path.exists(p) else None
def leak(r): return r['record']['sanity_gate']['empty_atp'] > 1e-6
def gr(r): return r['record']['growth']['glucose']
def pair(us, a, b):
    P = [(u, rec(a, u), rec(b, u)) for u in us]; P = [p for p in P if p[1] and p[2] and p[1]['status'] == p[2]['status'] == 'ok']
    G = [(gr(x), gr(y)) for _, x, y in P]; k = lambda r: r['record']['gapfill'].get('n_new', r['record']['gapfill'].get('n_new_rxn'))
    d = [(y - x) / x for x, y in G if x > 1e-5 and y > 1e-5]
    return {'n': len(P), 'leak_before': sum(leak(x) for _, x, _ in P), 'leak_after': sum(leak(y) for *_, y in P), 'new_leaks': [u for u, x, y in P if leak(y) and not leak(x)],
            'still_leaking': [u for u, x, y in P if leak(y) and leak(x)],
            'grow_before': sum(x > 1e-5 for x, _ in G), 'grow_after': sum(y > 1e-5 for _, y in G), 'usable_before': sum(not leak(x) and gr(x) > 1e-5 for _, x, _ in P), 'usable_after': sum(not leak(y) and gr(y) > 1e-5 for *_, y in P),
            'growth_rel_change_median': st.median(d) if d else None, 'growth_changed_over_1pct': sum(abs(x) > .01 for x in d), 'growth_up_1pct': sum(x > .01 for x in d), 'growth_down_1pct': sum(x < -.01 for x in d), 'growth_rel_change_range': [min(d), max(d)] if d else None,
            'gapfilled_before': sum((k(x) or 0) for _, x, _ in P), 'gapfilled_after': sum((k(y) or 0) for *_, y in P)}
out['paired_all_gapfiller_fixes'] = pair(open('data/units_pr14_pair.txt').read().split(), 'A8_trial', 'A10')
out['paired_archaea_all_gapfiller_fixes'] = pair(open('data/units_pr14_arch.txt').read().split(), 'A8_arch', 'A10_arch')
S = json.load(open('data/sample.json')); a9 = open('data/units_pr14_leaky.txt').read().split(); ga = set(S['gated'])
def recp(u): return f'../data/panel10k/models/{u}.json'
_r = rec
def rec(arm, u):
    if arm == 'panel': return json.load(open(recp(u))) if os.path.exists(recp(u)) else None
    return _r(arm, u)
out['original_gapfiller_leaky'] = pair([u for u in a9 if u in ga], 'panel', 'A9')
out['original_gapfiller_healthy'] = pair([u for u in a9 if u not in ga], 'panel', 'A9')
json.dump(out, open('data/pr14_tests.json', 'w'), indent=1); print(json.dumps(out, indent=1))
