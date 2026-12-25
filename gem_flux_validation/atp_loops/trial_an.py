#!/usr/bin/env python
"""All three fixes (arm A8) on the 685 models behind 150 random organisms: usable share against the panel's own builds. -> data/trial.json"""
import json, os, statistics as st, collections
P = '../data/panel10k/models/'; U = open('data/units_headline.txt').read().split(); out = {}
def cls(r):
    if r['status'] != 'ok': return 'error'
    R = r['record']; leak = R['sanity_gate']['empty_atp'] > 1e-6; grow = R['growth']['glucose'] > 1e-5
    return 'leak' if leak else 'usable' if grow else 'nogrow'
T = {u: json.load(open(f'data/arms/A8_trial/{u}.json')) for u in U if os.path.exists(f'data/arms/A8_trial/{u}.json')}
B = {u: json.load(open(P + u + '.json')) for u in T if os.path.exists(P + u + '.json')}   # the panel did not build the arms of an organism whose truth leaked
out['n'] = len(T); out['panel_built'] = len(B); out['trial'] = collections.Counter(cls(r) for r in T.values()); out['panel'] = collections.Counter(cls(r) for r in B.values())
out['bad'] = {u: [cls(r), r.get('error', '')[:200], (r.get('record') or {}).get('gapfill', {}).get('error')] for u, r in T.items() if cls(r) != 'usable'}
ok = [r for r in T.values() if r['status'] == 'ok']; nb = [r['record']['gapfill']['prefilter'][0]['n_blocked'] or 0 for r in ok]
out['blocked_median'] = st.median(nb); out['blocked_over_2000'] = sum(x > 2000 for x in nb); out['blocked_max'] = max(nb)
out['t_gapfill'] = st.median(r['record']['t']['gapfill'] for r in ok); out['t_total_mean'] = st.mean(r['t_total'] for r in ok)
RL = [r['record']['gapfill'].get('resolve_log') or {} for r in ok]
out['outcome'] = collections.Counter(x.get('outcome', 'none') for x in RL); out['soft'] = collections.Counter(o[0] for x in RL for o in x.get('soft_exceeded', []) if str(x.get('outcome', '')).startswith('kept'))
out['soft_ratio'] = sorted(round(o[1] / o[2], 2) for x in RL for o in x.get('soft_exceeded', []) if str(x.get('outcome', '')).startswith('kept') and o[2])
# the same units under fix 1 (+2)
def f12(u):
    for d in ('A7_headline', 'A7_core', 'A1_headline', 'A1'):
        if os.path.exists(f'data/arms/{d}/{u}.json'): return json.load(open(f'data/arms/{d}/{u}.json'))
q = [f12(u) for u in T]; q = [r for r in q if r and r['status'] == 'ok']; n1 = [r['record']['gapfill']['prefilter'][0]['n_blocked'] or 0 for r in q]
out['f12_blocked_over_2000'] = sum(x > 2000 for x in n1); out['f12_n'] = len(q); out['f12_t_gapfill'] = st.median(r['record']['t']['gapfill'] for r in q)
json.dump(out, open('data/trial.json', 'w'), indent=1); print(json.dumps(out, indent=1))
