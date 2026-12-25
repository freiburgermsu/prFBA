#!/usr/bin/env python
"""Does the gradient on slide 9 survive the fixed gapfiller? 150 random panel organisms: score each
arm model against its truth with the panel's own score.score_cell, panel builds vs rebuilds with fix 1 (arm A1), plus fix 2 (arm A7) where A1 failed.
Writes data/headline.json."""
import json, os, sys, statistics as st, random
sys.path.insert(0, '../scripts'); import score as S
H = json.load(open('data/headline_sample.json')); P = '../data/panel10k/models/'
TAG = sys.argv[1] if len(sys.argv) > 1 else ''    # 'trial' = all three fixes on every model
DIRS = ('A8_trial',) if TAG == 'trial' else ('A7_headline', 'A7_core', 'A1_headline', 'A1')   # A7 = A1 + fix 2, built only where A1 failed
ARMS = ['s16_fl_incl', 's16_fl_excl', 's16_v4_excl', 's16_fl_fmask']
def load(u, which):
    ps = [P + u + '.json'] if which == 'A0' else [f'data/arms/{d}/{u}.json' for d in DIRS]
    for p in ps:
        if os.path.exists(p):
            r = json.load(open(p)); return r['record'] if r['status'] == 'ok' else 'error'
    return None
def boot(d, n=4000):
    rng = random.Random(1729); m = sorted(st.mean(rng.choices(d, k=len(d))) for _ in range(n)); return [round(m[int(.025 * n)], 6), round(m[int(.975 * n)], 6)]
out = {}; cells = []
stat = {w: {} for w in ('A0', 'A1')}
for g, a in H['organisms'].items():
    tr = {w: load(a['truth'], w) for w in stat}
    if tr['A1'] is None: continue
    c = dict(g=g)
    for w in stat:
        t = tr[w]; okt = isinstance(t, dict) and S.model_gates(t)[0]; c['truth_' + w] = 'ok' if okt else 'error' if t == 'error' else 'gated:' + str(S.model_gates(t)[1])
        for arm in ARMS:
            if arm not in a: continue
            p = load(a[arm], w)
            if p is None: c[f'{arm}_{w}'] = 'missing'; continue
            if p == 'error': c[f'{arm}_{w}'] = 'error'; continue
            ok, why = S.model_gates(p)
            c[f'{arm}_{w}'] = 'truth' if not okt else 'gated:' + why if not ok else S.score_cell(t, p, {}, {})['flux_glc_internal']
    cells.append(c)
num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)
out['n_org'] = len(cells); out['truth'] = {w: {k: sum(c['truth_' + w] == k for c in cells) for k in {c['truth_' + w] for c in cells}} for w in stat}
for arm in ARMS:
    v0 = [c[arm + '_A0'] for c in cells if num(c.get(arm + '_A0'))]; v1 = [c[arm + '_A1'] for c in cells if num(c.get(arm + '_A1'))]
    both = [(c[arm + '_A0'], c[arm + '_A1']) for c in cells if num(c.get(arm + '_A0')) and num(c.get(arm + '_A1'))]
    resc = [c[arm + '_A1'] for c in cells if c['truth_A0'] != 'ok' and num(c.get(arm + '_A1'))]
    newv = [c[arm + '_A1'] for c in cells if not num(c.get(arm + '_A0')) and num(c.get(arm + '_A1'))]   # scored only after the rebuild
    d = [b - a for a, b in both]
    out[arm] = dict(n0=len(v0), mean0=round(st.mean(v0), 6), n1=len(v1), mean1=round(st.mean(v1), 6), n_both=len(both), both0=round(st.mean([x[0] for x in both]), 6), both1=round(st.mean([x[1] for x in both]), 6), diff=round(st.mean(d), 6), diff_ci=boot(d), rescued_n=len(resc), rescued_mean=round(st.mean(resc), 6) if resc else None, new_n=len(newv), new_mean=round(st.mean(newv), 6) if newv else None, gated0=sum(str(c.get(arm + '_A0')).startswith('gated') for c in cells), gated1=sum(str(c.get(arm + '_A1')).startswith('gated') for c in cells), missing1=sum(c.get(arm + '_A1') == 'missing' for c in cells), error1=sum(c.get(arm + '_A1') == 'error' for c in cells))
# paired contrasts within organism, all four arms scored
for w in stat:
    full = [c for c in cells if all(num(c.get(f'{a}_{w}')) for a in ARMS)]
    out['common_' + w] = dict(n=len(full), **{a: round(st.mean(c[f'{a}_{w}'] for c in full), 6) for a in ARMS}) if full else None
# the gradient itself, on organisms scored in both arms under both builds: does the gap to 'source kept' change?
out['gap'] = {}
for hi, lo in (('s16_fl_incl', 's16_fl_excl'), ('s16_fl_incl', 's16_fl_fmask'), ('s16_fl_excl', 's16_fl_fmask'), ('s16_fl_excl', 's16_v4_excl')):
    f = [c for c in cells if all(num(c.get(f'{a}_{w}')) for a in (hi, lo) for w in stat)]
    g0 = [c[hi + '_A0'] - c[lo + '_A0'] for c in f]; g1 = [c[hi + '_A1'] - c[lo + '_A1'] for c in f]; d = [y - x for x, y in zip(g0, g1)]
    out['gap'][f'{hi}-{lo}'] = dict(n=len(f), gap0=round(st.mean(g0), 6), gap0_ci=boot(g0), gap1=round(st.mean(g1), 6), gap1_ci=boot(g1), change=round(st.mean(d), 6), change_ci=boot(d))
f = [c for c in cells if all(num(c.get(f'{a}_{w}')) for a in ARMS for w in stat)]
out['common_both'] = dict(n=len(f), **{f'{a}_{w}': round(st.mean(c[f'{a}_{w}'] for c in f), 6) for a in ARMS for w in stat})
json.dump(dict(out=out, cells=cells), open(f"data/headline{'_' + TAG if TAG else ''}.json", 'w'), indent=1)
for k, v in out.items(): print(k, v)
