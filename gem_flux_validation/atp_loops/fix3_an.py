#!/usr/bin/env python
"""Arm A8 (fix 1 + 2 + tolerance) against A1 / A7 and the panel. -> data/fix3.json"""
import json, glob, os, statistics as st
G = set(json.load(open('data/sample.json'))['gated']); rows = []
def ruz(a, b):
    k = set(a) | set(b); n = d = 0
    for x in k:
        p, q = a.get(x, 0), b.get(x, 0); s = p * q > 0; n += min(abs(p), abs(q)) if s else 0; d += max(abs(p), abs(q)) if p * q >= 0 else abs(p) + abs(q)
    return n / d if d else None
for f in sorted(glob.glob('data/arms/A8_fix3/*.json')):
    u = os.path.basename(f)[:-5]; lim = f'data/arms/A8_limit/{u}.json'; r = json.load(open(lim if os.path.exists(lim) else f)); a = json.load(open(f'data/arms/A1/{u}.json')); f7 = f'data/arms/A7_core/{u}.json'; a7 = json.load(open(f7)) if os.path.exists(f7) else a
    b = json.load(open(f'../data/panel10k/models/{u}.json'))['record']
    if r['status'] != 'ok': rows.append(dict(u=u, err=r['error'])); continue
    R = r['record']; A = a.get('record') or {}; S = a7.get('record') or {}
    rows.append(dict(u=u, err=None, gated=u in G, lost=u in open('data/units_fail_A1.txt').read(), b1=A['gapfill']['prefilter'][0]['n_blocked'] if A else None, b8=R['gapfill']['prefilter'][0]['n_blocked'], atp=R['sanity_gate']['empty_atp'], g1=S['growth']['glucose'] if S else None, g8=R['growth']['glucose'], gp=b['growth']['glucose'], t1=A['t']['gapfill'] if A else None, t8=R['t']['gapfill'], outcome=(R['gapfill'].get('resolve_log') or {}).get('outcome'), retries=(R['gapfill'].get('resolve_log') or {}).get('retries'), new8=R['gapfill']['n_new_rxn'], agree7=ruz(R['pfba']['glucose']['internal'], S['pfba']['glucose']['internal']) if S and 'glucose' in R['pfba'] and 'glucose' in S['pfba'] else None))
json.dump(rows, open('data/fix3.json', 'w'), indent=1); ok = [r for r in rows if not r['err']]
print(len(rows), 'errors', len(rows) - len(ok), 'leaks', sum(r['atp'] > 1e-6 for r in ok), 'no growth', [r['u'] for r in ok if r['g8'] <= 1e-5])
for nm, sel in (('runaway (>2,000 blocked under fix 1)', lambda r: (r['b1'] or 0) > 2000), ('normal', lambda r: r['b1'] is not None and r['b1'] <= 2000)):
    q = [r for r in ok if sel(r)]
    if q: print(nm, len(q), 'blocked', st.median(r['b1'] for r in q), '->', st.median(r['b8'] for r in q), 'still >2000', sum(r['b8'] > 2000 for r in q), 'growth panel', round(st.median(r['gp'] for r in q), 3), 'fix1+2', round(st.median(r['g1'] or 0 for r in q), 3), '+fix3', round(st.median(r['g8'] for r in q), 3), 'agree', round(st.median(r['agree7'] for r in q if r['agree7'] is not None), 3), 'time', round(st.median(r['t1'] for r in q)), round(st.median(r['t8'] for r in q)), 'retries', sum((r['retries'] or 0) > 0 for r in q))
q = [r for r in ok if r['lost']]; print('lost under fix 1', len(q), 'outcomes', [(r['outcome'], r['retries'], r['b1'], r['b8'], round(r['g8'], 2)) for r in q])
