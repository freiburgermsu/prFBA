#!/usr/bin/env python
"""One row per panel-10k truth model: gate ATP, gapfilled reactions, growth. -> data/extent.tsv, data/extent.json"""
import json, os, statistics as st
from multiprocessing import Pool
P = '../data/panel10k/models/'
def f(u):
    try: r = json.load(open(P + u + '.json'))
    except FileNotFoundError: return u, None
    if r['status'] != 'ok': return u, None
    R = r['record']; s = R['sanity_gate']; g = set(R['gapfill']['new_rxn'])
    return u, (r['template'], s['empty_atp'], s['empty_biomass'], R['gapfill']['n_new_rxn'], len(R['gapfill']['reversed_applied']), R['growth']['glucose'], int('rxn00362_c' in g), int(s['pass']))
if __name__ == '__main__':
    U = sorted(json.load(open('../data/panel10k/units_truth.json')))
    with Pool(8) as p: rows = p.map(f, U, chunksize=50)
    ok = [(u, *x) for u, x in rows if x]; print(len(U), len(ok))
    with open('data/extent.tsv', 'w') as fh:
        fh.write('unit\ttemplate\tempty_atp\tempty_biomass\tn_new\tn_reversed\tgrowth_glucose\thas_rxn00362\tpass\n'); [fh.write('\t'.join(map(str, r)) + '\n') for r in ok]
    s = sorted(ok, key=lambda r: (r[4], r[0])); n = len(s); D = []
    for i in range(10):
        q = s[i * n // 10:(i + 1) * n // 10]; D.append(dict(lo=q[0][4], hi=q[-1][4], n=len(q), gated=sum(not r[8] for r in q)))
    T = {t: dict(n=sum(r[1] == t for r in ok), gated=sum(r[1] == t and not r[8] for r in ok)) for t in ('gramneg', 'grampos', 'archaea')}
    out = dict(n=n, gated=sum(not r[8] for r in ok), atp_1000=sum(r[2] >= 999.99 for r in ok), biomass=sum(r[3] > 1e-6 for r in ok), deciles=D, templates=T, median_growth=dict(gated=st.median(r[6] for r in ok if not r[8]), passing=st.median(r[6] for r in ok if r[8])))
    json.dump(out, open('data/extent.json', 'w'), indent=1); print(json.dumps(out))
