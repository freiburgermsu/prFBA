#!/usr/bin/env python
"""Compare rebuild arms with the panel's own models (A0), paired by unit. Writes data/arms_summary.json."""
import json, os, statistics as st, collections, glob
P = '../data/panel10k/models/'
S = json.load(open('data/sample.json')); GATED = set(S['gated'])
def rec(p):
    r = json.load(open(p)); return r['record'] if r['status'] == 'ok' else {'_err': r.get('error')}
def ruz(a, b):
    k = set(a) | set(b); num = sum(min(abs(a.get(x, 0)), abs(b.get(x, 0))) for x in k if a.get(x, 0) * b.get(x, 0) > 0); den = sum(max(abs(a.get(x, 0)), abs(b.get(x, 0))) if a.get(x, 0) * b.get(x, 0) >= 0 else abs(a.get(x, 0)) + abs(b.get(x, 0)) for x in k)
    return num / den if den else None
def bio(r): return {k for p in r['biolog'].values() for k, v in p.items() if v > 1e-5}
def summ(units, arm):
    out = collections.OrderedDict(); rows = []
    for u in units:
        f = f'data/arms/{arm}/{u}.json'
        if not os.path.exists(f): continue
        r = rec(f)
        if '_err' in r: rows.append(dict(u=u, err=r['_err'])); continue
        b = rec(P + u + '.json'); g = r['gapfill']; pf = g.get('prefilter') or [{}]
        rows.append(dict(u=u, err=None, gferr=g['error'], atp=r['sanity_gate']['empty_atp'], bioe=r['sanity_gate']['empty_biomass'], glc=r['growth']['glucose'], glc0=b['growth']['glucose'], new=g['n_new_rxn'], new0=b['gapfill']['n_new_rxn'],
            blocked=pf[0].get('n_blocked'), blocked_draft=pf[0].get('n_draft'), atpm=pf[0].get('atpm'), only=len(g.get('draft_closed_in_gapfiller_only') or []), ncalls=len(pf),
            shared=len(set(g['new_rxn']) & set(b['gapfill']['new_rxn'])), biolog=len(bio(r)), biolog0=len(bio(b)), bj=(len(bio(r) & bio(b)) / len(bio(r) | bio(b))) if (bio(r) | bio(b)) else None,
            ruz=ruz(r['pfba']['glucose']['internal'], b['pfba']['glucose']['internal']) if 'glucose' in r['pfba'] and 'glucose' in b['pfba'] else None, t=r['t'].get('gapfill')))
    ok = [r for r in rows if not r['err']]
    if not ok: return None, rows
    md = lambda k: round(st.median([r[k] for r in ok if r[k] is not None]), 4)
    out.update(n=len(rows), build_err=len(rows) - len(ok), leak=sum(r['atp'] > 1e-6 or r['bioe'] > 1e-6 for r in ok), gapfill_err=sum(bool(r['gferr']) for r in ok), grows=sum(r['glc'] > 1e-5 for r in ok), usable=sum(r['glc'] > 1e-5 and r['atp'] <= 1e-6 and r['bioe'] <= 1e-6 and not r['gferr'] for r in ok),
        glc=md('glc'), glc0=md('glc0'), new=md('new'), new0=md('new0'), shared=md('shared'), blocked=md('blocked'), atpm_blocked=sum(bool(r['atpm']) for r in ok), draft_blocked_any=sum((r['blocked_draft'] or 0) > 0 for r in ok), closed_only_any=sum(r['only'] > 0 for r in ok), biolog=md('biolog'), biolog0=md('biolog0'), biolog_jacc=md('bj') if any(r['bj'] is not None for r in ok) else None, ruz=md('ruz') if any(r['ruz'] is not None for r in ok) else None, t_gapfill=md('t'))
    return out, rows
if __name__ == '__main__':
    core = open('data/units_core600.txt').read().split(); sub = open('data/units_sub160.txt').read().split(); rest = open('data/units_restgated.txt').read().split()
    res = {}
    for arm in ('A1', 'A2', 'A3', 'A5', 'A6'):
        L = core if arm in ("A1",) else sub if arm in ("A2", "A3", "A5", "A6") else core
        for nm, us in (('gated', [u for u in L if u in GATED]), ('passing', [u for u in L if u not in GATED])) + ((('restgated', rest),) if arm == 'A1' else ()):
            o, rows = summ(us, arm)
            if o: res[f'{arm}:{nm}'] = o; json.dump(rows, open(f'data/rows_{arm}_{nm}.json', 'w')); print(arm, nm, json.dumps(o)); lk = [r['u'] for r in rows if not r['err'] and r['atp'] > 1e-6]; ng = [(r['u'], r['gferr']) for r in rows if not r['err'] and r['glc'] <= 1e-5]; print('    leaks', lk[:8], 'no growth', ng[:5], 'err', [(r['u'], r['err'][:100]) for r in rows if r['err']][:3])
    json.dump(res, open('data/arms_summary.json', 'w'), indent=1)
