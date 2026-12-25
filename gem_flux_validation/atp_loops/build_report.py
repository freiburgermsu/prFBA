#!/usr/bin/env python
"""Assemble the report: page 1 executive summary, then supporting pages. HTML -> PDF (headless Chrome).
Numbers come from data/*.json(l). Output: ../../reports/ATP from nothing in panel models.{html,pdf}"""
import json, os, re, statistics as st, subprocess, sys, tempfile, glob, collections
from figs import *
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
J = lambda f: json.load(open('data/' + f)); JL = lambda f: [json.loads(l) for l in open('data/' + f)]
OUT = os.path.abspath('../../reports/ATP from nothing in panel models'); P = '../data/panel10k/models/'
ext, fam, arms, edits, retro, hl = J('extent.json'), J('families.json'), J('arms_summary.json'), J('edits.json'), JL('retro.jsonl'), J('headline_trial.json')['out']
rep = JL('replay.jsonl'); samp = J('sample.json'); N, NG = ext['n'], ext['gated']; pct = lambda a, b, d=0: f'{100 * a / b:.{d}f}%'


# ---- outcomes per patch, on the gated models of each arm's sample
def outcome(arm, units, merge=None):
    n = a = g = l = 0
    for u in units:
        r = None
        for d in ([merge] if merge else []) + [arm]:
            f = f'data/arms/{d}/{u}.json'
            if os.path.exists(f): r = json.load(open(f)); break
        if r is None: continue
        n += 1; R = r.get('record')
        if r['status'] != 'ok': g += 1; continue
        leak = R['sanity_gate']['empty_atp'] > 1e-6; grow = R['growth']['glucose'] > 1e-5
        l += leak; a += (not leak and grow); g += (not leak and not grow)
    return n, a, g, l


core = open('data/units_core600.txt').read().split(); sub = open('data/units_sub160.txt').read().split(); G = set(samp['gated'])
cg, cp = [u for u in core if u in G], [u for u in core if u not in G]; sg, sp = [u for u in sub if u in G], [u for u in sub if u not in G]
rt = {'n': len(retro), 'free': sum(r['all']['atp'] <= 1e-6 for r in retro), 'ok': sum(r['all']['atp'] <= 1e-6 and r['all']['growth'] > 1e-5 for r in retro)}
O = {'A1g': outcome('A1', cg), 'A1p': outcome('A1', cp), 'A7g': outcome('A1', cg, 'A7_core'), 'A7p': outcome('A1', cp, 'A7_core')}
for a in ('A2', 'A3', 'A5'): O[a + 'g'], O[a + 'p'] = outcome(a, sg), outcome(a, sp)
wt = lambda g, p: 100 * (NG / N * g[1] / g[0] + (1 - NG / N) * p[1] / p[0])     # share of the whole panel usable
use1, use2 = wt(O['A1g'], O['A1p']), wt(O['A7g'], O['A7p'])
nA1 = O['A1g'][0] + O['A1p'][0]; F2 = [json.load(open(f)) for f in glob.glob('data/arms/A7_core/*.json')]
failn = len(open('data/units_fail_A1.txt').read().split())
resc = sum(r['status'] == 'ok' and r['record']['growth']['glucose'] > 1e-5 and r['record']['sanity_gate']['empty_atp'] <= 1e-6 for r in F2)
soft = collections.Counter(tuple(sorted(x[0] for x in (r['record']['gapfill'].get('resolve_log') or {}).get('soft_exceeded', []))) for r in F2 if r['status'] == 'ok')
YA = {d['unit']: d for d in JL('yield_A0_pass1000.jsonl')}; YB = {d['unit']: d for d in JL('yield_A1_core.jsonl') if 'error' not in d}
yp = [u for u in YB if u in YA]
if '--numbers' in sys.argv:
    print(O, rt, use1, use2, nA1, failn, len(F2), resc, soft, len(yp)); print(json.dumps(hl, indent=0)); sys.exit()
exec(open('report_text.py').read())
