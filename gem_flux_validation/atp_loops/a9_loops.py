#!/usr/bin/env python
"""Loops of the arm-A9 models that still make ATP (original gapfiller + the 14 edits): loop_census.one on the rebuilt models. -> data/a9_loops.jsonl"""
import json, os, tempfile, collections
import loop_census as L
D = json.load(open('data/pr14_tests.json')); us = D['original_gapfiller_leaky']['still_leaking'] + D['original_gapfiller_healthy']['new_leaks']
t = tempfile.mkdtemp(dir=os.environ['SCR']); os.symlink(os.path.abspath('data/arms/A9'), t + '/models'); L.P10K = t
N = {x['rxn'] for x in (lambda e: e.get('edits', e))(json.load(open('data/edits.json'))) if x['pr'] == 'none'}
E = {x['rxn']: (x['allow'], x['pr']) for x in (lambda e: e.get('edits', e))(json.load(open('data/edits.json')))}
TW = {'rxn08879', 'rxn05554', 'rxn05562', 'rxn08167', 'rxn13760', 'rxn13761', 'rxn13734', 'rxn13735'}
old = {json.loads(l)['unit']: json.loads(l) for l in open('data/loop_census.jsonl')}
with open('data/a9_loops.jsonl', 'w') as fh:
    for u in us:
        r = L.one(u); fh.write(json.dumps(r) + '\n')
        if 'error' in r: print(u, r['error']); continue
        ids = {x[0].split('_')[0]: x[1] for x in r['loop']}
        tag = [('of14!' if k in N else 'PR' + str(E[k][1])) + ' ' + k for k, d in ids.items() if k in E and d != E[k][0]] + ['twin ' + k + d for k, d in ids.items() if k in TW] + [k for k in ids if k in ('rxn05939', 'rxn05937')]
        o = {x[0].split('_')[0] for x in old.get(u, {'loop': []})['loop'] if x[1] == '<'} & N
        print(u, 'NEW ' if u in D['original_gapfiller_healthy']['new_leaks'] else 'still', round(r['atp']), '| was via 14:', sorted(o), '| now', tag, '|', ' '.join(k + d for k, d in ids.items()))
