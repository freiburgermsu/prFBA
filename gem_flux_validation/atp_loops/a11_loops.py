#!/usr/bin/env python
"""Loops of the arm-A11 models that still make ATP (original gapfiller + all 23 edits). -> data/a11_loops.jsonl"""
import json, os, tempfile
import loop_census as L
D = json.load(open('data/nine_tests.json')); us = [u for k in ('leaky_original_gapfiller', 'healthy_original_gapfiller') for u in D[k]['still'] + D[k]['new_leaks']]
t = tempfile.mkdtemp(dir=os.environ['SCR']); os.symlink(os.path.abspath('data/arms/A11'), t + '/models'); L.P10K = t
E = {x['rxn']: (x['allow'], x['pr']) for x in json.load(open('data/edits.json'))['edits']}
with open('data/a11_loops.jsonl', 'w') as fh:
    for u in us:
        r = L.one(u); fh.write(json.dumps(r) + '\n')
        ids = {x[0].split('_')[0]: x[1] for x in r['loop']}
        print(u, round(r['atp']), 'known wrong:', [f'{k} PR{E[k][1]}' for k, d in ids.items() if k in E and d != E[k][0]] + [k for k in ids if k in ('rxn05939', 'rxn05937')], '|', ' '.join(k + d for k, d in ids.items()))
