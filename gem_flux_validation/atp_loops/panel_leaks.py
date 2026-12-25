#!/usr/bin/env python
"""Leaks across every panel model (truth and arms), and paired growth of passing truths under fix 1. -> data/panel_leaks.json"""
import json, os, glob, statistics as st
from multiprocessing import Pool
P = '../data/panel10k/models/'; T = set(json.load(open('../data/panel10k/units_truth.json')))
def one(f):
    r = json.load(open(P + f)); 
    if r['status'] != 'ok': return f[:-5], None
    return f[:-5], r['record']['sanity_gate']['empty_atp'] > 1e-6
if __name__ == '__main__':
    with Pool(12) as p: R = dict(p.imap_unordered(one, [f for f in os.listdir(P) if f.endswith('.json')], chunksize=200))
    out = dict(built=len(R), leak=sum(v is True for v in R.values()), truth=sum(u in T for u in R), truth_leak=sum(v is True for u, v in R.items() if u in T)); out['arm'] = out['built'] - out['truth']; out['arm_leak'] = out['leak'] - out['truth_leak']
    G = set(json.load(open('data/sample.json'))['gated']); q = {'gated': [], 'passing': []}
    for u in open('data/units_core600.txt').read().split():
        r = json.load(open(f'data/arms/A1/{u}.json'))
        if r['status'] == 'ok' and r['record']['growth']['glucose'] > 1e-5: q['gated' if u in G else 'passing'].append(r['record']['growth']['glucose'] / json.load(open(P + u + '.json'))['record']['growth']['glucose'])
    out['growth_ratio'] = {k: round(st.median(v), 3) for k, v in q.items()}
    json.dump(out, open('data/panel_leaks.json', 'w')); print(out)
