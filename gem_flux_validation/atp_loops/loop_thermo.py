#!/usr/bin/env python
"""Per loop step (reaction + direction used in the minimal loops): membership, origin, single cuts,
EC, database direction, and dG'0 (kcal/mol) in the direction used, at standard state and at 1 mM."""
import json, glob, collections, ast, math, sys, os
C = collections.Counter
R = [json.loads(l) for l in open('data/loop_census.jsonl')]
DB = {}
for f in glob.glob(os.path.expanduser('~/Documents/ModelSEEDDatabase-e8446e3e/Biochemistry/reaction_*.json')):
    for r in json.load(open(f)):
        DB[r['id']] = r
RT = 0.0019872 * 298.15
def th(rid, d):
    r = DB.get(rid)
    if not r: return None
    eq = (r.get('thermodynamics') or {}).get('eQuilibrator')
    st = r['stoichiometry']; st = ast.literal_eval(st) if isinstance(st, str) else st
    n = sum(s['coefficient'] for s in st if s['compound'] not in ('cpd00001', 'cpd00067'))
    tr = r.get('is_transport')
    sg = 1 if d == '>' else -1
    if not eq or eq[0] in ('', None) or abs(float(eq[0])) > 1e6: return dict(dg0=None, err=None, dgm=None, rev=r['reversibility'], ec=r.get('ec_numbers'), name=r['name'], definition=r['definition'], transport=tr)
    dg = float(eq[0]) * sg
    return dict(dg0=round(dg, 1), err=eq[1], dgm=round(dg + sg * n * RT * math.log(1e-3), 1), rev=r['reversibility'], ec=r.get('ec_numbers'), name=r['name'], definition=r['definition'], transport=tr)
m = C(); o = collections.defaultdict(C); cut = C(); T = {}
for r in R:
    for x in r['loop']:
        k = (x[0][:-3], x[1]); m[k] += 1; o[k][x[3]] += 1
    for c in r['single_cuts']: cut[(c[0][:-3], c[1])] += 1
rows = []
for k, n in m.most_common():
    t = th(*k) or {}
    rows.append(dict(rxn=k[0], dir=k[1], loops=n, new=o[k]['new'] + o[k]['reversed'], draft=o[k]['draft_gene'] + o[k]['draft_free'], single_cut=cut[k], **t))
json.dump(rows, open('data/loop_steps.json', 'w'), indent=1)
opp = lambda r: r.get('rev') in ('>', '<') and r['rev'] != r['dir']
def hyd_back(r):
    ec = r.get('ec') or []; ec = ec if isinstance(ec, list) else [ec]
    d = r.get('definition') or ''
    if not any(str(e).startswith('3.') for e in ec) or r.get('transport'): return False
    L, Rr = (d.split('=>')[0] if '=>' in d else d.split('<=')[0]), d
    left = d.replace('<=>', '|').replace('=>', '|').replace('<=', '|').split('|')
    w = 'H2O[0]' in left[0], 'H2O[0]' in left[1]
    return (r['dir'] == '<' and w[0]) or (r['dir'] == '>' and w[1])
print('steps', len(rows))
print('%-9s d loops new cut  db  dG0   dGm  ec  name' % 'rxn')
for r in rows:
    if r['new'] >= 5 or r['loops'] >= 40 or (opp(r) and r['loops'] >= 5):
        print('%-9s %s %5d %5d %5d %3s %6s %6s %-14s %-40s %s %s' % (r['rxn'], r['dir'], r['loops'], r['new'], r['single_cut'], r.get('rev'), r.get('dg0'), r.get('dgm'), ','.join(map(str, (r.get('ec') or [])))[:14], (r.get('name') or '')[:40], 'DB-OPPOSED' if opp(r) else '', 'HYDROLASE-BACK' if hyd_back(r) else ''))
key = {(r['rxn'], r['dir']): r for r in rows}
S = lambda f: sum(any(f(key[(x[0][:-3], x[1])]) for x in r['loop']) for r in R)
print('loops with a DB-opposed step', S(opp)); print('hydrolase backward', S(hyd_back)); print('uphill >4 at 1 mM', S(lambda r: (r.get('dgm') or 0) > 4)); print('any of three', S(lambda r: opp(r) or hyd_back(r) or (r.get('dgm') or 0) > 4)); print('uphill >2 dG0', S(lambda r:(r.get('dg0') or 0)>2))
