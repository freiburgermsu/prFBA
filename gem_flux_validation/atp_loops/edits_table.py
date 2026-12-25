#!/usr/bin/env python
"""Evidence per template edit: loops it ran in, loops only it cuts, database direction and energy, open PR. -> data/edits.json"""
import json, sys, collections
sys.path.insert(0, '.')
from template_patch import EDITS, BASE
R = [json.loads(l) for l in open('data/loop_census.jsonl')]; S = {(s['rxn'], s['dir']): s for s in json.load(open('data/loop_steps.json'))}
PR = {**{r: '#14' for r in ('rxn00427', 'rxn39679', 'rxn45223')}, **{r: '#15' for r in ('rxn23850', 'rxn05746', 'rxn08933', 'rxn08934', 'rxn08935', 'rxn08936')}, 'rxn00014': '#14, #15'}
T = {r['id'].split('_')[0]: r for r in json.load(open(BASE + '/GramNegModelTemplateV7.json'))['reactions']}
out = []
for r, (d, cls, why) in EDITS.items():
    bad = '<' if d == '>' else '>'; loops = [x for x in R if any(a[0] == r + '_c0' and a[1] == bad for a in x['loop'])]; s = S.get((r, bad)) or {}
    only = sum(any(c[0] == r + '_c0' and c[1] == bad for c in x['single_cuts']) for x in loops)
    out.append(dict(rxn=r, allow=d, cls=cls, why=why, name=T.get(r, {}).get('name'), loops=len(loops), single=only, base=(T[r]['direction'], T[r]['GapfillDirection']) if r in T else None, dg_wrong=s.get('dg0'), rev=s.get('rev'), pr=PR.get(r, 'none')))
fd = [x for x in R if any(a[0] in ('rxn05939_c0', 'rxn05937_c0') for a in x['loop'])]
cov = sum(any((a[0][:-3] in EDITS and a[1] != EDITS[a[0][:-3]][0]) for a in x['loop']) for x in R)
json.dump(dict(edits=out, ferredoxin_loops=len(fd), covered_by_directions=cov, n=len(R)), open('data/edits.json', 'w'), indent=1)
for o in out: print(o['rxn'], o['allow'], o['loops'], o['single'], o['base'], o['dg_wrong'], o['rev'], o['pr'], o['name'])
print('ferredoxin', len(fd), 'direction-covered', cov)
