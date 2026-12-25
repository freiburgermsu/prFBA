import json,collections
C=collections.Counter
R=[json.loads(l) for l in open('data/replay.jsonl')]
e=[r for r in R if 'error' in r]; R=[r for r in R if 'error' not in r]; print(len(R),'err',[(r['unit'],r['error']) for r in e])
for nm,S in(('GATED',[r for r in R if r['stored_atp']>1e-6]),('PASS',[r for r in R if r['stored_atp']<=1e-6])):
    print(nm,len(S),'same solution as panel',sum(r['same_solution'] for r in S),'final==stored',sum(abs(r['final_atp']-r['stored_atp'])<1e-3 for r in S),'base leaks',sum(r['base_atp']>1e-6 for r in S))
    print('   ATPM blocked',sum(r['atpm_blocked'] for r in S),'  #candidates blocked',C(r['n_candidate_blocked'] for r in S).most_common(6),'  draft blocked besides ATPM',C(len([d for d in r['draft_blocked'] if not d[0].startswith('ATPM')]) for r in S))
    print('   n calls',C(len(r['calls']) for r in S),'offered',min(r['calls'][0]['n_offered'] for r in S),max(r['calls'][0]['n_offered'] for r in S))
    print('   blocks applied fixes', sum(r['final_atp_blocks_applied']<1e-6 for r in S), 'open_in_delivered_only n',C(len(r['open_in_delivered_only']) for r in S).most_common(4))
    print('   not blocked cases', [(r['unit'],r['tests'][:3],[ (c['n_offered'],None if c['blocked'] is None else len(c['blocked'])) for c in r['calls']]) for r in S if not r['atpm_blocked']][:6])
