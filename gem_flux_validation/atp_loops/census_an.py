import json,collections
C=collections.Counter
R=[json.loads(l) for l in open('data/loop_census.jsonl')]
bad=[r for r in R if 'error' in r]; R=[r for r in R if 'error' not in r]
print(len(R),'errors',len(bad), bad[:1])
print('stored==recomputed',sum(abs(r['atp']-r['stored_atp'])<1e-3 for r in R),'atp>0',sum(r['atp']>1e-6 for r in R),'drains',sum(bool(r['open_drains']) for r in R),'exch in loop',sum(bool(r['exchange']) for r in R))
print('loop len',sorted(C(len(r['loop']) for r in R).items()))
print('loops with a new rxn',sum(any(x[3]=='new' for x in r['loop']) for r in R),'reversed',sum(any(x[3]=='reversed' for x in r['loop']) for r in R),'only draft',sum(all(x[3].startswith('draft') for x in r['loop']) for r in R))
print('with >=1 single cut',sum(bool(r['single_cuts']) for r in R),' single cut on a new rxn',sum(any(c[2]=='new' for c in r['single_cuts']) for r in R))
sig=C(tuple((x[0],x[1]) for x in r['loop']) for r in R)
print('distinct loops',len(sig)); 
for s,n in sig.most_common(12): print(n,[a[:-3]+b for a,b in s])
m=C((x[0],x[1]) for r in R for x in r['loop']); o=C((x[0],x[1],x[3]) for r in R for x in r['loop'])
print('membership'); 
for (a,b),n in m.most_common(40): print('  ',a,b,n,{k:o[(a,b,k)] for k in('new','reversed','draft_gene','draft_free') if o[(a,b,k)]})
cu=C((c[0],c[1]) for r in R for c in r['single_cuts']); print('single cuts'); print(cu.most_common(30))
# greedy hitting set of single cuts
left=[set((c[0],c[1]) for c in r['single_cuts']) for r in R if r['single_cuts']]; cum=0;n0=len(R)
print('greedy')
while left and cum<30:
    c=C(x for s in left for x in s); x,n=c.most_common(1)[0]; left=[s for s in left if x not in s]; cum+=1
    print('  ',cum,x,n,'remaining',len(left)+sum(not r['single_cuts'] for r in R))
for t in('gramneg','grampos','archaea'):
    s=C(tuple((x[0],x[1]) for x in r['loop']) for r in R if r['template']==t); print(t,len(s),s.most_common(3))
