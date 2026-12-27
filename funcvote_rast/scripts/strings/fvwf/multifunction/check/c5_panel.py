# panel check: contrasts the report did not test, and ranking, from its own per-organism method recomputed with my role map (400 organisms)
import json,gzip,os,re,sys,random,collections as cl,statistics as st,multiprocessing as mp
D='/home/freiburger/Documents/prFBA/gem_flux_validation/data/panel10k/'; GC='/home/freiburger/Documents/prFBA/bvbrc_cache/kbase_genome_cache/'
U,V=json.load(open(D+'units.json')),json.load(open(D+'units_vote.json')); by=cl.defaultdict(dict); arms=cl.Counter()
for tag,X in(('union',U),('vote',V)):
    for u in X.values():
        for g,a in u['cells']: arms[(a,tag)]+=1; by[g][a if a=='truth' else a+'|'+tag]=u
print('arms in the benchmark',dict(arms)); print('organisms with truth',sum('truth' in x for x in by.values()))
sys.path.insert(0,'/home/freiburger/Documents/prFBA'); sys.path.insert(0,os.path.dirname(__file__))
from c2_census import rmap,N,SP
TN={'gramneg':'GramNegModelTemplateV7.json','grampos':'GramPosModelTemplateV7.json','archaea':'ArchaeaTemplateV6.json'}
MP={k:rmap(v)[0] for k,v in TN.items()}
miss=cl.Counter()
def fs(u):
    if u.get('fnset'): return {f for f in gzip.open(D+u['fnset'],'rt').read().split('\n') if f}
    import build_synthetic_genomes as B; o=set()
    for g in u['reps']:
        if not os.path.exists(GC+g+'.json'): return None
        for f in B.load_source_genome(GC+g+'.json')['features']: o.update(x for x in f['functions'] if x)
    return o
def one(g):
    us=by[g]; M=MP[us['truth']['template']]; r={}
    for a,u in us.items():
        F=fs(u)
        if F is None: r[a]=None; continue
        rx=lambda s:frozenset(x for n in s if n in M for x in M[n]); r[a]=(rx({N(f) for f in F}),rx({N(p) for f in F for p in SP.split(f)}))
    if r.get('truth') is None: return None
    t=r['truth']; return g,{a:(None if v is None else tuple(len(v[i]&t[i])/len(v[i]|t[i]) for i in(0,1))) for a,v in r.items() if a!='truth'}
if __name__=='__main__':
    G=sorted(g for g in by if 'truth' in by[g]); random.Random(99).shuffle(G); G=G[:700]
    with mp.get_context('fork').Pool(8) as p: R=[x for x in p.imap_unordered(one,G,chunksize=8) if x]
    print('scored',len(R),'arm cells missing from cache',cl.Counter(a for _,r in R for a,v in r.items() if v is None))
    import numpy as np; rng=np.random.default_rng(3)
    A=['mag_c100_incl','mag_c100_excl','s16_fl_incl','s16_fl_excl','s16_fl_gmask','s16_fl_fmask','s16_v4_incl','s16_v4_excl','s16_v4_gmask','s16_v4_fmask']
    def con(a,b):
        x=[(r[a],r[b]) for _,r in R if r.get(a) and r.get(b)]
        if len(x)<20: return print(a,b,len(x))
        o=[]
        for i in(0,1):
            d=np.array([p[i]-q[i] for p,q in x]); o.append(f'{d.mean():+.4f} {np.percentile(d[rng.integers(0,len(d),(3000,len(d)))].mean(1),[2.5,97.5]).round(4)}')
        print(f'{a} - {b} n={len(x)} whole {o[0]} split {o[1]}')
    for tag in('union','vote'):
        for a,b in zip(A[:-1],A[1:]): 
            if a!='mag_c100_excl' and a!='s16_fl_fmask': con(a+'|'+tag,b+'|'+tag)
        con('mag_c100_excl|'+tag,'s16_fl_excl|'+tag); con('mag_c100_excl|'+tag,'s16_v4_excl|'+tag); con('s16_fl_excl|'+tag,'s16_v4_excl|'+tag); con('s16_fl_gmask|'+tag,'s16_v4_gmask|'+tag)
        con('s16_fl_fmask|'+tag,'s16_v4_fmask|'+tag)
    for a in A: con(a+'|vote',a+'|union')
