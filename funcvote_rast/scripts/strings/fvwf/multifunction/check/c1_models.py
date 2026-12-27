import json,os,statistics as st,numpy as np,collections as cl
B=os.path.expanduser('~/prfba_funcvote/fvwf/multifunction/out/')
M={}; n=0; stat=cl.Counter(); dup=0
for l in open(B+'models.jsonl'):
    x=json.loads(l); stat[(x['variant'],x['status'])]+=1
    k=(x['target'],x['variant']); dup+=k in M; M[k]=x
print(stat,'dups',dup)
T=sorted({t for t,_ in M}); S=json.load(open(os.path.expanduser('~/prfba_funcvote/borrow/out/sets.json')))
print(len(T),'mag flag',cl.Counter(S[t]['mag'] for t in T), 'split',cl.Counter(S[t]['split'] for t in T),'tmpl',cl.Counter(M[t,'whole']['template'] for t in T))
g=lambda t,v:set(M[t,v]['draft']['gene_rxns'])
def rep(n,a,b):
    d=np.array(b,float)-np.array(a,float); r=np.random.default_rng(5); bs=d[r.integers(0,len(d),(20000,len(d)))].mean(1)
    print(f'{n}: mean {np.mean(a):.3f}->{np.mean(b):.3f} diff {d.mean():.3f} CI {np.percentile(bs,[2.5,97.5]).round(3)} med {np.median(d):.3f} up {(d>1e-9).sum()} down {(d<-1e-9).sum()} min {d.min():.3f} max {d.max():.3f}')
rep('gene',[len(g(t,'whole')) for t in T],[len(g(t,'split')) for t in T])
rep('gene sa',[len(g(t,'whole')) for t in T],[len(g(t,'sa')) for t in T])
rep('gene slash',[len(g(t,'whole')) for t in T],[len(g(t,'slash')) for t in T])
rep('gene sa->split',[len(g(t,'sa')) for t in T],[len(g(t,'split')) for t in T])
print('lost',[len(g(t,'whole')-g(t,'split')) for t in T])
gf=lambda t,v:set(M[t,v]['gapfill']['new_rxn'])
print('gapfill keys',list(M[T[0],'whole']['gapfill'].keys()), M[T[0],'whole']['gapfill']['n_new_rxn'],len(gf(T[0],'whole')), M[T[0],'whole']['atp_correction'])
rep('gf',[len(gf(t,'whole')) for t in T],[len(gf(t,'split')) for t in T])
rep('gf sa->split',[len(gf(t,'sa')) for t in T],[len(gf(t,'split')) for t in T])
rep('atp gf',[M[t,'whole']['atp_correction']['n_atp_gapfill'] for t in T],[M[t,'split']['atp_correction']['n_atp_gapfill'] for t in T])
norm=lambda s:{x[:-1] if x[-1]=='0' else x for x in s}
x=[len(norm(gf(t,'whole'))&norm(g(t,'split'))) for t in T]; print('gf->gene',np.mean(x),np.sum(x)/sum(len(gf(t,'whole')) for t in T)); print('ids',list(gf(T[0],'whole'))[:3],list(g(T[0],'split'))[:3])
def bio(t,v,th=1e-5): return {f'{k}|{m}' for k,q in M[t,v]['biolog'].items() for m,y in q.items() if y>th}
tot=[sum(len(q) for q in M[t,'whole']['biolog'].values()) for t in T]; print('media',set(tot))
for th in (1e-5,1e-3,1e-2): rep(f'biolog>{th}',[len(bio(t,'whole',th)) for t in T],[len(bio(t,'split',th)) for t in T])
print('bio per genome',[(len(bio(t,'whole')),len(bio(t,'split')),len(bio(t,'whole')&bio(t,'split'))) for t in T])
j=[len(bio(t,'whole')&bio(t,'split'))/max(1,len(bio(t,'whole')|bio(t,'split'))) for t in T]; print('jac',np.mean(j),np.median(j)); print('sa vs split calls',sum(len(bio(t,'sa')^bio(t,'split')) for t in T))
print('jac excluding none-growing',np.mean([a for a,t in zip(j,T) if bio(t,'whole')|bio(t,'split')]), 'none in both',sum(not(bio(t,'whole')|bio(t,'split')) for t in T))
rep('glc',[M[t,'whole']['growth']['glucose'] for t in T],[M[t,'split']['growth']['glucose'] for t in T])
rep('final n',[len(M[t,'whole']['final']['rxns']) for t in T],[len(M[t,'split']['final']['rxns']) for t in T])
fj=[len(set(M[t,'whole']['final']['rxns'])&set(M[t,'split']['final']['rxns']))/len(set(M[t,'whole']['final']['rxns'])|set(M[t,'split']['final']['rxns'])) for t in T]; print('final jac',np.mean(fj))
for v in('whole','split','sa'): print(v,cl.Counter(tuple(M[t,v]['gate']) for t in T),'err',cl.Counter(str(M[t,v]['gapfill'].get('error')) for t in T),'atpempty max',max(M[t,v]['gs_atp'].get('empty',0) for t in T),'sanity',cl.Counter(M[t,v]['sanity_gate']['pass'] for t in T))
for flag in(False,True):
    s=[t for t in T if S[t]['mag']==flag]; print(flag,len(s),[round(np.mean([len(g(t,v)) for t in s]),1) for v in('whole','sa','split')],'semi gains',sorted(len(g(t,'split')-g(t,'sa')) for t in s))
