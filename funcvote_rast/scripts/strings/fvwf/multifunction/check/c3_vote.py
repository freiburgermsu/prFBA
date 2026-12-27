# own recomputation of the vote effect from raw fv1 records, on a random sample of neighbourhoods; compares with vote.pkl
import functools,gzip,json,os,re,pickle,random,sys,collections as cl,statistics as st,multiprocessing as mp
sys.path.insert(0,os.path.dirname(__file__)); from c2_census import M,N,SP,FV
D=pickle.load(open(os.path.expanduser('~/prfba_funcvote/fvwf/multifunction/out/vote.pkl'),'rb')); R=D['R']; J=D['jobs']
leak=sum(any(s in {a for a,_ in J[r['md5']]} for s,*_ in r['own']) for r in R); print('hoods',len(R),'jobs',len(J),'with the target itself among neighbours',leak,'own pairs',sum(len(r['own']) for r in R))
print('raw nb vs used', sum(len(J[r['md5']])!=r['n_nb'] for r in R),'hoods with missing records; share missing', 1-sum(r['n_nb'] for r in R)/sum(len(J[r['md5']]) for r in R))
random.Random(4).shuffle(R); S=R[:int(sys.argv[1])]
need=sorted({a for r in S for a,_ in J[r['md5']]}|{s for r in S for s,*_ in r['own']}); print('genomes',len(need),flush=True)
def ld(g):
    p=FV+g+'.json.gz'
    if not os.path.exists(p): return g,None
    d=json.load(gzip.open(p)); W={N(f):f for f in d['fn'] if N(f)}; P={}
    for f in d['fn']:
        for p_ in SP.split(f.split(' # ')[0]):
            if N(p_): P[N(p_)]=p_
    fam=cl.defaultdict(set)
    for f,v in d['fn'].items():
        for x in v['pgfams']: fam[x].add(f)
    return g,(W,set(P),{k:tuple(v) for k,v in fam.items()},set(d['pgfams_all']))
if __name__=='__main__':
    with mp.get_context('fork').Pool(10) as p: G={g:x for g,x in p.imap_unordered(ld,need,chunksize=40) if x}
    pn=functools.lru_cache(None)(lambda f:{N(q) for q in SP.split(f.split(' # ')[0]) if N(q)}); rx=lambda s:set().union(*[M[n] for n in s if n in M])
    tot=cl.Counter(); mism=[]; minor=[]; pr=[]; pbase=[0,0]; q_own=[]; tp=0;n=0; marg=[]
    for r in S:
        nb=[(g,w) for g,w in J[r['md5']] if g in G and G[g][0]]; tw=sum(w for _,w in nb); qw=cl.Counter(); qp=cl.Counter(); qf=cl.Counter(); twf=0; rep={}
        for g,w in nb:
            W,P,fam,pa=G[g]
            for k in W: qw[k]+=w; rep.setdefault(k,W[k])
            for k in P: qp[k]+=w
            if pa:
                twf+=w
                for f in pa: qf[f]+=w
        T=.5-1e-12; A=set().union(*[pn(rep[k]) for k,v in qw.items() if v/tw>=T]) if qw else set(); B={k for k,v in qp.items() if v/tw>=T}
        cv=set(); left={f for f,v in qf.items() if v/twf>=T} if twf else set()
        for g,w in sorted(nb,key=lambda t:-t[1]):
            for f in list(left):
                if f in G[g][2]: cv|=set().union(*[pn(s) for s in G[g][2][f]]); left.discard(f)
        res=B-A; mism.append((len(res)-r['nres'],len(rx(B))-r['rxB'],len(rx(A))-r['rxA'],len(rx(B)-rx(A))-r['rx_gain'],len(rx(cv))-r['rx_cv']))
        tot['res']+=len(res); tot['res_notcv']+=len(res-cv); tot['B_notcv']+=len(B-cv); tot['cv_notB']+=len(cv-B); tot['lost']+=len(A-B); tot['rxgain']+=len(rx(B)-rx(A)); tot['rxB']+=len(rx(B)); tot['rxcv']+=len(rx(cv)); tot['rxB_notcv']+=len(rx(B)-rx(cv)); tot['any']+=bool(res)
        for k in res:
            forms=sorted((qw[f]/tw for f in qw if k in pn(rep[f])),reverse=True); 
            if forms: marg.append((qp[k]/tw,forms[0],qp[k]/tw-forms[0]))
            else: tot["noform"]+=1
        for s,*_ in r['own']:
            if s not in G: continue
            t=G[s][1]; tp+=len(res&t); n+=len(res); q_own+= [qp[k]/tw for k in res]; pbase[0]+=len(A&t); pbase[1]+=len(A)
            nearA={k for k in A if qp[k]/tw<.75}; pr.append((len(nearA&t),len(nearA)))
    print('max |diff| from vote.pkl (nres,rxB,rxA,gain,rx_cv)',[max(abs(m[i]) for m in mism) for i in range(5)]); k=len(S)
    print({a:round(b/k,2) for a,b in tot.items()}); print('rescued not in PGFam vote',tot['res_notcv']/tot['res'])
    print('truth share of rescued',tp/n,'mean vote',st.mean(q_own),'truth share of all whole-won',pbase[0]/pbase[1],'of whole-won with vote<.75',sum(a for a,_ in pr)/sum(b for _,b in pr))
    m=[x[2] for x in marg]; print('rescued n',len(marg),'median best single form',st.median(x[1] for x in marg),'median split vote',st.median(x[0] for x in marg),'median added by other forms',st.median(m),'share where other forms add <0.05',sum(x<.05 for x in m)/len(m),'<0.02',sum(x<.02 for x in m)/len(m),'split vote<0.55',sum(x[0]<.55 for x in marg)/len(marg))
