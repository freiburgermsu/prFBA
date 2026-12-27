# exact: parts won when only ' / ' and ' @ ' are split, vs all three, vs whole; random 250 hoods
import gzip,json,os,re,pickle,random,sys,collections as cl,multiprocessing as mp
sys.path.insert(0,os.path.dirname(__file__)); from c2_census import M,N,SP,FV
SA=re.compile(r'\s+[@/]\s+'); D=pickle.load(open(os.path.expanduser('~/prfba_funcvote/fvwf/multifunction/out/vote.pkl'),'rb')); J=D['jobs']; S=sorted(J); random.Random(8).shuffle(S); S=S[:250]
need=sorted({a for m in S for a,_ in J[m]})
def ld(g):
    p=FV+g+'.json.gz'
    if not os.path.exists(p): return g,None
    F=[f.split(' # ')[0] for f in json.load(gzip.open(p))['fn']]
    return g,({N(f):f for f in F if N(f)},{N(q):q for f in F for q in SA.split(f) if N(q)},{N(q):q for f in F for q in SP.split(f) if N(q)})
with mp.get_context('fork').Pool(8) as p: G={g:x for g,x in p.imap_unordered(ld,need,chunksize=40) if x}
t=cl.Counter()
for m in S:
    nb=[(g,w) for g,w in J[m] if g in G and G[g][0]]; tw=sum(w for _,w in nb); out=[]
    for i in range(3):
        q=cl.Counter(); r={}
        for g,w in nb:
            for k,v in G[g][i].items(): q[k]+=w; r.setdefault(k,v)
        out.append({N(x) for k,v in q.items() if v/tw>=.5-1e-12 for x in SP.split(r[k]) if N(x)})
    W,A,B=out; res=B-W; t['res']+=len(res); t['sa']+=len(res&A); ro={x for x in res if x in M}; t['role']+=len(ro); t['role_sa']+=len(ro&A)
    rx=lambda s:set().union(*[M[n] for n in s if n in M]) if s else set(); t['rx_all']+=len(rx(B)-rx(W)); t['rx_sa']+=len(rx(A)-rx(W))
print(len(S),dict(t),'still win',t['sa']/t['res'],'model roles',t['role_sa']/t['role'],'reactions',t['rx_sa']/t['rx_all'])
