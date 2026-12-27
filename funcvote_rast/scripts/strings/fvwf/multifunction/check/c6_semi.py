# weight of true either/or strings in what '; ' adds, and which string causes the lost reaction
import gzip,json,os,random,re,collections as cl,multiprocessing as mp
from c2_census import M,N,SP,FV
SA=re.compile(r'\s+[@/]\s+'); SC=re.compile(r'\s*;\s+')
rx=lambda ps:set().union(*[M[N(p)] for p in ps if N(p) in M]) if ps else set()
def one(g):
    F=set(json.load(gzip.open(FV+g+'.json.gz'))['fn']); base=rx([p for f in F for p in SA.split(f)]); w=rx(F); sp=rx([p for f in F for p in SP.split(f)]); c=cl.Counter(); both=set(); eo=set()
    for f in F:
        if not SC.search(f): continue
        h=[rx(SA.split(p)) for p in SC.split(f)]; h=[x for x in h if x]
        if not h: continue
        new=set().union(*h)-base; (both if len(h)<2 or all(x==h[0] for x in h) else eo).update(new)
    return len(both|eo),len(eo-both),[f for f in F if 'rxn14159_c' in M.get(N(f),()) and 'rxn14159_c' not in sp]
if __name__=='__main__':
    L=sorted(x[:-8] for x in os.listdir(FV) if x.endswith('.json.gz')); random.Random(77).shuffle(L); L=L[:1500]
    with mp.get_context('fork').Pool(8) as p: R=p.map(one,L,chunksize=25)
    print('reactions only from ";" strings',sum(r[0] for r in R),'of which only from strings whose alternatives give different reactions',sum(r[1] for r in R)/sum(r[0] for r in R)); print(cl.Counter(f for r in R for f in r[2]).most_common(5))
