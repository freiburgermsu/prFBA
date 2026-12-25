"""Every raw bin >= 250 kb (kept MAGs' contigs removed) was scored; the serious ones are exactly the refined candidates; DAS Tool was fed exactly the passing refined bins; its picks are what was scored and kept."""
import glob, hashlib, json, os
from collections import defaultdict
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; SETS=["mb1500_Q","mx1000_Q","cc1000_Q","mb2500_prod","mx1000_prod","cc2500_prod"]
S=[x['sample'] for x in json.load(open('b1_samples.json')) if x['new']]; key=lambda c:hashlib.sha1('\n'.join(sorted(c)).encode()).hexdigest()[:16]
def c2b(p):
    d=defaultdict(set)
    if os.path.exists(p):
        for l in open(p): c,b=l.rstrip('\n').split('\t')[:2]; d[b].add(c)
    return d
def one(s):
    P=f'{B}/multi/{s}'; O=f'{B}/all39/out/{s}'; L={}; n=None; prob=[]
    for l in open(f'{P}/sets/A.fa'):
        if l[0]=='>': n=l[1:].split()[0]; L[n]=0
        else: L[n]+=len(l.strip())
    kept={c for v in json.load(open(f'{O}/arm/R0/kept.json')).values() for c in v['contigs']}; q=pd.read_csv(f'{O}/score/checkm2/all.tsv',sep='\t',dtype={'Name':str}).set_index('Name'); g=pd.read_csv(f'{O}/score/gunc/all.tsv',sep='\t',dtype={'genome':str}).set_index('genome')
    big={}; 
    for x in SETS:
        for b,c in c2b(f'{P}/c2b/{x}.tsv').items():
            c=c-kept
            if sum(L[z] for z in c)>=250000: big[x,b]=c
    miss=[k for k,c in big.items() if key(c) not in q.index]
    if miss: prob.append((s,'raw bins without a score',len(miss)))
    want={(k,key(c)) for k,c in big.items() if key(c) in q.index and q.Completeness[key(c)]>=50 and q.Contamination[key(c)]<50}
    C=pd.read_csv(f'{O}/arm/F1/candidates.tsv',sep='\t'); have={((r.set,r.bin),r.hash0) for r in C.itertuples()}
    if want!=have: prob.append((s,'serious set differs',len(want-have),len(have-want)))
    # block-size/batch noise: score of the raw bin in the store against iteration 0 of the refinement run
    d=[(abs(r.comp0-q.Completeness[r.hash0]),abs(r.cont0-q.Contamination[r.hash0])) for r in C.itertuples()]; flip=sum((q.Completeness[r.hash0]>=50)!=(r.comp0>=50) for r in C.itertuples())
    # GUNC store (score stage) against the refinement run's own verdict at iteration 0
    gg=[(r.hash0,str(g['pass.GUNC'][r.hash0]),str(r.gunc0),abs(g.clade_separation_score[r.hash0]-r.css0)) for r in C.itertuples() if r.hash0 in g.index]
    fed={os.path.basename(f)[:-4]:{b:key(c) for b,c in c2b(f).items()} for f in glob.glob(f'{O}/arm/F1_das/in/*.tsv')}; ok=defaultdict(dict)
    for r in C.itertuples():
        kp=r.comp>=50 and r.cont<10 and r.gunc is True or (r.comp>=50 and r.cont<10 and str(r.gunc)=='True')
        if kp!=bool(r.keep): prob.append((s,'keep rule',r.bin))
        if kp: ok[r.set][r.bin]=r.hash
    if fed!=dict(ok): prob.append((s,'DAS input differs from the passing refined bins'))
    das={b:key(c) for b,c in c2b(f'{O}/arm/F1_das/{s}_DASTool_contig2bin.tsv').items()}; T=pd.read_csv(f'{O}/arm/F1_das/picks.tsv',sep='\t'); pk=dict(zip(T.bin,T.hash))
    if das!=pk: prob.append((s,'picks differ from DAS Tool output'))
    K=json.load(open(f'{O}/arm/F1_das/kept.json')); add={b:key(v['contigs']) for b,v in K.items() if v['source']!='production'}
    if add!={r.bin:r.hash for r in T.itertuples() if r.keep}: prob.append((s,'kept added genomes differ from the passing picks'))
    known=set(C.hash[C.keep]); un=[r for r in T.itertuples() if r.hash not in known]
    if any(r.hash not in q.index or (r.comp>=50 and r.hash not in g.index) for r in un): prob.append((s,'trimmed pick without a score'))
    if sum(r.trimmed for r in T.itertuples())!=len(un): prob.append((s,'trimmed flag'))
    if any(abs(q.Completeness[r.hash]-r.comp)>1e-6 for r in un): prob.append((s,'trimmed pick score differs from the store'))
    return dict(sample=s,raw250=len(big),serious=len(want),near50=int(sum(abs(q.Completeness[key(c)]-50)<1 for c in big.values())),d_comp_max=round(max((x for x,_ in d),default=0),2),d_comp_gt2=sum(x>2 for x,_ in d),d_cont_max=round(max((y for _,y in d),default=0),2),flip50=int(flip),gunc_same=sum(a==b for _,a,b,_ in gg),gunc_n=len(gg),css_dmax=max((x for *_,x in gg),default=0),passing=int(C.keep.sum()),picked=len(T),trimmed=len(un),picks_failed=int((~T.keep.astype(bool)).sum()) if len(T) else 0,added=len(add)),prob,[(s,r.set,r.bin,r.bp,r.comp0,q.Completeness[r.hash0]) for r in C.itertuples() if abs(r.comp0-q.Completeness[r.hash0])>2]
with ProcessPoolExecutor(3) as ex: z=list(ex.map(one,S))
R=pd.DataFrame([x[0] for x in z]); print(R.to_string()); print(R.drop(columns='sample').sum().to_dict()); print('PROBLEMS',[p for x in z for p in x[1]]); print('completeness of the same bin differs by > 2 between two CheckM2 calls:',[p for x in z for p in x[2]])
