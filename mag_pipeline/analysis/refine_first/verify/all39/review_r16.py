import pandas as pd,os,collections,glob
H=os.path.expanduser('~');B=f'{H}/magp_refine_first'
D=pd.read_csv('sk.map.tsv',sep='\t');A=pd.read_csv('added2.tsv',sep='\t');A['id']=A['sample']+'__'+A.bin+'#'+A.hash;K=A[A.keep]
nm=dict(zip(D.path,D.name));k=pd.read_csv('sk.tsv',sep='\t');k['q'],k['r']=k.Query_file.map(nm),k.Ref_file.map(nm);k=k[k.q!=k.r];k['af']=k[['Align_fraction_ref','Align_fraction_query']].max(axis=1);e=k[(k.ANI>=95)&(k.af>=50)]
S=collections.defaultdict(set)
for u,v in zip(e.q,e.r): S[u].add(v);S[v].add(u)
kd=dict(zip(D.name,D.kind));P=pd.read_csv('prod.tsv',sep='\t');low=set(P.mag[(P.keep==1)&(P.c1<30)])
N=K[K.cls=='new'];a=[any(kd[x]=='K' and x not in low for x in S[g]) for g in N.id];f=[any(kd[x]=='F' for x in S[g]) for g in N.id]
print('130: match kept elsewhere',sum(a),'match failed elsewhere',sum(f),'any production bin',sum(x or y for x,y in zip(a,f)),'none',sum(not(x or y) for x,y in zip(a,f)))
al=[any(kd[x]=='K' and x not in low for x in S[g]) for g in K.id];print('265: same species as a kept MAG of another sample',sum(al))
# removal reasons of the added genomes of the 29 without a reference
rows=collections.Counter();bp=collections.Counter();n=0;gen=0
for s,t in K[~K.pilot].groupby('sample'):
    d=f'{B}/all39/out/{s}';c=pd.read_csv(f'{d}/arm/F1/candidates.tsv',sep='\t')
    for r in t.itertuples():
        b=r.bin if r.bin in set(c.bin) else r.bin[:-4];q=c[(c.bin==b)].iloc[0]
        if bool(q.has_ref): continue
        gen+=1;x=pd.read_csv(f'{d}/run/{q.run}/final/removed_contigs.tsv',sep='\t');x=x[x.mag==f'{s}__{b}']
        for z in x.itertuples(): rows[z.decision]+=1;bp[z.decision]+=z.length
        n+=len(x)
print('no-ref kept genomes of the 29',gen,'contigs removed',n,rows,{a:round(b/1e6,2) for a,b in bp.items()})
