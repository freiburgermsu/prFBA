# is a cleaner passing version of any chosen genome left unchosen? contig overlap between added genomes and all passing refined candidates of the sample
import os,pandas as pd
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';A=pd.read_csv('added2.tsv',sep='\t');A=A[A.keep]
def fa(p):
    d={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0].split('|')[-1];d[n]=0
        else: d[n]+=len(l.strip())
    return d
rows=[];nc=0
for s,t in A.groupby('sample'):
    d=f"{B}/pilot/{s}" if t.pilot.iloc[0] else f'{B}/all39/out/{s}'
    c=pd.read_csv(f'{d}/arm/F1/candidates.tsv',sep='\t');c=c[c['keep'].astype(bool)];X={}
    for r in c.itertuples():
        p=f'{d}/run/{r.run}/final/bins/{s}__{r.bin}.fa'
        if os.path.exists(p): X[(r.run,r.bin)]=(fa(p),r);nc+=1
    for g in t.itertuples():
        G=fa(f'{d}/eval/fa/{g.hash}.fa');tot=sum(G.values());best=None
        for (run,b),(f,r) in X.items():
            if b in (g.bin,g.bin[:-4] if g.bin.endswith('_sub') else g.bin): continue
            sh=sum(v for k,v in f.items() if k in G);sm=sum(f.values())
            if sh>=.5*min(tot,sm): rows.append((s,g.bin,round(tot/1e6,2),g.comp,g.cont,g.css,run,b,round(sm/1e6,2),r.comp,r.cont,r.css,round(sh/tot,2),round(sh/sm,2),(r.comp-5*r.cont)-(g.comp-5*g.cont)))
R=pd.DataFrame(rows,columns='s bin mb comp cont css run alt amb acomp acont acss sh_chosen sh_alt gain'.split())
print('passing candidates',nc,'pairs',len(R),'chosen with an alternative',R.groupby(['s','bin']).ngroups)
z=R.sort_values('gain',ascending=False).drop_duplicates(['s','bin']);print('alt better by >10 / >20:',(z.gain>10).sum(),(z.gain>20).sum());print(z.head(25).to_string())
q=R[(R.acomp>=R.comp-1)&(R.acont<=R.cont-2)].sort_values('gain',ascending=False).drop_duplicates(['s','bin']);print('alt at least as complete (−1) and >=2 points cleaner',len(q));print(q.to_string())
R.to_csv('alternatives.tsv',sep='\t',index=False)
