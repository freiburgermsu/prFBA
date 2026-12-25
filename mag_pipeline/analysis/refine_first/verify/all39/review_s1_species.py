import pandas as pd,os,glob
H=os.path.expanduser('~');RES=f'{H}/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results'
K=pd.read_csv(f'{RES}/all39_keep.tsv',sep='\t');print(K.columns.tolist());k=K[K.keep]
print('species of 265',k.species_across.nunique(),k.species_across.value_counts().value_counts().sort_index().to_dict())
for c in K.columns:
    if K[c].dtype==bool: print(c,k[c].sum())
print(open(f'{RES}/all39_final.json').read()[:3000])
print(pd.read_csv(f'{RES}/all39_final.tsv',sep='\t').head(5).to_string())
P=pd.read_csv('prod.tsv',sep='\t');P=P[(P.keep==1)];Q=P[P.c1>=30]
print('today 1051: median comp/cont',Q.comp.median(),Q.cont.median(),'hq',Q.hq.sum(),'c1x>=10',(Q.c1x>=10).sum(),'50/10',((Q.c1>=50)&(Q.c1x<10)).sum(),'comp<60',(Q.comp<60).mean())
# comparable: today's non-HQ
N=Q[Q.hq!=1];print('today non-HQ',len(N),N.comp.median(),N.cont.median(),'c1x>=10',(N.c1x>=10).mean())
A=pd.read_csv('added2.tsv',sep='\t');A=A[A.keep];print('added',len(A),'c1x>=10',(A.c1x>=10).mean(),'<50',(A.c1<50).sum())
print('Mbp added',A.bp.sum()/1e6,'today',Q.bp.sum()/1e6)
