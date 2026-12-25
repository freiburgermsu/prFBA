import os,pandas as pd,numpy as np
H=os.path.expanduser('~');RES=f'{H}/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results'
A=pd.read_csv('added.tsv',sep='\t');P=pd.read_csv('prod.tsv',sep='\t')
print(len(A),A.groupby('pilot').size().to_dict(),'inkept',A.inkept.sum(),'same_c1',A.same_c1.sum(),'same_g',A.same_g.sum(),A.same_g.isna().sum())
print('raw c2 missing',A.raw_c2.isna().sum(),'g05',A.g05.value_counts(dropna=False).to_dict())
A['c2diff']=(A.raw_c2-A.comp).abs();A['x2diff']=(A.raw_x2-A.cont).abs();print('raw C2 vs comp differ',A[(A.c2diff>0)|(A.x2diff>0)][['sample','bin','comp','raw_c2','cont','raw_x2','model']].to_string())
c2=(A.comp>=50)&(A.cont<10);A['g']=A.g20.astype(bool);A['keep']=c2&A.g&(A.c1>=30)
print('c2 ok',c2.sum(),'raw',((A.raw_c2>=50)&(A.raw_x2<10)).sum());A['hq']=(A.comp>=90)&(A.cont<5);A['c15010']=(A.c1>=50)&(A.c1x<10)
for n,t in (('pilot',A[A.pilot]),('29',A[~A.pilot]),('all',A)):
    k=t[t.keep];print(n,len(t),'gfail',(~t.g).sum(),'low',(t.c1<30).sum(),'keep',len(k),'hq',k.hq.sum(),'c1 50/10',k.c15010.sum(),'c1x>=10',(k.c1x>=10).sum(),'med',k.comp.median(),k.cont.median(),'c1 med',k.c1.median(),k.c1x.median(),'cls',k.cls.value_counts().to_dict(),'mbp',k.bp.sum()/1e6,'<600kb',(t.bp<600000).sum(),(k.bp<600000).sum())
print(A[~A.keep].T.to_string())
print('kept hq all added',A.hq.sum()); K=A[A.keep]
print('minimum margins',K.comp.min(),K.cont.max(),K.c1.min(),K.css20.max()); print('c1<50',(K.c1<50).sum(),'c1x>=10',(K.c1x>=10).sum(),'both',((K.c1<50)&(K.c1x>=10)).sum())
print(K[K.c1x>=10][['sample','bin','comp','cont','c1','c1x','pilot']].sort_values('c1x').to_string())
T=pd.read_csv(f'{RES}/all39_keep.tsv',sep='\t');M=A.merge(T,on=['sample','bin'],suffixes=('','_t'),validate='1:1');print(len(M),'keep eq',(M.keep==M.keep_t).all(),'comp',(M.comp==M.comp_t).all(),(M.cont==M.cont_t).all(),(M.c1==M.checkm1_comp).all(),(M.c1x==M.checkm1_cont).all(),(M.g==M.pass_block20).all(),(M.css20==M.css_block20).all(),(M.bp==M.bp_t).all(),(M.hash==M.hash_t).all(),(M.cls==M.cls_t).all(),(M.hq==M.hq_t).all(),(M.pilot==M.pilot_t).all(),(M.n==M.n_contigs).all(),(M.sp==M.species).mean(),(M.c15010==M.checkm1_50_10).all())
P['ok']=(P.comp>=50)&(P.cont<10)&(P.g==1);print('prod',len(P),'keep',(P.keep==1).sum(),'rule eq',(P.ok==(P.keep==1)).all());Q=P[P.keep==1];print('c1 na',Q.c1.isna().sum(),Q[Q.c1<30].to_string());print('30-40',Q[(Q.c1>=30)&(Q.c1<40)][['mag','c1']].values.tolist());R=Q[Q.c1>=30];print(len(R),'hq',((R.comp>=90)&(R.cont<5)).sum(),(R.hq==1).sum(),'bp',R.bp.sum(),(P.bp==P.bp_tab).all());print('prod c1x>=10',(R.c1x>=10).sum(),'50/10',((R.c1>=50)&(R.c1x<10)).sum(),'prod medians',R.comp.median(),R.cont.median())
F=pd.read_csv(f'{RES}/all39_final.tsv',sep='\t').set_index('scope');a=R.groupby('sample').size();b=K.groupby('sample').size();o=[(s,a[s],b.get(s,0),a[s]+b.get(s,0)) for s in a.index];print('tab eq',all((F.loc[s,['production','added','total']]==[x,y,z]).all() for s,x,y,z in o))
rep=open(f'{RES}/../RESULT_ALL39.md').read().split('## Per sample')[1];d={}
for l in rep.splitlines():
    c=[x.strip() for x in l.strip().strip('|').split('|')]
    for i in (0,4):
        if len(c)>=i+4 and c[i+1].isdigit(): d[c[i]]=tuple(map(int,c[i+1:i+4]))
print('report table',len(d),[(s,d.get(s),(x,y,z)) for s,x,y,z in o if d.get(s)!=(x,y,z)]);print('sum',np.array(list(d.values())).sum(0));print('samples with gain',(np.array(list(d.values()))[:,1]>0).sum())
A.to_csv('added2.tsv',sep='\t',index=False)
