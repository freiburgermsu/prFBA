import os,json,glob,collections,itertools,numpy as np,pandas as pd
pd.set_option('display.width',250,'display.max_columns',60,'display.max_rows',100)
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';O=f'{B}/all39/out';PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
A=pd.read_csv('added2.tsv',sep='\t');N=A[~A.pilot].copy()
# references, candidates
refs={};cand=[]
for s in sorted(set(A['sample'])|{'SF2_C_D1'}):
    d=f"{B}/pilot/{s}" if os.path.isdir(f'{B}/pilot/{s}') else f'{O}/{s}'
    c=pd.read_csv(f'{d}/arm/F1/candidates.tsv',sep='\t');c['sample']=s;cand.append(c)
C=pd.concat(cand);new=[s for s in C['sample'].unique() if not os.path.isdir(f'{B}/pilot/{s}')]
print('SF2_C_D1',len(C[C['sample']=='SF2_C_D1']),'keep',C[C['sample']=='SF2_C_D1'].keep.sum(),'keep0',C[C['sample']=='SF2_C_D1'].keep0.sum())
def ref(r):
    c=C[C['sample']==r['sample']];q=c[c.bin==r.bin]
    if not len(q): q=c[c.bin==r.bin[:-4]]
    q=q[q.keep] if len(q)>1 else q
    return q.has_ref.iloc[0]
A['ref']=A.apply(ref,axis=1);print('no ref: 29',(~A[~A.pilot].ref.astype(bool)).sum(),'pilot',(~A[A.pilot].ref.astype(bool)).sum(),'of 265',(~A[A.keep].ref.astype(bool)).sum())
cn=C[C['sample'].isin(new)];print('cands 29',len(cn),'pass before',cn.keep0.sum(),'after',cn.keep.sum(),'fail GUNC only',((cn.comp>=50)&(cn.cont<10)&~cn.gunc.astype(bool)).sum(),'css<=.46',((cn.comp>=50)&(cn.cont<10)&~cn.gunc.astype(bool)&(cn.css<=.465)).sum(),cn[(cn.comp>=50)&(cn.cont<10)&~cn.gunc.astype(bool)&(cn.css<=.465)][['sample','set','bin','css']].values.tolist())
cp=C[~C['sample'].isin(new)];print('pilot cands',len(cp),'fail GUNC only css<=.465',((cp.comp>=50)&(cp.cont<10)&~cp.gunc.astype(bool)&(cp.css<=.465)).sum())
print('small',A[A.bp<600000][['sample','bin','bp','comp','cont','c1','c1x','lineage','pilot','ref','cls']].to_string())
# picks failing
P=pd.concat([pd.read_csv(f,sep='\t') if os.path.getsize(f)>5 else pd.DataFrame() for f in glob.glob(f'{O}/*/arm/F1_das/picks.tsv')]);print('picks 29',len(P),'keep',P["keep"].sum());print(P[~P["keep"].astype(bool)].to_string())
# yield
a=N.groupby('sample').size().reindex(new,fill_value=0).values;b=A[A.pilot].groupby('sample').size().values;print('yield',a.mean(),b.mean(),a.sum(),b.sum(),len(a),len(b),sorted(a),sorted(b))
v=np.r_[b,a].astype(float);rng=np.random.default_rng(7);d0=b.mean()-a.mean();R=np.array([rng.permutation(v)[:10].mean() for _ in range(200000)]);d=R-(v.sum()-R*10)/29;print('perm p two-sided',(abs(d)>=abs(d0)-1e-9).mean())
from scipy import stats;print('MWU',stats.mannwhitneyu(b,a).pvalue,'welch',stats.ttest_ind(b,a,equal_var=False).pvalue)
# noise from raw
def qc(d): return {int(f.split('/iter')[1].split('/')[0]):pd.read_csv(f,sep='\t').set_index('mag') for f in glob.glob(f'{d}/iter*/qc/qc.tsv')}
def rem(f):
    r=pd.read_csv(f,sep='\t');return {m:set(zip(g.contig,g.iteration)) for m,g in r.groupby('mag')}
rows=[]
for s in new:
    p,q=f'{PR}/{s}.combined_031',f'{O}/{s}/run/self';a1,a2=qc(p),qc(q);r1,r2=rem(f'{p}/final/removed_contigs.tsv'),rem(f'{q}/final/removed_contigs.tsv')
    for k in a1:
        if k not in a2: continue
        for m in a1[k].index.intersection(a2[k].index):
            x,y=a1[k].loc[m],a2[k].loc[m];same=x.n_contigs==y.n_contigs and x.bp==y.bp and x.n50==y.n50 and {c for c,i in r1.get(m,()) if i<k}=={c for c,i in r2.get(m,()) if i<k}
            if same: rows.append((s,m,k,x.checkm2_completeness,y.checkm2_completeness,x.checkm2_contamination,y.checkm2_contamination,x.checkm2_model,y.checkm2_model))
Z=pd.DataFrame(rows,columns='s m k ca cb xa xb ma mb'.split());dc=(Z.ca-Z.cb).abs();dx=(Z.xa-Z.xb).abs();print('pairs',len(Z),'comp>1',(dc>1).sum(),'cont>1',(dx>1).sum(),'either',((dc>1)|(dx>1)).sum(),'any diff',((dc>0)|(dx>0)).sum(),'max',dc.max(),dx.max());print(Z[(dc>1)|(dx>1)].to_string())
def ex(T,k=300):
    t=0
    for u in T.itertuples():
        i=(Z.cb-u.comp).abs().argsort()[:k];t+=((u.comp+(Z.ca-Z.cb).values[i])<50).mean();i=(Z.xb-u.cont).abs().argsort()[:k];t+=((u.cont+(Z.xa-Z.xb).values[i])>=10).mean()
    return t
print('expected loss 180',ex(N),'265',ex(A[A.keep]))
