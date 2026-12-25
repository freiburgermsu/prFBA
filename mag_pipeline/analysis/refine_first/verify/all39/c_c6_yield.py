"""Is the lower yield of the 29 samples (6.2 against 8.7 a sample) a fault? Per-sample candidates, passes, picks and pool sizes of all 39 samples from the raw tables."""
import os,json,glob,itertools,numpy as np,pandas as pd
pd.set_option('display.width',260,'display.max_columns',60,'display.max_rows',200)
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'; rng=np.random.default_rng(1); rows=[]
EARLY=["R2_C_D2","R2A_B_H2O","R2_restored_H2O","R1_A_D1","SF2_A_H2O"]
for root,g in ((f'{B}/pilot','pilot'),(f'{B}/all39/out','new')):
    for f in sorted(glob.glob(f'{root}/*/eval/summary.json')):
        s=f.split('/')[-3]; c=pd.read_csv(f'{root}/{s}/arm/F1/candidates.tsv',sep='\t'); G=pd.read_csv(f'{root}/{s}/eval/genomes.tsv',sep='\t'); G=G[G.arm=='F1_das']; a=G[G.source!='production']; p=pd.read_csv(f'{root}/{s}/arm/F1_das/picks.tsv',sep='\t') if os.path.exists(f'{root}/{s}/arm/F1_das/picks.tsv') else []
        q=pd.read_csv(f'{PR}/{s}.combined_031/final/refine_summary.tsv',sep='\t'); d=next(x for x in (f'/mnt/hot/prfba_taxfold_runs/explore_ab/multi/{s}',f'{B}/multi/{s}') if os.path.exists(f'{x}/c2b/cc1000_Q.tsv'))
        L=[int(l.split('_length_')[1].split('_')[0]) for l in open(f'{d}/sets/A.fa') if l[0]=='>']; kb=G[G.source=='production'].bp.sum(); L=np.array(L)
        rows.append(dict(sample=s,group='pilot early' if s in EARLY else 'pilot random' if g=='pilot' else 'new',kept=(G.source=='production').sum(),failed=len(q)-(G.source=='production').sum(),asm=L.sum()/1e6,asm5k=L[L>=5000].sum()/1e6,pool5k=(L[L>=5000].sum()-kb)/1e6,n50=0,cand=len(c),before=c.keep0.sum() if len(c) else 0,after=c.keep.sum() if len(c) else 0,noref=(~c.has_ref).sum() if len(c) else 0,picks=len(p),added=len(a)))
R=pd.DataFrame(rows); R.to_csv('yield.tsv',sep='\t',index=False); print(R.drop(columns='n50').round(0).to_string()); g=R.groupby('group').agg(n=('sample','size'),kept=('kept','sum'),asm=('asm','sum'),asm5k=('asm5k','sum'),pool5k=('pool5k','sum'),cand=('cand','sum'),before=('before','sum'),after=('after','sum'),picks=('picks','sum'),added=('added','sum')); print(g.round(0).to_string())
g['per_sample']=g.added/g.n; g['picks_per_pass']=g.picks/g.after; g['pass_rate']=g.after/g.cand; g['before_rate']=g.before/g.cand; g['cand_per_Mb_pool5k']=g.cand/g.pool5k; g['added_per_100Mb_pool5k']=100*g.added/g.pool5k; print(g.iloc[:,-6:].round(3).to_string())
n=R.group=='new'
def perm(v,k=200000):
    v=v.values.astype(float); o=v[~n].mean()-v[n].mean(); m=(~n).sum(); x=np.array([rng.permutation(v)[:m].mean() for _ in range(20000)]); t=v.sum(); d=x-(t-x*m)/(len(v)-m); return round(o,2),round((np.abs(d)>=abs(o)-1e-12).mean(),3)
print('pilot minus new, added per sample, permutation p',perm(R.added)); print('per kept MAG',perm(R.added/R.kept)); print('per 100 Mb of unbinned contigs >= 5 kb',perm(100*R.added/R.pool5k))
r=R[R.group!='pilot early'].reset_index(drop=True); m=r.group=='pilot random'; v=r.added.values; o=v[m].mean()-v[~m].mean(); x=np.array([rng.permutation(v)[:m.sum()].mean() for _ in range(20000)]); d=x-(v.sum()-x*m.sum())/(len(v)-m.sum()); print('five random pilot samples against the 29',round(v[m].mean(),2),round(v[~m].mean(),2),'p',round((abs(d)>=abs(o)-1e-12).mean(),3))
# prediction of the new samples from a one-variable fit on the ten
for z in ('pool5k','after','before','cand','failed'):
    p=R[~n]; b=(p.added.sum())/(p[z].sum()); print(z,'ratio from the pilot',round(b,4),'predicts',round(b*R[n][z].sum(),0),'for the 29; found',R[n].added.sum(),'spearman over 39',round(R[z].corr(R.added,method='spearman'),2))
