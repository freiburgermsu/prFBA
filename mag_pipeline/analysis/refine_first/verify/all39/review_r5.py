import os,glob,json,pandas as pd,collections
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
A=pd.read_csv('added2.tsv',sep='\t');P=pd.read_csv('prod.tsv',sep='\t')
# production raw checkm1
q={}
for f in glob.glob(f'{PR}/*.combined_031/final/qc/checkm1/qa.tsv'):
    t=pd.read_csv(f,sep='\t')
    for r in t.itertuples(): q[r[1]]=(r.Completeness,r.Contamination)
P['raw']=P.mag.map(lambda m:q.get(m,(None,None))[0]);K=P[P.keep==1];print('prod raw final qa',K.raw.notna().sum(),'eq',(K.raw==K.c1).sum(),'missing',K[K.raw.isna()].shape[0]);print(K[(K.raw!=K.c1)&K.raw.notna()][['mag','c1','raw']]);
# unchanged ones: iter0 input
miss=K[K.raw.isna()];n=0
for s,t in miss.groupby('sample'):
    z=pd.read_csv(f'{PR}/{s}.combined_031/iter0/qc/qc.tsv',sep='\t').set_index('mag')
    n+=sum(z.loc[m].checkm1_completeness==c for m,c in zip(t.mag,t.c1))
print('unchanged MAGs with iter0 value equal',n,'of',len(miss))
low=['R2A_B_H2O__maxbin2.Bin.005','SF2_B_H2O__maxbin2.Bin.006','SF2_C_H2O__metabat2.bin.058'];print(P[P.mag.isin(low)][['mag','c1','raw']])
for m in low:
    for f in glob.glob(f'{H}/Documents/salterns_rollout_local/rollout*/qc/**/{m.split("__")[0]}/checkm1/qa.tsv',recursive=True): 
        t=pd.read_csv(f,sep='\t');u=t[t.iloc[:,0].astype(str).str.contains(m.split('__')[1],regex=False)];print(f,u.iloc[:,[0,11,12]].values.tolist())
# scores of added genomes: refinement qc.tsv
bad=0;src=collections.Counter()
for r in A.itertuples():
    d=f"{B}/{'pilot' if r.pilot else 'all39/out'}/{r.sample}";hit=[]
    for f in glob.glob(f'{d}/run/F1.*/iter*/qc/qc.tsv'):
        t=pd.read_csv(f,sep='\t');b=r.bin
        for u in t[t.mag.isin([f'{r.sample}__{b}',f'{r.sample}__{b[:-4]}'])&(t.bp==r.bp)&(t.n_contigs==r.n)].itertuples(): hit.append((u.checkm2_completeness,u.checkm2_contamination,int(u.gunc_pass),u.gunc_css))
    ok=(r.comp,r.cont) in {(a,b) for a,b,_,_ in hit}; src['qc' if ok else 'score' if r.raw_c2==r.comp and r.raw_x2==r.cont else 'none']+=1
    if not ok and not(r.raw_c2==r.comp): print(r.sample,r.bin,r.comp,r.cont,hit)
    if hit and not all(h[2]==1 for h in hit): print('gunc',r.sample,r.bin,hit)
print(src)
