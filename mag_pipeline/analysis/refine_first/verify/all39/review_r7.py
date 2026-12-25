import os,json,glob,collections,numpy as np,pandas as pd
pd.set_option('display.width',250,'display.max_columns',60,'display.max_rows',100)
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';s='R2_restored_D_shore';O=f'{B}/all39/out/{s}'
def fa(p):
    q={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0].split('|')[-1];q[n]=[]
        else:q[n].append(l.strip().upper())
    return {a:''.join(b) for a,b in q.items()}
X=fa(f'{O}/eval/fa/2593792717d70f5a.fa');Y=fa(f'{O}/run/F1.mx1000_Q/final/bins/{s}__mx1000_Q.Bin.046.fa')
bp=lambda d,k=None:sum(len(v) for c,v in d.items() if k is None or c in k)
print('chosen',len(X),bp(X),'clean',len(Y),bp(Y),'shared',bp(X,set(Y)),'only chosen',bp(X)-bp(X,set(Y)),'only clean',bp(Y)-bp(Y,set(X)))
M={z:collections.defaultdict(set) for z in ('bacteria','archaea')}
for z in M:
    for l in open(f'{B}/multi/{s}/das/prot.faa.{z}.scg'): a,b=l.rstrip('\n').split('\t')[:2];M[z][a.rsplit('_',1)[0]].add(b)
m=M['bacteria'];mx=set().union(*(m[c] for c in X if c in m));my=set().union(*(m[c] for c in Y if c in m));print('markers',len(mx),len(my),'only chosen',mx-my)
print([(c,len(X[c]),m[c]) for c in X if c in m and c not in Y])
e=[]
for f in glob.glob(f'{O}/run/F1.mb1500_Q/iter*/audit/contig_evidence.tsv'):
    t=pd.read_csv(f,sep='\t',low_memory=False);e.append(t[t.mag==f'{s}__mb1500_Q.bin.11'].assign(it=int(f.split('/iter')[1].split('/')[0])))
e=pd.concat(e).sort_values('it').drop_duplicates('contig',keep='last');e['c']=e.contig.str.split('|').str[-1];e=e[e.c.isin(X)];print('evidence',len(e));e['inclean']=e.c.isin(Y);e['mk']=e.c.map(lambda c:len(m.get(c,())))
core=(e.cov_own>=8)&e.gc.between(.60,.73);print('core share',e.length[core].sum()/e.length.sum(),'rest',e.length[~core].sum(),e.length[~core].sum()/e.length.sum());off=(e.gc-.67).abs()>.10;print('GC off',e.length[off].sum()/e.length.sum())
print('rest in clean',e.length[~core&e.inclean].sum(),'rest not in clean',e.length[~core&~e.inclean].sum(),'core not in clean',e.length[core&~e.inclean].sum())
print('by bp cov median core/rest',np.average(e.cov_own[core],weights=e.length[core]),np.average(e.cov_own[~core],weights=e.length[~core]))
g=e[~core].groupby(e.gunc_contig_clade.astype(str)).length.sum().sort_values(ascending=False);print(g.head(8));g=e[core].groupby(e.gunc_contig_clade.astype(str)).length.sum().sort_values(ascending=False);print(g.head(4))
gm=e.gunc_frac_mag_clade;print('rest: share with frac_mag_clade<0.5',e.length[~core&(gm<.5)].sum()/e.length[~core].sum(),'n genes>=3 & 0',e.length[~core&(e.gunc_n_genes>=3)&(gm==0)].sum()/e.length[~core].sum(),'overall foreign',e.length[(e.gunc_n_genes>=3)&(gm==0)].sum()/e.length.sum())
print(e[(e.mk>0)&~core][['c','length','gc','cov_own','gunc_contig_clade','gunc_frac_mag_clade','gunc_n_genes','mk','inclean']].to_string())
print('only-in-chosen markers with contigs', [(c,len(X[c]),sorted(m[c]-my)) for c in X if c in m and m[c]-my])
k=json.load(open(f'{O}/arm/F1_das/kept.json'));print('clean overlaps other kept genomes',{b:bp(Y,set(v['contigs'])) for b,v in k.items() if set(v['contigs'])&set(Y)})
tot=51
def score(d): 
    u=[x for c in d for x in m.get(c,())];return len(set(u)),len(u)
print(score(X),score(Y))
A=pd.read_csv(f'{O}/arm/F1_das/{s}_allBins.eval',sep='\t') if os.path.exists(f'{O}/arm/F1_das/{s}_allBins.eval') else None
T=pd.read_csv(f'{B}/all39/check/recount/c/marker_origin.tsv',sep='\t');print(len(T));T['drop']=T.pct-T.pct_wo_lowcov;print(T.sort_values('drop',ascending=False).head(8).to_string());print(T.sort_values('foreign_share',ascending=False).head(10).to_string());print('drop below 50 wo foreign',(T.pct_wo_foreign<50).sum())
Z=pd.read_csv(f'{B}/all39/check/recount/c/gc_scg.tsv',sep='\t');print(Z.sort_values('off_share',ascending=False).head(8).to_string())
