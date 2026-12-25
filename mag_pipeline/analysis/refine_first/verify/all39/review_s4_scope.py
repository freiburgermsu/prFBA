import pandas as pd,os,glob,json,collections,re
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';RUNS=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all';RES=f'{H}/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results'
K=pd.read_csv(f'{RES}/all39_keep.tsv',sep='\t');K=K[K.keep]
# 1 trimmed by DAS Tool after refinement: no refinement record of the final contig set
root=lambda s:f'{B}/pilot/{s}' if os.path.isdir(f'{B}/pilot/{s}') else f'{B}/all39/out/{s}'
tr=0;nr=0
for s,g in K.groupby('sample'):
    c=pd.read_csv(f'{root(s)}/arm/F1/candidates.tsv',sep='\t');p=pd.read_csv(f'{root(s)}/arm/F1_das/picks.tsv',sep='\t').set_index('hash')
    for r in g.itertuples():
        tr+=bool(p.loc[r.hash].trimmed)
        nr+= r.hash not in set(c.hash)
print('of 265: trimmed by DAS Tool after refinement',tr,'final contig set not a refined candidate',nr)
# 2 recruited contigs of today's MAGs that belong to added genomes
tot=collections.Counter();mg=set();ng=set();ss=set();cs=collections.Counter()
for s,g in K.groupby('sample'):
    kept=json.load(open(f'{root(s)}/arm/F1_das/kept.json'));new={c:b for b in g.bin for c in kept[b]['contigs']}
    rs=pd.read_csv(f'{RUNS}/{s}.combined_031/final/refine_summary.tsv',sep='\t').set_index('mag');km=set(rs.index[(rs.keep_final==1)&(rs.checkm1_completeness_final>=30)])
    ca=pd.read_csv(f'{RUNS}/{s}.combined_031/recruit/contig_assignments.tsv',sep='\t');ca['c']=ca.contig.str.split('|',n=1).str[1]
    h=ca[(ca.status=='RECRUITED')&ca.mag.isin(km)&ca.c.isin(new)];tot['n']+=len(h);tot['bp']+=h.length.sum();mg|=set(h.mag);ng|={(s,new[c]) for c in h.c};ss|={s} if len(h) else set()
    x=ca[ca.c.isin(new)];cs.update(x.groupby('status').length.sum().to_dict());tot['newbp_in_pool']+=x.length.sum()
print('recruited to today\'s kept MAGs but in added genomes',dict(tot),'MAGs',len(mg),'added genomes',len(ng),'samples',len(ss));print({k:round(v/1e6,2) for k,v in cs.items()})
# 3 species
sp=K.species_across.value_counts();print('species',K.species_across.nunique(),'species with >1 added genome',(sp>1).sum(),'genomes in them',sp[sp>1].sum())
# 4 share of assembled reads (coverage x length from contig headers), kept vs added
rows=[]
cov=lambda c:(lambda m:int(m[1])*float(m[2]))(re.search(r'_length_(\d+)_cov_([\d.]+)',c))
for s,g in K.groupby('sample'):
    P=next(p for p in ('/mnt/hot/prfba_taxfold_runs/explore_ab/multi/'+s,B+'/multi/'+s) if os.path.exists(p+'/sets/A.ids'))
    t=sum(cov(l) for l in open(P+'/sets/A.ids') if '_cov_' in l);kept=json.load(open(f'{root(s)}/arm/F1_das/kept.json'));a=sum(cov(c) for b in g.bin for c in kept[b]['contigs']);k=sum(cov(c) for v in kept.values() if v['source']=='production' for c in v['contigs']);rows.append((s,t,k,a))
R=pd.DataFrame(rows,columns='s all kept added'.split());R['k']=R.kept/R['all'];R['a']=R.added/R['all'];print('share of assembled bases x coverage (contigs >=1 kb): kept',R.kept.sum()/R['all'].sum(),'added',R.added.sum()/R['all'].sum(),'medians',R.k.median(),R.a.median(),R.a.min(),R.a.max())
