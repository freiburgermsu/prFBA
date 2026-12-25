"""One organism split over two genomes? Pairs (added, other genome of the arm) of one sample with near-disjoint single-copy gene sets and the same GC and coverage. Also: which evidence columns differ at round 0 in the 13 self-check MAGs; closest species-level pair in the run's own skani table."""
import os,json,glob,numpy as np,pandas as pd
from collections import defaultdict
pd.set_option('display.width',220,'display.max_columns',60)
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; O=f'{B}/all39/out'; PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'; tot={'bacteria':51,'archaea':38}; P=[]; best=[]
def gcs(s):
    d,n,g,t={},None,0,0
    for l in open(f'{B}/multi/{s}/sets/A.fa'):
        if l[0]=='>':
            if n: d[n]=(g,t)
            n=l[1:].split()[0]; g=t=0
        else: l=l.strip().upper(); g+=l.count('G')+l.count('C'); t+=len(l)
    d[n]=(g,t); return d
for f in sorted(glob.glob(f'{O}/*/eval/summary.json')):
    s=f.split('/')[-3]; k=json.load(open(f'{O}/{s}/arm/F1_das/kept.json')); add=[b for b,v in k.items() if v['source']!='production']
    if not add: continue
    gc=gcs(s); scg={z:defaultdict(set) for z in tot}
    for z in tot:
        for l in open(f'{B}/multi/{s}/das/prot.faa.{z}.scg'): a,b=l.rstrip('\n').split('\t')[:2]; scg[z][a.rsplit('_',1)[0]].add(b)
    I={}
    for b,v in k.items():
        c=v['contigs']; L=np.array([gc[x][1] for x in c]); m={z:set().union(*(scg[z].get(x,set()) for x in c)) for z in tot}; I[b]=dict(gc=sum(gc[x][0] for x in c)/L.sum(),cov=np.average([float(x.split('_cov_')[1]) for x in c],weights=L),m=m,dom=max(tot,key=lambda z:len(m[z])/tot[z]),comp=v['comp'])
    seen=set()
    for a in add:
        for b in k:
            if a==b or (b,a) in seen: continue
            seen.add((a,b)); x,y=I[a],I[b]
            if x['dom']!=y['dom']: continue
            z=x['dom']; p,q=x['m'][z],y['m'][z]; ov=len(p&q); P.append(dict(sample=s,a=a,b=b,na=len(p),nb=len(q),overlap=ov,expected=round(len(p)*len(q)/tot[z],1),union=len(p|q),dgc=round(abs(x['gc']-y['gc']),3),covr=round(max(x['cov'],y['cov'])/min(x['cov'],y['cov']),2),comp_a=x['comp'],comp_b=y['comp']))
    r=pd.read_csv(f'{O}/{s}/eval/skani.tsv',sep='\t'); r['q'],r['r']=[r[c].str.split('/').str[-1].str[:-3] for c in ('Query_file','Ref_file')]; hs=set(pd.read_csv(f'{O}/{s}/arm/F1_das/picks.tsv',sep='\t').query('keep').hash); r=r[(r.q!=r.r)&(r.q.isin(hs)|r.r.isin(hs))]
    for z in r.itertuples(): best.append((z.ANI,max(z.Align_fraction_ref,z.Align_fraction_query),s,z.q,z.r))
P=pd.DataFrame(P); P['ratio']=P.overlap/P.expected; P.to_csv('split_pairs.tsv',sep='\t',index=False); print('pairs',len(P),'overlap/expected: min',P.ratio.min().round(2),'1%',P.ratio.quantile(.01).round(2),'median',P.ratio.median().round(2)); print(P.sort_values('ratio').head(12).to_string()); z=P[(P.dgc<.02)&(P.covr<1.3)]; print('same GC (<0.02) and coverage (<1.3x):',len(z)); print(z.sort_values('ratio').head(8).to_string())
print('run\'s own skani: closest pairs that involve an added genome',sorted(best,reverse=True)[:4])
F=pd.read_csv('selfcheck.tsv',sep='\t'); F=F[~F.equal]
for r in F.itertuples():
    a,b=[pd.read_csv(f'{x}/iter0/audit/contig_evidence.tsv',sep='\t',low_memory=False,dtype=str,keep_default_na=False).query('mag==@r.mag').set_index('contig') for x in (f'{PR}/{r.sample}.combined_031',f'{O}/{r.sample}/run/self')]; b=b.loc[a.index]; d={c:int((a[c]!=b[c]).sum()) for c in a.columns if (a[c]!=b[c]).any()}; print(r.mag,{c:n for c,n in d.items()})
