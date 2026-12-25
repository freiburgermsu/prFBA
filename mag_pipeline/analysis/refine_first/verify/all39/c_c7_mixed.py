"""Do the odd-GC parts of the added genomes hold second copies of single-copy genes? All 267 added genomes (29 + pilot); SCG calls of DAS Tool (protein names carry the contig)."""
import os,json,glob,numpy as np,pandas as pd
from collections import defaultdict
pd.set_option('display.width',260,'display.max_columns',60,'display.max_rows',200)
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; rows=[]; keepx={}
def fa(p):
    q={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0]; q[n]=[]
        else: q[n].append(l.strip().upper())
    return {a:''.join(b) for a,b in q.items()}
for root,g in ((f'{B}/pilot','pilot'),(f'{B}/all39/out','new')):
    for s in sorted(os.listdir(root)):
        if not os.path.exists(f'{root}/{s}/eval/summary.json'): continue
        k=json.load(open(f'{root}/{s}/arm/F1_das/kept.json')); d=next(x for x in (f'/mnt/hot/prfba_taxfold_runs/explore_ab/multi/{s}',f'{B}/multi/{s}') if os.path.exists(f'{x}/c2b/cc1000_Q.tsv')); scg={z:defaultdict(list) for z in ('bacteria','archaea')}
        for z in scg:
            for l in open(f'{d}/das/prot.faa.{z}.scg'): a,b=l.rstrip('\n').split('\t')[:2]; scg[z][a.rsplit('_',1)[0]].append(b)
        G=pd.read_csv(f'{root}/{s}/eval/genomes.tsv',sep='\t'); G=G[(G.arm=='F1_das')&(G.source!='production')]
        for r in G.itertuples():
            q=fa(f'{root}/{s}/eval/fa/{r.hash}.fa'); assert set(q)==set(k[r.bin]['contigs']); n=list(q); L=np.array([len(q[c]) for c in n]); gc=np.array([(q[c].count('G')+q[c].count('C'))/len(q[c]) for c in n]); cov=np.array([float(c.split('_cov_')[1]) for c in n]); o=np.argsort(gc); med=gc[o][np.searchsorted(np.cumsum(L[o]),L.sum()/2)]; off=abs(gc-med)>.10
            z=max(scg,key=lambda z:len({x for c in n for x in scg[z].get(c,())})); core={x for c,f in zip(n,off) if not f for x in scg[z].get(c,())}; om=[x for c,f in zip(n,off) if f for x in scg[z].get(c,())]; al=[x for c in n for x in scg[z].get(c,())]
            rows.append(dict(group=g,sample=s,bin=r.bin,bp=r.bp,n=len(n),comp=r.comp,cont=r.cont,css=r.css,gc=round(med,3),off_share=round(L[off].sum()/L.sum(),4),off_kb=int(L[off].sum()/1000),off_n=int(off.sum()),scg_set=z,scg=len(set(al)),scg_extra=len(al)-len(set(al)),off_scg=len(om),off_scg_second_copy=sum(x in core for x in om),off_scg_new=len(set(om)-core),cov_main=round(np.average(cov[~off],weights=L[~off]),2),cov_off=round(np.average(cov[off],weights=L[off]),2) if off.any() else ''))
R=pd.DataFrame(rows); R.to_csv('gc_scg.tsv',sep='\t',index=False); print(R.groupby('group')[['off_share','scg','scg_extra']].describe(percentiles=[.5,.95]).T.round(3).to_string()); print(R.sort_values('off_share').tail(8).to_string()); print('highest SCG redundancy'); R['red']=R.scg_extra/R.scg.clip(lower=1); print(R.sort_values('red').tail(10).to_string()); print('few SCGs'); print(R.sort_values('scg').head(8).to_string())
