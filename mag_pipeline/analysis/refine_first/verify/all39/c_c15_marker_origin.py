"""How many of an added genome's single-copy markers sit on contigs that GUNC places elsewhere (>= 3 genes, none in the genome's own clade) and whose coverage is under half the genome's median? 29 samples and the pilot."""
import os,json,glob,numpy as np,pandas as pd
from collections import defaultdict
pd.set_option('display.width',240,'display.max_columns',60)
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; R=[]
for root,lab in ((f'{B}/all39/out','new'),(f'{B}/pilot','pilot')):
    for sf in sorted(glob.glob(f'{root}/*/eval/summary.json')):
        s=sf.split('/')[-3]; k=json.load(open(f'{root}/{s}/arm/F1_das/kept.json')); d=next(x for x in (f'/mnt/hot/prfba_taxfold_runs/explore_ab/multi/{s}',f'{B}/multi/{s}') if os.path.exists(f'{x}/c2b/cc1000_Q.tsv')); g={}
        for z in ('bacteria','archaea'):
            q=defaultdict(set)
            for l in open(f'{d}/das/prot.faa.{z}.scg'): a,b=l.rstrip('\n').split('\t')[:2]; q[a.rsplit('_',1)[0]].add(b)
            g[z]=q
        cand=pd.read_csv(f'{root}/{s}/arm/F1/candidates.tsv',sep='\t') if os.path.getsize(f'{root}/{s}/arm/F1/candidates.tsv')>5 else None; ev={}
        for b,v in k.items():
            if v['source']=='production': continue
            base=b if b in set(cand.bin) else b[:-4]; run=cand[cand.bin==base].run.iloc[0]
            if run not in ev: ev[run]={f:pd.read_csv(f,sep='\t',low_memory=False,usecols=['mag','contig','length','gc','cov_own','gunc_frac_mag_clade','gunc_n_genes','decision']) for f in glob.glob(f'{root}/{s}/run/{run}/iter*/audit/contig_evidence.tsv')}
            t=[(int(f.split('/iter')[1].split('/')[0]),x[x.mag==f'{s}__{base}']) for f,x in ev[run].items()]; t=max((x for x in t if len(x[1])),key=lambda x:x[0])[1].copy(); t['c']=t.contig.str.split('|').str[-1]; t=t[t.c.isin(v['contigs'])]
            o=t.sort_values('cov_own'); med=o.cov_own.iloc[np.searchsorted(o.length.cumsum(),o.length.sum()/2)]; fo=(t.gunc_n_genes>=3)&(t.gunc_frac_mag_clade==0); lo=fo&(t.cov_own<med/2)
            z=max(g,key=lambda z:len(set().union(*(g[z].get(c,set()) for c in v['contigs'])))); N={'bacteria':51,'archaea':38}[z]; m=lambda x:len(set().union(set(),*(g[z].get(c,set()) for c in x.c)))
            R.append(dict(group=lab,sample=s,bin=b,bp=t.length.sum(),n_ev=len(t),n=len(v['contigs']),comp=v['comp'],cont=v['cont'],css=v['css'],set=z,markers=m(t),pct=round(100*m(t)/N,1),foreign_share=round(t.length[fo].sum()/t.length.sum(),3),pct_wo_foreign=round(100*m(t[~fo])/N,1),foreign_lowcov_share=round(t.length[lo].sum()/t.length.sum(),3),pct_wo_lowcov=round(100*m(t[~lo])/N,1)))
R=pd.DataFrame(R); R.to_csv('marker_origin.tsv',sep='\t',index=False); print(R.groupby('group')[['pct','pct_wo_foreign','pct_wo_lowcov','foreign_share','foreign_lowcov_share']].agg(['median','min','max']).T.to_string())
for c in ('pct_wo_foreign','pct_wo_lowcov'): print(c,'drops below 50:',R[R[c]<50].groupby('group').size().to_dict(),'of',R.groupby('group').size().to_dict())
print(R[(R.pct_wo_lowcov<50)|(R.pct-R.pct_wo_lowcov>=8)].sort_values('pct_wo_lowcov').to_string())
