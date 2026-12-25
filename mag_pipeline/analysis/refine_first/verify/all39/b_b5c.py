import pandas as pd, os, glob
H=os.path.expanduser('~'); PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'; O=f'{H}/magp_refine_first/all39/out'; rd=lambda p:pd.read_csv(p,sep='\t',low_memory=False)
from collections import Counter
C=Counter(); tot=0
for f in sorted(glob.glob(f'{O}/*/eval/self_check.tsv')):
    t=rd(f); s=t['sample'][0]; P=f'{PR}/{s}.combined_031'; Q=f'{O}/{s}/run/self'; t=t[~t.contigs_equal]
    a,b=rd(f'{P}/iter0/audit/contig_evidence.tsv').set_index('contig'),rd(f'{Q}/iter0/audit/contig_evidence.tsv').set_index('contig')
    # all contigs of iteration 0: which evidence columns differ between production and here
    assert set(a.index)==set(b.index),s; b=b.loc[a.index]; tot+=len(a); d={}
    for c in a.columns:
        x,y=a[c],b[c]; n=(~((x==y)|(x.isna()&y.isna()))).sum() if not (pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y)) else ((x.astype(float)-y.astype(float)).abs()>1e-6).sum()+(x.isna()!=y.isna()).sum()
        if n: d[c]=int(n); C[c]+=int(n)
    print(s,len(a),d)
    for r in t.itertuples():
        m=f'{s}__{r.bin}'; z=a.index[(a.mag==m)&(a.decision.astype(str)!=b.decision.astype(str))]
        for c in z: 
            k=[q for q in a.columns if str(a.at[c,q])!=str(b.at[c,q])]; print('   ',c,a.at[c,'length'],{q:(a.at[c,q],b.at[c,q]) for q in k if q not in('reason','evidence')})
print('all iteration-0 contigs of the 29 self checks',tot,dict(C))
