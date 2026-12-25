import pandas as pd, os, glob, json
pd.set_option('display.width',260,'display.max_columns',60,'display.max_colwidth',90)
H=os.path.expanduser('~'); P=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all/R2_A_D2.combined_031'; Q=f'{H}/magp_refine_first/all39/out/R2_A_D2/run/self'; m='R2_A_D2__maxbin2.Bin.007_sub'
rd=lambda p:pd.read_csv(p,sep='\t',low_memory=False)
for i in (0,1):
    for lab,r in (('prod',P),('here',Q)):
        f=f'{r}/iter{i}/audit/contig_evidence.tsv'
        if not os.path.exists(f): print(lab,i,'none'); continue
        e=rd(f); print(lab,i,list(e.columns)[:40] if i==0 and lab=='prod' else ''); e=e[(e.mag==m)]; z=e[e.decision.astype(str).str.startswith('REMOVE')]; print(z[['contig','length','decision']].to_string(index=False))
for lab,r in (('prod',P),('here',Q)):
    for i in range(0,6):
        f=f'{r}/iter{i}/qc/qc.tsv'
        if os.path.exists(f):
            q=rd(f); q=q[q.mag==m]; print(lab,i,q[[c for c in q if c in('n_contigs','bp','checkm2_model','checkm2_completeness','checkm2_general_completeness','checkm2_specific_completeness','checkm2_contamination','gunc_css','gunc_pass','gunc_contamination_portion','gunc_level')]].to_string(index=False,header=i==0))
print(glob.glob(f'{P}/iter1/rejected/*'))
for f in glob.glob(f'{P}/iter1/rejected/{m}*'):
    if f.endswith('.fa'):
        a={l[1:].split()[0].split('|')[-1] for l in open(f) if l[0]=='>'}; print('prod rejected proposal contigs',len(a))
t=rd(f'{P}/final/unapplied_removals.tsv'); print(t[t.mag==m].to_string(index=False))
