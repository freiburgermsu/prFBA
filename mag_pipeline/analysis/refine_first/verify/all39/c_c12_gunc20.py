import os,json,glob,numpy as np,pandas as pd
pd.set_option('display.width',220,'display.max_columns',60)
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; A=pd.read_csv('added_risk.tsv',sep='\t'); u=pd.read_csv(f'{B}/all39/gunc_check/all.tsv',sep='\t').drop_duplicates('genome').set_index('genome'); raw=pd.read_csv(glob.glob(f'{B}/all39/gunc_check/batch*/out/GUNC*maxCSS_level.tsv')[0],sep='\t').set_index('genome'); assert (raw['clade_separation_score']==u.loc[raw.index].clade_separation_score).all()
A['key']=A['sample']+'__'+A.hash; print('added',len(A),'checked at block size 2.0',A.key.isin(u.index).sum(),'rows',len(u)); A['css20']=A.key.map(u.clade_separation_score); A['pass20']=A.key.map(u['pass.GUNC']); A['level20']=A.key.map(u.taxonomic_level); d=A.css20-A.css
print('fail at 2.0:',(~A.pass20.astype(bool)).sum(),'| CSS differs in',(d.abs()>.001).sum(),'max',d.abs().max().round(3),'>0.015:',(d.abs()>.015).sum()); print(A[~A.pass20.astype(bool)|(d.abs()>.015)|(A.css>=.44)][['sample','bin','bp','comp','cont','css','css20','pass20','rrs','trimmed']].to_string())
A.to_csv('added_gunc20.tsv',sep='\t',index=False)
# the 100% ANI pairs in the run's skani table
O=f'{B}/all39/out'; q=[]
for f in glob.glob(f'{O}/*/eval/skani.tsv'):
    s=f.split('/')[-3]; r=pd.read_csv(f,sep='\t'); r['q'],r['r']=[r[c].str.split('/').str[-1].str[:-3] for c in ('Query_file','Ref_file')]; r=r[r.q!=r.r]; g=pd.read_csv(f'{O}/{s}/eval/genomes.tsv',sep='\t'); add=set(g[(g.arm=='F1_das')&(g.source!='production')].hash); kept=set(g[g.arm=='R0'].hash); r=r[r.q.isin(add)|r.r.isin(add)]
    for z in r.itertuples(): o=z.r if z.q in add else z.q; q.append((s,'added' if o in add else 'kept' if o in kept else 'failed MAG',z.ANI,max(z.Align_fraction_ref,z.Align_fraction_query)))
q=pd.DataFrame(q,columns=['s','other','ani','af']); print(q.groupby('other').ani.describe().round(2).to_string()); print('with ANI>=95',q[q.ani>=95].groupby('other').size().to_dict())
