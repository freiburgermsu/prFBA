import os,pandas as pd,numpy as np,json,glob
H=os.path.expanduser('~');B=f'{H}/magp_refine_first'
P=pd.read_csv('prod.tsv',sep='\t');print(P[P.ok!=(P.keep==1)].to_string() if 'ok' in P else '')
P['ok']=(P.comp>=50)&(P.cont<10)&(P.g==1);print(P[P.ok!=(P.keep==1)].to_string())
P['h']=(P.comp>=90)&(P.cont<5);print(P[(P.keep==1)&(P.h!=(P.hq==1))].to_string())
PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
t=pd.read_csv(f'{PR}/R2A_B_H2O.combined_031/final/refine_summary.tsv',sep='\t');print(t[t.mag.str.endswith('maxbin2.Bin.005')].T.to_string())
for f in glob.glob(f'{PR}/R2A_B_H2O.combined_031/iter*/qc/qc.tsv'): q=pd.read_csv(f,sep='\t');print(f,q[q.mag.str.endswith('maxbin2.Bin.005')].T.to_string())
