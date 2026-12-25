import os,glob,json,pandas as pd,subprocess
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
A=pd.read_csv('added2.tsv',sep='\t');P=pd.read_csv('prod.tsv',sep='\t')
L=[]
for r in P.itertuples(): L.append((f'{PR}/{r.sample}.combined_031/final/bins/{r.mag}.fa','K' if r.keep==1 else 'F',r.sample,r.mag))
for r in A.itertuples(): L.append((f"{B}/{'pilot' if r.pilot else 'all39/out'}/{r.sample}/eval/fa/{r.hash}.fa",'A',r.sample,f'{r.sample}__{r.bin}#{r.hash}'))
s='R2_restored_D_shore';L.append((f'{B}/all39/out/{s}/run/F1.mx1000_Q/final/bins/{s}__mx1000_Q.Bin.046.fa','C',s,'clean046'))
D=pd.DataFrame(L,columns=['path','kind','sample','name']);assert D.path.map(os.path.exists).all() and D.path.is_unique;D.to_csv('sk.map.tsv',sep='\t',index=False);D.path.to_csv('sk.list',index=False,header=False)
subprocess.check_call([f'{H}/Documents/prFBA/bin/skani','dist','--ql','sk.list','--rl','sk.list','-t','4','-o','sk.tsv'])
