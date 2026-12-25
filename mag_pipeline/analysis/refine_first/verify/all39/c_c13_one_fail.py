import os,json,glob,hashlib,pandas as pd
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; s='SF2_A_D1'; O=f'{B}/all39/out/{s}'; A=pd.read_csv('added_gunc20.tsv',sep='\t'); r=A[(A['sample']==s)&(A.bin=='mb1500_Q.bin.1_sub')].iloc[0]; print(r.to_dict()); k=f'{s}__{r.hash}'; b=glob.glob(f'{B}/all39/gunc_check/batch*/out')[0]
print(pd.read_csv(f'{b}/GUNC.progenomes_2.1.maxCSS_level.tsv',sep='\t').set_index('genome').loc[k].to_dict()); g=pd.read_csv(f'{O}/score/gunc/all.tsv',sep='\t').set_index('genome'); print(g.loc[r.hash].to_dict())
p={};n=None
for l in open(f'{b}/gene_calls/{k}.genecalls.faa'):
    if l[0]=='>': n=l[1:].split()[0]; p[n]=[]
    else: p[n].append(l.strip())
c={}
for l in open(f'{O}/score/gunc/dmnd_cache.tsv'): x,v=l.rstrip('\n').split('\t',1); c.setdefault(x,v.split('\t')[0])
f=[x for x in glob.glob(f'{b}/diamond_output/*') if k in x]; h={l.split('\t')[0]:l.split('\t')[1] for l in open(f[0])}; d=[]
for q,v in p.items():
    x=c.get(hashlib.md5(''.join(v).encode()).hexdigest(),'absent'); y=h.get(q,'NOHIT')
    if x!=y: d.append((q,x,y))
print('proteins',len(p),'hits at 2.0',len(h),'other best hit',len(d),'absent from the 0.5 cache',sum(x[1]=='absent' for x in d)); print(d[:15])
C=pd.read_csv('cands.tsv',sep='\t'); print(C[(C['sample']==s)&(C.bin=='mb1500_Q.bin.1')][['bp0','bp','comp0','comp','cont','css0','css','keep','ref','status']].to_string()); print(pd.read_csv(f'{O}/eval/genomes.tsv',sep='\t').query('arm=="F1_das" and source!="production"')[['bin','bp','comp','cont','css','cls','holds_production']].to_string()); print(pd.read_csv(f'{O}/eval/arms.tsv',sep='\t')[['arm','kept','genomes_new','genomes_rescued','species','hq']].to_string())
z=C[~C.keep&(C.comp>=50)&(C.cont<10)&(C.g.astype(int)==0)]; print('candidates that fail on GUNC alone',len(z),'with CSS <=0.46',(z.css<=.46).sum()); print(z[z.css<=.46][['sample','bin','bp','comp','cont','css']].to_string())
