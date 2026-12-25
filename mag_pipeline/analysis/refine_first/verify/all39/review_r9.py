import os,pandas as pd,glob
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';W=f'{B}/all39/check/report_review/gunc/in'
for f in sorted(glob.glob(f'{B}/pilot/*/arm/F1/candidates.tsv')):
    s=f.split('/')[-4]
    if os.path.getsize(f)<=5: continue
    c=pd.read_csv(f,sep='\t');q=c[(c.comp>=50)&(c.cont<10)&~c.gunc.astype(bool)&(c.css<=.465)]
    for r in q.itertuples():
        p=f'{B}/pilot/{s}/run/{r.run}/final/bins/{s}__{r.bin}.fa';print(s,r.run,r.bin,r.comp,r.cont,r.css,os.path.exists(p));d=f'{W}/{s}__{r.run}__{r.bin}.fa';os.path.lexists(d) or os.symlink(p,d)
    p=f'{B}/pilot/{s}/arm/F1_das/picks.tsv'
    if os.path.exists(p) and os.path.getsize(p)>5:
        k=pd.read_csv(p,sep='\t');k=k[~k['keep'].astype(bool)]
        if len(k): print('failed picks pilot',k.to_string())
s='R2_B_D2';ids={l.split('\t')[0] for l in open(f'{B}/all39/out/{s}/arm/F1_das/{s}_DASTool_contig2bin.tsv') if l.rstrip('\n').split('\t')[1]=='cc1000_Q.cc.54_sub'}
o=open(f'{W}/{s}__cc.54_sub.fa','w');w=False;n=t=0
for l in open(f'{B}/multi/{s}/sets/A.fa'):
    if l[0]=='>': w=l[1:].split()[0] in ids;n+=w
    elif w: t+=len(l.strip())
    if w:o.write(l)
o.close();print(len(ids),n,t)
