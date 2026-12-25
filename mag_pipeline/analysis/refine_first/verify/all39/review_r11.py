import os,glob,json,collections,pandas as pd
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';A=pd.read_csv('added2.tsv',sep='\t')
c=collections.Counter();first=[];last=[];bad=[]
for f in glob.glob(f'{B}/all39/state/*.json'):
    a=json.load(open(f))
    if not isinstance(a,list): continue
    for i,x in enumerate(a):
        c[(x.get('rc'),i==len(a)-1)]+=1;first.append(x.get('start'))
        if x.get('rc')!=0: bad.append((os.path.basename(f),x))
print(c,min(filter(None,first)));print(bad[:12])
R=f'{H}/Documents/salterns_rollout_local';n=ok=0;miss=[]
for s,t in A.groupby('sample'):
    want={}
    for r in t.itertuples():
        d=f"{B}/{'pilot' if r.pilot else 'all39/out'}/{s}/eval/fa/{r.hash}.fa";k=None
        for l in open(d):
            if l[0]=='>': k=l[1:].split()[0].split('|')[-1];want[k]=[]
            else: want[k].append(l.strip().upper())
    p=[x for x in (f'{R}/rollout/{s}/asm/contigs.fa',f'{R}/rollout_poplar/{s}/asm/contigs.fa',f'{B}/multi/{s}/sets/A.fa',f'/mnt/hot/prfba_taxfold_runs/explore_ab/multi/{s}/sets/A.fa') if os.path.exists(x)]
    if not p: miss.append(s);continue
    k=None;g={}
    for l in open(p[0]):
        if l[0]=='>': k=l[1:].split()[0];k=k if k in want else None;g.setdefault(k,[]) if k else None
        elif k: g[k].append(l.strip().upper())
    n+=len(want);ok+=sum(''.join(g.get(x,['#']))==''.join(v) for x,v in want.items())
print('contigs',n,'equal to assembly',ok,'no assembly',miss,'samples',A['sample'].nunique())
