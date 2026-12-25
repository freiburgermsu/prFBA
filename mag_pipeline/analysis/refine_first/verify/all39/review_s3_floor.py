# The three MAGs under the CheckM1 floor were frozen as kept. Which first-round bins would have looked different had their contigs been free?
# Writes the changed bins (bin minus the other kept MAGs' contigs, floor MAG's contigs left in) for CheckM2.
import os,sys,json,hashlib,pandas as pd
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';W=f'{B}/all39/check/report_review/floor';os.makedirs(f'{W}/in',exist_ok=True)
def fa(p):
    d={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0].split('|')[-1];d[n]=[]
        else: d[n].append(l.strip().upper())
    return {k:''.join(v) for k,v in d.items()}
hs=lambda cs:hashlib.sha1("\n".join(sorted(cs)).encode()).hexdigest()[:16];rows=[]
for s,m in [("R2A_B_H2O","maxbin2.Bin.005"),("SF2_B_H2O","maxbin2.Bin.006"),("SF2_C_H2O","metabat2.bin.058")]:
    P=next(p for p in ("/mnt/hot/prfba_taxfold_runs/explore_ab/multi/"+s,B+"/multi/"+s) if os.path.exists(p+"/c2b/cc1000_Q.tsv"));O=f"{B}/pilot/{s}" if os.path.isdir(f"{B}/pilot/{s}") else f"{B}/all39/out/{s}"
    A=fa(f"{P}/sets/A.fa");k=json.load(open(f"{O}/arm/F1_das/kept.json"));pk={b:set(v['contigs']) for b,v in k.items() if v['source']=='production'};ad={b:set(v['contigs']) for b,v in k.items() if v['source']!='production'}
    fl=pk[f"{s}__{m}"];oth=set().union(*(c for b,c in pk.items() if b!=f"{s}__{m}"));L=lambda c:sum(len(A[x]) for x in c)
    sc=pd.concat([pd.read_csv(f,sep='\t') for f in (f"{O}/score/checkm2/all.tsv",) if os.path.exists(f)]).drop_duplicates('Name').set_index('Name')
    cand=pd.read_csv(f"{O}/arm/F1/candidates.tsv",sep='\t');n=0
    for st in ("mb2500_prod","mx1000_prod","cc2500_prod"):
        t=pd.read_csv(f"{P}/c2b/{st}.tsv",sep='\t',header=None,names=['c','b'],dtype=str)
        for b,g in t.groupby('b'):
            c=set(g.c);alt=c-oth;run=alt-fl
            if alt==run or L(alt)<250000: continue
            h=hs(alt);n+=1;c0=cand[(cand.set==st)&(cand.bin==b)]
            rows.append(dict(sample=s,set=st,bin=b,hash=h,alt_bp=L(alt),run_bp=L(run),floor_bp=L(alt&fl),run_c2=sc.Completeness.get(hs(run)),run_x2=sc.Contamination.get(hs(run)),cand_final=c0[['comp','cont','gunc','keep']].values.tolist(),floor_raw=(alt>=fl)))
            pos={x:i for i,x in enumerate(A)}
            with open(f"{W}/in/{h}.fa",'w') as o: [o.write(f">{x}\n{A[x]}\n") for x in sorted(alt,key=pos.get)]
    print(s,m,'floor contigs',len(fl),L(fl),'added genomes',len(ad),'bins to score',n)
R=pd.DataFrame(rows);R.to_csv(f"{W}/bins.tsv",sep='\t',index=False);print(R.to_string())
