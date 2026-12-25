# DNA of the 265 that sits in production bins that fail the keep rule; those bins are in final/bins, so they are recruitment and greedy targets too
import pandas as pd,os,json,collections
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';RUNS=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all';RES=f'{H}/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results'
K=pd.read_csv(f'{RES}/all39_keep.tsv',sep='\t');K=K[K.keep];n=bp=0;F=set();tot=0;half=0;L=lambda c:int(c.split('_length_')[1].split('_')[0]);allf=0;fb=collections.Counter();ft=collections.Counter()
for s,g in K.groupby('sample'):
    d=f'{B}/pilot/{s}' if os.path.isdir(f'{B}/pilot/{s}') else f'{B}/all39/out/{s}';k=json.load(open(f'{d}/arm/F1_das/kept.json'))
    P=f'{RUNS}/{s}.combined_031/final';rs=pd.read_csv(f'{P}/refine_summary.tsv',sep='\t').set_index('mag');m=pd.read_csv(f'{P}/membership.tsv',sep='\t');bad=set(rs.index[rs.keep_final!=1]);own={c:x for c,x in zip(m.original_contig,m.mag) if x in bad}
    for c,x in own.items(): ft[x]+=L(c)
    for b in g.bin:
        i=[c for c in k[b]['contigs'] if c in own];n+=bool(i);bp+=sum(map(L,i));tot+=sum(map(L,k[b]['contigs']))
        for c in i: fb[own[c]]+=L(c)
    assert all(os.path.exists(f'{P}/bins/{x}.fa') for x in bad)
print('added genomes sharing contigs with failed production bins',n,'of',len(K),'Mbp',bp/1e6,'of',tot/1e6,'failed bins touched',len(fb),'losing >=50%',sum(fb[x]>=.5*ft[x] for x in fb))
