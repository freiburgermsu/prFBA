# proteins of the code 4/25 genomes against verify1's own translation (table-4 calls, UGA marked @)
import gzip,hashlib,collections,numpy as np,pandas as pd,pyarrow.parquet as pq,pyarrow.compute as pc
G=pd.read_parquet("genomes_s.parquet").set_index("genome_id"); want=G[(G.code!=11)]; S=collections.defaultdict(list); g=None
for l in gzip.open("../../verify1/uga_all.faa.gz","rt"):
    if l[0]==">": g=l[1:].split("|")[0]; k=g in want.index
    elif k: S[g].append(l.strip())
print("code 4/25 genomes",len(want),"with sequences here",len(S)); tot=same=eqn=0; bad=[]
for a,gs in want[want.index.isin(S)].groupby("archive_oid"):
    t=pq.read_table(f"../../full/cds/{a}.parquet",columns=["genome_id","ordinal","sha256"],filters=[("genome_id","in",list(gs.index))]).to_pandas()
    for g in gs.index:
        x=t[t.genome_id==g].sort_values("ordinal").sha256.tolist(); y=S[g]; aa={4:"W",25:"G"}[int(G.code[g])]
        if len(x)!=len(y): bad.append((g,len(x),len(y))); continue
        eqn+=1; n=0
        for h,p in zip(x,y):
            q=p.replace("@",aa); n+= h in (hashlib.sha256(("M"+q[1:]).encode()).digest(),hashlib.sha256(q.encode()).digest())
        tot+=len(x); same+=n
        if n<len(x): bad.append((g,len(x),n))
print("genomes with equal gene count",eqn,"genes",tot,"identical proteins",same,"exceptions",len(bad),bad[:20])
