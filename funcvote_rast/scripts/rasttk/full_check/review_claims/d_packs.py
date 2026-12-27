import numpy as np,pandas as pd
A="arr/"; L=lambda x:np.load(A+x+".npy"); fc=np.load(A+"f_code.npy"); st=np.load(A+"f_stage.npy"); N=pd.read_parquet(A+"names.parquet").name; low=N.str.strip().str.lower(); hy=np.isin(fc,np.where(low=="hypothetical protein")[0])
row=L("row"); g=L("g"); n=len(fc); first=np.full(n,-1,np.int64); first[row[::-1]]=np.arange(len(row)-1,-1,-1); own=np.sort(first); r=row[own]; G=pd.read_parquet("genomes_x.parquet"); gg=g[own]; ct=L("ct")[own]
import hashlib,pyarrow.parquet as pq,os
P=pd.read_csv("../../full/packs.tsv",sep="\t"); print("packs",len(P),"own",len(r))
# verify plan for a few packs with sha of ids
f=pq.ParquetFile("../../full/out/functions.parquet"); rg=np.cumsum([0]+[f.metadata.row_group(i).num_rows for i in range(f.metadata.num_row_groups)])
test=[0,5000,11529]; need={p:r[p*20000:(p+1)*20000] for p in test}; got={p:[None]*len(v) for p,v in need.items()}
for i in range(f.metadata.num_row_groups):
    c=None
    for p,v in need.items():
        w=np.where((v>=rg[i])&(v<rg[i+1]))[0]
        if len(w):
            if c is None: c=f.read_row_group(i,columns=["sha256"])["sha256"]
            for k,x in zip(w,c.take(v[w]-rg[i]).to_pylist()): got[p][k]=x
for p in test: print("pack",p,"ids match plan:",hashlib.sha256(b"".join(got[p])).hexdigest()==P.ids_sha256[p])
pk=(np.arange(n)//20000).astype(np.int32); v2=(st[r]==2); v1=(st[r]==1); bl=(fc[r]<0); nm=~bl&~hy[r]; np.save(A+"own.npy",own)
Q=pd.read_csv("../packs.tsv",sep="\t"); m=len(P); B=lambda w:np.bincount(pk,weights=w,minlength=m).astype(int); print("counts per pack equal to raw pack counts (v2,v1,blank):",[(B(a)==Q[b]).all() for a,b in ((v2,"v2"),(v1,"v1"),(bl,"blank"))])
# paired test: genome that straddles a pack border
key=gg.astype(np.int64)*20000+pk; u,i,inv=np.unique(key,return_index=True,return_inverse=True); C=pd.DataFrame(dict(g=u//20000,p=u%20000,n=np.bincount(inv),v2=np.bincount(inv,weights=v2),v1=np.bincount(inv,weights=v1),nm=np.bincount(inv,weights=nm),bl=np.bincount(inv,weights=bl)))
s=C.merge(C.assign(p=C.p-1),on=["g","p"],suffixes=("","_b")); s=s[(s.n>=200)&(s.n_b>=200)]; 
for a in ("v2","v1","nm"):
    x=s[a]/s.n; y=s[a+"_b"]/s.n_b; q=(s[a]+s[a+"_b"])/(s.n+s.n_b); z=(x-y)/np.sqrt(np.maximum(q*(1-q),1e-4)*(1/s.n+1/s.n_b)); s["z_"+a]=z; s["d_"+a]=x-y; print(a,"pairs",len(s),"mean diff",round((x-y).mean(),5),"sd z",round(z.std(),2),"abs diff max",round((x-y).abs().max(),3),"n |diff|>0.2",int(((x-y).abs()>.2).sum()))
print(s.reindex(s.d_v2.abs().sort_values(ascending=False).index).head(12).assign(gid=lambda d:G.genome_id.iloc[d.g].values)[["gid","p","n","n_b","v2","v2_b","v1","v1_b","d_v2"]].to_string())
# runs without a v2 name inside a pack, in 500-protein windows
w=np.arange(n)//500; vw=np.bincount(w,weights=v2); lo=np.where(vw<=5)[0]; print("windows of 500 proteins with <=1% kmer_v2 names:",len(lo),"of",len(vw)); 
if len(lo): print(pd.Series(G.genome_id.iloc[gg[lo*500+250]].values).value_counts().head(20).to_dict())
# position effects within a pack
pos=(np.arange(n)%20000)//1000; print("v2 share by position in pack",np.round(np.bincount(pos,weights=v2)/np.bincount(pos),4).tolist()); print("v1 share by position",np.round(np.bincount(pos,weights=v1)/np.bincount(pos),4).tolist())
