import numpy as np,pandas as pd
pd.set_option("display.width",250,"display.max_columns",40,"display.max_colwidth",110,"display.max_rows",300)
A="arr/"; L=lambda x:np.load(A+x+".npy"); N=pd.read_parquet(A+"names.parquet").name; low=N.str.strip().str.lower(); H=(low=="hypothetical protein").to_numpy()
fc=np.load(A+"f_code.npy"); st=np.load(A+"f_stage.npy"); hi=np.load(A+"f_hits.npy"); row=L("row"); c=fc[row]; s=st[row]; h=hi[row]; g=L("g"); b=L("b"); e=L("e"); ln=e-b+1; full=~L("pb")&~L("pe"); med=np.load(A+"med.npy"); tight=np.load(A+"tight.npy")
print("inner stop genes / with X:"); G=pd.read_parquet("genomes_s.parquet"); print(G.n_inner_stop.sum(),(G.n_inner_stop>0).sum(),G.n_with_x.sum(),G.n_empty.sum()); print(G.nlargest(5,"n_inner_stop")[["genome_id","code","r_n","n_inner_stop","tax"]].to_string())
print("gene nt length: min",ln.min(),"max",ln.max(),"<90",(ln<90).sum(),"<60",(ln<60).sum(),">30000",(ln>30000).sum(),">60000",(ln>60000).sum(),"not multiple of 3 and full",((ln%3!=0)&full).sum())
nm=(c>=0)&~H[np.maximum(c,0)]; hy=(c>=0)&H[np.maximum(c,0)]
for q,l in ((2,"kmer_v2"),(1,"kmer_v1")):
    m=s==q; print(l,"genes",m.sum(),"named",(m&nm).sum(),"hyp",(m&hy).sum(),"hits quantiles (named)",np.percentile(h[m&nm],[0,1,5,10,25,50,75,95,100]).tolist())
    for k in (1,2,3,4,5,6,8,10): print("   named with hits <=",k,(m&nm&(h<=k)).sum(),round(100*(m&nm&(h<=k)).sum()/(nm.sum()),2),"% of all named")
t=full&nm&tight[np.maximum(c,0)]; r=ln[t]/med[c[t]]; ok=(r>.75)&(r<1.33); hh=h[t]; ss=s[t]; bins=[-1,1,2,3,4,5,7,10,20,50,100,1e9]
for q,l in ((2,"kmer_v2"),(1,"kmer_v1")):
    m=ss==q; print(l,"length agreement",round(ok[m].mean(),4),m.sum()); x=pd.cut(hh[m],bins); print(pd.DataFrame(dict(b=x,ok=ok[m])).groupby("b",observed=True).ok.agg(["mean","size"]).round(3).to_string())
# extreme hits vs length: more hits than residues-7?
aa=ln//3; print("hits > protein length",(nm&(h>aa)).sum(), "max hits",h.max()); 
# v1 names present in v2 vocabulary?
v2v=np.zeros(len(N),bool); v2v[np.unique(c[s==2])]=True; v1v=np.zeros(len(N),bool); v1v[np.unique(c[s==1])]=True; print("distinct names v2",v2v.sum(),"v1",v1v.sum(),"v1 only strings",(v1v&~v2v).sum(),"genes with a v1-only string",((s==1)&(c>=0)&~v2v[np.maximum(c,0)]).sum(),"of v1 named",((s==1)&nm).sum())
x=np.bincount(c[(s==1)&nm],minlength=len(N)); y=np.bincount(c[(s==2)&nm],minlength=len(N)); D=pd.DataFrame(dict(name=N,v1=x,v2=y)); print(D.sort_values("v1",ascending=False).head(25).to_string())
