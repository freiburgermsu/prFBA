import numpy as np,pandas as pd,re
A="arr/"; N=pd.read_parquet(A+"names.parquet").name.to_numpy(object); row=np.load(A+"row.npy"); fc=np.load(A+"f_code.npy"); st=np.load(A+"f_stage.npy"); hits=np.load(A+"f_hits.npy")
gc=fc[row]; T=len(gc); cnt=np.bincount(gc+1,minlength=len(N)+1); blank=cnt[0]; cnt=cnt[1:]; pc_=np.bincount(fc[fc>=0],minlength=len(N))
D=pd.DataFrame(dict(name=N,genes=cnt,prot=pc_)); D["len"]=D.name.str.len(); D.to_parquet("names_counts.parquet")
print("genes",T,"blank",blank)
low=D.name.str.strip().str.lower()
for s in ("hypothetical protein","hypothetical","uncharacterized protein"): print(s,D[low==s][["name","genes","prot"]].values.tolist())
import pandas as pd; G=pd.read_parquet("../../full/out/genomes.parquet"); R=pd.read_parquet("../recount.parquet"); print("genomes.parquet named/hyp",G.named.sum(),G.hypothetical.sum(),"recount",R.named.sum(),R.hypothetical.sum())
h=(low=="hypothetical protein").to_numpy(); named=~h
nt=cnt[named].sum(); print("named genes",nt,nt/T)
P={"contains 'hypothetical'":r"hypothetical","FIGnnn: hypothetical":r"^FIG\d+.*hypothetical","uncharacterized/uncharacterised":r"uncharacteri[sz]ed","unknown function / DUF / UPF":r"unknown function|\bDUF\d+|\bUPF\d+|unknown protein|protein of unknown","contains 'conserved protein'":r"conserved protein|conserved exported protein|conserved membrane protein","FIG only prefix":r"^FIG\d+","putative membrane protein-like":r"^(putative |probable |possible )?(conserved )?(integral |inner |exported |secreted )?(membrane|exported|secreted|cytoplasmic|lipo)protein$|^(putative |probable |possible )?(conserved )?(integral |inner )?(membrane|exported|secreted|cytoplasmic|periplasmic) protein$"}
anyp=np.zeros(len(D),bool)
for k,p in P.items():
    m=D.name.str.contains(p,case=False,regex=True).to_numpy()&named; print(f"{k}: strings {m.sum()} genes {cnt[m].sum()} = {100*cnt[m].sum()/nt:.2f}% of named, {100*cnt[m].sum()/T:.2f}% of all")
    if k!="FIG only prefix": anyp|=m
print("any uninformative",anyp.sum(),cnt[anyp].sum(),100*cnt[anyp].sum()/nt,100*cnt[anyp].sum()/T, "informative named share",100*(nt-cnt[anyp].sum())/T)
print(D[named].sort_values("genes",ascending=False).head(40).to_string())
print("non-ascii",D.name.str.contains(r"[^\x20-\x7e]").sum(),D[D.name.str.contains(r"[^\x20-\x7e]")].sort_values("genes",ascending=False).head(40).to_string())
print("replacement char / tabs / newline",D.name.str.contains("�|\t|\n|\r").sum())
print("html/escape",D[D.name.str.contains(r"&[a-z]+;|&#|%[0-9A-F]{2}|\\u|\\x|<[a-z]",regex=True)].sort_values("genes",ascending=False).head(20).to_string())
print("short names",D[D.len<=5].sort_values("genes",ascending=False).head(40).to_string()); print("long",D.sort_values("len",ascending=False).head(12).to_string())
print("len quantiles",D.len.quantile([0,.01,.5,.99,1]).to_dict()); print("length pile-up",D.len.value_counts().sort_index().tail(15).to_dict())
o=(D.name.str.count(r"\(")!=D.name.str.count(r"\)")); print("unbalanced (",o.sum(),D[o].genes.sum()); print(D[o].sort_values("genes",ascending=False).head(25).to_string())
o=D.name.str.contains(r"\(EC [^)]*$"); print("EC cut",o.sum(),D[o].genes.sum(),D[o].sort_values("genes",ascending=False).head(10).values.tolist())
o=D.name.str.contains(r"[,;/\-@(]$| (of|and|in|the|to|for|with)$",regex=True); print("ends oddly",o.sum(),D[o].genes.sum(),D[o].sort_values("genes",ascending=False).head(20).values.tolist())
print("once only",(D.genes==1).sum(), "zero",(D.genes==0).sum())
