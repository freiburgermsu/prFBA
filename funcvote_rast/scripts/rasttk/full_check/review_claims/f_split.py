import numpy as np,pandas as pd
pd.set_option("display.width",300,"display.max_columns",60,"display.max_colwidth",130,"display.max_rows",400)
A="arr/"; L=lambda x:np.load(A+x+".npy"); N=pd.read_parquet(A+"names.parquet").name; low=N.str.strip().str.lower(); hyp=np.where(low=="hypothetical protein")[0]
fc=np.load(A+"f_code.npy"); c=fc[L("row")]; g=L("g"); ct=L("ct"); ar=L("ar"); b=L("b"); e=L("e"); s=L("s"); med=np.load(A+"med.npy"); tight=np.load(A+"tight.npy"); od=L("od")
G=pd.read_parquet("genomes_t.parquet"); n=len(G)
# order check: genes in file order are by contig and begin
adj=(g[1:]==g[:-1])&(ct[1:]==ct[:-1]); print("adjacent pairs",adj.sum(),"begin decreasing",(adj&(b[1:]<b[:-1])).sum(),"ordinal not +1",(adj&(od[1:]-od[:-1]!=1)).sum())
same=adj&(s[1:]==s[:-1])&(c[1:]==c[:-1])&(c[1:]>=0)&~np.isin(c[1:],hyp); same&=tight[np.maximum(c[1:],0)]
la=(e-b+1); both=la[1:]+la[:-1]; sm=same&(both<1.35*med[np.maximum(c[1:],0)])&(la[1:]<.8*med[np.maximum(c[1:],0)])&(la[:-1]<.8*med[np.maximum(c[1:],0)])   # two short neighbours that together make one gene
gap=b[1:]-e[:-1]-1; inf=sm&(((b[1:]-b[:-1])%3)==0)
# in frame along the strand: codon phase equal. begin%3 equality for + strand; end%3 for - strand
ph=np.where(s[1:]==1,(b[1:]-b[:-1])%3,(e[1:]-e[:-1])%3); inf=sm&(ph==0)
gg=g[1:]; G["split"]=np.bincount(gg[sm],minlength=n); G["split_inframe"]=np.bincount(gg[inf],minlength=n); G["split_rate"]=G.split/G.r_n
G["fr"]=G.split_inframe/G.split.clip(lower=1); print("split pairs",sm.sum(),"in frame",inf.sum()/sm.sum()); G.to_parquet("genomes_s.parquet")
x=G[(G.split>=10)&(G.fr>.6)&(G.code==11)]; print("code 11, >=10 split genes, >60% in frame:",len(x)); print(x.sort_values("split_rate",ascending=False)[["genome_id","source","r_n","dens","mean_full","tl_n","tl_short","split","split_inframe","split_rate","pn","tax"]].head(60).to_string())
y=G[(G.split_rate>.02)&(G.r_n>300)]; print("split rate >2%:",len(y),y.source.value_counts().to_dict()); print(G.split_rate.describe(percentiles=[.5,.9,.99,.999]))
j=G[G.g.fillna("").str.contains("JABCPO02|WQVL01|UMGS1754|CAG-492")]; print(j.groupby("g").agg(n=("pn","size"),tls=("tl_short","median"),split=("split","sum"),inf=("split_inframe","sum"),dens=("dens","median"),mean=("mean_full","median")).to_string())
