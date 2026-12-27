import numpy as np,pandas as pd
pd.set_option("display.width",300,"display.max_columns",60,"display.max_colwidth",130,"display.max_rows",400)
G=pd.read_parquet("genomes_t.parquet"); G["v2s"]=G.by_kmer_v2/G.r_n; G["v1s"]=G.v1/G.r_n
G["gkey"]=G.f+";"+G.g; ok=G.g.fillna("").str.len()>3
for lev,mask in (("gkey",ok),("f",G.f.fillna("").str.len()>3),("o",G.o.fillna("").str.len()>3)):
    X=G[mask]; q=X.groupby(lev).pn; m=q.transform("median"); k=q.transform("size"); d=X.pn-m; X=X.assign(m=m,k=k,d=d); X=X[X.k>=5]; print(lev,"genomes in groups >=5:",len(X),"sd",round(X.d.std(),4),"d<-0.15",(X.d<-.15).sum(),"d<-0.2",(X.d<-.2).sum(),"d>0.2",(X.d>.2).sum())
    if lev!="o": print(X.sort_values("d")[["genome_id","source","code","r_n","dens","mean_full","part","ribo","pn","m","k","tl_ok","v2s","v1s","tax"]].head(25).to_string())
# archives
W=pd.read_parquet("../../worklist/worklist.parquet").set_index("genome_id"); X=G[G.f.fillna("").str.len()>3].copy(); X["res"]=X.pn-X.groupby("f").pn.transform("median"); a=X.groupby(["source","archive_oid"]).agg(n=("pn","size"),pn=("pn","median"),res=("res","median"),v1=("v1s","median")).reset_index(); a=a[a.n>=5]
print("archives with >=5 classified genomes",len(a),"residual quantiles",a.res.quantile([0,.01,.05,.5,.95,.99,1]).round(3).to_dict()); print(a.sort_values("res").head(12).to_string()); print("v1 share by archive",a.v1.quantile([0,.01,.5,.99,1]).round(4).to_dict())
# ribosomal protein count vs genome siblings
r=X.copy(); r["rm"]=r.groupby("f").ribo.transform("median"); print("GTDB genomes with <25 ribosomal names",((G.source=="GTDB_r232")&(G.ribo<25)).sum(),"ATB",((G.source=="ATB")&(G.ribo<25)).sum()); print(G[(G.source!="SPIRE")&(G.ribo<12)][["genome_id","source","code","r_n","dens","mean_full","part","ribo","pn","tl_ok","tax","organism_name_ncbi"]].sort_values("ribo").head(40).to_string())
z=G[(G.ribo==0)]; print("no ribosomal protein name at all:",len(z),z.source.value_counts().to_dict(),"classified",z.d.fillna("").str.startswith("d__").sum()); u=~G.d.fillna("").str.startswith("d__"); print("unclassified SPIRE excluding NaN with ribo<=4:",(u&G.tax.fillna("").str.startswith("Unc")&(G.ribo<=4)).sum()); print(z[z.d.fillna("").str.startswith("d__")][["genome_id","source","r_n","bp","dens","pn","tax"]].sort_values("pn").head(60).to_string())
