import numpy as np,pandas as pd,os
A="arr/"; L=lambda x:np.load(A+x+".npy"); N=pd.read_parquet(A+"names.parquet").name.to_numpy(object)
fc=np.load(A+"f_code.npy"); st=np.load(A+"f_stage.npy"); row=L("row"); c=fc[row]; s=st[row]; g=L("g"); b=L("b"); e=L("e"); pb=L("pb"); pe=L("pe"); ln=e-b+1
G=pd.read_parquet("../../full/out/genomes.parquet"); n=len(G); bc=lambda w=None:np.bincount(g,weights=w,minlength=n)
low=pd.Series(N).str.strip().str.lower(); hyp=np.isin(c,np.where(low=="hypothetical protein")[0]); named=(c>=0)&~hyp
full=~pb&~pe
G["r_named"]=bc(named); G["r_n"]=bc(); G["nt"]=bc(ln.astype(float)); G["dens"]=G.nt/G.bp; G["part"]=bc((~full).astype(float))/G.r_n; G["short"]=bc((full&(ln<150)).astype(float))/G.r_n; G["mean_full"]=bc(ln*full.astype(float))/np.maximum(bc(full.astype(float)),1); G["v1"]=bc((s==1).astype(float))
# length agreement: median length of each name over full genes, then share of full named genes within 30% of it
m=full&named; o=np.lexsort((ln[m],c[m])); cc=c[m][o]; ll=ln[m][o]; u,i0,ct=np.unique(cc,return_index=True,return_counts=True); med=np.zeros(len(N)); q1=med.copy();q3=med.copy(); med[u]=ll[i0+ct//2]; q1[u]=ll[i0+ct//4]; q3[u]=ll[i0+3*ct//4]; cnt=np.zeros(len(N),int); cnt[u]=ct
tight=(cnt>=1000)&(q3/np.maximum(q1,1)<1.15); print("names used for length test",tight.sum(),"genes",(m&tight[np.maximum(c,0)]).sum())
t=m&tight[np.maximum(c,0)]; r=ln/np.maximum(med[np.maximum(c,0)],1); okl=(r>.75)&(r<1.33); G["tl_n"]=bc(t.astype(float)); G["tl_ok"]=bc((t&okl).astype(float))/np.maximum(G.tl_n,1); G["tl_short"]=bc((t&(r<=.75)).astype(float))/np.maximum(G.tl_n,1)
print("overall length agreement",(t&okl).sum()/t.sum(),"short",(t&(r<=.75)).sum()/t.sum(),"long",(t&(r>=1.33)).sum()/t.sum())
# ribosomal proteins: distinct names
rp=pd.Series(N).str.extract(r"^([LS]SU ribosomal protein [LS]\d+[a-z]*)")[0]; ru={x:i for i,x in enumerate(sorted(rp.dropna().unique()))}; rc=rp.map(ru).fillna(-1).astype(int).to_numpy(); w=rc[np.maximum(c,0)]; w[c<0]=-1; k=w>=0; z=np.unique(g[k].astype(np.int64)*1000+w[k]); G["ribo"]=np.bincount((z//1000).astype(int),minlength=n)
W=pd.read_parquet("../../worklist/worklist.parquet").set_index("genome_id"); cols=["taxonomy","taxonomy_source","taxonomy_r232_via_twin","organism_name_ncbi","domain","genus_gtdb","genus_ncbi","f3_gene_count","n_contigs","kbdl_coding_density","mean_cds_nt","genetic_code_use","genetic_code_basis","genes_from","f3_tier","flag_not_prokaryote_like","spire_translation_table","ncbi_translation_table","code_label_taxon"]
G=G.join(W[cols],on="genome_id"); G["pn"]=G.r_named/G.r_n; G.to_parquet("genomes_x.parquet"); np.save(A+"med.npy",med); np.save(A+"tight.npy",tight)
pd.set_option("display.width",250,"display.max_columns",50,"display.max_colwidth",120)
print(G[["dens","part","short","mean_full","tl_ok","tl_short","ribo","pn"]].describe(percentiles=[.001,.01,.05,.5,.95,.99,.999]).T.to_string())
print("contigs vs worklist diff",(G.contigs!=G.n_contigs).sum(),"dens vs kbdl",(G.dens-G.kbdl_coding_density).abs().describe().to_dict()); print(G.genetic_code_basis.str[:60].value_counts().head(20)); print(G.groupby(["code","calls"]).size())
