import numpy as np,pandas as pd,pyarrow.parquet as pq,gzip,hashlib,collections,os
pd.set_option("display.width",250,"display.max_columns",40,"display.max_colwidth",110,"display.max_rows",300)
A="arr/"; B="../../"; G=pd.read_parquet("genomes_s.parquet"); gi=G.set_index("genome_id"); K=np.load(A+"f_key.npy"); fc=np.load(A+"f_code.npy"); st=np.load(A+"f_stage.npy"); N=pd.read_parquet(A+"names.parquet").name; H=(N.str.strip().str.lower()=="hypothetical protein").to_numpy()
hx=lambda s:np.frombuffer(bytes.fromhex("".join(x[:16] for x in s)),dtype=">u8").astype(np.uint64)
def find(k): r=np.searchsorted(K,k); r[r==len(K)]=0; return np.where(K[r]==k,r,-1)
# sample of 440
I=pq.read_table(B+"verify1/pass1/my_proteins.parquet").to_pandas(); x=[g for g in I.genome_id.unique()]; inr=[g for g in x if g in gi.index]; print("independent extraction genomes",len(x),"in run",len(inr)); s=gi.loc[inr]; print(s.groupby(["source","code","calls"]).size()); s11=s[s.code==11]; print("code 11:",len(s11),s11.source.value_counts().to_dict(),"genes",s11.r_n.sum())
print("not in run",[g for g in x if g not in gi.index]); print("in run, skipped by check.py:",[ (g,int(gi.code[g])) for g in inr if gi.code[g]!=11])
# source of proteins: which sources hold each protein
row=np.load(A+"row.npy"); g=np.load(A+"g.npy"); sc={v:i for i,v in enumerate(["SPIRE","GTDB_r232","ATB","MGnify"])}; srcg=G.source.map(sc).to_numpy(np.int8); src=np.full(len(K),-1,np.int8); src[row]=srcg[g]; has=np.zeros((4,len(K)),bool)
for i in range(4): has[i][row[srcg[g]==i]]=True
# rehearsal by source
J=pd.read_parquet(B+"rehearsal_main/jobs.parquet"); print("rehearsal genomes",J.groupby(["source","code"]).size().to_dict(),J.genome_id.isin(gi.index).sum())
# union of genomes touched by any names check
