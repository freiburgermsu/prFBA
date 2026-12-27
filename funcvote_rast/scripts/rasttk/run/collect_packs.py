"""collect_packs.py RUN: like collect.py, for a run that has only packs (RUN/packs.tsv, RUN/ann), no job list or genome tables.
Writes RUN/out/functions.parquet (sha256 as 32 raw bytes, sorted; function; stage; hits) only if every pack passes the checks of collect.read (planned ids in planned order, plausible stages) and no protein is there twice. Exit 1 otherwise."""
import sys,os,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq
import collect
from pack import order
RUN=collect.RUN=os.path.abspath(sys.argv[1]); pl=pd.read_csv(RUN+"/packs.tsv",sep="\t"); R=[collect.read(a) for a in pl.itertuples(index=False,name=None)]; bad=[(p,e) for p,e,_ in R if e]
if bad or not len(R): print("NOT COMPLETE",bad[:20]); sys.exit(1)
D=np.frombuffer(b"".join(r[0] for _,_,r in R),np.uint8).reshape(-1,32); F=np.concatenate([np.array(r[1],dtype=object)[r[2]] for _,_,r in R]); S=np.concatenate([r[3] for _,_,r in R]); X=np.concatenate([r[4] for _,_,r in R]); o,_,twice=order(D)
if len(twice): print("NOT COMPLETE:",len(twice),"proteins are there twice"); sys.exit(1)
blank=F[o]==""; T=pa.table({"sha256":pa.array([x.tobytes() for x in D[o]],pa.binary(32)),"function":pa.array(F[o],pa.string(),mask=blank).dictionary_encode(),"stage":pa.array(np.array(collect.ST,dtype=object)[S[o]],pa.string(),mask=S[o]==0).dictionary_encode(),"hits":pa.array(X[o],pa.int32(),mask=S[o]==0)})
os.makedirs(RUN+"/out",exist_ok=True); q=RUN+"/out/functions.parquet"; pq.write_table(T,q+".tmp",compression="zstd"); os.rename(q+".tmp",q); k=np.array([0 if x=="" else 1 if x.strip().lower() in collect.HYP else 2 for x in F]); print("COMPLETE: packs",len(pl),"proteins",len(D),"named",int((k==2).sum()),"hypothetical",int((k==1).sum()),"blank",int((k==0).sum()),"from kmer_v1",int((S==2).sum()))
