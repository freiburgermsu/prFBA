"""Reviewer's own recount (CPU, 8 threads). functions.parquet is sorted by hash; genes are looked up by the first 8 bytes and the other 24 bytes are compared."""
import os,glob,time,json,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
from concurrent.futures import ThreadPoolExecutor
pa.set_cpu_count(8); pa.set_io_thread_count(8); T=time.time()
B=os.path.expanduser("~/prfba_funcvote/scale_plan/"); D=B+"full/"; O=B+"full_check/review_numbers/"
def P(*a): print(f"[{time.time()-T:.0f}s]",*a,flush=True)
def words(arr):
    r=[]
    for x in (arr.chunks if isinstance(arr,pa.ChunkedArray) else [arr]):
        assert x.null_count==0 and x.type.byte_width==32
        r.append(np.frombuffer(x.buffers()[1],np.uint8)[32*x.offset:32*(x.offset+len(x))].reshape(-1,32))
    b=np.concatenate(r); return b[:,:].copy().view(">u8").astype(np.uint64)
f=pq.ParquetFile(D+"out/functions.parquet"); N=f.metadata.num_rows
W=[np.empty(N,np.uint64) for _ in range(4)]; name=np.empty(N,np.int32); stage=np.empty(N,np.int8); hits=np.empty(N,np.int32); reg={}; sreg={}; o=0
nullh=0
for g in range(f.metadata.num_row_groups):
    t=f.read_row_group(g); m=len(t); w=words(t["sha256"])
    for j in range(4): W[j][o:o+m]=w[:,j]
    for col,rg,dst in (("function",reg,name),("stage",sreg,stage)):
        q=o
        for c in t[col].chunks:
            c=c if pa.types.is_dictionary(c.type) else c.dictionary_encode()
            lut=np.array([-1 if s is None else rg.setdefault(s,len(rg)) for s in c.dictionary.to_pylist()]+[-1],np.int64)
            i=c.indices.fill_null(len(lut)-1).to_numpy(zero_copy_only=False); dst[q:q+len(c)]=lut[i]; q+=len(c)
    h=t["hits"]; nullh+=h.null_count; hits[o:o+m]=pc.fill_null(h,-1).to_numpy(); o+=m
assert o==N
P("rows",N,"stages",sreg,"null hits",nullh)
P("strictly sorted by first 8 bytes",bool((W[0][1:]>W[0][:-1]).all()))
NM=np.array(sorted(reg,key=reg.get),dtype=object); P("distinct name strings incl hypothetical",len(NM),"distinct after strip/lower",len({x.strip().lower() for x in NM}),"empty strings",[x for x in NM if not x.strip()])
hy=[x for x in NM if "hypothetical protein" in x.lower()]; P("rows using the empty string",[int(((name==reg[x]) if x in reg else np.zeros(1)).sum()) for x in ("",)]) if False else None; P("strings containing 'hypothetical protein'",len(hy)); cnt_name=np.bincount(name[name>=0],minlength=len(NM))
pd.DataFrame({"name":NM,"proteins":cnt_name}).to_parquet(O+"names.parquet")
kind=np.full(len(NM),2,np.int8); 
kind[[i for i,x in enumerate(NM) if x=="hypothetical protein"]]=1; kind[[i for i,x in enumerate(NM) if x!="hypothetical protein" and x.strip().lower()=="hypothetical protein"]]=3
K=np.where(name>=0,kind[np.maximum(name,0)],0).astype(np.int8); P("distinct proteins blank/hyp/named/HypCaps",np.bincount(K,minlength=4).tolist())
P("stage by kind",pd.crosstab(pd.Series(stage),pd.Series(K)).to_dict()); P("hits by stage min",{s:int(hits[stage==i].min()) for s,i in sreg.items() if (stage==i).any()},"hits on blanks",int((hits[stage<0]>0).sum()))
files=sorted(glob.glob(D+"cds/*.parquet"))
def one(p):
    t=pq.read_table(p,columns=["genome_id","ordinal","begin","end","contig","sha256"],use_threads=False); w=words(t["sha256"]); od=np.argsort(w[:,0]); s=w[od]
    r=np.searchsorted(W[0],s[:,0]); r=np.minimum(r,N-1); ok=np.ones(len(r),bool)
    for j in range(4): ok&=W[j][r]==s[:,j]
    row=np.empty(len(r),np.int64); row[od]=np.where(ok,r,-1)
    d=pd.DataFrame({"g":t["genome_id"].to_pandas(),"o":t["ordinal"].to_numpy(),"b":t["begin"].to_numpy(),"e":t["end"].to_numpy(),"c":t["contig"].to_pandas()})
    codes,u=pd.factorize(d.g); k=np.where(row>=0,K[row],4); nn=name[row]; ge=len(u)
    M=np.bincount(codes*5+k,minlength=5*ge).reshape(ge,5); st=np.where(row>=0,stage[row],-1); NS=len(sreg)+1; S=np.bincount(codes*NS+(st+1),minlength=NS*ge).reshape(ge,NS); S=np.c_[S[:,0],S[:,sreg["kmer_v2"]+1],S[:,sreg["kmer_v1"]+1]]
    dup=int(d.duplicated(["g","o"]).sum()); dupc=int(d.duplicated(["g","c","b","e"]).sum()); mx=d.groupby(codes).o.agg(["min","max","size"]); gap=int(((mx["min"]!=0)|(mx["max"]+1!=mx["size"])).sum())
    return u.tolist(),M,S,dup,dupc,gap,row,len(row)
used=np.zeros(N,np.int32); R=[]; tot=dup=dupc=gap=0
with ThreadPoolExecutor(8) as ex:
    for i in range(0,len(files),80):
        for u,M,S,a,b,c,row,n in ex.map(one,files[i:i+80]):
            np.add.at(used,row[row>=0],1); tot+=n; dup+=a; dupc+=b; gap+=c
            for j,g in enumerate(u): R.append((g,*M[j].tolist(),*S[j].tolist()))
P("files",len(files),"genes",tot,"dup (genome, ordinal)",dup,"dup (genome, contig, begin, end)",dupc,"genomes whose ordinals are not 0..n-1",gap,"unused rows",int((used==0).sum()),"proteins used by >1 gene",int((used>1).sum()))
X=pd.DataFrame(R,columns="genome_id blank hyp named hypcaps absent st_none st0 st1".split()); P("genome rows",len(X),"unique",X.genome_id.is_unique); X.to_parquet(O+"my_recount.parquet")
gn=np.bincount(name[name>=0],weights=used[name>=0],minlength=len(NM)).astype(np.int64); pd.DataFrame({"name":NM,"proteins":cnt_name,"genes":gn}).to_parquet(O+"names.parquet")
np.save(O+"w0.npy",W[0])
# comparisons
def look(w):
    r=np.minimum(np.searchsorted(W[0],w[:,0]),N-1); ok=np.ones(len(r),bool)
    for j in range(4): ok&=W[j][r]==w[:,j]
    return np.where(ok,r,-1)
SN=np.array(sorted(sreg,key=sreg.get),dtype=object)
def attach(w):
    r=look(w); f=np.where((r>=0)&(name[r]>=0),NM[np.maximum(name[r],0)],None); s=np.where((r>=0)&(stage[r]>=0),SN[np.maximum(stage[r],0)],None); return r,f,s,np.where(r>=0,hits[r],-1)
t=pq.read_table(B+"rehearsal_main/out/functions.parquet"); r,fn,s,h=attach(words(t["sha256"])); A=pd.DataFrame({"row":r,"new":fn,"new_stage":s,"new_hits":h,"old":t["function"].cast(pa.string()).to_pandas(),"old_stage":t["stage"].cast(pa.string()).to_pandas(),"old_hits":t["hits"].to_pandas()}); A["sha"]=[x.hex() for x in t["sha256"].to_pylist()]; A.to_parquet(O+"rehearsal_join.parquet")
P("SCAN END")
