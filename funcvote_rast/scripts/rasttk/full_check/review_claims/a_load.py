"""Builds per-gene arrays (genome idx, contig-run idx, begin, end, strand, partial, name code, stage, hits) by sha lookup. CPU, 8 threads."""
import glob,os,time,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
from concurrent.futures import ThreadPoolExecutor
pa.set_cpu_count(6); pa.set_io_thread_count(4)
D=os.path.expanduser("~/prfba_funcvote/scale_plan/full/"); O=os.path.expanduser("~/prfba_funcvote/scale_plan/full_check/review_claims/arr/"); os.makedirs(O,exist_ok=True); T=time.time()
f=pq.ParquetFile(D+"out/functions.parquet"); n=f.metadata.num_rows; K=np.empty(n,np.uint64); K1=np.empty(n,np.uint64); code=np.empty(n,np.int32); st=np.empty(n,np.int8); hits=np.empty(n,np.int32); names={}; o=0
for g in range(f.metadata.num_row_groups):
    t=f.read_row_group(g); m=t.num_rows; c=t["sha256"].combine_chunks(); c=c.chunks[0] if isinstance(c,pa.ChunkedArray) else c
    x=np.frombuffer(c.buffers()[1],dtype=">u8",count=4*m,offset=32*c.offset).reshape(-1,4); K[o:o+m]=x[:,0]; K1[o:o+m]=x[:,1]
    p=o
    for ch in t["function"].chunks:
        d=ch.dictionary.to_pylist(); loc=np.array([names.setdefault(q,len(names)) for q in d]+[-1],np.int32); i=ch.indices.fill_null(len(d)).to_numpy(zero_copy_only=False); code[p:p+len(i)]=loc[i]; p+=len(i)
    p=o
    for ch in t["stage"].chunks:
        d=ch.dictionary.to_pylist(); loc=np.array([{"kmer_v2":2,"kmer_v1":1,"":0}[q] for q in d]+[0],np.int8); i=ch.indices.fill_null(len(d)).to_numpy(zero_copy_only=False); st[p:p+len(i)]=loc[i]; p+=len(i)
    hits[o:o+m]=t["hits"].fill_null(-1).combine_chunks().to_numpy(zero_copy_only=False) if t["hits"].num_chunks>0 else -1
    o+=m
print("loaded",n,time.time()-T,"sorted",bool((K[1:]>K[:-1]).all()),flush=True)
pd.Series(sorted(names,key=names.get)).to_frame("name").to_parquet(O+"names.parquet")
np.save(O+"f_code.npy",code); np.save(O+"f_stage.npy",st); np.save(O+"f_hits.npy",hits); np.save(O+"f_key.npy",K)
G=pd.read_parquet(D+"out/genomes.parquet"); gid={g:i for i,g in enumerate(G.genome_id)}
files=sorted(glob.glob(D+"cds/*.parquet"))
def rd(a):
    ai,p=a; t=pq.read_table(p,use_threads=False); g=pc.cast(t["genome_id"],pa.string()).combine_chunks().dictionary_encode(); g=g.chunks[0] if isinstance(g,pa.ChunkedArray) else g
    ct=pc.cast(t["contig"],pa.string()).combine_chunks().dictionary_encode(); ct=ct.chunks[0] if isinstance(ct,pa.ChunkedArray) else ct
    gi=np.array([gid[x] for x in g.dictionary.to_pylist()],np.int32)[g.indices.to_numpy(zero_copy_only=False)]
    c=t["sha256"].combine_chunks(); c=c.chunks[0] if isinstance(c,pa.ChunkedArray) else c; x=np.frombuffer(c.buffers()[1],dtype=">u8",count=4*len(c),offset=32*c.offset).reshape(-1,4); k=x[:,0].astype(np.uint64); k1=x[:,1].astype(np.uint64)
    o=np.argsort(k); r=np.empty(len(k),np.int64); r[o]=np.searchsorted(K,k[o]); assert ((K[r]==k)&(K1[r]==k1)).all()
    z=lambda n:t[n].combine_chunks().to_numpy(zero_copy_only=False)
    return dict(ar=np.full(len(k),ai,np.int16),g=gi,ct=ct.indices.to_numpy(zero_copy_only=False).astype(np.int32),b=z("begin"),e=z("end"),s=z("strand"),pb=z("partial_begin"),pe=z("partial_end"),od=z("ordinal"),row=r.astype(np.int32))
R=[]
with ThreadPoolExecutor(8) as ex:
    for i,x in enumerate(ex.map(rd,enumerate(files))):
        R.append(x)
        if i%500==0: print(i,time.time()-T,flush=True)
for k in R[0]: np.save(O+k+".npy",np.concatenate([x[k] for x in R])); print(k,flush=True)
pd.Series([os.path.basename(x)[:-8] for x in files]).to_frame("archive").to_parquet(O+"archives.parquet"); print("DONE",time.time()-T)
