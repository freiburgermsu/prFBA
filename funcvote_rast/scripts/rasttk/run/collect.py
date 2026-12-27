"""collect.py RUN [PROCS]: put the pack results together and prove completeness.
  RUN/out/functions.parquet  sha256 (32 raw bytes, sorted), function (null = no name), stage (kmer_v2 | kmer_v1 | null), hits : every distinct protein once
  RUN/out/genomes.parquet    one row per genome: counts of CDS, named, hypothetical, blank, by stage, missing, complete, error
  RUN/out/bad_packs.tsv      packs without a good result, with the reason
Until everything is complete the first table is called functions.partial.parquet.
Checks: jobs.parquet has the number of genomes that jobs.py recorded; each genome was extracted with the listed code; each pack's ids are exactly the planned ids in the planned order; no protein twice; every kept CDS of every genome finds its row. Exit 1 if anything is missing.
The third table is RUN/cds/*.parquet (genome, coordinates, sha256): join it to functions.parquet on sha256."""
import sys,os,time,gzip,hashlib,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq
from pack import digests,order,key,jobs,extracted,workers,EMPTY
HYP={"hypothetical protein","hypothetical","uncharacterized protein"}; ST=["","kmer_v2","kmer_v1"]
def read(a):
    p,n,ids=a; f=f"{RUN}/ann/{p}.tsv.gz"
    if not os.path.exists(f): return p,"no result",None
    try: L=[l.rstrip("\n").split("\t") for l in gzip.open(f,"rt",encoding="utf8")]; h=bytes.fromhex("".join(l[0] for l in L))
    except Exception as e: return p,"unreadable: "+repr(e)[:100],None
    if len(L)!=n or hashlib.sha256(h).hexdigest()!=ids or any(len(l)!=4 for l in L): return p,"ids differ from the plan",None
    s=np.array([ST.index(l[2]) for l in L],np.int8); v2=int((s==1).sum()); v1=int((s==2).sum())
    if n>=500 and not v2 or n>=10000 and not v1 or n>=1000 and v1>.2*n or v1+v2>=100 and v1>v2: return p,f"implausible: {v2} names from kmer_v2 and {v1} from kmer_v1 for {n} proteins",None   # same limits as in reduce.pl
    u,c=np.unique(np.array([l[1] for l in L],dtype=object),return_inverse=True); return p,"",(h,list(u),c.astype(np.int32),s,np.array([int(float(l[3] or 0)) for l in L],np.int32))
def genome_counts(a):
    t=pq.read_table(f"{RUN}/cds/{a}.parquet",columns=["genome_id","sha256"],read_dictionary=["genome_id"],use_threads=False).combine_chunks(); q=digests(t["sha256"]); g=t["genome_id"].combine_chunks() if isinstance(t["genome_id"],pa.ChunkedArray) else t["genome_id"]
    g=pa.concat_arrays(g.chunks) if isinstance(g,pa.ChunkedArray) else g; g=g if isinstance(g,pa.DictionaryArray) else g.dictionary_encode(); names=g.dictionary.to_pylist(); gi=g.indices.to_numpy(zero_copy_only=False)
    i=np.searchsorted(K,key(q)); i[i==len(K)]=0; ok=(D[i]==q).all(1)
    if not ok.all(): j=np.minimum(i+1,len(K)-1); n=(D[j]==q).all(1); i=np.where(n,j,i); ok|=n   # two proteins with the same first 8 bytes: the second one
    e=(q==EMPTY).all(1); k=np.where(ok,kind[i],np.where(e,0,3)); s=np.where(ok,stage[i],0)
    f=lambda m:np.bincount(gi[m],minlength=len(names)); return pd.DataFrame(dict(genome_id=names,n_rows=f(k>=0),named=f(k==2),hypothetical=f(k==1),blank=f(k==0),missing=f(k==3),by_kmer_v2=f(s==1),by_kmer_v1=f(s==2))).assign(archive_oid=a)
if __name__=="__main__":
    RUN=os.path.abspath(sys.argv[1]); N=int(sys.argv[2]) if len(sys.argv)>2 else 8; t=time.time(); os.makedirs(RUN+"/out",exist_ok=True); q=RUN+"/out/functions.parquet"; part=RUN+"/out/functions.partial.parquet"; J=jobs(RUN); gen=extracted(RUN,J); pl=pd.read_csv(RUN+"/packs.tsv",sep="\t"); H=[];F=[];S=[];X=[]; fn={}; bad=[]
    if os.path.exists(q): os.replace(q,RUN+"/out/functions.earlier.parquet")   # kept; an earlier result has its final name again only if this check passes
    with workers(N) as P:
        for p,e,r in P.map(read,list(pl.itertuples(index=False,name=None)),chunksize=4):
            if e: bad.append((p,e)); continue
            m=np.array([fn.setdefault(x,len(fn)) for x in r[1]],np.int32); H.append(r[0]); F.append(m[r[2]]); S.append(r[3]); X.append(r[4])
    with open(RUN+"/out/bad_packs.tsv","w") as f: f.writelines(f"{p}\t{e}\n" for p,e in bad)
    if not H: sys.exit("no pack has a result: run annotate.sh")
    D=np.frombuffer(b"".join(H),np.uint8).reshape(-1,32); F=np.concatenate(F); stage=np.concatenate(S); X=np.concatenate(X); del H,S; o,K,twice=order(D); D=D[o]; F=F[o]; stage=stage[o]; X=X[o]; print("packs",len(pl),"without a good result",len(bad),"proteins",len(D),"twice",len(twice),round(time.time()-t),"s",flush=True)
    for p,e in bad[:20]: print("  ",p,e)
    if len(bad)>20: print("   and",len(bad)-20,"more in out/bad_packs.tsv")
    names=np.array(sorted(fn,key=fn.get),dtype=object); kn=np.array([0 if x=="" else 1 if x.strip().lower() in HYP else 2 for x in names],np.int8); kind=kn[F]
    d=pa.DictionaryArray.from_arrays(pa.array(F,mask=kind==0),pa.array(names)); T=pa.table({"sha256":pa.FixedSizeBinaryArray.from_buffers(pa.binary(32),len(D),[None,pa.py_buffer(np.ascontiguousarray(D))]),"function":d,"stage":pa.DictionaryArray.from_arrays(pa.array(stage,mask=stage==0),pa.array(ST)),"hits":pa.array(X,mask=stage==0)})
    pq.write_table(T,part+".tmp",compression="zstd",row_group_size=1000000,use_dictionary=["function","stage"],dictionary_pagesize_limit=1<<26); os.rename(part+".tmp",part); print("functions",T.num_rows,"rows",len(names),"distinct strings",round(os.path.getsize(part)/1e6,1),"MB",round(time.time()-t),"s",flush=True)
    A=[a for a in sorted(J.archive_oid.unique()) if os.path.exists(f"{RUN}/cds/{a}.parquet")]
    with workers(N) as P: G=pd.concat(P.map(genome_counts,A))
    G=gen.merge(G.drop(columns="archive_oid"),on="genome_id",how="left"); c=["n_rows","named","hypothetical","blank","missing","by_kmer_v2","by_kmer_v1"]; G[c]=G[c].fillna(0).astype("int64")
    G["complete"]=G.error.isna()&(G.n_cds>0)&(G.n_cds==G.n_rows)&(G.missing==0); g=RUN+"/out/genomes.parquet"; G.to_parquet(g+".tmp",index=False); os.rename(g+".tmp",g)
    print("genomes",len(G),"complete",int(G.complete.sum()),"| CDS",int(G.n_rows.sum()),"named",int(G.named.sum()),"hypothetical",int(G.hypothetical.sum()),"blank",int(G.blank.sum()),"missing",int(G.missing.sum()))
    z=G[~G.complete]; print(z[["genome_id","n_cds","n_rows","missing","error"]].head(20).to_string()+(f"\n{len(z)} genomes are not complete" if len(z)>20 else "") if len(z) else "every kept CDS of every genome has a row"); ok=not len(z) and not bad and not len(twice)
    if ok: os.rename(part,q)
    print(f"COMPLETE: {len(G)} genomes, out/functions.parquet" if ok else "NOT COMPLETE: the table is out/functions.partial.parquet",round(time.time()-t,1),"s"); sys.exit(0 if ok else 1)
