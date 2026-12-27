"""pack.py RUN [PROCS] [--only PACK ...]: drop duplicate proteins across archives and write packs of 20,000 for RASTtk.
A protein belongs to the first archive (in name order) that has it. RUN/packs.tsv is the plan (pack, proteins, sha256 over the pack's ids in order);
RUN/packs/<pack>.proteins.gto.json are the inputs, the sha256 (hex) is the feature id. Existing packs are kept (resume); --only rewrites the named packs.
If the plan differs from an existing packs.tsv the script stops: packs of two different job lists must never mix."""
import sys,os,time,glob,fcntl,ctypes,hashlib,signal,contextlib,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,multiprocessing as mp
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
SIZE=20000; EMPTY=np.frombuffer(hashlib.sha256(b"").digest(),np.uint8)
KEY=["genome_id","code","calls"]
def start_worker(): signal.signal(signal.SIGINT,signal.SIG_DFL); ctypes.CDLL(None).prctl(1,signal.SIGKILL)   # Ctrl-C ends a worker at once, and it never outlives the main process
@contextlib.contextmanager
def workers(n):
    """n worker processes; stops with a message when one of them dies (mp.Pool would wait for ever)"""
    try:
        with ProcessPoolExecutor(n,mp.get_context("fork"),start_worker) as X: yield X
    except BrokenProcessPool: sys.exit("a worker process was killed (out of memory?): run the same command again, finished files are kept")
def jobs(run):
    """the job list; it must hold as many genomes as jobs.py recorded"""
    global LOCK; LOCK=open(run+"/steps.lock","w")
    try: fcntl.flock(LOCK,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except OSError: sys.exit("another extract.py, pack.py or collect.py already works on "+run)
    J=pd.read_parquet(run+"/jobs.parquet"); f=run+"/jobs.parquet.count"; n=int(open(f).read()) if os.path.exists(f) else None
    if len(J)!=n: sys.exit(f"jobs.parquet has {len(J)} genomes, but {f} says {n}. If the list was changed on purpose, write the new number into that file")
    return J
def extracted(run,J):
    """the job list with the counts of extract.py; a genome that was not extracted with its present code and calls gets an error"""
    f=[f"{run}/gen/{a}.tsv" for a in J.archive_oid.unique()]; g=pd.concat([pd.read_csv(x,sep="\t",dtype={"genome_id":str}) for x in f if os.path.exists(x)] or [pd.DataFrame(columns=KEY+["source","error","n_cds"])]).astype({"code":"int64","error":"string"})
    x=set(g.genome_id)-set(J.genome_id)
    if x: sys.exit(f"{len(x)} extracted genomes are no longer on the list ({sorted(x)[0]} ...): run extract.py again")
    J=J[["genome_id","source","archive_oid","code","calls"]].merge(g.drop(columns="source"),on=KEY,how="left"); J.loc[J.n_cds.isna(),"error"]="not extracted with this code: run extract.py"; return J
def digests(c):   # binary(32) column -> (n,32) bytes
    c=c.combine_chunks() if isinstance(c,pa.ChunkedArray) else c; c=pa.concat_arrays(c.chunks) if isinstance(c,pa.ChunkedArray) else c
    return np.frombuffer(c.buffers()[1],np.uint8)[c.offset*32:(c.offset+len(c))*32].reshape(-1,32) if len(c) else np.zeros((0,32),np.uint8)
def key(D): return D[:,:8].copy().view(">u8").ravel().astype(np.uint64)
def order(D):
    """stable sort -> order, sorted first 8 bytes, positions whose right neighbour is the same protein. If two different proteins share the first 8 bytes (chance 1 in 670 for the full run), 16 bytes are sorted"""
    K=key(D); o=np.argsort(K,kind="stable"); s=K[o]; i=np.flatnonzero(s[1:]==s[:-1]); same=(D[o[i+1]]==D[o[i]]).all(1)
    if not same.all(): o=np.lexsort((key(D[:,8:]),K)); same=(D[o[i+1]]==D[o[i]]).all(1)
    return o,s,i[same]
def write(span):
    a,b=span; rows=own[a*SIZE:b*SIZE]; seqs=np.empty(len(rows),dtype=object); f,l=np.searchsorted(off,[rows[0],rows[-1]],side="right")-1
    for x in range(f,l+1):
        i,j=np.searchsorted(rows,[off[x],off[x+1]])
        if i<j: seqs[i:j]=pq.read_table(f"{RUN}/prot/{A[x]}.parquet",columns=["seq"],use_threads=False)["seq"].take(pa.array(rows[i:j]-off[x])).to_pylist()
    by=aa=0
    for p in range(a,b):
        n=names[p]; q=f"{RUN}/packs/{n}.proteins.gto.json"
        if p not in todo: continue
        F=[]
        for k in range((p-a)*SIZE,min((p-a+1)*SIZE,len(rows))):
            s=seqs[k]; h=D[rows[k]].tobytes()
            if hashlib.sha256(s.encode()).digest()!=h: sys.exit("sequence does not match its sha256 in "+n)
            F.append('{"id":"%s","type":"CDS","protein_translation":"%s","location":[]}'%(h.hex(),s)); aa+=len(s)
        z=f"{q}.{os.getpid()}.tmp"
        with open(z,"w") as o: o.write('{"id":"%s","scientific_name":"Unknown","domain":"Bacteria","genetic_code":11,"contigs":[],"features":[\n'%n+",\n".join(F)+"\n]}\n"); by+=o.tell()
        os.rename(z,q)
    return by,aa
if __name__=="__main__":
    v=sys.argv[1:]; only=v[v.index("--only")+1:] if "--only" in v else None; v=v[:v.index("--only")] if only else v; RUN=os.path.abspath(v[0]); N=int(v[1]) if len(v)>1 else 8; t=time.time(); pa.set_cpu_count(N)
    J=jobs(RUN); A=sorted(J.archive_oid.unique()); g=extracted(RUN,J); e=g[g.error.notna()]
    if len(e): print(e[["genome_id","archive_oid","error"]].to_string()); sys.exit(f"{len(e)} genomes without a good extraction: run extract.py again (the RUNBOOK says how to leave a genome out)")
    with ThreadPoolExecutor(N) as X: H=list(X.map(lambda a:digests(pq.read_table(f"{RUN}/prot/{a}.parquet",columns=["sha256"],use_threads=False)["sha256"]),A))
    off=np.r_[0,np.cumsum([len(h) for h in H])]; D=np.concatenate(H); del H; print("read",len(D),"ids of",len(A),"archives",round(time.time()-t),"s",flush=True)
    o,_,i=order(D); keep=np.ones(len(D),bool); keep[o[i+1]]=False; assert not (D==EMPTY).all(1).any(); own=np.flatnonzero(keep); del o,keep
    P=-(-len(own)//SIZE); names=[f"p{p:06d}" for p in range(P)]; plan="pack\tproteins\tids_sha256\n"+"".join(f"{names[p]}\t{len(own[p*SIZE:(p+1)*SIZE])}\t{hashlib.sha256(D[own[p*SIZE:(p+1)*SIZE]].tobytes()).hexdigest()}\n" for p in range(P)); f=RUN+"/packs.tsv"
    if os.path.exists(f) and open(f).read()!=plan: sys.exit("packs.tsv exists and differs from the new plan: use a new RUN folder, or delete packs.tsv, packs/ and ann/")
    if not os.path.exists(f) and glob.glob(RUN+"/packs/*.json"): sys.exit("packs/ holds packs of an earlier plan, but packs.tsv is gone: delete packs/ and ann/ too")
    open(f+".tmp","w").write(plan); os.rename(f+".tmp",f); os.makedirs(RUN+"/packs",exist_ok=True); [os.remove(x) for x in glob.glob(RUN+"/packs/*.tmp")]; print("genomes",len(J),"distinct",len(own),"duplicates across archives",len(D)-len(own),"packs",P,round(time.time()-t),"s",flush=True)
    if only and set(only)-set(names): sys.exit("no such pack: "+" ".join(sorted(set(only)-set(names))))
    todo={p for p,n in enumerate(names) if (n in only if only else not os.path.exists(f"{RUN}/packs/{n}.proteins.gto.json"))}; S=[(a,min(a+10,P)) for a in range(0,P,10) if any(p in todo for p in range(a,min(a+10,P)))]
    with workers(N) as X: r=list(X.map(write,S))
    miss=[n for n in names if not os.path.exists(f"{RUN}/packs/{n}.proteins.gto.json")]; print("DONE packs written",len(todo),"GB",round(sum(x[0] for x in r)/1e9,2),"residues",sum(x[1] for x in r),"missing",len(miss),round(time.time()-t,1),"s"); sys.exit(1 if miss else 0)
