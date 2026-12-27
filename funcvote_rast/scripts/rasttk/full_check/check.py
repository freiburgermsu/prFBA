"""Independent check of the full RASTtk run (2026-12-23). Shares no code with the driver. Lookups of 235 M hashes run on the GPU (cupy); reading runs on CPU."""
import glob,json,os,sys,time,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,cupy as cp
from concurrent.futures import ThreadPoolExecutor
B=os.path.expanduser("~/prfba_funcvote/scale_plan/"); D=B+"full/"; OUT={}; T0=time.time(); pa.set_cpu_count(12)
def say(k,v): OUT[k]=v; print(f"[{time.time()-T0:.0f}s] {k}: {v}",flush=True)
def raw(c):   # n x 4 big-endian words of a fixed_size_binary[32] column
    out=[]
    for x in (c.chunks if isinstance(c,pa.ChunkedArray) else [c]):
        assert x.null_count==0; out.append(np.frombuffer(x.buffers()[1],dtype=">u8",count=4*len(x),offset=32*x.offset).reshape(-1,4))
    return np.concatenate(out).astype(np.uint64) if len(out)>1 else out[0].astype(np.uint64)
def hexw(s): return np.frombuffer(bytes.fromhex("".join(s)),dtype=">u8").reshape(-1,4).astype(np.uint64)
# --- the function table
f=pq.ParquetFile(D+"out/functions.parquet"); n=f.metadata.num_rows; K=np.empty((n,4),np.uint64); code=np.empty(n,np.int32); st=np.empty(n,np.int8); hits=np.empty(n,np.int32); names={}; o=0
for g in range(f.metadata.num_row_groups):
    t=f.read_row_group(g); m=t.num_rows; K[o:o+m]=raw(t["sha256"])
    def codes(col,reg):
        c=pa.compute.cast(t[col],t[col].type.value_type).combine_chunks().dictionary_encode(null_encoding="mask"); c=c if isinstance(c,pa.DictionaryArray) else c.combine_chunks()
        loc=np.array([reg.setdefault(x,len(reg)) for x in c.dictionary.to_pylist()]+[-1]); i=c.indices.fill_null(len(loc)-1).to_numpy(zero_copy_only=False); return loc[i]
    if g==0: sreg={}
    code[o:o+m]=codes("function",names); st[o:o+m]=codes("stage",sreg); hits[o:o+m]=t["hits"].to_pandas().fillna(-1).to_numpy(); o+=m
say("function rows",n); say("distinct names",len(names)); say("stages",sreg)
k0=cp.asarray(K[:,0]); order=cp.argsort(k0); ks=k0[order]; say("first 8 bytes unique (so no protein twice)",bool((ks[1:]!=ks[:-1]).all())); order_h=cp.asnumpy(order).astype(np.int64); del k0,order; cp.get_default_memory_pool().free_all_blocks()
nm=np.array(sorted(names,key=names.get),dtype=object); low=np.array([(x or "").strip().lower() for x in nm]); say("empty or odd names",[x for x in nm if x is None or x!=x.strip() or x==""][:5])
hyp_code=[i for i,x in enumerate(low) if x=="hypothetical protein"]; say("strings counted as hypothetical",[nm[i] for i in hyp_code])
kind=np.full(n,2,np.int8); kind[code==-1]=0; kind[np.isin(code,hyp_code)]=1   # 0 blank, 1 hypothetical, 2 named
say("blank with a stage or hits, name without",[int(((code==-1)&((st!=-1)|(hits>0))).sum()),int(((code!=-1)&((st==-1)|(hits<=0))).sum())])
say("distinct proteins blank/hyp/named",np.bincount(kind,minlength=3).tolist()); say("by stage",{s:int((st==i).sum()) for s,i in sreg.items()})
used=np.zeros(n,bool)
def find(q):   # row of every hash; -1 if absent. All 32 bytes are compared
    p=cp.searchsorted(ks,cp.asarray(q[:,0])); p=cp.minimum(p,len(ks)-1); r=order_h[cp.asnumpy(p)]; r[(K[r]!=q).any(axis=1)]=-1; return r
# --- every gene of every genome
J=pd.read_parquet(D+"jobs.parquet"); G=pd.read_parquet(D+"out/genomes.parquet"); files=sorted(glob.glob(D+"cds/*.parquet")); say("jobs, genomes table, cds files",[len(J),len(G),len(files)])
say("same genomes in job list and result",bool(set(J.genome_id)==set(G.genome_id) and J.genome_id.is_unique and G.genome_id.is_unique))
def rd(p): t=pq.read_table(p,columns=["genome_id","ordinal","sha256"],use_threads=False); d=pa.compute.cast(t["genome_id"],pa.string()).combine_chunks().dictionary_encode(); return d.dictionary.to_pylist(),d.indices.to_numpy(zero_copy_only=False),t["ordinal"].to_numpy(),raw(t["sha256"])
rows=[]; tot=0; absent=0; dup_ord=0; other={}
W=pd.read_parquet(B+"rehearsal_main/jobs.parquet").genome_id; want=set(W); I=pq.read_table(B+"verify1/pass1/my_proteins.parquet").to_pandas(); want_i=set(I.genome_id); keep={}
with ThreadPoolExecutor(8) as ex:
    for a in range(0,len(files),64):
        for gs,gi,od,q in ex.map(rd,files[a:a+64]):
            r=find(q); absent+=int((r<0).sum()); used[r[r>=0]]=True; tot+=len(q); kk=np.where(r>=0,kind[r],3); v2=np.where(r>=0,st[r],-1)
            M=np.zeros((len(gs),4),np.int64); np.add.at(M,(gi,kk),1); s1=np.bincount(gi,weights=(v2==sreg["kmer_v1"]),minlength=len(gs)).astype(int)
            key=gi.astype(np.int64)<<32|od; dup_ord+=len(key)-len(np.unique(key))
            for i,g in enumerate(gs):
                rows.append((g,*M[i].tolist(),int(s1[i])))
                if g in want or g in want_i: w=gi==i; keep[g]=(od[w],q[w],r[w])
say("genes read",tot); say("genes whose protein has no row",absent); say("same gene twice in a genome",dup_ord); say("function rows no gene uses",int((~used).sum()))
R=pd.DataFrame(rows,columns=["genome_id","blank","hypothetical","named","absent","v1"]); say("genomes in cds files, once each",[len(R),bool(R.genome_id.is_unique)])
X=G.set_index("genome_id"); Y=R.set_index("genome_id").reindex(X.index); say("genomes whose recounted blank/hypothetical/named/v1 differ from genomes.parquet",[int((X[a]!=Y[b]).sum()) for a,b in (("blank","blank"),("hypothetical","hypothetical"),("named","named"),("by_kmer_v1","v1"))])
say("genomes without a gene",[g for g in X.index[X.n_rows.fillna(0)==0]][:10]); say("gene counts equal the job list's expected count",str(((X.n_rows-J.set_index("genome_id")[[c for c in J.columns if "cds" in c.lower()][0]].reindex(X.index)).fillna(0)!=0).sum())+" differ ("+str([c for c in J.columns if "cds" in c.lower()])+")")
S=Y[["blank","hypothetical","named"]].groupby(X.source).sum(); S.loc["all"]=S.sum(); P=S.div(S.sum(axis=1),axis=0).mul(100).round(1); P["genes"]=S.sum(axis=1); P["genomes"]=X.groupby("source").size(); P.loc["all","genomes"]=len(X); say("percent of genes by source",json.loads(P.to_json(orient="index")))
# --- against the independent extraction from raw sequences (v3_extract.py, table 11 only)
ok=bad=0; badg=[]; code11=set(J.genome_id[J.code==11]); miss=[g for g in want_i if g not in keep]
for g,d in I.groupby("genome_id"):
    if g not in keep or g not in code11: continue
    od,q,_=keep[g]; a=pd.Series(q[:,0],index=od).sort_index(); b=pd.Series(hexw(d["hash"].tolist())[:,0],index=d.ordinal.to_numpy()).sort_index(); same=len(a)==len(b) and (a.index==b.index).all() and (a.to_numpy()==b.to_numpy()).all()
    ok+=same; bad+=not same
    if not same: badg.append((g,len(a),len(b),int((a.reindex(b.index)!=b).sum())))
say("genomes with proteins identical to the independent extraction / not",[ok,bad,badg[:15]]); say("independent genomes that are not in this run",len(miss))
# --- against the rehearsal of 12-22 (another run of the annotation)
t=pq.read_table(B+"rehearsal_main/out/functions.parquet"); q=raw(t["sha256"]); fn=t["function"].cast(pa.string()).to_pandas().to_numpy(); s0=t["stage"].cast(pa.string()).to_pandas().to_numpy(); r=find(q); here=r>=0; new=np.where(code[r]>=0,nm[code[r]],None); isn=lambda x:pd.isna(x)
d=here&~((new==fn)|(isn(new)&isn(fn))); say("rehearsal proteins, found here, with another name",[len(q),int(here.sum()),int(d.sum()),round(100*d.sum()/here.sum(),4)]); say("of these a name against blank, kmer_v1 involved",[int((isn(new[d])^isn(fn[d])).sum()),int(((s0[d]=="kmer_v1")|(st[r[d]]==sreg["kmer_v1"])).sum())])
say("examples name against another name",[(a,b) for a,b in zip(fn[d],new[d]) if not isn(a) and not isn(b)][:6])
Y.join(X[["source","code","calls","bp","n_cds","contigs"]]).to_parquet(B+"full_check/recount.parquet"); json.dump(OUT,open(B+"full_check/check.json","w"),indent=1,default=str); print("CHECK ENDED")
