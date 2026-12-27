"""extract.py RUN [PROCS]: per archive, stream the tar once, translate every kept CDS, and write
  RUN/prot/<archive>.parquet  sha256 (32 raw bytes), seq : each distinct protein of the archive once
  RUN/cds/<archive>.parquet   genome_id, contig, ordinal, begin, end, strand, partial_begin, partial_end, sha256 : every kept CDS
  RUN/gen/<archive>.tsv       one row per wanted genome: counts, checks, error. Written last, so it marks the archive as done.
Files are written as *.<pid>.tmp and renamed. Archives that are done without an error, for the same genomes with the same code and calls, are skipped: run it again to resume.
sha256 is of the uppercase protein without the closing '*'. ordinal is KBDL's CDS number, or the pyrodigal order for calls=pyrodigal."""
import sys,os,time,glob,tarfile,hashlib,resource,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
from pack import workers,jobs,KEY
OBJ=os.path.join(os.environ["KBDL_OBJECTS"],""); RUN=os.path.abspath(sys.argv[1]); N=int(sys.argv[2]) if len(sys.argv)>2 else 8
CDS=pa.schema([("genome_id",pa.string()),("contig",pa.string()),("ordinal",pa.int32()),("begin",pa.int32()),("end",pa.int32()),("strand",pa.int8()),("partial_begin",pa.bool_()),("partial_end",pa.bool_()),("sha256",pa.binary(32))])
PROT=pa.schema([("sha256",pa.binary(32)),("seq",pa.string())])
# codon tables on base codes A C G T other = 0..4; a codon with any other base is X
ENC=np.full(256,4,np.uint8)
for i,b in enumerate(("Aa","Cc","Gg","TtUu")): ENC[[ord(x) for x in b]]=i
AA="KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"   # code 11, codons in order AAA AAC AAG AAT ACA ... TTT
def tables(code):
    f=np.full(125,ord("X"),np.uint8); r=f.copy()
    for i,a in enumerate(AA):
        x,y,z=i//16,i//4%4,i%4
        if (x,y,z)==(3,2,0): a={11:"*",4:"W",25:"G"}[code]                # TGA
        f[25*x+5*y+z]=ord(a); r[25*(3-z)+5*(3-y)+(3-x)]=ord(a)           # r: the codon read on the other strand
    return f,r
TAB={c:tables(c) for c in (4,11,25)}
def contigs(raw):
    out={}
    for rec in (b"\n"+raw).split(b"\n>")[1:]:
        h,_,s=rec.partition(b"\n"); n=h.split()[0].decode()
        if n in out: raise ValueError("contig name twice: "+n)
        out[n]=s.translate(None,b"\r\n\t ")
    return out
def kbdl_calls(row,seqs):
    """coordinates of the kept CDS from the companion's row; contig order and lengths must match the FASTA"""
    c=row["contigs"].values; names=[x.split()[0] for x in c.field("source_id").to_pylist()]; S=[seqs[n] for n in names]
    if [len(s) for s in S]!=c.field("length").to_pylist(): raise ValueError("contig lengths differ from the companion")
    v=row["cds"].values; k=~v.field("dropped_overlapping_rna").to_numpy(zero_copy_only=False)
    return names,S,{f:v.field(f).to_numpy(zero_copy_only=False)[k] for f in ("contig","ordinal","begin","end","strand","partial_begin","partial_end")}
def own_calls(seqs,code):
    import pyrodigal
    names=list(seqs); S=[seqs[n] for n in names]; g=pyrodigal.GeneFinder(meta=False); g.train(*S,translation_table=code)
    q=[(i,x.begin,x.end,x.strand,x.partial_begin,x.partial_end) for i,s in enumerate(S) for x in g.find_genes(s)]
    c=dict(zip(("contig","begin","end","strand","partial_begin","partial_end"),map(np.array,zip(*q)))); c["ordinal"]=np.arange(len(q)); return names,S,c
def proteins(S,c,code):
    f,r=TAB[code]; cur=-1; out=[]
    for k,b,e,s,pb,pe in zip(*(c[x].tolist() for x in ("contig","begin","end","strand","partial_begin","partial_end"))):
        if k!=cur: x=ENC[np.frombuffer(S[k],np.uint8)]; L=len(x); x=x[:-2]*25+x[1:-1]*5+x[2:]; F=f[x]; R=r[x]; cur=k
        if not 1<=b<e<=L: raise ValueError(f"coordinates {b}-{e} outside contig of {L}")
        n=(e-b+1)//3*3
        if s==1: p=F[b-1:b-1+n:3].tobytes(); no5,no3=pb,pe
        else: p=R[e-n:e-2:3][::-1].tobytes(); no5,no3=pe,pb
        if not no5: p=b"M"+p[1:]
        if not no3 and p[-1:]==b"*": p=p[:-1]
        out.append(p)
    return out
class Out:
    """parquet writer that collects batches and writes row groups of about 200,000 rows"""
    def __init__(s,path,schema,dic): s.p=path; s.t=f"{path}.{os.getpid()}.tmp"; s.w=pq.ParquetWriter(s.t,schema,compression="zstd",use_dictionary=dic,write_statistics=False); s.sc=schema; s.b=[]; s.n=0
    def add(s,cols,flush=200000):
        s.b.append(pa.record_batch([pa.array(c,type=f.type) for c,f in zip(cols,s.sc)],schema=s.sc)); s.n+=s.b[-1].num_rows
        if s.n>=flush: s.flush()
    def flush(s):
        if s.b: s.w.write_table(pa.Table.from_batches(s.b),row_group_size=1<<30); s.b=[]; s.n=0
    def close(s): s.flush(); s.w.close(); os.rename(s.t,s.p)
def fastas(oid,want):
    """(entry name, bytes) of the wanted members, in the order they come out of the archive"""
    if oid=="local_fasta":
        for n in want:
            p=f"{RUN}/local_fasta/{n}"
            if os.path.exists(p): yield n,open(p,"rb").read()
        return
    left=set(want)
    with tarfile.open(OBJ+oid,"r|*",bufsize=1<<20) as tf:
        for m in tf:
            if m.name in left: left.discard(m.name); yield m.name,tf.extractfile(m).read()
            if not left: break
def one(a):
    oid,rows=a; t0=time.time(); c0=time.process_time(); want={r["entry_name"]:r for r in rows}; seen=set(); st={}; tr=0.
    g=f"{RUN}/gen/{oid}.tsv"; os.path.exists(g) and os.remove(g)   # no old mark while prot/ and cds/ are replaced
    pa.set_cpu_count(1); P=Out(f"{RUN}/prot/{oid}.parquet",PROT,False); C=Out(f"{RUN}/cds/{oid}.parquet",CDS,["genome_id","contig"]); err=""
    try:
        comp={}; kb=[r["genome_id"] for r in rows if r["calls"]=="kbdl"]
        if kb:
            f=pq.ParquetFile(OBJ+rows[0]["companion_oid"]); md=(f.schema_arrow.metadata or {}).get(b"source_archive_object_id",b"").decode()
            if md!=oid: raise ValueError("companion belongs to archive "+md)
            t=f.read(columns=["genome_key","contigs","cds"],use_threads=False); t=t.filter(pc.is_in(t["genome_key"],value_set=pa.array(kb))).combine_chunks(); comp={g:{c:t[c][i] for c in ("contigs","cds")} for i,g in enumerate(t["genome_key"].to_pylist())}
        for name,raw in fastas(oid,want):
            t1=time.time(); r=want[name]; g=r["genome_id"]; e=""; k=dict(contigs=0,bp=0,n_cds=0,aa=0,n_with_x=0,n_inner_stop=0,n_empty=0)
            try:
                seqs=contigs(raw); k["contigs"]=len(seqs); k["bp"]=sum(map(len,seqs.values()))
                if k["bp"]!=r["expect_bp"]: raise ValueError(f"{k['bp']} bp, expected {r['expect_bp']}")
                names,S,c=kbdl_calls(comp[g],seqs) if r["calls"]=="kbdl" else own_calls(seqs,r["code"]); p=proteins(S,c,r["code"]); h=[hashlib.sha256(x).digest() for x in p]
                k.update(n_cds=len(p),aa=sum(map(len,p)),n_with_x=sum(b"X" in x for x in p),n_inner_stop=sum(b"*" in x for x in p),n_empty=sum(not x for x in p))
                if r["calls"]=="kbdl" and len(p)!=r["expect_cds"]: raise ValueError(f"{len(p)} CDS, expected {r['expect_cds']}")
                new=[(x,y.decode()) for x,y in dict(zip(h,p)).items() if y and x not in seen]; seen.update(x for x,_ in new)
                if new: P.add(list(zip(*new)))
                C.add([[g]*len(p),np.array(names,dtype=object)[c["contig"]],c["ordinal"],c["begin"],c["end"],c["strand"],c["partial_begin"],c["partial_end"],h])
            except Exception as x: e=repr(x)[:300]
            st[g]=dict(k,error=e); tr+=time.time()-t1
    except Exception as x: err=repr(x)[:300]
    P.close(); C.close(); R=[dict(genome_id=r["genome_id"],source=r["source"],code=r["code"],calls=r["calls"],**st.get(r["genome_id"],dict(contigs=0,bp=0,n_cds=0,aa=0,n_with_x=0,n_inner_stop=0,n_empty=0,error=err or ("no such file in local_fasta/" if oid=="local_fasta" else "not found in the archive")))) for r in rows]
    pd.DataFrame(R).to_csv(f"{RUN}/gen/{oid}.tsv.tmp",sep="\t",index=False); os.rename(f"{RUN}/gen/{oid}.tsv.tmp",f"{RUN}/gen/{oid}.tsv")
    return dict(archive=oid,source=rows[0]["source"],bytes=int(rows[0]["archive_bytes"]),genomes=len(rows),errors=sum(bool(x["error"]) for x in R),cds=sum(x["n_cds"] for x in R),distinct=len(seen),wall=round(time.time()-t0,2),translate=round(tr,2),cpu=round(time.process_time()-c0,2),maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
def done(oid,rows):
    p=f"{RUN}/gen/{oid}.tsv"
    if not os.path.exists(p): return False
    t=pd.read_csv(p,sep="\t",dtype={"genome_id":str}); return t.error.isna().all() and sorted(t[KEY].itertuples(index=False,name=None))==sorted(tuple(r[k] for k in KEY) for r in rows)
if __name__=="__main__":
    J=jobs(RUN)   # takes the lock before any temp file is deleted
    for d in ("prot","cds","gen"): os.makedirs(f"{RUN}/{d}",exist_ok=True); [os.remove(x) for x in glob.glob(f"{RUN}/{d}/*.tmp")]
    G=[(o,g.to_dict("records")) for o,g in J.groupby("archive_oid",sort=False)]; todo=[x for x in G if not done(*x)]; todo.sort(key=lambda x:-x[1][0]["archive_bytes"])
    t=time.time(); bad=0; n=0; print(time.strftime("%F %T %Z"),len(G),"archives,",len(todo),"to do,",sum(os.path.exists(f"{RUN}/gen/{x[0]}.tsv") for x in todo),"of them again (an error, or the job list changed),",N,"processes",flush=True)
    with workers(N) as P, open(RUN+"/extract_times.tsv","a") as F:
        if not F.tell(): F.write("archive\tsource\tbytes\tgenomes\terrors\tcds\tdistinct\twall\ttranslate\tcpu\tmaxrss_mb\n")
        for i,r in enumerate(P.map(one,todo),1):
            F.write("\t".join(map(str,r.values()))+"\n"); F.flush(); bad+=r["errors"]; n+=r["cds"]
            if i%50==0 or i==len(todo) or r["errors"]: print(i,"/",len(todo),n,"CDS",round(time.time()-t),"s","" if not r["errors"] else f"{r['errors']} genome(s) with an error in {r['archive']}",flush=True)
    print("DONE archives",len(todo),"CDS",n,"genomes with an error",bad,round(time.time()-t,1),"s"); sys.exit(1 if bad else 0)
