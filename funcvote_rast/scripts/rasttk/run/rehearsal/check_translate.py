"""Independent check of extract.py: up to 3 random genomes per archive and every genome on code 4/25 or called with pyrodigal. Members are read again, translated with Biopython,
and sequence, sha256 and coordinates are compared with cds/ and prot/. Re-called genomes are also compared with pyrodigal's own translation."""
import os,sys,io,random,tarfile,hashlib,collections,multiprocessing as mp,pandas as pd,pyarrow.parquet as pq,pyrodigal
from Bio import SeqIO
from Bio.Seq import Seq
RUN=sys.argv[1]; O=os.path.join(os.environ["KBDL_OBJECTS"],"")
def one(a):
    oid,g=a; r=random.Random(oid); g=g.to_dict("records"); pick={x["entry_name"]:x for x in r.sample(g,min(3,len(g)))}; pick.update({x["entry_name"]:x for x in g if x["code"]!=11 or x["calls"]!="kbdl"}); k=collections.Counter()
    cds=pq.read_table(f"{RUN}/cds/{oid}.parquet",filters=[("genome_id","in",[x["genome_id"] for x in pick.values()])]).to_pandas(); P=dict(zip(*pq.read_table(f"{RUN}/prot/{oid}.parquet").to_pydict().values())); left=set(pick)
    if any(x["calls"]=="kbdl" for x in pick.values()): T={x["genome_key"]:x for x in pq.read_table(O+g[0]["companion_oid"],columns=["genome_key","contigs","cds"],filters=[("genome_key","in",[x["genome_id"] for x in pick.values()])]).to_pylist()}
    with tarfile.open(O+oid,"r|*") as tf:
        for m in tf:
            if m.name not in left: continue
            left.discard(m.name); x=pick[m.name]; S={q.id:str(q.seq).upper() for q in SeqIO.parse(io.StringIO(tf.extractfile(m).read().decode()),"fasta")}; c=cds[cds.genome_id==x["genome_id"]]; k["genomes"]+=1; k["genomes code %d %s"%(x["code"],x["calls"])]+=1
            mine=list(c[["contig","begin","end","strand","partial_begin","partial_end"]].itertuples(index=False,name=None))
            if x["calls"]=="kbdl": t=T[x["genome_id"]]; ref=[(t["contigs"][y["contig"]]["source_id"].split()[0],y["begin"],y["end"],y["strand"],y["partial_begin"],y["partial_end"]) for y in t["cds"] if not y["dropped_overlapping_rna"]]; tr=None
            else:
                f=pyrodigal.GeneFinder(meta=False); f.train(*[s.encode() for s in S.values()],translation_table=x["code"]); q=[(n,y) for n,s in S.items() for y in f.find_genes(s.encode())]; ref=[(n,y.begin,y.end,y.strand,y.partial_begin,y.partial_end) for n,y in q]; tr=[y.translate(include_stop=False) for _,y in q]
            k["coordinate lists differ"]+=mine!=ref
            for i,((n,b,e,s,pb,pe),h) in enumerate(zip(mine,c.sha256)):
                d=S[n][b-1:e]; d=str(Seq(d).reverse_complement()) if s==-1 else d; no5,no3=(pb,pe) if s==1 else (pe,pb); d=d[:len(d)//3*3]; p="".join("X" if set(d[j:j+3])-set("ACGT") else str(Seq(d[j:j+3]).translate(table=x["code"])) for j in range(0,len(d),3)) if set(d)-set("ACGT") else str(Seq(d).translate(table=x["code"]))
                p=p if no5 else "M"+p[1:]; p=p[:-1] if not no3 and p[-1]=="*" else p; k["cds"]+=1; k["sha differs"]+=hashlib.sha256(p.encode()).digest()!=h; k["sequence differs"]+=P[h]!=p; k["with X"]+="X" in p; k["reverse"]+=s==-1; k["partial"]+=pb or pe; k["length not a multiple of 3"]+=(e-b+1)%3!=0
                if tr: k["pyrodigal translation differs"]+=tr[i]!=p; k["pyrodigal compared"]+=1
            if not left: break
    k["not found"]+=len(left); return k
if __name__=="__main__":
    J=pd.read_parquet(RUN+"/jobs.parquet"); C=collections.Counter()
    with mp.Pool(8) as P:
        for k in P.imap_unordered(one,list(J.groupby("archive_oid"))): C.update(k)
    print(dict(C))
