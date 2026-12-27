# On the server that holds the archives, 4 processes, read-only: translate the 339 differing genes from the raw contigs in both ways and see whose hash each way gives
import os,sys,tarfile,hashlib,io,multiprocessing as mp,pandas as pd,pyarrow.parquet as pq
from Bio import SeqIO
from Bio.Seq import Seq
O=os.path.join(os.environ["KBDL_OBJECTS"],""); W=os.environ["RASTTK_ROOT"]; D=pd.read_csv(W+"/plan/recheck/diff.tsv",sep="\t"); J=pd.read_parquet(W+"/full/jobs.parquet").set_index("genome_id")
def one(a):
    gs=D[D.genome.map(J.archive_oid)==a]; names={J.entry_name[g]:g for g in gs.genome.unique()}; R=[]
    with tarfile.open(O+a,"r|*") as tf:
        for m in tf:
            if m.name in names:
                g=names.pop(m.name); s={x.id:str(x.seq).upper() for x in SeqIO.parse(io.StringIO(tf.extractfile(m).read().decode()),"fasta")}
                for r in gs[gs.genome==g].itertuples():
                    n=Seq(s[r.contig][r.begin-1:r.end]); n=str(n.reverse_complement() if r.strand==-1 else n); no5=r.pe if r.strand==-1 else r.pb; no3=r.pb if r.strand==-1 else r.pe; H=[]
                    cod=[n[i:i+3] for i in range(0,len(n)//3*3,3)]; p0=str(Seq("".join(cod)).translate(table=11))
                    for p in ("".join("X" if set(c)-set("ACGT") else q for c,q in zip(cod,p0)),p0):
                        if not no5: p="M"+p[1:]
                        if not no3 and p.endswith("*"): p=p[:-1]
                        H.append(hashlib.sha256(p.encode()).hexdigest())
                    R.append((g,r.ordinal,H[0]==r.mine,H[1]==r.other,sum(bool(set(c)-set("ACGT")) for c in cod)))
                if not names: break
    return R
if __name__=="__main__":
    with mp.Pool(4) as P: T=pd.DataFrame([x for r in P.imap_unordered(one,sorted(set(D.genome.map(J.archive_oid)))) for x in r],columns=["g","o","X_rule_gives_ours","degenerate_rule_gives_other","ambiguous_codons"])
    print(len(T),"genes;",T.groupby(["X_rule_gives_ours","degenerate_rule_gives_other"]).size().to_dict(),"ambiguous codons min",T.ambiguous_codons.min())
