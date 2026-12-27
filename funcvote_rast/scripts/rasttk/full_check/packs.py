# Run on the server that holds the packs, 8 processes, read-only: names per pack by stage, and how many proteins of the 12-22 rehearsal each pack holds
import glob,gzip,sys,os,multiprocessing as mp,numpy as np,pyarrow.parquet as pq
W=os.path.join(os.environ["RASTTK_ROOT"],""); c=pq.read_table(W+"rehearsal/main/out/functions.parquet",columns=["sha256"])["sha256"].combine_chunks(); c=c.chunks[0] if hasattr(c,"chunks") else c
K=np.sort(np.frombuffer(c.buffers()[1],dtype=">u8",count=4*len(c),offset=32*c.offset).reshape(-1,4)[:,0].astype(np.uint64))
def one(p):
    a=[l.rstrip("\n").split("\t") for l in gzip.open(p,"rt",encoding="utf8",errors="replace")]; h=np.array([int(x[0][:16],16) for x in a if len(x[0])==64],dtype=np.uint64); i=np.minimum(np.searchsorted(K,h),len(K)-1)
    s=[x[2] if len(x)>2 else "" for x in a]; return (os.path.basename(p)[:7],len(a),s.count("kmer_v2"),s.count("kmer_v1"),sum(x=="" for x in s),int((K[i]==h).sum()))
if __name__=="__main__":
    F=sorted(glob.glob(W+"full/ann/*.tsv.gz")); print("pack\tn\tv2\tv1\tblank\trehearsal")
    with mp.Pool(8) as P:
        for r in P.imap(one,F,chunksize=20): print(*r,sep="\t")
