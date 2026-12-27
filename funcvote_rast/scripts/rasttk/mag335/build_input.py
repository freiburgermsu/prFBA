"""build_input.py: input for the local RASTtk run of the 335 self-annotated salterns MAGs (classes C and B-self). FM only, reads files, no network.
Writes beside this file:
  in/               a RUN folder for ~/prfba_funcvote/scale_plan/run (annotate.sh, collect.py), and the ONLY part that may leave FM. Feature ids are protein
                    sha256 values; packs are in sha256 order, so no genome, sample or neighbourhood can be read from them. The one 'genome' in its tables is called 'pool'.
                      packs.tsv, packs/pNNNNNN.proteins.gto.json   what the containers read (20,000 proteins a pack), written by the driver's own pack.py
                      jobs.parquet(.count), gen/, cds/, prot/      what pack.py and collect.py need for their completeness check
  genes.tsv         genome, gene, protein_sha256, genetic_code, code_source, code_called : one row per gene of the present calls (Prodigal 2.6.3 -p meta, 2026-12-08)
  genes_recalled.tsv  the same columns: genes called again on the contigs that Prodigal read with another genetic code than the genome's
  proteins.tsv      protein_sha256, protein_md5, length, n_genes, n_genomes, set (present | recalled) : one row per distinct protein. md5 is the key of rast_functions.tsv
genetic_code: GTDB-Tk's translation table. It has no row for the 128 genomes that its ANI screen placed; those get 11, checked by coding density (code_source ani_screen).
code_called: the table Prodigal used for the contig. In -p meta mode it ignores -g 11 and takes the table of the best-scoring model, so some contigs were read with table 4.
gene is the feature number in runs/novel_mag_db/db/genomes/<genome>.json (order of genes.faa)."""
import csv,hashlib,os,re,subprocess,sys,collections,multiprocessing as mp
import pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyrodigal
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/novel_mag_db"); DRV=os.path.expanduser("~/prfba_funcvote/scale_plan/run"); N=8
sys.path.insert(0,os.path.expanduser("~/Documents/prFBA-fv")); sys.dont_write_bytecode=True
from function_strings import protein_sha256
COLS=["genome","gene","protein_sha256","genetic_code","code_source","code_called"]
def fasta(p):
    n=None;s=[]
    for l in open(p):
        if l[0]==">":
            if n is not None: yield n,"".join(s)
            n=l[1:].split()[0]; s=[]
        else: s.append(l.strip())
    if n is not None: yield n,"".join(s)
def density(S,code):
    g=pyrodigal.GeneFinder(meta=False); g.train(*S,translation_table=code); return sum(x.end-x.begin+1 for s in S for x in g.find_genes(s))/sum(map(len,S))
def one(job):
    sha,code=job; g="nmag_"+sha[:16]; d=f"{R}/annot/{sha}"; tab={}; c=None; src="gtdbtk"
    for l in open(d+"/genes.gff"):
        if l.startswith("# Sequence Data"): c=re.search('seqhdr="([^" ]*)',l).group(1)
        elif l.startswith("# Model Data"): tab[c]=int(re.search(r"transl_table=(\d+)",l).group(1))
    C=list(fasta(f"{R}/query_fasta/{sha}.fa")); S=[s.encode() for _,s in C]; dens=None
    if code is None:   # GTDB-Tk's own rule: table 4 if it raises the coding density by more than 5 points to over 70%
        a,b=density(S,11),density(S,4); code=4 if b-a>.05 and b>.7 else 11; src="ani_screen"; dens=(round(a,4),round(b,4))
    P={}; genes=[]; again=[]
    for i,(n,s) in enumerate(fasta(d+"/genes.faa"),1):
        s=s.rstrip("*"); h=protein_sha256(s); P[h]=s; genes.append((g,i,h,code,src,tab[n.rsplit("_",1)[0]]))
    bad=[k for k,(n,_) in enumerate(C) if n in tab and tab[n]!=code]
    if bad:
        f=pyrodigal.GeneFinder(meta=False); f.train(*S,translation_table=code); i=0
        for k in bad:
            for x in f.find_genes(S[k]):
                i+=1; s=x.translate(include_stop=False) if "include_stop" in (x.translate.__doc__ or "") else x.translate(); s=s.rstrip("*"); h=protein_sha256(s); P[h]=s; again.append((g,f"r{i}",h,code,src,code))
    replaced=sum(1 for x in genes if x[5]!=code); return g,P,genes,again,dict(genome=g,code=code,src=src,dens=dens,contigs=len(C),contigs_other_code=len(bad),genes=len(genes),genes_other_code=replaced,genes_recalled=len(again))
if __name__=="__main__":
    M=sorted({r["sha256"] for r in csv.DictReader(open(R+"/final/classes.tsv"),delimiter="\t") if r["class"] in ("C","B-self")}); assert len(M)==335
    T=dict(l.rstrip("\n").split("\t") for l in open(R+"/gtdbtk/identify/gtdbtk.translation_table_summary.tsv")); T={k:int(v) for k,v in T.items()}
    with mp.Pool(N) as X: Q=X.map(one,[(s,T.get("nmag_"+s[:16])) for s in M],chunksize=1)
    seq={};genes=[];again=[]
    for g,P,a,b,_ in Q: seq.update(P); genes+=a; again+=b
    G=pd.DataFrame(genes,columns=COLS); A=pd.DataFrame(again,columns=COLS); G.to_csv(H+"/genes.tsv",sep="\t",index=False); A.to_csv(H+"/genes_recalled.tsv",sep="\t",index=False)
    I=pd.DataFrame([x[4] for x in Q]); I.to_csv(H+"/genomes.tsv",sep="\t",index=False)
    B=pd.concat([G,A]); u=B.groupby("protein_sha256").agg(n_genes=("genome","size"),n_genomes=("genome","nunique")).sort_index(); own=set(G.protein_sha256)
    ids=list(u.index); assert set(ids)==set(seq)
    pd.DataFrame(dict(protein_sha256=ids,protein_md5=[hashlib.md5(seq[h].encode()).hexdigest() for h in ids],length=[len(seq[h]) for h in ids],n_genes=u.n_genes.values,n_genomes=u.n_genomes.values,set=["present" if h in own else "recalled" for h in ids])).to_csv(H+"/proteins.tsv",sep="\t",index=False)
    # the RUN folder: one pseudo-genome 'pool' that holds every distinct protein once
    r=H+"/in"; [os.makedirs(f"{r}/{d}",exist_ok=True) for d in ("prot","cds","gen")]; raw=[bytes.fromhex(h) for h in ids]; n=len(ids)
    pq.write_table(pa.table({"sha256":pa.array(raw,pa.binary(32)),"seq":pa.array([seq[h] for h in ids])}),r+"/prot/pool.parquet",compression="zstd",use_dictionary=False)
    pq.write_table(pa.table({"genome_id":pa.array(["pool"]*n),"sha256":pa.array(raw,pa.binary(32))}),r+"/cds/pool.parquet",compression="zstd",use_dictionary=["genome_id"])
    row=dict(genome_id="pool",source="pool",code=11,calls="present"); pd.DataFrame([dict(row,n_cds=n,error="")]).to_csv(r+"/gen/pool.tsv",sep="\t",index=False)
    pd.DataFrame([dict(row,archive_oid="pool")]).to_parquet(r+"/jobs.parquet",index=False); open(r+"/jobs.parquet.count","w").write("1")
    print(f"genomes {len(M)} | genes {len(G)} distinct {len(own)} | genes on contigs read with another code {I.genes_other_code.sum()}, called again {len(A)}, new distinct proteins {n-len(own)} | to annotate {n}, {sum(map(len,seq.values()))} residues",flush=True)
    sys.exit(subprocess.run([sys.executable,"-B",DRV+"/pack.py",r,str(N)]).returncode)
