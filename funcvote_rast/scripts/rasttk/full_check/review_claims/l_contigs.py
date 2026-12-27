# contig names against genome ids; does a contig belong to two genomes?
import glob,re,collections,pandas as pd,pyarrow.parquet as pq,pyarrow.compute as pc,pyarrow as pa
pa.set_cpu_count(6); G=pd.read_parquet("full_check/review_claims/genomes_s.parquet").set_index("genome_id"); R=[]
for p in sorted(glob.glob("full/cds/*.parquet")):
    t=pq.read_table(p,columns=["genome_id","contig"]); t=t.group_by(["genome_id","contig"]).aggregate([]); R.append(t.cast(pa.schema([("genome_id",pa.string()),("contig",pa.string())])))
T=pa.concat_tables(R).to_pandas(); print("genome-contig pairs",len(T)); T["src"]=T.genome_id.map(G.source)
gt=T[T.src=="GTDB_r232"].copy(); gt["pre"]=gt.contig.str.replace(r"\d+(\.\d+)?$","",regex=True); k=gt.groupby("genome_id").pre.nunique(); print("GTDB genomes",len(k),"with one contig prefix",(k==1).sum(),"more",(k>1).sum(), k[k>1].head(10).to_dict())
d=gt[gt.duplicated("contig",keep=False)]; print("GTDB contig names in two genomes",d.contig.nunique(),d.genome_id.nunique(),d.head(6).values.tolist())
for s in ("ATB","MGnify","SPIRE"):
    x=T[T.src==s]; print(s,x.contig.head(3).tolist(),"contigs in two genomes",x[x.duplicated("contig",keep=False)].contig.nunique(), "of",len(x))
a=T[T.src=="ATB"]; m=a.contig.str.extract(r"^(SAM[A-Z]*\d+)")[0]; print("ATB contigs that name a sample",m.notna().sum(),"equal to the genome",(m==a.genome_id).sum())
a=T[T.src=="MGnify"]; m=a.contig.str.extract(r"^(MGYG\d+)")[0]; print("MGnify contigs that name a genome",m.notna().sum(),"equal",(m==a.genome_id).sum())
