import os,numpy as np,pandas as pd,pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc
B=os.path.expanduser("~/prfba_funcvote/scale_plan/"); D=B+"full/"
f=pq.ParquetFile(D+"out/functions.parquet"); HP=[]; 
t=pq.read_table(D+"out/functions.parquet",columns=["sha256","function"]); fn=pc.cast(t["function"],pa.string()); m=pc.equal(fn,"Hypothetical Protein"); hp=set(x for x in t.filter(m)["sha256"].to_pylist()); print("distinct proteins called 'Hypothetical Protein'",len(hp)); del t,fn
I=pq.read_table(B+"verify1/pass1/my_proteins.parquet").to_pandas(); J=pd.read_parquet(D+"jobs.parquet").set_index("genome_id"); G=pd.read_parquet(D+"out/genomes.parquet").set_index("genome_id"); R=pd.read_parquet(B+"full_check/recount.parquet"); R=R if R.index.name=="genome_id" else R.set_index("genome_id")
d=(R.hypothetical-G.hypothetical.reindex(R.index)); print("genomes with another hypothetical count",int((d!=0).sum()),"genes",int(d.sum()),"named the other way",int((G.named.reindex(R.index)-R.named).sum()))
st=pd.read_csv(B+"verify1/pass1/my_stats.tsv",sep="\t",dtype={"genome_id":str}).set_index("genome_id"); S={g:x for g,x in I.groupby("genome_id")}
out=[]; n=0; genes=0
for a,gs in J[J.index.isin(S)&(J.code==11)].groupby("archive_oid"):
    c=pq.read_table(D+f"cds/{a}.parquet").to_pandas(); 
    for g in gs.index:
        x=c[c.genome_id==g].set_index("ordinal"); y=S[g].set_index("ordinal"); h=x.sha256.map(lambda b:b.hex()); n+=1; genes+=len(x)
        z=h.index[h!=y["hash"].reindex(h.index)]
        for o in z: r=x.loc[o]; out.append((g,o,r.contig,r.begin,r.end,r.strand,r.partial_begin,r.partial_end,y.partial.get(o),y.length.get(o),G.n_with_x[g],G.n_inner_stop[g],(st["ambig"] if "ambig" in st else pd.Series(0,index=st.index)).get(g)))
O=pd.DataFrame(out,columns="genome ordinal contig begin end strand pb pe partial2 len2 n_with_x n_inner_stop ambig2".split()); O["span"]=O.end-O.begin+1; O["mod3"]=O.span%3
print("genomes",n,"genes",genes,"different proteins",len(O),"in genomes",O.genome.nunique()); print(O.head(12).to_string()); print(O.groupby(["pb","pe","mod3"]).size()); print("genomes with a difference: ambiguous genes by the second extraction",O.groupby("genome").ambig2.first().describe().to_dict()); 
g=[g for g in S if g in J.index and J.code[g]==11]; print("genomes without a difference: ambiguous genes",(st["ambig"] if "ambig" in st else pd.Series(0,index=st.index)).reindex([x for x in g if x not in set(O.genome)]).fillna(0).describe().to_dict())
cnt=O.groupby("genome").size(); print("differences never exceed ambiguous genes:",bool((cnt<=(st["ambig"] if "ambig" in st else pd.Series(0,index=st.index)).reindex(cnt.index)).all()))
O.to_csv(B+"full_check/protein_differences.tsv",sep="\t",index=False)
