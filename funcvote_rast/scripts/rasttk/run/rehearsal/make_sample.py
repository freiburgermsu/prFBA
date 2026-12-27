"""make_sample.py ALL_JOBS.parquet OUT.parquet: seeded random archives per source (all wanted genomes of each) plus forced archives that hold genomes on code 4 or 25 and the one failed KBDL call."""
import sys,random,pandas as pd
J=pd.read_parquet(sys.argv[1]); J=J[J.archive_oid!="local_fasta"]; R=random.Random(20261223); N={"SPIRE":7,"GTDB_r232":16,"MGnify":2,"ATB":1}; pick={}
for s,n in N.items():
    for a in R.sample(sorted(J[J.source==s].archive_oid.unique()),n): pick[a]="random"
def force(q,n):
    c=sorted(set(q.archive_oid)-set(pick))
    for a in R.sample(c,min(n,len(c))): pick[a]="forced"
force(J[J.genome_id.isin(["spire_mag_00033305","spire_mag_00173773","spire_mag_02034436","spire_mag_02034591"])],1); force(J[J.genome_id.isin(["spire_mag_00017149","spire_mag_01746105","spire_mag_01960652"])],1); force(J[(J.code==4)&(J.source=="GTDB_r232")],1); force(J[(J.code==25)&(J.source=="GTDB_r232")],1); force(J[(J.calls=="pyrodigal")&(J.code==11)],1)
S=J[J.archive_oid.isin(pick)].copy(); S["pick"]=S.archive_oid.map(pick); S.reset_index(drop=True).to_parquet(sys.argv[2],index=False)
print(S.groupby(["pick","source"]).agg(archives=("archive_oid","nunique"),genomes=("genome_id","size"),kbdl_cds=("expect_cds","sum"),GB=("archive_bytes",lambda x:round(x[~S.archive_oid[x.index].duplicated()].sum()/1e9,2))).to_string()); print(len(S),"genomes",round(100*len(S)/len(J),2),"% of all; codes",S.code.value_counts().to_dict(),"calls",S.calls.value_counts().to_dict())
