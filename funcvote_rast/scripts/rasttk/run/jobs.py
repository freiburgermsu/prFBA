"""jobs.py WORKLIST.parquet|WORKLIST.tsv.gz OUT.parquet [--in-kbdl-only]: one row per genome to annotate (the distinct, prokaryote-like representatives).
Genetic codes come from the worklist, corrected by code_fixes.tsv (independent check of 2026-12-22). Genomes with KBDL gene calls on code 11
use KBDL's coordinates (calls=kbdl); the others are called again with pyrodigal and their own code (calls=pyrodigal).
Genomes that are not in KBDL get archive_oid=local_fasta: put their FASTA in RUN/local_fasta/<genome_id>.fna before extract.py,
or leave them out with --in-kbdl-only.
The number of genomes also goes to OUT.count: the later steps stop if jobs.parquet has more or fewer genomes than that."""
import sys,os,pandas as pd
w=pd.read_csv(sys.argv[1],sep="\t",low_memory=False,dtype={c:str for c in ("archive_oid","archive","entry_name","companion_oid")}) if sys.argv[1].endswith((".tsv",".tsv.gz")) else pd.read_parquet(sys.argv[1]); fix=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),"code_fixes.tsv"),sep="\t").set_index("genome_id").code
assert fix.index.isin(w.genome_id).all()
w=w[w.identical_annotated_genome.isna()&w.identical_to_worklist_rep.isna()&~w.flag_not_prokaryote_like].copy()
w["code"]=w.genome_id.map(fix).fillna(w.genetic_code_use).astype("int8"); kb=(w.code==11)&(w.genecall_status=="called"); loc=w.archive_oid.isna()
w["calls"]=kb.map({True:"kbdl",False:"pyrodigal"}); w["expect_bp"]=w.bp.astype("int64"); w["expect_cds"]=w.kbdl_n_cds_kept.where(kb).astype("Int64")
if "--in-kbdl-only" in sys.argv: print("left out, not in KBDL:",int(loc.sum())); w=w[~loc]; loc=loc[~loc]
w.loc[loc,"archive_oid"]="local_fasta"; w.loc[loc,"entry_name"]=w.genome_id[loc]+".fna"; w.loc[loc,"archive_bytes"]=0
j=w[["genome_id","source","archive_oid","archive","archive_bytes","entry_name","companion_oid","code","calls","expect_bp","expect_cds"]].reset_index(drop=True)
assert j.genome_id.is_unique and not j.duplicated(["archive_oid","entry_name"]).any(); K=["genome_id","code","calls"]
if os.path.exists(sys.argv[2]) and pd.read_parquet(sys.argv[2])[K].astype(str).values.tolist()!=j[K].astype(str).values.tolist(): sys.exit(sys.argv[2]+" exists and holds another job list: use a new RUN folder")
j.to_parquet(sys.argv[2],index=False); open(sys.argv[2]+".count","w").write(f"{len(j)}\n")
print(len(j),"genomes",j.archive_oid.nunique(),"archives; codes",j.code.value_counts().to_dict(),"; calls",j.calls.value_counts().to_dict(),"; not in KBDL",int(loc.sum()),"; expected CDS (kbdl)",int(j.expect_cds.sum()))
